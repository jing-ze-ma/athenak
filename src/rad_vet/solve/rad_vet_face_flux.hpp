#ifndef RAD_VET_SOLVE_RAD_VET_FACE_FLUX_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACE_FLUX_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_face_flux.hpp
//! \brief device functions on faces: the sources of a face's energy flux (FaceSource) and
//! the flux itself (FaceFlux)

#include <type_traits>

#include "rad_vet/solve/rad_vet_face_stress.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real AdvectCorr
//! \brief upwind advection: the lagged rest of the upwind share phi of a face,
//!   A_f = a_up E_up + [(a E)_f - a_up E_up]^k,  (a E)_f the FaceMeanL mean,
//! donor cell in the matrix (M-matrix at any beta tau), rest at E^k (CLW_EK).
//! (AdvectLight adds the way from that mean to the gas's own face value, in 0 .. 2 E_up)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real AdvectCorr(const SA &x, const int dir, const int m, const int k,
                const int j, const int i, const FacePre *pp = nullptr) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  auto e = [&](const int o) {return x.w(m,CLW_EK,k+o*dk,j+o*dj,i+o*di);};
  Real ul, ur, gl;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
  }
  const Real gr = 1.0 - gl;
  return (gl*ul + gr*ur > 0.0) ? gr*(ur*e(0) - ul*e(-1)) : gl*(ul*e(-1) - ur*e(0));
}

//----------------------------------------------------------------------------------------
//! \fn Real LimitedFace
//! \brief the value at a face of the limited linear reconstruction (PLM: van Leer's, on
//! spherical grids and an uneven x1 of the volume centroids) of the cell below it (lo) or
//! above it, as the gas's; f the cells of a merged lateral group.  e(o): the cell o from
//! the face's upper one

template <typename SA, typename F>
KOKKOS_INLINE_FUNCTION
Real LimitedFace(const SA &x, const int dir, const int m, const int j, const int i,
                 const bool lo, const int f, const F &e) {
  const int u = lo ? -1 : 0, s = lo ? 1 : -1;   // (its place, the way to the face)
  Real ef, d;
  if ((x.geo && dir == 0) || (x.sph && dir == 1 && f == 1)) {
    auto &xv = (dir == 0) ? x.x1v : x.x2v;
    auto &xf = (dir == 0) ? x.x1f : x.x2f;
    const int p = (dir == 0) ? i : j, c = p + u;
    WbRecon::PLM_nonuniform(e(u - s), e(u), e(u + s), fabs(xv(m,c) - xv(m,c-s)),
                            fabs(xv(m,c+s) - xv(m,c)),
                            fabs(xv(m,c) - xf(m,c + (lo ? 0 : 1))),
                            fabs(xf(m,p) - xv(m,c)), ef, d);
  } else {
    PLM(e(u - s*f), e(u), e(u + s), ef, d);
  }
  return ef;
}

//----------------------------------------------------------------------------------------
//! \fn Real CarriedE
//! \brief the E that the gas velocity uf carries through a face: LimitedFace of the
//! upwind cell, as the gas's mass and energy; 0 <= E_f <= 2 E_up.  e(o): E of the cell o
//! from the face's upper one, cln_edep deep.  As in the gas:
//! a merged lateral group is one cell, and a face that took the first-order flux
//! (cln_sfo) carries the donor cell.  The first cell at an end of the x1 mesh has no cell
//! beyond it: the slope to its one neighbour, at most that of a profile that falls to 0
//! at the cell's far face (PLM's own bound; without it the face carries more light than
//! the cell holds, and the solves of flux_pulse at 10 cells a step fail).  em: the two
//! cells' mean, for a face inside a group and a group too wide for the ghosts

template <typename SA, typename F>
KOKKOS_INLINE_FUNCTION
Real CarriedE(const SA &x, const int dir, const int m, const int k, const int j,
              const int i, const Real uf, const Real em, const F &e) {
  const bool lo = (uf > 0.0);        // (the upwind cell: the lower one)
  const int u = lo ? -1 : 0, s = lo ? 1 : -1;   // (its place, the way to the face)
  const Real eu = e(u);
  if (x.sfo.size() > 0 && ((x.sfo(m,k,j,i) >> dir) & 1)) return eu;
  const int f = (x.mg && dir > 0) ? x.mf(m,i) : 1;
  if (f > 1) {
    const int p = (dir == 1) ? j - x.js : k - x.ks;
    if (p%f != 0 || f >= x.edep) return em;
  }
  const Real ed = e(u + s);          // (the cell downwind of it)
  const bool end = (dir == 0) &&
                   (lo ? (i - 1 == x.is && FaceBc(x, m, 0) != VET_IBC_PERIODIC) :
                         (i == x.ie && FaceBc(x, m, 1) != VET_IBC_PERIODIC));
  if (end) {
    if (!x.geo) return fmin(0.5*(eu + ed), 2.0*eu);
    const int c = i + u;
    const Real h = fabs(x.x1f(m,i) - x.x1v(m,c)), dd = fabs(x.x1v(m,c+s) - x.x1v(m,c));
    const Real hb = fabs(x.x1v(m,c) - x.x1f(m,c + (lo ? 0 : 1)));
    return fmin(eu + (ed - eu)*h/dd, eu*(1.0 + h/hb));
  }
  return LimitedFace(x, dir, m, j, i, lo, f, e);
}

//----------------------------------------------------------------------------------------
//! \fn Real AdvectLight
//! \brief a_f CarriedE less the mean (a E)_f that FaceWeights has in
//! the matrix, gl a_L E_L + gr a_R E_R, at E^k, with the velocity (advect_face = hydro:
//! the mass flux's) that carries the gas.  Where a shock is thinner than a cell the
//! light's energy then moves as the gas's does; the mean of the two cells there puts the
//! light of the cell ahead into the flux, and the shock lags.  P v (FaceCross) and the
//! force keep their one face pressure (HrPi)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real AdvectLight(const SA &x, const int dir, const int m, const int k, const int j,
                 const int i, const FacePre *pp = nullptr) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  auto e = [&](const int o) {return x.w(m,CLW_EK,k+o*dk,j+o*dj,i+o*di);};
  Real ul, ur, gl;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
  }
  const Real al = gl*ul, ar = (1.0 - gl)*ur, uf = al + ar;
  const Real el = e(-1), er = e(0);
  return uf*CarriedE(x, dir, m, k, j, i, uf, gl*el + (1.0 - gl)*er, e) - (al*el + ar*er);
}

//----------------------------------------------------------------------------------------
//! \fn Real CrossCorr
//! \brief the lagged rest of an upwind face's FaceCross part,
//! x_o (E_o - E_donor) at E^k, o the other cell (FaceWeights, donor as AdvectCorr).
//! As AdvectCorr's, the rest in the flow's direction is capped at the donor's own
//! FaceCross coefficient (before FaceWeights' phi xo shift) times E_donor: donor L
//! max(xl, 0) E_L, donor R max(-xr, 0) E_R; a rest against the flow and one below the
//! cap are unchanged

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CrossCorr(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const FacePre *pp = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real ul, ur, gl, xl, xr;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
    xl = pp->xl;
    xr = pp->xr;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
    FaceCross(x, dir, m, k, j, i, xl, xr);
  }
  const Real er = x.w(m,CLW_EK,k,j,i), el = x.w(m,CLW_EK,kl,jl,il);
  const Real d = er - el;
  if (gl*ul + (1.0 - gl)*ur > 0.0) {
    const Real r = xr*d;
    return fmin(r, fmax(xl, 0.0)*fmax(el, 0.0));
  }
  const Real r = -xl*d;
  return fmax(r, -fmax(-xr, 0.0)*fmax(er, 0.0));
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceSource
//! \brief the E-independent face flux: (1-w) theta G (+ lagged terms) inside; the
//! incoming (beam, bath) or imposed flux on physical boundaries

template <typename SA>
CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceSource(const SA &x, const int dir, const int m, const int k,
                const int j, const int i, const Real *phw = nullptr,
                FacePre *pp = nullptr) {
  const int pos = (dir == 0) ? i : ((dir == 1) ? j : k);
  const int lo = (dir == 0) ? x.is : ((dir == 1) ? x.js : x.ks);
  const int hi = (dir == 0) ? x.ie + 1 : ((dir == 1) ? x.je + 1 : x.ke + 1);
  if (!SA::inr && pos == lo && FaceBc(x, m, 2*dir) != VET_IBC_PERIODIC) {
    if (FaceBc(x, m, 2*dir) == VET_IBC_REFLECT) return 0.0;
    if (FaceBc(x, m, 2*dir) == VET_IBC_FLUX) return dir ? x.ifx2[0](m,k,i) : x.iflux[0];
    if (x.use_beam && dir == 0 && x.beam(m,k-x.ks,j-x.js) > 0.0) {
      return x.beam(m,k-x.ks,j-x.js) + EndGiven(x, m, k, j, i, 0);
    }
    // (a bath at rest: its half flux alone, whatever the gas does behind the face)
    const Real f = x.hin(m,k,j,0)*x.c*x.ebath[2*dir];
    if (x.loc) return (f != 0.0) ? f*EndLight(x, dir, m, k, j, i, 0).sq : f;
    return (dir == 0 && x.bsl >= 0) ? f + EndGiven(x, m, k, j, i, 0) : f;
  }
  if (!SA::inr && pos == hi && FaceBc(x, m, 2*dir+1) != VET_IBC_PERIODIC) {
    if (FaceBc(x, m, 2*dir+1) == VET_IBC_REFLECT) return 0.0;
    if (FaceBc(x, m, 2*dir+1) == VET_IBC_FLUX) return dir ? x.ifx2[1](m,k,i) :
        x.iflux[1];
    const Real f = -x.hin(m,k,j,4)*x.c*x.ebath[2*dir+1];
    if (x.loc) return (f != 0.0) ? f*EndLight(x, dir, m, k, j, i, 1).sq : f;
    return (dir == 0 && x.bsl >= 0) ? f + EndGiven(x, m, k, j, i, 1) : f;
  }
  // (explicit share of the lagged fluxes, XSplit)
  if (x.xq >= 0 && !x.hi) return x.fc[dir](m,x.xq+2,k,j,i);
  const Real w = FaceW(x, dir, m, k, j, i);
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const Real th = (x.loc == CLN_FLD) ? 0.0 :   // (fld: no beta term, FaceWeights)
                  (1.0 - w)*FaceTheta(x, dir, m, k, j, i);
  const Real cs = CarryShare(x, dir, m, k, j, i, w);   // (the gas's)
  // (the steady diffusion flux, no memory of F; fld: of the gradient along v, LimiterDir)
  Real s = (x.loc == CLN_FLD) ? x.fc[dir](m,CLF_GL,k,j,i) : 0.0;
  const bool pre = pp && pp->on;
  if (x.feedback && pre) {   // (FacePre's sums: the same expressions as below)
    s += 0.25*th*x.c*pp->bts*pp->sre;
    s -= 0.25*th*x.c*pp->bts*x.h*x.c*pp->srk;
  } else if (x.feedback) {   // (the emission part of the beta term, FaceWeights)
    s += 0.25*th*x.c*(FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                      FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i))*
         (x.w(m,CLW_RE,kl,jl,il) + x.w(m,CLW_RE,k,j,i));
    // (less the emission's linear response at E_k, FaceWeights)
    {
      auto rk = [&](const int kk, const int jj, const int ii) {
        return x.w(m,CLW_GX,kk,jj,ii)*x.op(m,VET_OP_E,kk,jj,ii)*x.w(m,CLW_EK,kk,jj,ii);
      };
      s -= 0.25*th*x.c*(FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                        FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i))*x.h*x.c*
           (rk(kl, jl, il) + rk(k, j, i));
    }
  }
  // (the advective share 1 - theta_d of an upwind face, FaceWeights)
  if (x.feedback) {
    Real al, ar, u[3] = {0.0, 0.0, 0.0};   // (phw: the caller's of these args, FaceFlux)
    if (!phw) FaceWeights(x, dir, m, k, j, i, al, ar, u, pp);
    const Real phi = phw ? *phw : u[0];
    if (pre) {
      if (pp->nl) {
        pp->ae = AdvectLight(x, dir, m, k, j, i, pp);
        pp->nl = false;
      }
      s += cs*pp->ae;
    } else {
      s += cs*AdvectLight(x, dir, m, k, j, i);
    }
    if (phi > 0.0) {
      const Real sc = CarryShare(x, dir, m, k, j, i, w, true);   // (as FaceWeights')
      if (pre) {   // (the rests are w- and variant-free: once per face)
        if (pp->na) {
          pp->ac = AdvectCorr(x, dir, m, k, j, i, pp);
          pp->na = false;
        }
        s += phi*cs*pp->ac;
        if (pp->nc) {
          pp->cc = CrossCorr(x, dir, m, k, j, i, pp);
          pp->nc = false;
        }
        s += phi*sc*pp->cc;
      } else {
        s += phi*cs*AdvectCorr(x, dir, m, k, j, i);
        s += phi*sc*CrossCorr(x, dir, m, k, j, i);
      }
    }
  }
  return s;
}

//----------------------------------------------------------------------------------------
//! \fn void XSplit
//! \brief split the lagged cross flux C(E_k) (slot CLF_XC) and face
//! source S (from xr) into a donor part q E_donor (q <= c; slots xq, xq + 1) and an
//! explicit part (xq + 2).  The explicit share s keeps the outflow h (A/V) |s L| <=
//! CLN_MEMUP E_old,donor, so the RHS stays >= 0 and the operator an M-matrix.  phw: as
//! FaceSource's

template <typename SA, typename SB>
KOKKOS_INLINE_FUNCTION
void XSplit(const SA &x, const SB &xr, const int dir, const int m,
            const int k, const int j, const int i, const Real *phw,
            FacePre *pp = nullptr) {
  const auto &f = x.fc[dir];
  Real sr = FaceSource(xr, dir, m, k, j, i, phw, pp);
  Real ql = 0.0, qr = 0.0, ex = 0.0;
  if (IsBoundaryFace(x, dir, m, k, j, i)) {
    ex = sr;
  } else {
    const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
    // (explicit share s of a lagged flux l: outflow at most CLN_MEMUP E_old,donor)
    auto share = [&](const Real l) {
      if (l == 0.0) return 1.0;
      const bool up = (l > 0.0);
      const Real eo = fmax(up ? x.w(m,CLW_EO,kl,jl,il) : x.w(m,CLW_EO,k,j,i), 0.0);
      const Real out = x.h*fabs(l)*(up ? OwnerAV(x, dir, m, k, j, i, kl, jl, il, 1) :
                                         OwnerAV(x, dir, m, k, j, i, k, j, i, 0));
      return (out > CLN_MEMUP*eo) ? CLN_MEMUP*eo/out : 1.0;
    };
    // (donor part li: DonorSpeed at E_k, exact at the fixed point.  Not at
    // E_old: where a stage's old vector has E <= 0 a source of any size became c E, its
    // side the source's sign, and the passes flipped between two states (mlt_time))
    auto put = [&](const Real li) {
      if (li == 0.0) return;
      const bool up = (li > 0.0);
      const Real ed = up ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
      const Real q = DonorSpeed(li, ed, x.c);
      if (up) ql += q;
      if (!up) qr -= q;
    };
    const Real cf = f(m,CLF_XC,k,j,i);
    const Real s = share(cf + sr);
    if (x.xop) {
      // the same fluxes at E_k: C* = C(E_k) or, past the limit, s C + c E_donor.  Where
      // the rows take t C(X) (CrossRest), t = C*/C(E_k), C* is whole in the donor part
      // and the source's share is its own; else (t = 0) as below
      const Real g = f(m,CLF_XC+1,k,j,i), ac = fabs(cf);   // (g > 0: C has turned over)
      const Real ed = (cf > 0.0) ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
      const bool in = (1.0 - s)*ac < x.c*ed;
      if (ed > 0.0 && (in || g > 0.0)) {
        const Real t = in ? 1.0 : s + x.c*ed/ac, q = t*ac/ed;
        ((cf > 0.0) ? ql : qr) += (cf > 0.0) ? q : -q;
        const Real es = (sr > 0.0) ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
        const Real so = (es > 0.0) ? fmin(s, share(sr)) : s;
        ex += so*sr;
        put((1.0 - s)*sr);
        if (so < s) ((sr > 0.0) ? ql : qr) += (s - so)*sr/es;
        f(m,CLF_XC,k,j,i) = t*cf;
        f(m,CLF_XC+1,k,j,i) = -t*fabs(g);
      } else {
        ex += s*(cf + sr);
        put((1.0 - s)*cf);
        put((1.0 - s)*sr);
        f(m,CLF_XC+1,k,j,i) = 0.0;
      }
    } else {
      ex += s*(cf + sr);
      put((1.0 - s)*cf);
      put((1.0 - s)*sr);
    }
  }
  f(m,x.xq,k,j,i) = ql;
  f(m,x.xq+1,k,j,i) = qr;
  f(m,x.xq+2,k,j,i) = ex;
}

//----------------------------------------------------------------------------------------
//! \fn void DirCase
//! \brief f(D) with dir as a compile-time constant (fewer index ops, bitwise)

template <typename F>
KOKKOS_FORCEINLINE_FUNCTION
void DirCase(const int dir, const F &f) {
  if (dir == 0) {
    f(std::integral_constant<int, 0>());
  } else if (dir == 1) {
    f(std::integral_constant<int, 1>());
  } else {
    f(std::integral_constant<int, 2>());
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFluxBody
//! \brief FaceFlux's body, inlined: RhsFaces calls it with its face's FacePre (pp)

template <int D = -1, typename SA>
KOKKOS_FORCEINLINE_FUNCTION
Real FaceFluxBody(const SA &x, const int e, const int dn, const int m,
                  const int k, const int j, const int i, const bool with_source,
                  FacePre *pp = nullptr) {
  const int dir = (D < 0) ? dn : D;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real al, ar, phi[3] = {0.0, 0.0, 0.0};   // (the sources of FaceWeights, once)
  FaceWeights(x, dir, m, k, j, i, al, ar, phi, pp);
  Real f = FaceCross(x, e, dir, m, k, j, i);
  const int z = EndFace(x, dir, m, k, j, i);
  if (al != 0.0) f += al*x.w(m,e,kl,jl,(z > 0) ? i + 1 : il);
  if (ar != 0.0) f += ar*x.w(m,e,k,j,(z < 0) ? i - 2 : i);
  if (with_source) f += FaceSource(x, dir, m, k, j, i, phi, pp);
  return f;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFlux
//! \brief flux through face (k,j,i) normal to dir for E in work vector e; with_source
//! adds the E-independent part; D >= 0: dir = D at compile time (DirCase)

template <int D = -1, typename SA>
CLEAN_DEVICE_NOINLINE CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceFlux(const SA &x, const int e, const int dn, const int m,
              const int k, const int j, const int i, const bool with_source) {
  return FaceFluxBody<D>(x, e, dn, m, k, j, i, with_source);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFluxCall, FaceStressCall
//! \brief the face flux and stress as HIP calls, for paths a pass does not take

template <typename SA>
CLEAN_HIP_NOINLINE KOKKOS_INLINE_FUNCTION
Real FaceFluxCall(const SA &x, const int e, const int dir, const int m,
                  const int k, const int j, const int i, const bool with_source) {
  return FaceFlux(x, e, dir, m, k, j, i, with_source);
}

template <typename SA>
CLEAN_HIP_NOINLINE KOKKOS_INLINE_FUNCTION
Real FaceStressCall(const SA &x, const int e, const int dir, const int m,
                    const int k, const int j, const int i, const bool hi) {
  return FaceStress(x, e, dir, m, k, j, i, hi);
}

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_FACE_FLUX_HPP_
