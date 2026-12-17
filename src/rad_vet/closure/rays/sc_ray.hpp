#ifndef RAD_VET_CLOSURE_RAYS_SC_RAY_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_RAY_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_ray.hpp
//! \brief upwind core of the vet_gd ray solve shared by the sp and cs sweeps (chord,
//! top inflow, inner face, upwind intensity, closing segment), plus sp theta helpers.
//! Stencil accessor A: N() cells, K(e), J(e) band position, W(e) weight, Interp(f).
//! Fields: fI(kk,jj) upwind-shell intensity, fC(c,kk,jj,ii) ln chi (c=0) / ln S (c=1).

#include <cmath>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

//----------------------------------------------------------------------------------------
//! \fn ScRayChord
//! \brief upwind shell iu, chord ds and own-cell part dso (split: centre to shared face).
//! typ: 1 upwind shell, 2 inner face, 3 own shell (turned ray)
template <typename VX>
KOKKOS_INLINE_FUNCTION
void ScRayChord(const bool inw, const int l, const int lcut, const int m, const int i,
                const Real zr, const Real p2, const VX &cx1v, const VX &cx1f,
                const bool spl, int &typ, int &iu, Real &ds, Real &dso) {
  typ = 1;
  iu = i + 1;
  if (inw) {
    const Real ru = cx1v(m,i+1);
    ds = sqrt(ru*ru - p2) - zr;
  } else {
    const Real rd = (l > lcut) ? cx1v(m,i-1) : cx1f(m,i);
    if (l > lcut && p2 <= rd*rd*(1.0 + 1.0e-13)) {
      iu = i - 1;
      ds = zr - sqrt(fmax(rd*rd - p2, 0.0));
    } else if (l == lcut && p2 <= rd*rd) {
      typ = 2;
      iu = i;
      ds = zr - sqrt(fmax(rd*rd - p2, 0.0));
    } else {
      typ = 3;
      iu = i;
      ds = 2.0*zr;
    }
  }
  dso = 0.5*ds;
  if (spl && typ == 1) {
    const Real rf = inw ? cx1f(m,i+1) : cx1f(m,i);
    dso = inw ? (sqrt(fmax(rf*rf - p2, 0.0)) - zr)
              : (zr - sqrt(fmax(rf*rf - p2, 0.0)));
    dso = fmin(fmax(dso, 0.0), ds);
  }
}

//----------------------------------------------------------------------------------------
//! \fn ScGam, ScGam4
//! \brief a moving gas: Gamma = gamma (1 - n.beta) of direction (nx, ny, nz) in the gas
//! at beta = bv(m, :, k, j, i): the lab ray sees chi Gamma and S Gamma^-4 of the comoving
//! chi, S (Ma et al. 2025, frequency-integrated); ScGam4: Gamma^-4.  1 without the view

template <typename V>
KOKKOS_INLINE_FUNCTION
Real ScGam(const V &bv, const bool on, const int m, const int k, const int j,
           const int i, const Real nx, const Real ny, const Real nz) {
  if (!on) {return 1.0;}
  const Real bx = bv(m,0,k,j,i), by = bv(m,1,k,j,i), bz = bv(m,2,k,j,i);
  return (1.0 - (nx*bx + ny*by + nz*bz))/sqrt(1.0 - (bx*bx + by*by + bz*bz));
}

template <typename V>
KOKKOS_INLINE_FUNCTION
Real ScGam4(const V &bv, const bool on, const int m, const int k, const int j,
            const int i, const Real nx, const Real ny, const Real nz) {
  if (!on) {return 1.0;}
  const Real bx = bv(m,0,k,j,i), by = bv(m,1,k,j,i), bz = bv(m,2,k,j,i);
  const Real g = 1.0 - (nx*bx + ny*by + nz*bz), q = 1.0 - (bx*bx + by*by + bz*bz);
  return SQR(q/(g*g));
}

//----------------------------------------------------------------------------------------
//! \fn ScLnGam, ScLab
//! \brief ln Gamma of direction n in the gas at beta (bx, by, bz); ScLab: a cell's lab
//! ln chi (c = 0) or ln S (c = 1) in shell data cv: the comoving value with the cell's
//! OWN Gamma, from the beta in slots 2..4 (global Cartesian, ScSource), so a segment
//! between cells of different beta carries the gradient term (radiative viscosity);
//! on false: as stored.  beta = 0: bitwise the stored value

KOKKOS_INLINE_FUNCTION
Real ScBetaS(const Real bx, const Real by, const Real bz) {
  return sqrt(1.0 - (bx*bx + by*by + bz*bz));
}

// (sb: the cell's ScBetaS, made once per cell)
KOKKOS_INLINE_FUNCTION
Real ScLnGamS(const Real nx, const Real ny, const Real nz, const Real bx, const Real by,
              const Real bz, const Real sb) {
  return log((1.0 - (nx*bx + ny*by + nz*bz))/sb);
}

KOKKOS_INLINE_FUNCTION
Real ScLnGam(const Real nx, const Real ny, const Real nz, const Real bx, const Real by,
             const Real bz) {
  return ScLnGamS(nx, ny, nz, bx, by, bz, ScBetaS(bx, by, bz));
}

template <typename V>
KOKKOS_INLINE_FUNCTION
Real ScLab(const V &cv, const bool on, const int c, const int m, const int k, const int j,
           const int i, const Real nx, const Real ny, const Real nz) {
  if (!on) {return cv(m,c,k,j,i);}
  const Real lg = ScLnGam(nx, ny, nz, cv(m,2,k,j,i), cv(m,3,k,j,i), cv(m,4,k,j,i));
  return cv(m,c,k,j,i) + ((c == 0) ? lg : -4.0*lg);
}

// ScLab for one reader-direction: the first 4 cells' ln Gamma kept (its stencil is read
// for ln chi and ln S), each made once; the same expression as ScLab (bitwise)
struct ScLabMemo {
  int n = 0, q[4][3];
  Real lg[4];
  template <typename V>
  KOKKOS_INLINE_FUNCTION
  Real operator()(const V &cv, const bool on, const int c, const int m, const int k,
                  const int j, const int i, const Real nx, const Real ny, const Real nz) {
    if (!on) {return cv(m,c,k,j,i);}
    int e = 0;
    while (e < n && !(q[e][0] == k && q[e][1] == j && q[e][2] == i)) {++e;}
    const Real g = (e < n) ? lg[e] : ScLnGam(nx, ny, nz, cv(m,2,k,j,i), cv(m,3,k,j,i),
                                             cv(m,4,k,j,i));
    if (e == n && n < 4) {
      q[n][0] = k;
      q[n][1] = j;
      q[n][2] = i;
      lg[n++] = g;
    }
    return cv(m,c,k,j,i) + ((c == 0) ? g : -4.0*g);
  }
};

//----------------------------------------------------------------------------------------
//! \fn ScTopInflow
//! \brief inflow at the top face: extrapolated S (vacuum) or attenuated bath intensity;
//! sbl = S of the shell below
KOKKOS_INLINE_FUNCTION
Real ScTopInflow(const Real ch0, const Real ds, const Real s0, const Real sbl,
                 const bool tbh, const Real itop) {
  const Real stp = fmax(1.5*s0 - 0.5*sbl, 1.0e-300);
  Real ex, w0, wu;
  VetSegW(ch0*ds, ex, w0, wu);
  if (tbh) {
    return itop*ex + wu*stp + w0*s0;
  } else {
    return wu*stp + w0*s0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn ScInnerFace
//! \brief typ 2 value: emit (ie0 carried in) or diffusion S + mu (-dS/dtau_r) at the
//! inner face rf (face S linear in r through S_a, S_b); ra, rb = first two shell
//! radii;
//! mus >= 0: the face cosine mu (Cartesian slab), else from the impact parameter p2;
//! bad: a beam's intensity added to the diffusion intensity; ifc: the face intensity;
//! fC: lab ln chi, ln S of a cell, its own Gamma on them (ScLab); ncl: counts a
//! diffusion intensity clipped at 0
template <typename A, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScInnerFace(const A &acc, const FC &fC, const int i, const bool emi,
                 const Real ie0, const Real rf, const Real ra,
                 const Real rb, const Real p2, const Real ch0, const Real ds,
                 const Real s0, const Real mus = -1.0, const Real bad = 0.0,
                 Real *ifc = nullptr, Real *ncl = nullptr) {
  const int i1 = i + 1;
  // face S linear in radius through the first two shells' points (1.5, -0.5 on a
  // uniform x1; a stretched x1 has its own c)
  const Real cf = (ra - rf)/(rb - ra);
  auto sbt = [&](const int kk, const int jj) {
    return fmax((1.0 + cf)*exp(fC(1,kk,jj,i)) - cf*exp(fC(1,kk,jj,i1)), 1.0e-300);
  };
  if (emi) {
    Real ex, w0, wu;
    VetSegW(ch0*ds, ex, w0, wu);
    const Real qv = acc.Interp(sbt);
    if (ifc != nullptr) {*ifc = ie0;}
    return ie0*ex + wu*qv + w0*s0;
  }
  const Real muf = (mus >= 0.0) ? mus : sqrt(fmax(1.0 - p2/(rf*rf), 0.0));
  auto ib = [&](const int kk, const int jj) {
    const Real sa = exp(fC(1,kk,jj,i)), sb = exp(fC(1,kk,jj,i1));
    const Real g0 = -(sb - sa)/(rb - ra)/exp(fC(0,kk,jj,i));
    // |g0 mu| <= S: thin gas at the inner face (chi at its 1e-10 tau floor) gave I up to
    // 1e10 dS; the diffusion limit has |g0 mu| << S (unchanged)
    const Real sf = (1.0 + cf)*sa - cf*sb, cap = fabs(sf);
    return sf + fmin(fmax(g0*muf, -cap), cap);
  };
  Real ex, w0, wu;
  VetSegW(ch0*ds, ex, w0, wu);
  const Real bi = acc.Interp(ib);
  if (bi < 0.0 && ncl != nullptr) {Kokkos::atomic_add(ncl, 1.0);}
  const Real bv = ScPos(bi) + bad;
  if (ifc != nullptr) {*ifc = bv;}
  const Real qv = acc.Interp(sbt);
  return bv*ex + wu*qv + w0*s0;
}

//----------------------------------------------------------------------------------------
//! \fn ScUpwindI
//! \brief upwind intensity over the stencil cells of the right pass (ok), weights
//! renormalised; -1 if none (the segment then starts from the upwind S)
template <typename A, typename FI>
KOKKOS_INLINE_FUNCTION
Real ScUpwindI(const A &acc, const FI &fI, const bool *ok, const bool all) {
  if (all) {return acc.Interp(fI);}
  Real ws = 0.0, vs = 0.0;
  for (int e = 0; e < acc.N(); ++e) {
    const Real we = acc.W(e);
    if (ok[e] && we > 0.0) {ws += we; vs += we*fI(acc.K(e), acc.J(e));}
  }
  return (ws > 0.0) ? vs/ws : -1.0;
}

//----------------------------------------------------------------------------------------
//! \fn ScEdgeShare
//! \brief vet_interp = auto: the corner rule's share at a material edge: the variance of
//! ln chi over the stencil's weights in units of ln^2(kVetCornerRatio)/4, less 1, in
//! [0, 1]. 0 for every ratio <= kVetCornerRatio; continuous, also as a weight -> 0
template <typename A, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScEdgeShare(const A &acc, const FC &fC, const int iu) {
  auto l = [&](const int kk, const int jj) {return fC(0, kk, jj, iu);};
  const Real a = acc.Interp(l);
  Real v = 0.0;
  for (int e = 0; e < acc.N(); ++e) {v += acc.W(e)*SQR(l(acc.K(e), acc.J(e)) - a);}
  return fmin(fmax(4.0*v/SQR(log(kVetCornerRatio)) - 1.0, 0.0), 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn ScSegLine
//! \brief closing segment from the upwind point (ivu, chu, su; ivu < 0: none) to the
//! cell (ch0, s0) over chord ds (own part dso):
//!  - jump (spe >= 2), turned ray below inner face rfi: piecewise constant per cell
//!  - corner (vim 2, or 3 with its share ScEdgeShare): one segment per stencil cell,
//!    interpolated
//!  - the rest: split or plain linear-in-tau segment
//! iuu / idd: shells one further upwind / downstream for the jump plateau tests;
//! ifc: the intensity where the segment crosses the face to the upwind shell (not the
//! turned-ray jump); fC: as ScInnerFace's (lab, each cell its own Gamma);
//! fG, ivg: fI, ivu at the foot of S (VetSegSplit's ig)
template <typename A, typename FI, typename FG, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScSegLine(const A &acc, const FI &fI, const FG &fG, const FC &fC,
               const bool *ok, const int iu, const int k, const int j, const int i,
                 const Real ivu, const Real ivg, const Real chu, const Real su,
                 const Real ch0, const Real s0, const Real ds, const Real dso,
                 const bool spl, const int spe, const int typ,
                 const int l, const int lcut, const Real p2, const Real rfi,
                 const Real zr, const int vim, const int iuu, const int idd,
                 Real *ifc = nullptr, Real *ncl = nullptr) {
  // jump: S one shell further upwind (iuu) / downstream (idd); -1 where none
  const bool hu2 = (spl && spe == 2 && typ == 1 && iuu != iu);
  const Real sdd = (spl && spe == 2 && typ == 1 && idd != i) ? exp(fC(1, k, j, idd))
                                                              : -1.0;
  if (spl && spe >= 2 && typ == 3 && l > lcut && p2 < rfi*rfi) {
    auto lind = [&](const int c) {
      const Real a = acc.Interp([&](const int kk, const int jj) {
        return fC(c, kk, jj, i - 1);
      });
      return exp(0.5*(a + fC(c, k, j, i - 1)));
    };
    const Real zf = sqrt(fmax(rfi*rfi - p2, 0.0));
    const Real e1 = exp(-chu*(zr - zf)), e2 = exp(-lind(0)*2.0*zf);
    const Real e3 = exp(-ch0*(zr - zf));
    const Real ia = ((ivu < 0.0) ? su : ivu)*e1 + su*(1.0 - e1);
    return ScPos((ia*e2 + lind(1)*(1.0 - e2))*e3 + s0*(1.0 - e3));
  }
  const Real fe = (vim == 3) ? ScEdgeShare(acc, fC, iu) : ((vim == 2) ? 1.0 : 0.0);
  Real vc = 0.0, fcc = 0.0;
  if (fe > 0.0) {
    Real ws = 0.0, vs = 0.0, fs = 0.0;
    for (int e = 0; e < acc.N(); ++e) {
      const Real we = acc.W(e);
      if (!(we > 0.0) || !(ok[e] || ivu < 0.0)) {continue;}
      const int kk = acc.K(e), jj = acc.J(e);
      const Real cq = exp(fC(0,kk,jj,iu)), sq = exp(fC(1,kk,jj,iu));
      const Real iq = (ivu < 0.0) ? sq : fI(kk, jj);
      Real vq, fq = 0.0;
      if (spl) {
        vq = VetSegSplit(iq, (ivg < 0.0) ? sq : fG(kk, jj), sq, s0, cq*(ds - dso),
                         ch0*dso, spe,
                         (ifc != nullptr) ? &fq : nullptr,
                         hu2 ? exp(fC(1,kk,jj,iuu)) : -1.0, sdd);
      } else {
        Real ex, w0, wu;
        VetSegW(0.5*(cq + ch0)*ds, ex, w0, wu);
        vq = iq*ex + wu*sq + w0*s0;
        if (ifc != nullptr) {fq = VetSegFaceI(iq, sq, s0, cq*(ds - dso), ch0*dso, 0);}
      }
      ws += we;
      vs += we*vq;
      fs += we*fq;
    }
    vc = ScPos(vs/ws);
    fcc = fs/ws;
    if (fe == 1.0) {
      if (ifc != nullptr) {*ifc = fcc;}
      return vc;
    }
  }
  Real v;
  if (spl) {
    const Real suu = hu2 ? exp(acc.Interp([&](const int kk, const int jj) {
      return fC(1, kk, jj, iuu);
    })) : -1.0;
    v = ScPos(VetSegSplit((ivu < 0.0) ? su : ivu, (ivg < 0.0) ? su : ivg, su, s0,
                          chu*(ds - dso), ch0*dso, spe, ifc, suu, sdd));
  } else {
    Real ex, w0, wu;
    VetSegW(0.5*(chu + ch0)*ds, ex, w0, wu);
    if (ifc != nullptr) {
      *ifc = VetSegFaceI((ivu < 0.0) ? su : ivu, su, s0, chu*(ds - dso), ch0*dso, 0);
    }
    v = ScPos(((ivu < 0.0) ? su : ivu)*ex + wu*su + w0*s0);
  }
  if (fe > 0.0) {
    if (ifc != nullptr) {*ifc = (1.0 - fe)*(*ifc) + fe*fcc;}
    v = (1.0 - fe)*v + fe*vc;
  }
  return v;
}

//----------------------------------------------------------------------------------------
//! \fn ScSegFinish
//! \brief ScSegLine, and with wk (ray_walk) the segment through the cells the ray really
//! crosses, each with its own chi and S (constant in each): the own shell's from the
//! centre back to the shared face, then the upwind shell's to the foot.  The walked value
//! replaces ScSegLine's (its corner share too) by f = 1 - exp(-d^2), d^2 the largest
//! ((d ln chi)^2 + (d ln S)^2) x (its part of the half) x (the transmission from it to
//! the centre) of a cell on the path, in the own shell against the own cell, in the
//! upwind one against the foot's blend: O(dx^2) in smooth gas, 1 at a surface, 0 for a
//! cell only touched or not seen.  Nothing is walked behind a transmission below the
//! round-off (kScDark): the opaque interior costs no cell.  The lateral index along the
//! ray is linear to its foot (the stencil's), in every geometry.  A turned ray (typ 3):
//! the own shell from the centre and to the foot, and between them the shell below where
//! it dips under the own inner face (against ScSegLine's mean there).  The inner face's
//! rays (typ 2) keep ScSegLine
// (the round-off of a double: light weaker than this beside S is not there)
constexpr Real kScDark = 2.2e-16;

template <typename A, typename FI, typename FG, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScSegFinish(const A &acc, const FI &fI, const FG &fG, const FC &fC,
                 const bool *ok, const int iu, const int k, const int j, const int i,
                 const Real ivu, const Real ivg, const Real chu, const Real su,
                 const Real ch0, const Real s0, const Real ds, const Real dso,
                 const bool spl, const int spe, const int typ,
                 const int l, const int lcut, const Real p2, const Real rfi,
                 const Real zr, const int vim, const int iuu, const int idd,
                 Real *ifc = nullptr, const bool wk = false) {
  Real v = ScSegLine(acc, fI, fG, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0, s0, ds,
                     dso, spl, spe, typ, l, lcut, p2, rfi, zr, vim, iuu, idd, ifc);
  if (!wk || typ == 2 || !spl || !(dso > 0.0) || !(ds > dso)) {return v;}
  // (the foot's distance in cells; differences first: the same on every block layout)
  const Real dj = acc.Interp([&](const int, const int jj) {return Real(jj - j);});
  const Real dk = acc.Interp([&](const int kk, const int) {return Real(kk - k);});
  const Real aj = fabs(dj)/ds, ak = fabs(dk)/ds;   // (cells per path length)
  const int gj = (dj > 0.0) ? 1 : -1, gk = (dk > 0.0) ? 1 : -1;
  // the cells of shell ii from path a to b (back from the centre): their light at a, the
  // transmission t and d^2 against (l0, m0), all as seen from a; stops where tc t is
  // below the round-off.  (Ties at round-off, a 45-degree ray on square cells: the same
  // way in mirror images)
  const Real eps = 1.0e-5;
  auto path = [&](const int ii, const Real a, const Real b, const Real l0, const Real m0,
                  const Real tc, Real &em, Real &t, Real &d) {
    int mj = static_cast<int>(aj*a + 0.5 - eps), mk = static_cast<int>(ak*a + 0.5 - eps);
    const Real tol = eps*(b - a);
    Real pos = a;
    em = 0.0;
    t = 1.0;
    d = 0.0;
    while (pos < b - tol && tc*t > kScDark) {
      const Real tj = (mj + 0.5)/fmax(aj, 1.0e-30), tk = (mk + 0.5)/fmax(ak, 1.0e-30);
      const Real e = fmin(fmin(tj, tk), b), len = e - pos;
      if (len > tol) {   // (else through the edge between two side faces)
        const Real lc = fC(0, k + gk*mk, j + gj*mj, ii);
        const Real sc = fC(1, k + gk*mk, j + gj*mj, ii);
        const Real ab = -expm1(-exp(lc)*len);   // (absorbed in the cell)
        d = fmax(d, (SQR(lc - l0) + SQR(sc - m0))*len/(b - a)*t);
        em += exp(sc)*ab*t;
        t *= 1.0 - ab;
        pos = e;
      }
      if (tj <= tk) {++mj;} else {++mk;}
    }
  };
  // (the own cell hides all else from its centre)
  if (ifc == nullptr && exp(-ch0*fmin(0.5/fmax(fmax(aj, ak), 1.0e-30), dso)) < kScDark) {
    return v;
  }
  Real eo, to, eu = 0.0, tu = 0.0, em = 0.0, tm = 1.0, dn = 0.0, dm = 0.0, du = 0.0;
  Real a = dso, b = dso;   // (the ends of the own shell's part, of the upwind one's)
  const bool dip = (typ == 3 && spe >= 2 && l > lcut && p2 < rfi*rfi);
  if (dip) {
    const Real zf = sqrt(fmax(rfi*rfi - p2, 0.0));
    a = zr - zf;
    b = zr + zf;
  }
  path(i, 0.0, a, fC(0, k, j, i), fC(1, k, j, i), 1.0, eo, to, dn);
  if (dip && to > kScDark) {
    auto mean = [&](const int c) {
      return 0.5*(acc.Interp([&](const int kk, const int jj) {
        return fC(c, kk, jj, i - 1);
      }) + fC(c, k, j, i - 1));
    };
    path(i - 1, a, b, mean(0), mean(1), to, em, tm, dm);
  }
  const Real tb = to*tm;
  if (ifc != nullptr || tb > kScDark) {
    path(iu, b, ds, log(chu), log(su), (ifc != nullptr) ? 1.0 : tb, eu, tu, du);
  }
  const Real d = fmax(dn, fmax(to*dm, tb*du));
  const Real iw = eu + ((ivu < 0.0) ? su : ivu)*tu;   // (at the shared face)
  if (d > 0.0) {
    const Real f = -expm1(-d);
    v = (1.0 - f)*v + f*(eo + to*(em + tm*iw));
  }
  // (a direct ray's only: the slab's, which has no turned rays)
  if (ifc != nullptr && typ == 1) {
    const Real f = -expm1(-fmax(dn, du));
    *ifc = (1.0 - f)*(*ifc) + f*iw;
  }
  return v;
}

//----------------------------------------------------------------------------------------
// spherical-polar theta helpers

// fractional band row of theta thu, walking from the guess jb
template <typename T>
KOKKOS_INLINE_FUNCTION
Real ScThFj(const T &tn, const int m, const int jb, const Real thu, const int c2w,
            const int sh = 0) {
  int j0 = (jb < 0) ? 0 : ((jb > c2w - 2) ? (c2w - 2) : jb);
  while (j0 < c2w - 2 && tn(m,j0+1) <= thu) {++j0;}
  while (j0 > 0 && tn(m,j0) > thu) {--j0;}
  // sh: global row of band row 0; the global fractional row rounds layout-invariantly
  return (j0 + sh) + (thu - tn(m,j0))/(tn(m,j0+1) - tn(m,j0));
}

// full sphere: an upwind point behind the pole (|dphi| > pi/2) maps to the extended
// chart: theta -> -theta (north) or 2 pi - theta (south), phi -> phi + pi
KOKKOS_INLINE_FUNCTION
void ScPoleChart(const bool pol, const Real th, Real &thu, Real &dph) {
  if (!pol || !(fabs(dph) > 0.5*M_PI)) {return;}
  thu = (th < 0.5*M_PI) ? -thu : (2.0*M_PI - thu);
  dph += (dph > 0.0) ? -M_PI : M_PI;
}

// pole-slot band row jj -> row of the on-rank partner, reversed about the pole
KOKKOS_INLINE_FUNCTION
int ScPoleRow(const int jj, const int w, const int nx2) {
  return (jj < w) ? (2*w - 1 - jj) : (2*(w + nx2) - 1 - jj);
}

// vet_gd_theta_wall = mirror: interior row read by a ghost g rows beyond the wall (hi:
// upper), reflected as often as needed
KOKKOS_INLINE_FUNCTION
int ScMirRow(const int g, const bool hi, const int w, const int nx2) {
  const int p = g % nx2;
  return (hi == ((g/nx2) % 2 == 0)) ? (w + nx2 - 1 - p) : (w + p);
}

#endif  // RAD_VET_CLOSURE_RAYS_SC_RAY_HPP_
