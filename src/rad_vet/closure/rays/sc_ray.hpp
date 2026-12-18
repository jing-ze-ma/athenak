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
//! fG, ivg: fI, ivu at the foot of S (VetSegSplit's ig); d0: the cell's own step of S
//! (slope, VetSegSplit)
template <typename A, typename FI, typename FG, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScSegLine(const A &acc, const FI &fI, const FG &fG, const FC &fC,
               const bool *ok, const int iu, const int k, const int j, const int i,
                 const Real ivu, const Real ivg, const Real chu, const Real su,
                 const Real ch0, const Real s0, const Real ds, const Real dso,
                 const bool spl, const int spe, const int typ,
                 const int l, const int lcut, const Real p2, const Real rfi,
                 const Real zr, const int vim, const int iuu, const int idd,
                 Real *ifc = nullptr, const Real d0 = 0.0) {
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
                         hu2 ? exp(fC(1,kk,jj,iuu)) : -1.0, sdd, d0);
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
                          chu*(ds - dso), ch0*dso, spe, ifc, suu, sdd, d0));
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
//! \fn ScOwnD0
//! \brief ray_slope: the step of S of cell (k, j, i) over half a cell toward the shell id
//! the ray goes to (ScOwnStep times S_0), from the cell's own column; 0 (its S up to the
//! face) for a turned ray and where the mesh has no shell id; xf: vgd_x1f of the block
template <typename V, typename VX>
KOKKOS_INLINE_FUNCTION
Real ScOwnD0(const V &cv, const VX &cx1f, const int xf, const int typ, const int m,
             const int k, const int j, const int i, const int id, const int is,
             const int ie, const Real s0) {
  if (typ != 1 || (id < is && (xf & 1)) || (id > ie && (xf & 2))) {return 0.0;}
  return s0*ScOwnStep(cv(m,0,k,j,id) - cv(m,0,k,j,i), cv(m,1,k,j,id) - cv(m,1,k,j,i),
                      (cx1f(m,id+1) - cx1f(m,id))/(cx1f(m,i+1) - cx1f(m,i)));
}

//----------------------------------------------------------------------------------------
//! \fn Real ScChordStart
//! \brief ray_chord: where the walk starts, the point of the chord from which the
//! segment's own optical depth to the centre is 8 (0 if the whole chord is thinner)
KOKKOS_INLINE_FUNCTION
Real ScChordStart(const Real ds, const Real dso, const Real ch0, const Real chu) {
  constexpr Real kChordTau = 8.0;
  if (ch0*dso >= kChordTau) {return ds - kChordTau/ch0;}
  if (chu*(ds - dso) > kChordTau - ch0*dso) {
    return ds - dso - (kChordTau - ch0*dso)/chu;
  }
  return 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn bool ScChordFlat
//! \brief ray_chord: every cell a chord may cross lies in the box of columns from (k, j)
//! to the stencil's; true where all of them hold the column's own chi and S in both
//! shells (iu, i): there the walk equals the segment's reference to round-off and is
//! skipped (a laterally uniform star walks nothing)
template <typename A, typename FC>
KOKKOS_INLINE_FUNCTION
bool ScChordFlat(const A &acc, const FC &fC, const int k, const int j, const int i,
                 const int iu, const Real fx = 1.0) {
  // (fx: the share of the offsets the walk covers, from its start to the centre)
  auto ext = [&](const int c, const int cq) {
    const Real x = Real(cq - c)*fx;
    return c + static_cast<int>((x > 0.0) ? ceil(x) : floor(x));
  };
  int k0 = k, k1 = k, j0 = j, j1 = j;
  for (int q = 0; q < acc.N(); ++q) {
    const int kq = ext(k, acc.K(q)), jq = ext(j, acc.J(q));
    k0 = (kq < k0) ? kq : k0;
    k1 = (kq > k1) ? kq : k1;
    j0 = (jq < j0) ? jq : j0;
    j1 = (jq > j1) ? jq : j1;
  }
  const Real a0 = fC(0, k, j, iu), a1 = fC(1, k, j, iu);
  const Real b0 = fC(0, k, j, i), b1 = fC(1, k, j, i);
  bool uni = true;
  for (int kk = k0; uni && kk <= k1; ++kk) {
    for (int jj = j0; uni && jj <= j1; ++jj) {
      uni = fC(0, kk, jj, iu) == a0 && fC(1, kk, jj, iu) == a1 &&
            fC(0, kk, jj, i) == b0 && fC(1, kk, jj, i) == b1;
    }
  }
  return uni;
}

//----------------------------------------------------------------------------------------
//! \fn ScSegFinish
//! \brief ScSegLine, and with wk (ray_walk) the ray's path through its OWN shell where it
//! leaves the cell through a side face before the shell's: the side cells with their own
//! chi and S (constant in each), from the shell's face to the centre; one crossing per
//! side axis, the rest of the path in the last cell.  Blended with ScSegLine by the share
//! f = 1 - exp(-d^2), d^2 = (d ln chi)^2 + (d ln S)^2 of the side cell that differs most:
//! O(dx^2) in smooth gas, 1 at a surface.  The lateral index along the ray is linear to
//! its foot (the stencil's), in every geometry
template <typename A, typename FI, typename FG, typename FC>
KOKKOS_INLINE_FUNCTION
Real ScSegFinish(const A &acc, const FI &fI, const FG &fG, const FC &fC,
                 const bool *ok, const int iu, const int k, const int j, const int i,
                 const Real ivu, const Real ivg, const Real chu, const Real su,
                 const Real ch0, const Real s0, const Real ds, const Real dso,
                 const bool spl, const int spe, const int typ,
                 const int l, const int lcut, const Real p2, const Real rfi,
                 const Real zr, const int vim, const int iuu, const int idd,
                 Real *ifc = nullptr, const int wk = 0, const Real d0 = 0.0) {
  Real v = ScSegLine(acc, fI, fG, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0, s0, ds,
                     dso, spl, spe, typ, l, lcut, p2, rfi, zr, vim, iuu, idd, ifc, d0);
  // ray_chord (wk 2): the chord from the foot (the upwind shell, lateral offset dj, dk
  // cells, linear along the chord) to the centre crosses cells of the upwind shell up to
  // the shell's face at ds - dso and of the own shell after it; walked with each cell's
  // chi and S (constant in each), minus the same walk with the segment's two values
  // (chu, su before the face, ch0, s0 after): v gains the light of the cells the chord
  // crosses that the segment does not see, 0 in a laterally uniform medium
  if (wk == 2) {
    // (a turned ray, typ 3: its whole chord lies in the own shell, iu = i; at middle
    // angles it is most of the light beside a clump, and the segment sees only the
    // foot's and the cell's chi and S)
    if ((typ != 1 && typ != 3) || !spl || !(ds > 0.0) || ivu < 0.0) {return v;}
    const Real sf = ds - dso, eps = 1.0e-9*ds;
    // the next s past s where the offset dx (1 - s/ds) crosses a half-integer (toward 0)
    auto nxt = [&](const Real dx, const Real s) {
      if (!(fabs(dx) > 1.0e-12)) return 1.0e300;
      const Real x = dx*(1.0 - s/ds);
      const Real bb = (dx > 0.0) ? (floor(x + 0.5) - 0.5) : (ceil(x - 0.5) + 0.5);
      return ds*(1.0 - bb/dx);
    };
    // one chord from the foot point (its intensity ivu); in each piece the overlap
    // mean of the cells that the stencil cells' own chords (from their centres, offsets
    // K - k, J - j) cross there, of their transmission and emission.  A
    // foot across an edge keeps the edge's share along the whole chord, and the pieces
    // end at every member chord's half-integer crossing
    const int nq = acc.N();
    // (the walk starts where the segment's own optical depth to the centre falls to
    // kChordTau: the light of the chord's far part reaches the centre at most e^-8
    // dimmed, and a turned ray across a thin shell walks a few cells, not a hundred)
    Real s = ScChordStart(ds, dso, ch0, chu);
    if (ScChordFlat(acc, fC, k, j, i, iu, 1.0 - s/ds)) {return v;}
    Real ir = ivu;
    {
      const Real lu = fmin(s, sf), lo = fmax(s - sf, 0.0);
      const Real xu = exp(-chu*lu), xo = exp(-ch0*lo);
      ir = (ir*xu + su*(1.0 - xu))*xo + s0*(1.0 - xo);
    }
    Real iw = ir, fw = (s < sf - eps) ? -1.0 : 0.0, fr = 0.0;
    for (int stp = 0; stp < 4096 && s < ds - eps; ++stp) {
      Real e = ds;
      for (int q = 0; q < nq; ++q) {
        e = fmin(e, fmin(nxt(Real(acc.J(q) - j), s + eps),
                         nxt(Real(acc.K(q) - k), s + eps)));
      }
      if (s < sf - eps && e > sf) e = sf;
      const Real sm = 0.5*(s + e), len = e - s, fr1 = 1.0 - sm/ds;
      const bool up = (sm < sf);
      const int ic = up ? iu : i;
      // (the members' transmissions and emissions, not their chi: a half-covered
      // piece of an opaque edge passes half the light)
      Real wsum = 0.0, xw = 0.0, ew = 0.0;
      for (int q = 0; q < nq; ++q) {
        const Real wq = acc.W(q);
        if (!(wq > 0.0) || (ok != nullptr && !ok[q])) {continue;}
        const int cj = j + static_cast<int>(round(Real(acc.J(q) - j)*fr1));
        const int ck = k + static_cast<int>(round(Real(acc.K(q) - k)*fr1));
        const Real xq = exp(-exp(fC(0, ck, cj, ic))*len);
        wsum += wq;
        xw += wq*xq;
        ew += wq*(1.0 - xq)*exp(fC(1, ck, cj, ic));
      }
      if (!(wsum > 0.0)) {return v;}
      const Real cr = up ? chu : ch0, sr = up ? su : s0;
      const Real xr = exp(-cr*len);
      iw = iw*xw/wsum + ew/wsum;
      ir = ir*xr + sr*(1.0 - xr);
      s = e;
      if (fw < 0.0 && !(s < sf - eps)) {fw = iw; fr = ir;}
    }
    if (ifc != nullptr && typ == 1 && fw >= 0.0) {*ifc = ScPos(*ifc + fw - fr);}
    return ScPos(v + iw - ir);
  }
  if (!wk || typ != 1 || !spl || !(dso > 0.0)) {return v;}
  // (the foot's distance in cells; differences first: the same on every block layout)
  const Real dj = acc.Interp([&](const int, const int jj) {return Real(jj - j);});
  const Real dk = acc.Interp([&](const int kk, const int) {return Real(kk - k);});
  // (the path to the side faces, half a cell away)
  Real tj = 0.5*ds/fmax(fabs(dj), 1.0e-30), tk = 0.5*ds/fmax(fabs(dk), 1.0e-30);
  const Real h0 = fmin(tj, tk);
  // (ties at round-off, a 45-degree ray on square cells: the same way in mirror images)
  const Real eps = 1.0e-5*dso;
  if (!(h0 < dso - eps)) {return v;}
  constexpr int nc = 2;
  Real len[nc], lc[nc], sc[nc];
  int n = 0, jj = j, kk = k;
  Real pos = h0, d = 0.0;
  const Real l0 = fC(0, k, j, i), m0 = fC(1, k, j, i);
  while (n < nc && pos < dso - eps) {
    if (tj <= tk) {
      jj += (dj > 0.0) ? 1 : -1;
      tj = 1.0e300;
    } else {
      kk += (dk > 0.0) ? 1 : -1;
      tk = 1.0e300;
    }
    const Real e = fmin(fmin(tj, tk), dso);
    if (!(e > pos + eps)) {continue;}   // (through the edge between two side faces)
    len[n] = e - pos;
    lc[n] = fC(0, kk, jj, i);
    sc[n] = fC(1, kk, jj, i);
    d = fmax(d, SQR(lc[n] - l0) + SQR(sc[n] - m0));
    pos = e;
    ++n;
  }
  const Real f = -expm1(-d);
  if (!(f > 0.0)) {return v;}
  // the shell's face: the upwind shell's part toward the last side cell
  Real ia = 0.0;
  ScSegLine(acc, fI, fG, fC, ok, iu, k, j, i, ivu, ivg, chu, su, exp(lc[n-1]),
            exp(sc[n-1]), ds, dso, spl, spe, typ, l, lcut, p2, rfi, zr, vim, iuu, idd,
            &ia);
  ia = ScPos(ia);
  const Real iw = ia;
  for (int q = n - 1; q >= 0; --q) {
    const Real ex = exp(-exp(lc[q])*len[q]);
    ia = ia*ex + exp(sc[q])*(1.0 - ex);
  }
  const Real ex0 = exp(-ch0*h0);
  v = (1.0 - f)*v + f*(ia*ex0 + s0*(1.0 - ex0));
  if (ifc != nullptr) {*ifc = (1.0 - f)*(*ifc) + f*iw;}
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
