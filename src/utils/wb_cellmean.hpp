#ifndef UTILS_WB_CELLMEAN_HPP_
#define UTILS_WB_CELLMEAN_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file wb_cellmean.hpp
//! \brief the hydrostatic profile of ONE cell from its mean density, and the pressures it
//! gives the two faces (wb_option = polytropic, isothermal).
//!
//! A finite-volume cell knows the mean of rho, not its value at the centre.  Where the
//! gas falls by many e-foldings over the cell the two differ by a large factor
//! (sinh(h/2)/(h/2) for h isothermal e-foldings), and a profile hung at the centre value
//! weighs more than the cell's mass.  Here the profile holds the mass:
//!   theta = p/rho: ln(theta) linear in x inside the cell (slope: limited, from the three
//!   cells; the cell's own theta at its mass centre; 0 under the isothermal option),
//!   dp/dPhi = -p/theta, integral of rho = the cell's mass.
//! So p(left face) - p(right face) is the cell's own weight, exactly, at any resolution,
//! positive always, without a bound on anything: no steepness at which the profile has to
//! be given up.  A push of the gas (the reference radiation force) known as one number a
//! cell gets a limited slope inside the cell about the mass centre: its total stays.
//! (WBCellProfile; the mass centre is found in three rounds.  Mass, weight
//! and rest do not depend on their number, and 30 rounds give the exact columns' forces
//! to the same two digits; a hot thin cell beside a cold one can keep some per cent in
//! the thin side's face pressure.)
//!
//! Gas at rest: the profiles of two neighbours meet at their face with one pressure.  The
//! step L = ln(p of the upper cell/p of the lower one) at a face is the departure from
//! rest; its limited slope tilts the profile about the cell (the mean p kept).  Where the
//! gas is not held by its pressure (falling gas, a cold sheet) the steps are as large as
//! the hydrostatic change itself and ln p alone, whose steps T are then the smaller, is
//! the better guide: the two are mixed by T^2/(T^2 + L^2), a choice that keeps rest exact
//! (L = 0) and has no scale of its own.  Where p has its largest or smallest value at a
//! face (the push of the light equals the gravity there) T is near 0 although the gas
//! rests: T is there the change along the two profiles, up and down, less |L|; where p
//! runs one way that is |T| itself.  Each face has its own T and L: a cold sheet that
//! the gas below holds keeps its full weight on that face, whatever lies above.
//! (WBCellFaces)
//! One function for every direction, every geometry, hydro and MHD, and the start of the
//! stars (StarWalkFaceP), which solves L = 0.

#include <math.h>

#include "athena.hpp"
#include "eos/eos.hpp"

//! the options that take this form
KOKKOS_INLINE_FUNCTION
bool WBCellMean(const WBOption o) {
  return o == WBOption::polytropic || o == WBOption::isothermal;
}

//! the lengths of a cell: centre to its faces, centre to the neighbours' centres (in any
//! unit; the default: equal cells); s: the slope in x of a push (an acceleration to
//! larger x) of which the potential steps hold the cell's mean only
struct WBWidths {
  Real hl = 0.5, hr = 0.5, dl = 1.0, dr = 1.0, s = 0.0;
};

KOKKOS_INLINE_FUNCTION
WBWidths WBCellWidths(const bool on, const DvceArray2D<Real> &xv,
                      const DvceArray2D<Real> &xf, const int m, const int i) {
  WBWidths g;
  if (on) {
    g.hl = xv(m,i) - xf(m,i); g.hr = xf(m,i+1) - xv(m,i);
    g.dl = xv(m,i) - xv(m,i-1); g.dr = xv(m,i+1) - xv(m,i);
  }
  return g;
}

struct WBProfile {
  Real pl, pc, pr;   // p at the left face, the centre, the right face
  Real tl, tc, tr;   // theta at the left face, the centre, the right face
};

//! van Leer's limited slope (Mignone 2014 for unequal cells, as PLM_nonuniform) from the
//! one-sided slopes
KOKKOS_INLINE_FUNCTION
Real WBLimited(const WBWidths &g, const Real sl, const Real sr) {
  if (!(sl*sr > 0.0)) return 0.0;
  const Real cl = g.dl/g.hl, cr = g.dr/g.hr;
  return sl*sr*(cr*sl + cl*sr)/(sl*sl + (cr + cl - 2.0)*sl*sr + sr*sr);
}

//! e^-s times (e^x - 1)/x, the mean of e^(x u) over 0 < u < 1; es = e^-s, exs = e^(x-s)
KOKKOS_INLINE_FUNCTION
Real WBExpMean(const Real x, const Real es, const Real exs) {
  if (x == 0.0) return es;
  return (fabs(x) < 1.0) ? es*expm1(x)/x : (exs - es)/x;
}

//! e^-s times the mean of u e^(x u); m0 = WBExpMean
KOKKOS_INLINE_FUNCTION
Real WBExpMoment(const Real x, const Real es, const Real exs, const Real m0) {
  if (fabs(x) < 1.0e-2) {
    return es*(0.5 + x*(1.0/3.0 + x*(0.125 + x*(1.0/30.0 + x/144.0))));
  }
  return (exs - m0)/x;
}

//----------------------------------------------------------------------------------------
//! \fn bool WBCellProfile
//! \brief the profile of a cell of mean density d; thm, thc, thp: p/rho of the cell
//! below, the cell, the cell above; fm = Phi_c - Phi_l, fp = Phi_r - Phi_c.  iso: theta =
//! thc.
//! pl - pr is the weight of the cell's gas in fm and fp; g.s shifts these two between the
//! halves without a change of that weight: with u the upper half's share of the mass, the
//! lower half takes u ds, the upper one -(1-u) ds.  u - R(u), R the share of the profile
//! that u gives, is <= 0 at 0 and >= 0 at 1: Newton inside a bracket, to 1e-12 of p.  One
//! root for an even pull (fm0/hl = fp0/hr); else, should there be two, the bracket picks
//! one.  False (a profile of the cell's own p and weight, linear) for values that
//! are not a gas.

KOKKOS_INLINE_FUNCTION
bool WBCellProfile(const WBWidths &g, const bool iso, const Real thm, const Real thc,
                   const Real thp, const Real d, const Real fm0, const Real fp0,
                   WBProfile &q) {
  const Real b = iso ? 0.0 : WBLimited(g, log(thc/thm)/g.dl, log(thp/thc)/g.dr);
  const Real wl = g.hl/(g.hl + g.hr), wr = g.hr/(g.hl + g.hr);
  // the mean of 1/theta over each half cell, times theta at the centre
  const Real yl = b*g.hl, yr = -b*g.hr;
  const Real ql = WBExpMean(yl, 1.0, exp(yl)), qr = WBExpMean(yr, 1.0, exp(yr));
  Real xi = 0.0, em = 1.0, ec = 1.0, ep = 1.0, r = 1.0, tc = thc;
  Real ml = wl, mr = wr, fm = fm0, fp = fp0;   // (ml, mr: the halves' shares of the mass)
  const Real ds = 0.5*g.s*(g.hl + g.hr);   // the push of the upper half less the lower's
  Real u = wr, u0 = 0.0, u1 = 1.0, duo = 2.0;
  const int nxi = (b == 0.0) ? 0 : 2;      // (rounds of xi, the mass centre)
  for (int it = 0; it < 80; ++it) {        // (80: every bracket is closed long before)
    tc = thc*exp(-b*xi);
    fm = fm0 + u*ds*g.hl; fp = fp0 - (1.0 - u)*ds*g.hr;
    const Real am = tc/ql, ap = tc/qr;
    const Real xm = fm/am, xp = -fp/ap;   // ln(pl/pc), ln(pr/pc)
    const Real s = fmax(fmax(xm, xp), 0.0);
    ec = exp(-s); em = exp(xm - s); ep = exp(xp - s);
    const Real rm = WBExpMean(xm, ec, em), rp = WBExpMean(xp, ec, ep);
    r = wl*rm/am + wr*rp/ap;
    ml = wl*rm/(am*r); mr = wr*rp/(ap*r);
    const Real du = u - mr;
    // (what is left of the weight goes to the larger face pressure below: round-off)
    if (it >= nxi && !(fabs(ds*du)*r > 1.0e-12*fmax(em, ep))) break;
    // (the halves' mean distances from the centre, times their shares)
    const Real zm = g.hl*wl*WBExpMoment(xm, ec, em, rm)/(am*r);
    const Real zp = g.hr*wr*WBExpMoment(xp, ec, ep, rp)/(ap*r);
    if (it < nxi) {
      xi = zp - zm;
    } else if (du < 0.0) {
      u0 = u;
    } else {
      u1 = u;
    }
    Real un = u - du/(1.0 + ds*(mr*zm/am + ml*zp/ap));
    if (it >= nxi) {   // (outside the bracket, or the last step has not halved u - R)
      if (!(un >= u0 && un <= u1) || fabs(du) > 0.5*duo) un = 0.5*(u0 + u1);
      duo = fabs(du);
    }
    un = fmin(fmax(un, 0.0), 1.0);
    if (it >= nxi && un == u) break;
    u = un;
  }
  const Real a = d/r;
  q.tl = tc*exp(-yl); q.tc = tc; q.tr = tc*exp(-yr);
  q.pl = a*em; q.pc = a*ec; q.pr = a*ep;
  if (ds != 0.0) {   // (the weight in fm0, fp0 to the last bit: what the rounds left)
    const Real o = d*(ml*(fm - fm0)/wl + mr*(fp - fp0)/wr);
    if (q.pl > q.pr) {q.pl -= o;} else {q.pr += o;}
  }
  if (thm > 0.0 && thc > 0.0 && thp > 0.0 && d > 0.0 && isfinite(q.pl) &&
      isfinite(q.pr) && isfinite(q.tl) && isfinite(q.tr) && q.pl > 0.0 && q.pr > 0.0) {
    return true;
  }
  q.pc = thc*d; q.pl = q.pc + d*fm0; q.pr = q.pc - d*fp0;
  q.tl = thc; q.tc = thc; q.tr = thc;
  return false;
}

//----------------------------------------------------------------------------------------
//! \fn bool WBCellFaces
//! \brief the pressures fl, fr that the cell gives its two faces: its profile q tilted by
//! the limited departure.  lm, lp: L at the left and the right face; pm, p, pp: the three
//! cells' p.  side: a closed wall's cell (-1 the wall at the left face, 1 at the right
//! one) takes the slope of its other side, unlimited.  False: no positive values.

KOKKOS_INLINE_FUNCTION
bool WBCellFaces(const WBWidths &g, const WBProfile &q, Real lm, Real lp, const Real pm,
                 const Real p, const Real pp, const int side, Real &fl, Real &fr) {
  Real tm = log(p/pm), tp = log(pp/p);
  // the profiles' own changes from cell to face and from face to cell: T less L
  const Real hm = log(p/q.pl), hp = log(q.pr/p);
  Real vm = fabs(hm) + fabs(tm - lm - hm), vp = fabs(hp) + fabs(tp - lp - hp);
  if (side < 0) {lm = lp*g.dl/g.dr; tm = tp*g.dl/g.dr; vm = vp*g.dl/g.dr;}
  if (side > 0) {lp = lm*g.dr/g.dl; tp = tm*g.dr/g.dl; vp = vm*g.dr/g.dl;}
  const Real sq = WBLimited(g, lm/g.dl, lp/g.dr), st = WBLimited(g, tm/g.dl, tp/g.dr);
  auto mean = [&](const Real x, const Real y, const Real s) {
    const Real es = exp(-s);
    return (g.hl*WBExpMean(x, es, exp(x - s)) + g.hr*WBExpMean(y, es, exp(y - s)))/
           (g.hl + g.hr);
  };
  // the profile times e^(sq x), its mean p kept
  const Real lc = log(q.pc), xm = log(q.pl) - lc, xp = log(q.pr) - lc;
  const Real ym = xm - sq*g.hl, yp = xp + sq*g.hr;
  const Real s = fmax(fmax(fmax(xm, xp), fmax(ym, yp)), 0.0);
  const Real c = lc + log(mean(xm, xp, s)/mean(ym, yp, s));
  // ln p alone, linear, the cell's p kept
  const Real zm = -st*g.hl, zp = st*g.hr, lt = log(p/mean(zm, zp, 0.0));
  auto wgt = [](const Real t0, const Real l, const Real v) {
    const Real t = fmax(fabs(t0), v - fabs(l));
    return (t*t + l*l > 0.0) ? t*t/(t*t + l*l) : 1.0;
  };
  const Real wl = wgt(tm, lm, vm), wr = wgt(tp, lp, vp);
  fl = exp(wl*(c + ym) + (1.0 - wl)*(lt + zm));
  fr = exp(wr*(c + yp) + (1.0 - wr)*(lt + zp));
  return isfinite(fl) && isfinite(fr) && fl > 0.0 && fr > 0.0;
}

//----------------------------------------------------------------------------------------
//! The cache of one direction (15 channels, WBReadCache), for these options:
//!   p: 10 the pressure of the RIGHT state at the cell's left face, 11 the profile there,
//!      12 the cell's p, 13 the profile at the right face, 14 the pressure of the LEFT
//!      state at the right face;   rho (0-4) and e (5-9): the same (0: the profile's
//!      centre pressure until WBCellStates has run).
//! 11 and 13 are what the gravity takes: (11) - (13) = the cell's weight.
//! Two passes, for the second reads the neighbours' profiles.

//! pass 1: the profile of cell (k, j, i); d3, p3 of the three cells, e the cell's energy
KOKKOS_INLINE_FUNCTION
bool WBCellBuild(const DvceArray5D<Real> &c, const WBWidths &g, const bool iso,
                 const int m, const int k, const int j, const int i, const Real d3[3],
                 const Real p3[3], const Real e, const Real fm, const Real fp) {
  WBProfile q;
  const bool ok = WBCellProfile(g, iso, p3[0]/d3[0], p3[1]/d3[1], p3[2]/d3[2], d3[1],
                                fm, fp, q);
  const Real re = e/p3[1];
  c(m,0,k,j,i) = q.pc; c(m,1,k,j,i) = q.pl/q.tl; c(m,2,k,j,i) = d3[1];
  c(m,3,k,j,i) = q.pr/q.tr; c(m,4,k,j,i) = d3[1];
  c(m,5,k,j,i) = e; c(m,6,k,j,i) = q.pl*re; c(m,7,k,j,i) = e;
  c(m,8,k,j,i) = q.pr*re; c(m,9,k,j,i) = e;
  c(m,10,k,j,i) = p3[1]; c(m,11,k,j,i) = q.pl; c(m,12,k,j,i) = p3[1];
  c(m,13,k,j,i) = q.pr; c(m,14,k,j,i) = p3[1];
  return ok;
}

//! The two neighbours' half cells: the potential steps face to centre, centre to face of
//! the lower (0, 1) and the upper (2, 3) one, their half widths, their pushes' slopes
struct WBNear {
  Real f[4], h[4], s[2] = {0.0, 0.0};
  bool iso;   // (as WBCellProfile)
};
template <class RR>
KOKKOS_INLINE_FUNCTION
WBNear WBNeighbours(const DvceArray4D<Real> &pc, const DvceArray4D<Real> &pf,
                    const RR &rr, const bool on, const DvceArray2D<Real> &xv,
                    const DvceArray2D<Real> &xf, const bool iso, const int dir,
                    const int m, const int k, const int j, const int i) {
  WBNear n;
  n.iso = iso;
  const int dk = (dir == 3), dj = (dir == 2), di = (dir == 1);
  const int l = dk ? k : (dj ? j : i), c = 1 + 2*dir;
  for (int q = 0; q < 2; ++q) {
    const int o = 2*q - 1, kq = k + o*dk, jq = j + o*dj, iq = i + o*di;
    n.f[2*q] = pc(m,kq,jq,iq) - pf(m,kq,jq,iq);
    n.f[2*q+1] = pf(m,kq+dk,jq+dj,iq+di) - pc(m,kq,jq,iq);
    if (rr.extent_int(0) > 0) {   // (hydro::WbRadPhi)
      n.f[2*q] -= rr(m,c,kq,jq,iq);
      n.f[2*q+1] -= rr(m,c+1,kq,jq,iq);
    }
    n.h[2*q] = on ? xv(m,l+o) - xf(m,l+o) : 0.5;
    n.h[2*q+1] = on ? xf(m,l+o+1) - xv(m,l+o) : 0.5;
  }
  return n;
}

//! pass 2: the states of the cell at its two faces.  di, dj, dk: the direction.  near:
//! the neighbours' profiles are built (nghost > 2); else they are made here, with the
//! slope of ln(p/rho) between the two centres (nb; exact for isothermal gas too).
//! e/p and p/rho: their logarithms linear, limited (a closed wall's cell: the slope of
//! its other side), so that no face value can be negative
KOKKOS_INLINE_FUNCTION
void WBCellStates(const DvceArray5D<Real> &c, const WBWidths &g, const int m, const int k,
                  const int j, const int i, const int dk, const int dj, const int di,
                  const bool near, const Real d3[3], const Real p3[3], const Real e3[3],
                  const WBNear &nb, const int side) {
  WBProfile q;
  q.pc = c(m,0,k,j,i); q.pl = c(m,11,k,j,i); q.pr = c(m,13,k,j,i);
  const Real t0 = p3[0]/d3[0], t1 = p3[1]/d3[1], t2 = p3[2]/d3[2];
  Real lm, lp;
  if (near) {
    lm = log(q.pl/c(m,13,k-dk,j-dj,i-di));
    lp = log(c(m,11,k+dk,j+dj,i+di)/q.pr);
  } else {
    WBProfile a, b;
    WBWidths w;
    w.hl = nb.h[0]; w.hr = nb.h[1]; w.dl = g.dl; w.dr = g.dl; w.s = nb.s[0];
    WBCellProfile(w, nb.iso, t0*t0/t1, t0, t1, d3[0], nb.f[0], nb.f[1], a);
    w.hl = nb.h[2]; w.hr = nb.h[3]; w.dl = g.dr; w.dr = g.dr; w.s = nb.s[1];
    WBCellProfile(w, nb.iso, t1, t2, t2*t2/t1, d3[2], nb.f[2], nb.f[3], b);
    lm = log(q.pl/a.pr);
    lp = log(b.pl/q.pr);
  }
  Real fl, fr;
  const bool ok = WBCellFaces(g, q, lm, lp, p3[0], p3[1], p3[2], side, fl, fr);
  auto line = [&](const Real a, const Real b, const Real cc, Real &x, Real &y) {
    const Real sl = log(b/a)/g.dl, sr = log(cc/b)/g.dr;
    const Real s = WBLimited(g, (side < 0) ? sr : sl, (side > 0) ? sl : sr);
    x = b*exp(-s*g.hl); y = b*exp(s*g.hr);
  };
  Real x, y;
  if (!ok) line(p3[0], p3[1], p3[2], fl, fr);
  c(m,10,k,j,i) = fl; c(m,14,k,j,i) = fr;
  line(e3[0]/p3[0], e3[1]/p3[1], e3[2]/p3[2], x, y);
  c(m,5,k,j,i) = fl*x; c(m,9,k,j,i) = fr*y;
  line(t0, t1, t2, x, y);
  c(m,0,k,j,i) = fl/x; c(m,4,k,j,i) = fr/y;
}

//----------------------------------------------------------------------------------------
//! \fn Real WBCellFirst
//! \brief the first-order states of the cells a (below) and b (above) at their face, from
//! their profiles, in the way of Audusse et al. (2004, SIAM J. Sci. Comput. 25, 2050):
//! both at the point of highest potential among centre a, the face and centre b, where
//! each pressure is lowest.  A cell so gives about its mean density at most (the face
//! value of a profile of h e-foldings is up to h times the mean: more than the cell
//! holds can then leave in a step); a hydrostatic column keeps no jump.  fpa = Phi_face -
//! Phi_a, fmb = Phi_b - Phi_face; d, e, p of a and of b.  Returns what the momentum flux
//! gets on top: the mean of the two pressures at the face less that of the two states.

KOKKOS_INLINE_FUNCTION
Real WBCellFirst(const WBProfile &a, const WBProfile &b, const Real fpa, const Real fmb,
                 const Real rea, const Real reb,
                 Real &da, Real &ea, Real &pa, Real &db, Real &eb, Real &pb) {
  // the walk from the face to that point along the profile of the cell it lies in: the
  // factors of p and of p/rho
  Real fp = 1.0, ft = 1.0;
  if (fmb > 0.0 && fmb >= -fpa) {
    fp = b.pc/b.pl; ft = b.tc/b.tl;
  } else if (fpa < 0.0) {
    fp = a.pc/a.pr; ft = a.tc/a.tr;
  }
  pa = a.pr*fp; da = pa/(a.tr*ft); ea = pa*rea;
  pb = b.pl*fp; db = pb/(b.tl*ft); eb = pb*reb;
  return 0.5*(a.pr + b.pl - pa - pb);
}

#endif // UTILS_WB_CELLMEAN_HPP_
