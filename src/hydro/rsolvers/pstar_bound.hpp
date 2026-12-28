#ifndef HYDRO_RSOLVERS_PSTAR_BOUND_HPP_
#define HYDRO_RSOLVERS_PSTAR_BOUND_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file pstar_bound.hpp
//! \brief pressure between the two waves of a Riemann problem, from above: the outer wave
//! speeds of HLLC and LHLLC are then never slower than the exact ones.
//!
//! The acoustic estimate (pl + pr + (ul - ur) rho c)/2 with one mean rho c is far too
//! high where thin gas falls on a dense cell (wave speeds up to 200 times the exact ones
//! over the pairs below: the wave then crosses more than a cell in a step) and too low in
//! strong shocks (down to 0.001 of the exact ones).
//!
//! Weak waves, no power and no root (PStarWeak): with t = p/q - 1 the velocity change
//! across a wave, in units of q/(rho c), is at least t - b t^2/(1 + b t) for t > 0 (a
//! shock, a rarefaction) and t - b t^2/(1 + t) for t < 0, b = (gamma+1)/(4 gamma): the
//! p at which these add up to ul - ur is an upper bound, exact to third order in the
//! jumps.  It is taken where the test that it is a bound holds and where it lies above
//! the acoustic p, a lower bound, by no more than the lower of the two pressures: the
//! speeds are then at most sqrt(1 + (gamma+1)/(2 gamma)) times too fast (1.34 for
//! gamma 5/3, up to 1.41 towards 1).
//!
//! Elsewhere, upper bounds of the exact p, for gamma <= 5/3 on either side:
//!   1. both waves taken as rarefactions (Guermond & Popov 2016, J. Comput. Phys. 321,
//!      908), exact for weak waves; two gammas: the smaller (gamma-1)/(2 gamma) for both;
//!   2. a shock in the gas of lower pressure only: the higher of the two pressures, and
//!      the strong-shock relation of 3 on the low side, the high side having expanded
//!      down to the lower pressure;
//!   3. both are shocks: (p-q)/sqrt(p+b q) >= sqrt(p) - sqrt(q) for p >= q, b <= 1, in
//!      each side's shock relation, exact for strong shocks.
//! The acoustic p with each side's own rho c is a lower bound; the exact function whose
//! root is p is concave, so the chord between the two bounds meets zero above p: the
//! last step.  The larger wave speed over the exact one, over 6 decades of density and
//! pressure on each side and closing Mach numbers to 50 (3e5 pairs a case): never below
//! 1; 99 % of the pairs <= 1.4, at most 1.8 (gamma 5/3); <= 1.6 and about 3 for gammas
//! from 1.05 to 5/3, the same or two different ones.

//----------------------------------------------------------------------------------------
//! \fn Real WaveDv
//! \brief the velocity change across the wave that takes a gas from pressure q to p

KOKKOS_INLINE_FUNCTION
Real WaveDv(const Real p, const Real r, const Real q, const Real g, const Real c) {
  if (p > q) return (p - q)*sqrt(2.0/(r*((g + 1.0)*p + (g - 1.0)*q)));
  return 2.0*c/(g - 1.0)*(exp(0.5*(1.0 - 1.0/g)*log(p/q)) - 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn bool PStarWeak
//! \brief the bound p for weak waves; false: the waves are too strong for it

KOKKOS_INLINE_FUNCTION
bool PStarWeak(const Real pl, const Real gl, const Real cl, const Real pr, const Real gr,
               const Real cr, const Real du, Real &p) {
  const Real ig = 1.0/(gl*gr), igl = gr*ig, igr = gl*ig, ipl = 1.0/pl, ipr = 1.0/pr;
  const Real al = cl*igl, ar = cr*igr;            // (p/(rho c))
  const Real bl = 0.25*(1.0 + igl), br = 0.25*(1.0 + igr);
  const Real abl = al*bl, abr = ar*br;
  const Real is = 1.0/(al*ipl + ar*ipr);
  const Real pa = (al + ar + du)*is;              // the acoustic p
  // what the linear velocity changes are too large by, at p
  auto over = [&](const Real q) {
    const Real tl = q*ipl - 1.0, tr = q*ipr - 1.0;
    const Real dl = 1.0 + (tl > 0.0 ? bl*tl : tl), dr = 1.0 + (tr > 0.0 ? br*tr : tr);
    return (abl*tl*tl*dr + abr*tr*tr*dl)/(dl*dr);
  };
  if (!(pa > 0.0)) return false;
  const Real da = over(pa);
  if (da == 0.0) {p = pa; return true;}
  // a p above the root (tested, the factor 2 only sets where), then the chord from pa
  const Real d2 = 2.0*da, db = over(pa + d2*is);
  if (!(db <= d2)) return false;
  const Real dp = d2*is*da/(d2 + da - db);
  p = pa + dp;
  return dp <= fmin(pl, pr);
}

//----------------------------------------------------------------------------------------
//! \fn Real PStarBound
//! \brief rho, p, v, gamma, sound speed of the left and the right state

KOKKOS_INLINE_FUNCTION
Real PStarBound(const Real rl, const Real pl, const Real ul, const Real gl, const Real cl,
                const Real rr, const Real pr, const Real ur, const Real gr,
                const Real cr) {
  const bool lhigh = pl > pr;
  const Real ph = lhigh ? pl : pr, pq = lhigh ? pr : pl;
  const Real rq = lhigh ? rr : rl, gq = lhigh ? gr : gl;   // (the side of lower p)
  const Real gh = lhigh ? gl : gr, ch = lhigh ? cl : cr;
  const Real du = ul - ur;
  Real pw;
  if (PStarWeak(pl, gl, cl, pr, gr, cr, du, pw)) return pw;
  const Real al = cl/gl, ar = cr/gr;
  const Real z = 0.5*fmin(1.0 - 1.0/gl, 1.0 - 1.0/gr);
  const Real num = al + ar + z*du;
  if (num <= 0.0) return 0.0;   // the two sides part: vacuum
  // (exp and log for the powers: the ratios are > 0, and pow costs several times more)
  const Real f = exp(z*log(ph/pq));
  Real p = ph*exp(log(num/(lhigh ? al + ar*f : al*f + ar))/z);
  if (p <= pq) return p;   // (no shock: both outer speeds are the sound speeds)
  // (both shocks: a closing speed above that of a shock to the higher p in the low side)
  if (du*fabs(du)*0.5*rq*((gq + 1.0)*ph + (gq - 1.0)*pq) > SQR(ph - pq)) {
    const Real sl = sqrt(2.0/((gl + 1.0)*rl)), sr = sqrt(2.0/((gr + 1.0)*rr));
    p = fmax(ph, fmin(p, SQR((sl*sqrt(pl) + sr*sqrt(pr) + du)/(sl + sr))));
  } else {
    const Real dv = fmax(0.0, du - WaveDv(pq, 1.0, ph, gh, ch));
    p = fmin(fmin(p, ph), SQR(sqrt(pq) + dv*sqrt(0.5*(gq + 1.0)*rq)));
  }
  const Real zl = rl*cl, zr = rr*cr;
  const Real pa = fmax(0.0, (zr*pl + zl*pr + zl*zr*du)/(zl + zr));
  const Real fa = WaveDv(pa, rl, pl, gl, cl) + WaveDv(pa, rr, pr, gr, cr) - du;
  const Real fb = WaveDv(p, rl, pl, gl, cl) + WaveDv(p, rr, pr, gr, cr) - du;
  return (fa < 0.0 && fb > 0.0) ? p - fb*(p - pa)/(fb - fa) : p;
}
#endif // HYDRO_RSOLVERS_PSTAR_BOUND_HPP_
