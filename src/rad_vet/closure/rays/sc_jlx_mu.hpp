#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_MU_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_MU_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
//========================================================================================
//! \file sc_jlx_mu.hpp
//! \brief ray_jiang_lean's limb (ray_jiang_lean_limb / _turn), device helpers:
//!  - ScJlxConeSplit: the first outward shell on an inner face: the ring whose mu cell
//!    [ea, eb] holds the face's cone edge mu_c = sqrt(1 - (r_f/r)^2) takes the face's
//!    light over its lit part (mu > mu_c) and the turned light over the rest, each by its
//!    share of |mu| dmu, each read along its own line at the part's |mu|-weighted centre
//!    mu (ml, mt).  Not an interpolation across the face: the face light and the turned
//!    light are different lines.
//!  - ScJlxAtMu: a direction's (mu_theta, mu_phi) rescaled for another mu along its psi.

#include <cmath>

#include "athena.hpp"

// the inner face's cone ring: on = (ring's cell straddles mu_c, outward rings only); fl
// the lit part's share of |mu| dmu; ml, mt the lit and turned parts' |mu|-weighted
// centres.  ea < eb: the ring's mu cell edges (ScLocMuTable's vgd_loc_e[r+1], [r]); rc =
// r_face / r_cell (x1f(i)/x1v(i) in the first outward shell)
struct ScJlxConeParts {
  bool on;
  Real fl, ml, mt;
};

KOKKOS_INLINE_FUNCTION
ScJlxConeParts ScJlxConeSplit(const Real ea, const Real eb, const Real rc) {
  ScJlxConeParts s{false, 1.0, 0.0, 0.0};
  const Real muc = sqrt(fmax(1.0 - rc*rc, 0.0));
  if (!(ea < muc && muc < eb)) {return s;}
  auto F = [](const Real x) {return 0.5*x*fabs(x);};          // (int |mu| dmu)
  auto G = [](const Real x) {return x*x*fabs(x)/3.0;};        // (int |mu| mu dmu)
  s.on = true;
  s.fl = (F(eb) - F(muc))/(F(eb) - F(ea));
  s.ml = (G(eb) - G(muc))/(F(eb) - F(muc));
  s.mt = (G(muc) - G(ea))/(F(muc) - F(ea));
  return s;
}

// a direction's (mu_theta, mu_phi) rescaled for another mu along the same azimuth psi
// (ray_local's GeomV call: sn = sqrt(1 - mu'^2)/sqrt(mt^2 + mp^2))
KOKKOS_INLINE_FUNCTION
void ScJlxAtMu(const Real mu, const Real mtd, const Real mpd, Real &mt2, Real &mp2) {
  const Real sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
  const Real sn = sqrt(fmax(1.0 - mu*mu, 0.0))/sr;
  mt2 = mtd*sn;
  mp2 = mpd*sn;
}

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_MU_HPP_
