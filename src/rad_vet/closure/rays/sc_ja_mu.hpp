#ifndef RAD_VET_CLOSURE_RAYS_SC_JA_MU_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JA_MU_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
//========================================================================================
//! \file sc_ja_mu.hpp
//! \brief ray_jiang's two vacuum fixes, carried over from ray_local as device helpers
//! (the call sites are ray_jiang's: rays/sc_ja_sweep.cpp, rays/sc_jang.cpp):
//!  - ScJaMuRemap: a reader ring's light from the foot's rings by ScLocMuTable's weights
//!    (00fa04677, ray_local_mu 1): ring r's mu cell mapped along the exact lines
//!    r_i^2 (1 - mu^2) = r_u^2 (1 - mu'^2) onto the foot's mu cells, each overlap weighed
//!    by |mu'| dmu'.  r^2 F is kept in vacuum and the weights add up to 1, unlike an
//!    upwind rate a_mu ds, which smears the cone by a ring width where A ds >> 1.  The table
//!    is RadiationVet::ScLocMuTable's vgd_loc_mt (rows mni lv + i: x1 level lv's shell i;
//!    ring index r = 0 at mu = 1; a ring with no image in the foot, an outward ray below
//!    the turning mu, has an all-zero row: wsum 0, the caller keeps its turned read).
//!    vgd_loc_mtt holds such a straddling ring's part below mu_t on its own shell's inward
//!    rings (ray_local_mu 3), with vgd_loc_mfv(row, r) the share above mu_t.
//!  - ScJaConeSplit: the first outward shell on an inner face (33fd97e95): the ring whose
//!    mu cell [ea, eb] holds the face's cone edge mu_c = sqrt(1 - (r_f/r)^2) takes the
//!    face's light over its lit part (mu > mu_c) and the turned light over the rest, each
//!    by its share of |mu| dmu, each read along its own line at the part's |mu|-weighted
//!    centre mu (ml, mt).  Not an interpolation across the face: the face light and the
//!    turned light are different lines.

#include <cmath>

#include "athena.hpp"

// the reader ring r's light from the foot's rings q: sum_q mt(row, r, q) fq(q); fq is
// called only where the weight is nonzero.  wsum: the weights' sum (1, or 0 where ring r
// has no image in the foot)
template <class TB, class FQ>
KOKKOS_INLINE_FUNCTION
Real ScJaMuRemap(const TB &mt, const int row, const int r, const int nr, const FQ &fq,
                 Real &wsum) {
  Real v = 0.0, ws = 0.0;
  for (int q = 0; q < nr; ++q) {
    const Real w = mt(row, r, q);
    if (w == 0.0) {continue;}
    v += w*fq(q);
    ws += w;
  }
  wsum = ws;
  return v;
}

// the inner face's cone ring: on = (ring's cell straddles mu_c, outward rings only); fl
// the lit part's share of |mu| dmu; ml, mt the lit and turned parts' |mu|-weighted
// centres.  ea < eb: the ring's mu cell edges (ScLocMuTable's vgd_loc_e[r+1], [r]); rc =
// r_face / r_cell (x1f(i)/x1v(i) in the first outward shell)
struct ScJaCone {
  bool on;
  Real fl, ml, mt;
};

KOKKOS_INLINE_FUNCTION
ScJaCone ScJaConeSplit(const Real ea, const Real eb, const Real rc) {
  ScJaCone s{false, 1.0, 0.0, 0.0};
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
void ScJaAtMu(const Real mu, const Real mtd, const Real mpd, Real &mt2, Real &mp2) {
  const Real sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
  const Real sn = sqrt(fmax(1.0 - mu*mu, 0.0))/sr;
  mt2 = mtd*sn;
  mp2 = mpd*sn;
}

#endif  // RAD_VET_CLOSURE_RAYS_SC_JA_MU_HPP_
