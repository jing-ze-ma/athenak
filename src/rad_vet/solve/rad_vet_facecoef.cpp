//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_facecoef.cpp
//! \brief the faces' coefficients of the linear solve, from the closure and the opacities
//! of a pass: weights, stress, ceilings, the bracket of a face's flux.
//!
//!  called from: rad_vet_passes.cpp, rad_vet_tasks.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_init.cpp (DevArgs), rays/lc_closure.cpp
//!  (LcFaceLevel), rad_vet_newton.cpp (MlatMean) and others

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "eos/eos.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void FaceTabDir
//! \brief FaceStressTable of the inner faces normal to n (n a template argument: one face
//! body per kernel, as RhsFacesDir)

template <int n, typename SA>
static void FaceTabDir(const SA *px, const FaceGrid &g) {
  SolveFor("cln_facetab", g.nmb1, g.ks, g.ke+(n == 2), g.js, g.je+(n == 1), g.is,
           g.ie+(n == 0),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (!IsBoundaryFace(*px, n, m, k, j, i)) FaceStressTable(*px, n, m, k, j, i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void FaceCoefDir
//! \brief FaceCoefficients' faces normal to n (n and the args' type template arguments,
//! as FaceTabDir): chi_f, theta, the thin weight w, the start of the face F and the half
//! ranges; hc: the cells' thin measure, f0: F^n of the faces

template <int n, typename SA, typename X1F, typename BC>
static void FaceCoefDir(const SA *px, const FaceGrid &g, const X1F &x1f_,
                        const BC &mbc_, const DvceArray5D<Real> &hc_,
                        const DvceArray4D<Real> &f0_, const Real c1lo, const Real c1hi) {
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  auto x1f = x1f_;
  auto mbc = mbc_;
  auto hc = hc_;
  auto f0 = f0_;
  SolveFor<0, ATHENA_LB_FACECOEF>("cln_facecoef", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj,
                                  g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    const auto &fc = x.fc[n];
    const int kl = k - dk, jl = j - dj, il = i - di;
    Real chi = FaceChi(x.op, x1f, mbc, n, m, k, j, i, g.is, g.ie);
    if (!IsBoundaryFace(x, n, m, k, j, i)) {
      // (by the radiation force's half-cell depths, HrPi)
      Real wl, wr, tg[4], hw[2];
      HcTauW(x, n, m, k, j, i, wl, wr, tg, hw);
      chi = (tg[0] + tg[1])/(hw[0] + hw[1]);
    }
    const Real c1 = fmax(ThinG(x, n, m, k, j, i, k, j, i, hc(m,0,k,j,i)),
                         ThinG(x, n, m, k, j, i, kl, jl, il, hc(m,0,kl,jl,il)));
    fc(m,CLF_W,k,j,i) = SmoothStep((c1 - c1lo)/(c1hi - c1lo));
    fc(m,CLF_TH,k,j,i) = 1.0/(1.0 + x.h*x.c*chi);
    // (the t2inc F channels are the cells' F, HrCellFlux; no stage increment)
    fc(m,CLF_G,k,j,i) = f0(m,k,j,i);
    fc(m,CLF_N+2,k,j,i) = fc(m,CLF_G,k,j,i);   // (start of the face F)
    // (the upwind cells' own half ranges, the rays' face sums; x2: the streaming is
    // HrStream's)
    fc(m,CLF_HP,k,j,i) = CellHalf(x, n, m, k, j, i, kl, jl, il, true) +
                         FaceMore(x, n, -1, m, k, j, i, kl, jl, il, true);
    fc(m,CLF_HM,k,j,i) = CellHalf(x, n, m, k, j, i, k, j, i, false) +
                         FaceMore(x, n, -1, m, k, j, i, k, j, i, false);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void GshareCells
//! \brief FaceCoefficients' cells: the thin share (CLW_TW), the stress share (CLW_GS) and
//! the budget's face flux scale (CLW_FB) of their own faces

template <typename SA>
static void GshareCells(const SA *px, const FaceGrid &g) {
  SolveFor("cln_gshare", g.nmb1, g.ks, g.ke, g.js, g.je, g.is, g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    const auto &w = x.w;
    Real sx;
    w(m,CLW_TW,k,j,i) = CellThinMake(x, m, k, j, i, sx);
    w(m,CLW_TW+1,k,j,i) = sx;
    w(m,CLW_GS,k,j,i) = CellStressShare(x, m, k, j, i);
    // the budget's face flux scale (RhsCells): the old vector's, at least what the
    // cell's E can stream through it in h, c theta E, theta = 1/(1 + h c chi); a
    // physical boundary face takes the cell's streaming alone
    const Real eo = fabs(w(m,CLW_EO,k,j,i));
    const Real cs = x.c*eo/(1.0 + x.h*x.c*x.op(m,VET_OP_T,k,j,i));
    Real fl = 0.0;
    for (int n = 0; n < x.nf; ++n) {
      for (int sd = 0; sd < 2; ++sd) {
        const int kf = k + sd*(n == 2), jf = j + sd*(n == 1), iff = i + sd*(n == 0);
        fl += DivW(x, n, m, k, j, i, sd)*(IsBoundaryFace(x, n, m, kf, jf, iff) ? cs :
              fmax(fabs(x.fc[n](m,CLF_G,kf,jf,iff)),
                   x.c*x.fc[n](m,CLF_TH,kf,jf,iff)*eo));
      }
    }
    w(m,CLW_FB,k,j,i) = fl;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void FceilDir
//! \brief FluxCeiling's faces normal to n

template <int n, typename SA>
static void FceilDir(const SA *px, const FaceGrid &g) {
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  SolveFor("cln_fceil", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    const auto &fc = x.fc[n];
    if (IsBoundaryFace(x, n, m, k, j, i)) return;
    const Real el = x.c*x.w(m,CLW_EK,k-dk,j-dj,i-di), er = x.c*x.w(m,CLW_EK,k,j,i);
    const Real fv = fc(m,CLF_N+3,k,j,i);
    const Real g = ((fv > 0.0) ? fmin(fv, el) : fmax(fv, -er)) -
                   x.h*x.c*x.c*(FaceStress(x, CLW_EK, n, m, k, j, i, true) -
                           GroupStress(x, CLW_EK, n, m, k, j, i));
    const Real e = (g > 0.0) ? el : er;
    if (e > 0.0 && fc(m,CLF_TH,k,j,i)*fabs(g) > e) fc(m,CLF_TH,k,j,i) = -e/fabs(g);
  });
}

//----------------------------------------------------------------------------------------
//! \struct FaceLight
//! \brief the light through an inner face by the source that the lines take
//! the faces' own rows are built with: between two centres E is linear in the optical
//! depth, E_f = (t_R E_L + t_L E_R)/(t_L + t_R), a cell's S follows it by its s = dS/dE
//! up to the face; the light at a centre, J + 3 mu H + 5/4 (3 mu^2 - 1)(3 K - J) >= 0,
//! goes on to the face over the half cell.  hl, hr >= 0: that light's half fluxes there;
//! el, er: the emission's (an opaque cell's follows its E one to one: in the solve); gc
//! the part moving gas carries (CarryShare), fc what the lines' own sum holds of that
//! already.  The face's whole flux is the lines' own sum at every depth

struct FaceLight {
  Real hl = 0.0, hr = 0.0, el = 0.0, er = 0.0, gc = 0.0, fc = 0.0;
};

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool FaceLightOf(const SA &x, const int n, const int m, const int k,
                 const int j, const int i, const Real jl, const Real jr, FaceLight &o) {
  const int kl = k - (n == 2), ji = j - (n == 1), il = i - (n == 0), q = x.sfs;
  Real wl, wr, tg[4];
  HcTauW(x, n, m, k, j, i, wl, wr, tg);
  const Real tl = fmax(tg[0], 0.0), tr = fmax(tg[1], 0.0);
  if (!(tl + tr > 0.0)) return false;
  const Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                      0.9305681557970263};
  const Real wm[4] = {0.17392742256872692, 0.32607257743127307, 0.32607257743127307,
                      0.17392742256872692};
  const Real el = fmax(x.cs(m,q+1,kl,ji,il), 0.0)*jl,
             er = fmax(x.cs(m,q+1,k,j,i), 0.0)*jr;
  const Real dl = fmin(fmax(x.cs(m,q+5,kl,ji,il), 0.0), 1.0);
  const Real dr = fmin(fmax(x.cs(m,q+5,k,j,i), 0.0), 1.0);
  const Real fl = tr/(tl + tr), fr = tl/(tl + tr);
  // (each cell's half flux towards the face, h, and its K about the normal)
  const Real ol = CellHalf(x, n, m, k, j, i, kl, ji, il, true);
  const Real or_ = -CellHalf(x, n, m, k, j, i, k, j, i, false);
  const Real pl = 1.25*(3.0*FaceDnn(x, n, m, k, j, i, kl, ji, il) - 1.0);
  const Real pr = 1.25*(3.0*FaceDnn(x, n, m, k, j, i, k, j, i) - 1.0);
  // (3 H by these two, h = 1/4 + H/2 + 5/16 (3 K - 1): the other half range is not asked
  // for, in an end cell it is the light through the mesh's face)
  const Real al = 6.0*ol - 1.5 - 0.75*pl, ar = 6.0*or_ - 1.5 - 0.75*pr;
  Real gl = 0.0, gr = 0.0, hl = 0.0, hr = 0.0;
  Real cl = 0.0, cr = 0.0;   // (the emitted part of each side, 1 opaque)
  Real ql = 0.0, qr = 0.0;
  // (e^-h and (1 - e^-h)/h; past 40 the 1 stands alone, past 745 e^-h is 0: the same
  // bits)
  auto dim = [](const Real t, const Real h, Real &e, Real &p) {
    e = (t > 700.0) ? 0.0 : exp(-h);
    p = (t > 40.0) ? 1.0/h : ((h > 1.0e-6) ? -expm1(-h)/h : 1.0);
  };
  for (int d = 0; d < 4; ++d) {
    const Real u = mu[d], a = 0.5*wm[d]*u, h0 = tl/u, h1 = tr/u;
    Real e0, e1, p0, p1;
    dim(tl, h0, e0, p0);
    dim(tr, h1, e1, p1);
    const Real b = dl*fr*(1.0 - p0) + dr*fl*(1.0 - p1);
    gl += a*(dl*(1.0 - e0) - b);
    gr += a*(dr*(1.0 - e1) - b);
    const Real p = 3.0*SQR(u) - 1.0;
    const Real yl = a*fmax(1.0 + al*u + pl*p, 0.0), yr = a*fmax(1.0 + ar*u + pr*p, 0.0);
    ql += yl;
    qr += yr;
    hl += yl*e0;
    hr += yr*e1;
    cl += 6.0*a*u*(1.0 - e0);
    cr += 6.0*a*u*(1.0 - e1);
  }
  // (E moves with the gas by the solve's own carried term, at its present E and the mass
  // flux's velocity, CarryShare: E v, FaceAdvect's.  The lines' sum has the flux of
  // moving gas whole, 4/3 beta E, so the same term at the E and the beta they saw leaves
  // it)
  o.gc = fmin(fmin(cl, cr), 1.0);
  Real bl = 0.0, br = 0.0;
  if (x.cub) {
    for (int c = 0; c < 3; ++c) {
      bl += CsG<CLG_N>(x, m,3*n+c,k,j,i)*x.cs(m,q+2+c,kl,ji,il);
      br += CsG<CLG_N>(x, m,3*n+c,k,j,i)*x.cs(m,q+2+c,k,j,i);
    }
  } else {
    bl = x.cs(m,q+2+n,kl,ji,il);
    br = x.cs(m,q+2+n,k,j,i);
  }
  const Real ml = (n == 1) ? FaceMeanL(x.x2f, x.x2w, m, j) :
                             FaceMeanL(x.x1f, x.x1w && n == 0, m, i);
  o.fc = o.gc*(ml*bl*el + (1.0 - ml)*br*er);
  // (the light at a centre carries the cell's own half flux towards the face: the three
  // moments give its shape alone.  Of a beam they make light against it that is not
  // there, and the beam's half flux then exceeds its J)
  o.hl = (ql > 0.0) ? hl*fmax(ol, 0.0)/ql*jl : 0.0;
  o.hr = (qr > 0.0) ? hr*fmax(or_, 0.0)/qr*jr : 0.0;
  o.el = fmax(gl, 0.0)*el;
  o.er = fmax(gr, 0.0)*er;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void SbracketDir
//! \brief FaceBracket's faces normal to n

template <int n, typename SA>
static void SbracketDir(const SA *px, const FaceGrid &g, const bool mgj,
                        const bool lvl) {
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  // the half ranges' donor J floor in a ray hole, min(1e-3 E_old, R) (continuous in J,
  // fixed: not closure_ray_min, which is the closure's switch and 0 by default; with a 0
  // floor E in a ray hole streams along the rays' direction, idort_beams flux_err .9)
  const Real rmn = 1.0e-3;
  SolveFor("cln_sbracket", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    x.fc[n](m,CLF_GC,k,j,i) = 0.0;
    // cells' half ranges realisable, h+ in [0, 1], h- in [-1, 0]
    const Real h0 = x.fc[n](m,CLF_HP,k,j,i), h1 = x.fc[n](m,CLF_HM,k,j,i);
    if (!(h0 >= 0.0 && h0 <= 1.0 && h1 <= 0.0 && h1 >= -1.0)) {
      ClampCount(x.ccnt, VET_CC_H);
    }
    if (IsBoundaryFace(x, n, m, k, j, i)) {
      // ray_lc: an open x1 face's outflow per J of its cell, the end cell's half range
      // (LcClosure: the lines' own through that face)
      const bool lo = (i == x.is);
      if (n == 0 && IsOpenFace(x, m, lo ? 0 : 1)) {
        Real h, g;
        // (under a bath: per what the cells alone send, BathRows)
        auto ho = [&](const int e) {
          const Real q = (x.bsl < 0) ? 0.0 : fabs(EndOwn(x, m, k, j, e))/x.c;
          return (q > 0.0) ? q : (lo ? fmax(-x.cs(m,CLN_HM,k,j,e), 0.0) :
                                       fmax(x.cs(m,CLN_HP,k,j,e), 0.0));
        };
        if (lo) {
          EndSlope(x, m, k, j, i, 0, ho(i), h, g);
          x.fc[0](m,CLF_HM,k,j,i) = -h;
          x.fc[0](m,CLF_HP,k,j,i) = g;
        } else {
          EndSlope(x, m, k, j, i, 1, ho(i - 1), h, g);
          x.fc[0](m,CLF_HP,k,j,i) = h;
          x.fc[0](m,CLF_HM,k,j,i) = -g;
        }
      }
      return;
    }
    // (w = 0, an opaque face: no share of the rays, whose g+- every reader takes times w)
    if (!(x.fc[n](m,CLF_W,k,j,i) > 0.0)) return;
    // the rays' J also below closure_ray_min E (a diagonal beam's side cells)
    const Real jl = x.cs(m,CLN_JR,k-dk,j-dj,i-di), jr = x.cs(m,CLN_JR,k,j,i);
    Real fy = RayFace(x, n, m, k, j, i);   // (the rays' face flux)
    // the face's light by the lines' own source (FaceLight); its emission's
    // part goes with each cell's E, the rest is split over both sides below
    FaceLight fs;
    const bool sfl = jl > 0.0 && jr > 0.0 &&
                     FaceLightOf(x, n, m, k, j, i, jl, jr, fs);
    if (sfl) {
      x.fc[n](m,CLF_GC,k,j,i) = fs.gc;
      // (lvl: what the lines miss of the light of moving gas, LcFaceLevel)
      fy -= fs.el - fs.er + fs.fc - fs.gc*(lvl ? x.fc[n](m,CLF_GL,k,j,i) : 0.0);
    }
    // face_thin: the rest of the rays' face flux, dd = F_y - h+ J_L - h- J_R,
    // tilted into the face half ranges in proportion to their sizes (the shrinking one
    // at most to 0), per J of the donor (at least min(closure_ray_min E_old, R)), g+ in
    // [0, 1], g- in [-1, 0]: the thin share w c (g+ E_L + g- E_R) is within [-c E_R,
    // c E_L], realisable by construction, no DG.  A flux the cap cuts is carried by a
    // higher E (a diagonal beam's side cells: J ~ 0, R ~ E).  In a ray hole (R <<
    // closure_ray_min E_old) E streams along the rays' own direction: per
    // closure_ray_min E_old, g -> 0 as J -> 0, so E would stay, its flux independent.
    const Real hl = sfl ? fs.hl : x.fc[n](m,CLF_HP,k,j,i)*jl;
    const Real hr = sfl ? -fs.hr : x.fc[n](m,CLF_HM,k,j,i)*jr;
    const Real dd = fy - (hl + hr), fr = hl + hr + dd, s = hl - hr;
    const Real tl = hl + dd*hl/s, tr = hr - dd*hr/s;
    const bool cut = (tl < 0.0) || (tr > 0.0);
    const bool dk0 = sfl && !(s > 0.0);   // (no light from either centre: the donor's)
    const Real hp = dk0 ? fmax(fr, 0.0) : !(s > 0.0) ? hl :
                    (cut ? ((tl < 0.0) ? 0.0 : fmax(fr, 0.0)) : tl);
    const Real hm = dk0 ? fmin(fr, 0.0) : !(s > 0.0) ? hr :
                    (cut ? ((tl < 0.0) ? fmin(fr, 0.0) : 0.0) : tr);
    const Real el = fmax(x.w(m,CLW_EO,k-dk,j-dj,i-di), 0.0);
    const Real er = fmax(x.w(m,CLW_EO,k,j,i), 0.0);
    // (mgj, merged lateral groups: per the group's mean J, FaceBracket)
    Real dl = fmax(mgj ? x.w(m,CLW_Z,k-dk,j-dj,i-di) : jl,
                   fmin(rmn*el, x.w(m,CLW_Y,k-dk,j-dj,i-di)));
    Real dr = fmax(mgj ? x.w(m,CLW_Z,k,j,i) : jr, fmin(rmn*er, x.w(m,CLW_Y,k,j,i)));
    // the rays' sum is each face's own light, so a face's flux over the donor's cell-mean
    // J is not bounded by 1: a diagonal beam's edge cell has its exit face lit and half
    // its volume, F / (c J) = sqrt 2, and a cap at 1 raised its E to F / c (idort_beams).
    // The M-matrix needs only the upwind signs: a cell's out-fluxes are its column's
    // off-diagonals, the diagonal exceeds them
    Real gp = hp/dl;
    Real gm = hm/dr;
    if ((jl > 0.0 && hp > dl) || (jr > 0.0 && hm < -dr)) {   // (counted capped or not)
      ClampCount(x.ccnt, VET_CC_G);
    }
    if (sfl) {
      // (the emission per the same E as the light, dl: per its own cell's E it left (gl -
      // gr) E (1 - E/J) of a level E, a flux out of nothing wherever two neighbours'
      // dS/dE differ and the lines' J is not the solve's E)
      gp += fs.el/dl;
      gm -= fs.er/dr;
    }
    if (jl > 0.0) x.fc[n](m,CLF_HP,k,j,i) = gp;
    if (jr > 0.0) x.fc[n](m,CLF_HM,k,j,i) = gm;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceCoefficients
//! \brief per face: blend weight w(C1), theta, old-vector flux G and the upwind cells'
//! own half ranges h+_f, h-_f (cubed sphere: about the face normal); fop: new opacities,
//! their ghosts filled first

void RadiationVet::FaceCoefficients(const bool fop) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  if (cln_loc == CLN_FLD) {   // (closure = fld: the limiter's faces)
    if (fop || pmy_pack->pmesh->use_cubed_sphere) {
      GhostFill(opac, 0, opac.extent_int(1), false);
    } else {
      GhostFlush();
    }
    LimiterFaces();
    return;
  }
  const Real c1lo = cln_c0, c1hi = cln_c1;
  auto cs = cln_s;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto mbc = pmy_pack->pmb->mb_bcs.d_view;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  // the thin measure's ray flux |H'|/J0 of each cell, H' = H - (beta + D beta) J the
  // comoving flux (Ma et al. 2025, F' of the cell rows), J0 = J (1 + beta.(beta + D
  // beta)) - 2 beta.H the comoving J (VetRaySource's E0), along its half-range axes (sp:
  // (r, theta, phi); cs: the families). beta: the step's start state (VetRayBeta, global
  // Cartesian). The ghosts take this number, not its vectors, whose axes differ across a
  // periodic wall of a wedge or a panel seam: one w in both copies of a face (L_z).  At a
  // physical boundary: of the ghost's own closure, beta = 0
  const bool fb = cln_feedback && vray_bf.extent_int(0) > 0;
  auto bv = vray_bf;
  auto x3v = pmy_pack->pcoord->x3v;
  // (closure = m1: made with the closure, its ghosts too)
  auto hc = cln_loc ? loc_e :
            ScratchView<DvceArray5D<Real>>("cln_thinh", nmb1 + 1, 1, cs.extent_int(2),
                                           cs.extent_int(3), cs.extent_int(4));
  const int o2 = pmy_pack->pmesh->multi_d, o3 = pmy_pack->pmesh->three_d;
  auto thinh = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real u[3] = {0.0, 0.0, 0.0}, e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                                            {0.0, 0.0, 1.0} }, h2 = 0.0, j0 = 1.0;
    if (fb) {   // (D's frame: sp the local basis, cs and the slab Cartesian)
      Real b[3];
      if (x.sph) {LocalBasis(x.x2v(m,j), x3v(m,k), e);}
      for (int a = 0; a < 3; ++a) {
        b[a] = e[a][0]*bv(m,0,k,j,i) + e[a][1]*bv(m,1,k,j,i) + e[a][2]*bv(m,2,k,j,i);
      }
      for (int a = 0; a < 3; ++a) {
        u[a] = b[a];
        for (int c2 = 0; c2 < 3; ++c2) {
          u[a] += x.cs(m,CLN_D11+((a == c2) ? a : 2 + a + c2),k,j,i)*b[c2];
        }
      }
      Real s[3], hj[3];
      for (int a = 0; a < 3; ++a) {
        s[a] = x.cs(m,CLN_HP+a,k,j,i) + x.cs(m,CLN_HM+a,k,j,i);
      }
      RayFlux(x, m, k, j, i, s, hj);
      for (int a = 0; a < 3; ++a) j0 += b[a]*(u[a] - 2.0*hj[a]);
      if (x.cub) {CsFamily(x, m, k, j, i, e);}
    }
    for (int a = 0; a < 3; ++a) {
      const Real du = x.cub ? e[a][0]*u[0] + e[a][1]*u[1] + e[a][2]*u[2] : u[a];
      h2 += SQR(x.cs(m,CLN_HP+a,k,j,i) + x.cs(m,CLN_HM+a,k,j,i) - du);
    }
    hc(m,0,k,j,i) = sqrt(h2)/j0;
  };
  if (!cln_loc) {
    par_for("cln_thinh", DevExeSpace(), 0, nmb1, ks - o3, ke + o3, js - o2, je + o2,
            is - 1, ie + 1, thinh);
  // (one exchange with the opacities; cubed sphere: always, seam ghost opacities from the
  // neighbour's cells: single-valued faces)
    GhostDefer(hc, 0, 1, 1, false);
  }
  if (fop || pmy_pack->pmesh->use_cubed_sphere) {
    GhostFill(opac, 0, opac.extent_int(1), false);
  } else {
    GhostFlush();
  }
  // (a ghost across a 2:1 interface: the norm of the mean vectors, as a cell of that size
  // has, not the mean of the finer cells' norms)
  if (pmy_pack->pmesh->layered && !cln_loc) {
    auto rl = pmy_pack->pmesh->play->Roles();
    par_for("cln_thinl", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (rl(2*m + s, 0) != 0) thinh(m, k, j, s ? ie + 1 : is - 1);
    });
  }

  const SolveArgs xf = MakeArgs();
  PressShares(px, xf.nf);
  const FaceGrid gf{nmb1, ks, ke, js, je, is, ie};
  WithCase(xf, [&](auto c) {
    FaceCoefDir<0>(c.As(px), gf, x1f, mbc, hc, f0x1, c1lo, c1hi);
    if (xf.nf > 1) FaceCoefDir<1>(c.As(px), gf, x1f, mbc, hc, f0x2, c1lo, c1hi);
    if (xf.nf > 2) FaceCoefDir<2>(c.As(px), gf, x1f, mbc, hc, f0x3, c1lo, c1hi);
  });
  StressTables(xf, px);
  StressShares(xf, px);
  if (cln_loc) M1Rates();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StressShares
//! \brief each cell's stress share g (CellStressShare, FaceCross) of its own faces' w,
//! then the ghosts' (a ghost's far faces are not built here); layers: the coarse cell's own
//! g on the fine side (constant ghosts)

void RadiationVet::StressShares(const SolveArgs &x, const SolveArgs *px) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const FaceGrid g{pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
  WithCase(x, [&](auto c) {GshareCells(c.As(px), g);});
  const bool lc = cln_layc;
  cln_layc = true;
  GhostFill(cln_w, CLW_GS, 1, 0, 1);
  cln_layc = lc;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StressTables
//! \brief the inner faces' FaceStressTable

void RadiationVet::StressTables(const SolveArgs &x, const SolveArgs *px) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const FaceGrid g{pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
  WithCase(x, [&](auto c) {
    FaceTabDir<0>(c.As(px), g);
    if (x.nf > 1) FaceTabDir<1>(c.As(px), g);
    if (x.nf > 2) FaceTabDir<2>(c.As(px), g);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::KirchFaces
//! \brief each inner face's optical depth between its two centres over t_L + t_R, chi
//! following T on the way (VetKirch), from the stage's opacities and T (OldVector, held
//! gas too: the rays' T in iw is the last build's, and 0 after a restart).
//! Moving gas: times DragDepth of the drag chi (X + g g.X) on light that moves through it

void RadiationVet::KirchFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto op = opac;
  const int n3 = op.extent_int(2), n2 = op.extent_int(3), n1 = op.extent_int(4);
  if (cln_kd.extent_int(0) != nmb1 + 1) {
    cln_kd = DvceArray5D<Real>("cln_kd", nmb1 + 1, 3, n3, n2, n1);
  }
  const bool mv = cln_feedback;   // (the gas's velocity: a E and the drag have it too)
  auto c = ScratchView<DvceArray5D<Real>>("cln_kdc", nmb1 + 1, 3, n3, n2, n1);
  auto f = cln_kd;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto w = cln_w;
  const VetKapLaw kap(this, fl.eos);
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  par_for("cln_kdc", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = GasRho(uh, m, k, j, i), t = w(m,CLW_T,k,j,i);
    c(m,0,k,j,i) = log(fmax(op(m,VET_OP_T,k,j,i), 1.0e-300));
    c(m,1,k,j,i) = 4.0*log(fmax(t, 1.0e-300));
    c(m,2,k,j,i) = log(fmax(d, 1.0e-300));
    if (mv) {   // (the iterate's beta, as RightHandSide's, which comes after)
      Real v[3];
      FaceFrameGasMomentum(*px, uh, m, k, j, i, v);
      for (int n = 0; n < 3; ++n) {
        w(m,CLW_BT+n,k,j,i) = (v[n] + w(m,CLW_DM+n,k,j,i))/(uh(m,IDN,k,j,i)*px->c);
      }
    }
  });
  if (mv) GhostDefer(cln_w, CLW_BT, 3, 1);   // (one exchange)
  GhostFill(c, 0, 3, true);
  Kokkos::deep_copy(DevExeSpace(), f, 1.0);
  for (int dir = 0; dir < 3; ++dir) {
    if (dir == 1 && !pmy_pack->pmesh->multi_d) continue;
    if (dir == 2 && !pmy_pack->pmesh->three_d) continue;
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for("cln_kd", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const int kl = k - dk, jl = j - dj, il = i - di;
      // (a boundary's face: the end cell's)
      const bool bd = IsBoundaryFace(x, dir, m, k, j, i);
      const bool in = (dir == 0 ? i : (dir == 1 ? j : k)) !=
                      (dir == 0 ? is : (dir == 1 ? js : ks));   // (a cell below it)
      Real g = 1.0;
      if (mv) {
        Real b2 = 0.0, bn = 0.0;
        for (int n = 0; n < 3; ++n) {
          const Real l = w(m,CLW_BT+n,kl,jl,il), r = w(m,CLW_BT+n,k,j,i);
          const Real b = bd ? (in ? l : r) : 0.5*(l + r);
          const Real nn = x.cub ? CsG<CLG_N>(x, m,3*dir+n,k,j,i) : ((n == dir) ? 1.0 : 0.0);
          b2 += b*b;
          bn += b*nn;
        }
        g = DragDepth(b2, bn);
      }
      f(m,dir,k,j,i) = g;
      if (bd) {return;}
      Real wl, wr, tg[4], hw[2];
      HcTauW(x, dir, m, k, j, i, wl, wr, tg, hw);
      // (the ghosts' opacity is not filled yet: chi from c)
      // (opac is of this T: the opacity in use is the one at (rho, T))
      const Real xl = c(m,0,kl,jl,il), xr = c(m,0,k,j,i),
                 dl = c(m,2,kl,jl,il), dr = c(m,2,k,j,i);
      f(m,dir,k,j,i) = g*VetKirch(kap, {dl, c(m,1,kl,jl,il), xl - dl, xl - dl},
                                {dr, c(m,1,k,j,i), xr - dr, xr - dr}, hw[0]*exp(xl),
                                hw[1]*exp(xr));
    });
  }
  // (how many faces it moves, once a step)
  static int nc = -1;
  if (nc == pmy_pack->pmesh->ncycle) {return;}
  nc = pmy_pack->pmesh->ncycle;
  const int nf = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  Real n0 = 0.0, n1p = 0.0, n10 = 0.0, hi = 1.0, li = 1.0;   // (each cell's low faces)
  Kokkos::parallel_reduce("cln_kdn", Kokkos::RangePolicy<DevExeSpace>(0,
                          static_cast<int64_t>(nmb1 + 1)*nf*nk*nj*ni),
  KOKKOS_LAMBDA(const int64_t q, Real &a, Real &b, Real &c1, Real &u, Real &l) {
    const int i = q%ni, j = (q/ni)%nj, k = (q/(static_cast<int64_t>(ni)*nj))%nk;
    const int64_t r = q/(static_cast<int64_t>(ni)*nj*nk);
    const Real y = f(r/nf,r%nf,ks+k,js+j,is+i);
    a += 1.0;
    b += (fabs(y - 1.0) > 0.01);
    c1 += (fabs(y - 1.0) > 0.1);
    u = fmax(u, y);
    l = fmax(l, 1.0/y);
  }, n0, n1p, n10, Kokkos::Max<Real>(hi), Kokkos::Max<Real>(li));
  n0 = GlobalReduce(n0, false), n1p = GlobalReduce(n1p, false);
  n10 = GlobalReduce(n10, false);
  hi = GlobalReduce(hi, true), li = GlobalReduce(li, true);
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_lc depths, cycle " << nc << " solver faces " << n0
              << " | depth off t_a + t_b by > 1 % " << n1p << " | > 10 % " << n10
              << " | ratio " << 1.0/li << " .. " << hi << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PressShares
//! \brief each face's PressShare, of its lower and its upper cell: of the opacities and
//! the mesh alone, so once per FaceCoefficients and not in every sum of CsLateralStress

void RadiationVet::PressShares(const SolveArgs *px, const int nf) {
  if (!pmy_pack->pmesh->multi_d) {return;}
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (cln_ps.extent_int(0) != nmb1 + 1) {
    cln_ps = DvceArray5D<Real>("cln_ps", nmb1 + 1, 6, opac.extent_int(2),
                               opac.extent_int(3), opac.extent_int(4));
  }
  auto ps = cln_ps;
  for (int q = 0; q < nf; ++q) {
    par_for("cln_pshare", DevExeSpace(), 0, nmb1, id.ks, id.ke + (q == 2), id.js,
            id.je + (q == 1), id.is, id.ie + (q == 0),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      ps(m,2*q,k,j,i) = PressShare(*px, q, m, k, j, i, true);
      ps(m,2*q+1,k,j,i) = PressShare(*px, q, m, k, j, i, false);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxCeiling
//! \brief the telegraph branch of a face carries at most c E.  Its flux is
//! F = theta G, G = F^n - h c^2 div P, theta = 1/(1 + h c chi_f), |F^n| <= c E
//! (MemoryUpwind); where |F| would exceed c E of the donor cell, theta is lowered to
//! c E/|G| (more absorption in the face), so |F| = c E.  Both parts of G shrink alike: a
//! steady flux there is c E at any step (the cut of F^n alone left theta c E +
//! (1 - theta) F_s), and the signs of the matrix hold.  E, P: the iterate's; the light
//! the gas carries and emits into F, O(v/c), is not in G

void RadiationVet::FluxCeiling() {
  if (cln_loc == CLN_FLD) return;   // (the limiter bounds it)
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
  CsLateralStress(CLW_EK);
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  const FaceGrid g{nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
  WithCase(x, [&](auto c) {
    FceilDir<0>(c.As(px), g);
    if (x.nf > 1) FceilDir<1>(c.As(px), g);
    if (x.nf > 2) FceilDir<2>(c.As(px), g);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceBracket
//! \brief the gd consistency tilt: the bracket C_f = w (F_ray,f - Phi_f(J)) of
//! every interior face, F_ray the rays' energy flux (CLN_FX, CLN_F2, CLN_F3 of the upper
//! cell), Phi_f(J) the flux of the rays' own J, so Phi(J) + C = (1 - w) Phi(J) + w F_ray.
//! Lagged (fixed in the solve), energy flux only.  It enters the streaming share as flux
//! factors, Phi_w = c (g+ E_L + g- E_R) with
//!   c (g+ J_L + g- J_R) w = c (h+ J_L + h- J_R) w + C_f  (CLF_HP, CLF_HM):
//! the half ranges H+-_f = h+-_f J tilted by dd = C_f/(w c) in proportion to their sizes,
//!   H+-' = H+-_f (1 +- dd/s),  s = H+_f - H-_f,
//! the shrinking one at most to 0.  Linear in E with upwind signs, so the M-matrix holds
//! for any E.  g+- are not capped at 1 (a beam edge's face flux can exceed c J_donor).
//! Cubed sphere: a panel seam's high x2, x3 faces take the rays' flux from their last
//! cell (CLN_FH, RayFace).  face_thin takes the flux of the cells' half ranges there
//! (the face sum with fixed sets): the two MeshBlocks of a face mix or extrapolate its
//! sum with their own cells' weights, and the write-back's face tie would move the
//! difference into one side's E.

void RadiationVet::FaceBracket() {
  if (cln_loc) {   // (no lines: the open x1 ends alone)
    LocalEnds();
    return;
  }
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  x.feedback = false;   // the gas terms read the last iterate's work vectors
  // face_thin: R, what the rays hold of the cell: its J and its faces' fluxes
  SolveFor("cln_rayj", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real r = fmax(x.cs(m,CLN_JR,k,j,i), 0.0);
    for (int n = 0; n < x.nf; ++n) {
      for (int sd = 0; sd < 2; ++sd) {
        const int kf = k + sd*(n == 2), jf = j + sd*(n == 1), iff = i + sd*(n == 0);
        if (sd > 0 && IsBoundaryFace(x, n, m, kf, jf, iff)) continue;
        // (only the light the rays carry OUT of the cell: R normalises the cell's own
        // out-going half ranges, g = h/R.  A face's in-flux above its out-fluxes (rays
        // that do not conserve a dark cell's light, A's interpolated feet) made R >> the
        // out-going sums, g_out ~ 1e-5 beside the bright donor's g_in: a sink, E piled to
        // in/(c g_out) (geo_wall_cs i=0 row: E 1.8 where J 1e-12, pile 1840 -> 404)
        const Real fy = RayFace(x, n, m, kf, jf, iff);
        r = fmax(r, sd ? fmax(fy, 0.0) : fmax(-fy, 0.0));
      }
    }
    x.w(m,CLW_Y,k,j,i) = r;
  });
  GhostFill(cln_w, CLW_Y, 1);
  // merged lateral groups (MlatSolve): a donor's E is its group's mean, so the lines'
  // face light is taken per the group's mean J (a member's own J puts F J_group/J_member
  // through the face: of first order in the light's change across the group)
  const bool mgj = x.mg;
  if (mgj) {
    SolveFor("cln_groupj", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      x.w(m,CLW_Z,k,j,i) = fmax(x.cs(m,CLN_JR,k,j,i), 0.0);
    });
    MlatMean(CLW_Z);
    GhostFill(cln_w, CLW_Z, 1);
  }
  const SolveArgs *px = DevArgs(x, 0);
  const FaceGrid g{nmb1, ks, ke, js, je, is, ie};
  SolveArgs xg = x;
  xg.feedback = cln_feedback;
  if (lc_lvl < 0) {
    const bool on = LcFaceLevel();
    if (lcs != nullptr) {lc_lvl = on;}   // (before the lines: again at the next call)
  }
  const bool lvl = lc_lvl > 0;
  WithCase(xg, [&](auto c) {
    const auto *p = c.template As<5>(px);
    SbracketDir<0>(p, g, mgj, lvl);
    if (x.nf > 1) SbracketDir<1>(p, g, mgj, lvl);
    if (x.nf > 2) SbracketDir<2>(p, g, mgj, lvl);
  });
}

}  // namespace radvet
