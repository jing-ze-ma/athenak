//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_solver.cpp
//! \brief the linear solve for E: face coefficients, the operator A E = E (1 + h c kE
//! (1-r)) + h div F_lin(E), x1-line / multigrid preconditioner, right-preconditioned
//! BiCGStab.
//!
//!  called from: rad_vet_newton.cpp, rad_vet_tasks.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_seam.cpp, rad_vet_init.cpp

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <cstdlib>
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

struct FaceTabGrid {int nmb1, ks, ke, js, je, is, ie;};

template <int n, typename SA>
static void FaceTabDir(const SA *px, const FaceTabGrid &g) {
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
static void FaceCoefDir(const SA *px, const FaceTabGrid &g, const X1F &x1f_,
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
    fc(m,CLF_HP,k,j,i) = CellHalf(x, n, m, k, j, i, kl, jl, il, true);
    fc(m,CLF_HM,k,j,i) = CellHalf(x, n, m, k, j, i, k, j, i, false);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void GshareCells
//! \brief FaceCoefficients' cells: the thin share (CLW_TW), the stress share (CLW_GS) and
//! the budget's face flux scale (CLW_FB) of their own faces

template <typename SA>
static void GshareCells(const SA *px, const FaceTabGrid &g) {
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
static void FceilDir(const SA *px, const FaceTabGrid &g) {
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
//! \brief ray_trk_sf: the light through an inner face by the source that the lines take
//! (a28ad916b344f0794's face law, KB7): between two centres E is linear in the optical depth,
//! E_f = (t_R E_L + t_L E_R)/(t_L + t_R), a cell's S follows it by its s = dS/dE up to the
//! face; the light at a centre, J + 3 mu H + 5/4 (3 mu^2 - 1)(3 K - J) >= 0, goes on to the
//! face over the half cell.  hl, hr >= 0: that light's half fluxes there; gl, gr: the
//! emission's per E of its cell (an opaque cell's follows its E one to one: in the solve),
//! fe = gl E_L - gr E_R; f the rays' whole flux; gc the part moving gas carries (CarryShare).
//! T = 2 int mu e^-(t_L + t_R)/mu: the light that crosses both halves keeps the lines' own
//! sum f0.  TRK_FF: all of f0; = 2: what f0 was above this law at the sweep, by the depths the
//! lines saw (sfd, FaceHold), is added to the law at the present depths, per what the face lets
//! through for each E (cg: 4/3 over the depth where opaque, both half ranges where thin): f0
//! itself where no opacity has changed, a flux that answers a cell's opacity at once, and a
//! part of the law's own size at any depth.  f0 alone went on by the old opacity while the
//! cell's own changed in the step: a cool cell on a steep opacity took ten times its light in
//! one step

struct FaceLight {
  Real cg = 0.0;
  Real hl = 0.0, hr = 0.0, gl = 0.0, gr = 0.0, fe = 0.0, f = 0.0, gc = 0.0;
  Real el = 0.0, er = 0.0;   // (E of the lines' source, both cells)
};

template <typename SA, typename X3V>
KOKKOS_INLINE_FUNCTION
bool FaceLightOf(const SA &x, const X3V &x3v, const int n, const int m, const int k,
                 const int j, const int i, const Real jl, const Real jr, const Real f0,
                 FaceLight &o, const bool law = false) {
  const int kl = k - (n == 2), ji = j - (n == 1), il = i - (n == 0), q = x.sfs;
  Real wl, wr, tg[4];
  HcTauW(x, n, m, k, j, i, wl, wr, tg);
  const Real tl = fmax(tg[0], 0.0), tr = fmax(tg[1], 0.0);
  if (!(tl + tr > 0.0)) return false;
  const Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                      0.9305681557970263};
  const Real wm[4] = {0.17392742256872692, 0.32607257743127307, 0.32607257743127307,
                      0.17392742256872692};
  const Real sl = fmax(x.cs(m,q,kl,ji,il), 0.0)*jl, sr = fmax(x.cs(m,q,k,j,i), 0.0)*jr;
  const Real el = fmax(x.cs(m,q+1,kl,ji,il), 0.0)*jl, er = fmax(x.cs(m,q+1,k,j,i), 0.0)*jr;
  const Real dl = fmin(fmax(x.cs(m,q+5,kl,ji,il), 0.0), 1.0);
  const Real dr = fmin(fmax(x.cs(m,q+5,k,j,i), 0.0), 1.0);
  const Real fl = tr/(tl + tr), fr = tl/(tl + tr);
  // (each cell's half flux towards the face, h, and its K about the normal)
  const Real ol = CellHalf(x, n, m, k, j, i, kl, ji, il, true);
  const Real or_ = -CellHalf(x, n, m, k, j, i, k, j, i, false);
  const Real pl = 1.25*(3.0*FaceDnn(x, n, m, k, j, i, kl, ji, il) - 1.0);
  const Real pr = 1.25*(3.0*FaceDnn(x, n, m, k, j, i, k, j, i) - 1.0);
  // (3 H by these two, h = 1/4 + H/2 + 5/16 (3 K - 1): the other half range is not asked for,
  // in an end cell it is the light through the mesh's face)
  const Real al = 6.0*ol - 1.5 - 0.75*pl, ar = 6.0*or_ - 1.5 - 0.75*pr;
  // (moving gas emits S (1 + 4 beta mu): 4/3 beta S where it is opaque)
  Real bl = 0.0, br = 0.0;
  if (x.cub) {
    for (int c = 0; c < 3; ++c) {
      bl += CsG<CLG_N>(x, m,3*n+c,k,j,i)*x.cs(m,q+2+c,kl,ji,il);
      br += CsG<CLG_N>(x, m,3*n+c,k,j,i)*x.cs(m,q+2+c,k,j,i);
    }
  } else if (x.sph) {
    Real e0[3][3], e1[3][3];
    LocalBasis(x.x2v(m,ji), x3v(m,kl), e0);
    LocalBasis(x.x2v(m,j), x3v(m,k), e1);
    for (int c = 0; c < 3; ++c) {
      bl += e0[n][c]*x.cs(m,q+2+c,kl,ji,il);
      br += e1[n][c]*x.cs(m,q+2+c,k,j,i);
    }
  } else {
    bl = x.cs(m,q+2+n,kl,ji,il);
    br = x.cs(m,q+2+n,k,j,i);
  }
  Real gl = 0.0, gr = 0.0, hl = 0.0, hr = 0.0, tt = 0.0, fv = 0.0, fs = 0.0;
  Real cl = 0.0, cr = 0.0;   // (the emitted part of each side, 1 opaque)
  Real ql = 0.0, qr = 0.0;
  for (int d = 0; d < 4; ++d) {
    const Real u = mu[d], a = 0.5*wm[d]*u, h0 = tl/u, h1 = tr/u;
    const Real e0 = exp(-h0), e1 = exp(-h1);
    const Real p0 = (h0 > 1.0e-6) ? -expm1(-h0)/h0 : 1.0;
    const Real p1 = (h1 > 1.0e-6) ? -expm1(-h1)/h1 : 1.0;
    const Real b = dl*fr*(1.0 - p0) + dr*fl*(1.0 - p1);
    gl += a*(dl*(1.0 - e0) - b);
    gr += a*(dr*(1.0 - e1) - b);
    fs += a*((1.0 - e0)*sl - (1.0 - e1)*sr + b*(er - el));
    const Real p = 3.0*SQR(u) - 1.0;
    const Real yl = a*fmax(1.0 + al*u + pl*p, 0.0), yr = a*fmax(1.0 + ar*u + pr*p, 0.0);
    ql += yl;
    qr += yr;
    hl += yl*e0;
    hr += yr*e1;
    tt += 4.0*a*exp(-h0 - h1);
    fv += 4.0*a*u*((1.0 - e0)*sl*bl + (1.0 - e1)*sr*br);
    cl += 6.0*a*u*(1.0 - e0);
    cr += 6.0*a*u*(1.0 - e1);
  }
  // (E moves with the gas by the solve's own carried term, at its present E and the mass
  // flux's velocity, CarryShare; here only the rest)
  o.gc = fmin(fmin(cl, cr), 1.0);
  fv -= o.gc*(2.0/3.0)*(bl*el + br*er);
  // (the light at a centre carries the cell's own half flux towards the face: the three
  // moments give its shape alone.  Of a beam they make light against it that is not there,
  // and the beam's half flux then exceeds its J)
  o.hl = (ql > 0.0) ? hl*fmax(ol, 0.0)/ql*jl : 0.0;
  o.hr = (qr > 0.0) ? hr*fmax(or_, 0.0)/qr*jr : 0.0;
  const Real fn = fs + o.hl - o.hr + fv;
  o.cg = fmax(gl, 0.0) + fmax(gr, 0.0) + 2.0*(o.hl + o.hr)/(jl + jr);
  // (below the ray cut f0 is no lines' sum, it is made at the present depths each time)
  const Real fd = law ? 0.0 : (x.sfd.extent_int(0) > 0 && !FvcBelow(x, m, i)) ?
                  x.sfd(m,n,k,j,i)*o.cg : f0 - fn;
  const bool all = x.sff && !(x.sfr && n > 0);   // (TEST TRK_FF = 3, 4: radial faces)
  o.f = law ? fn : fn + (all ? fd + tt*(f0 - fn - fd) : tt*(f0 - fn));
  o.gl = fmax(gl, 0.0);
  o.gr = fmax(gr, 0.0);
  o.fe = o.gl*el - o.gr*er;
  o.el = el;
  o.er = er;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceHoldDir
//! \brief FaceHold's faces normal to n

template <int n, typename SA, typename X3V>
static void FaceHoldDir(const SA *px, const FaceTabGrid &g, const X3V &x3v_,
                        const DvceArray5D<Real> &d_) {
  auto x3v = x3v_;
  auto d = d_;
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  SolveFor("cln_fhold", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    d(m,n,k,j,i) = 0.0;
    if (IsBoundaryFace(x, n, m, k, j, i) || FvcBelow(x, m, i)) return;
    const Real jl = x.cs(m,CLN_JR,k-dk,j-dj,i-di), jr = x.cs(m,CLN_JR,k,j,i);
    const Real f0 = BracketFace(x, n, m, k, j, i);
    FaceLight fs;
    if (jl > 0.0 && jr > 0.0 && FaceLightOf(x, x3v, n, m, k, j, i, jl, jr, f0, fs, true)) {
      if (fs.cg > 0.0) d(m,n,k,j,i) = (f0 - fs.f)/fs.cg;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void SbracketDir
//! \brief FaceBracket's faces normal to n

template <int n, typename SA, typename X3V>
static void SbracketDir(const SA *px, const FaceTabGrid &g, const bool mgj,
                        const X3V &x3v_) {
  auto x3v = x3v_;
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  // the half ranges' donor J floor in a ray hole, min(1e-3 E_old, R) (continuous in J,
  // fixed: not closure_ray_min, which is the closure's switch and 0 by default; with a 0
  // floor E in a ray hole streams along the rays' direction, idort_beams flux_err .9)
  const Real rmn = 1.0e-3;
  SolveFor("cln_sbracket", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    if (x.sfs >= 0) x.fc[n](m,CLF_GC,k,j,i) = 0.0;
    // ray_book: the faces' own one-sided fluxes over the cells' J (J = 0: the fill's
    // half ranges), above 1 too where light clips a cell
    if (x.bok) {
      const int f0 = FiSlot(false);
      if (x.cs(m,CLN_J,k-dk,j-dj,i-di) > 0.0) {
        x.fc[n](m,CLF_HP,k,j,i) = fmax(x.cs(m,f0+2*n+1,k-dk,j-dj,i-di), 0.0);
      }
      if (x.cs(m,CLN_J,k,j,i) > 0.0) {
        x.fc[n](m,CLF_HM,k,j,i) = fmin(x.cs(m,f0+2*n,k,j,i), 0.0);
      }
      if (x.bkr) {
        x.fc[n](m,CLF_HP,k,j,i) = fmin(x.fc[n](m,CLF_HP,k,j,i), 1.0);
        x.fc[n](m,CLF_HM,k,j,i) = fmax(x.fc[n](m,CLF_HM,k,j,i), -1.0);
      }
      return;
    }
    // cells' half ranges realisable, h+ in [0, 1], h- in [-1, 0]
    const Real h0 = x.fc[n](m,CLF_HP,k,j,i), h1 = x.fc[n](m,CLF_HM,k,j,i);
    if (!(h0 >= 0.0 && h0 <= 1.0 && h1 <= 0.0 && h1 >= -1.0)) {
      ClampCount(x.ccnt, VET_CC_H);
    }
    if (!x.trk) {   // (ray_trk: by the lines' quadrature, counted, not cut)
      x.fc[n](m,CLF_HP,k,j,i) = fmin(fmax(h0, 0.0), 1.0);
      x.fc[n](m,CLF_HM,k,j,i) = fmax(fmin(h1, 0.0), -1.0);
    }
    if (IsBoundaryFace(x, n, m, k, j, i)) {
      // ray_trk: an open x1 face's outflow per J of its cell, the end cell's half range
      // (TrkClosure: the lines' own through that face)
      const bool lo = (i == x.is);
      if (x.trk && n == 0 && IsOpenFace(x, m, lo ? 0 : 1)) {
        Real h, g;
        // (under a bath: per what the cells alone send, BathRows)
        auto ho = [&](const int e) {
          const Real q = (x.bsl < 0) ? 0.0 : fabs(x.cs(m,x.bsl,k,j,e))/x.c;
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
    // the rays' J also below closure_ray_min E (a diagonal beam's side cells)
    const Real jl = x.cs(m,CLN_JR,k-dk,j-dj,i-di), jr = x.cs(m,CLN_JR,k,j,i);
    Real fy = BracketFace(x, n, m, k, j, i);   // (the rays' face flux)
    // ray_trk_sf: the face's light by the lines' own source (FaceLight); its emission's
    // part goes with each cell's E, the rest is split over both sides below
    FaceLight fs;
    const bool sfl = x.sfs >= 0 && jl > 0.0 && jr > 0.0 &&
                     FaceLightOf(x, x3v, n, m, k, j, i, jl, jr, fy, fs);
    if (sfl) {
      x.fc[n](m,CLF_GC,k,j,i) = fs.gc;
      fy = fs.f - fs.fe;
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
    const bool seq = sfl && x.sfq;
    const Real el = seq ? fs.el : fmax(x.w(m,CLW_EO,k-dk,j-dj,i-di), 0.0);
    const Real er = seq ? fs.er : fmax(x.w(m,CLW_EO,k,j,i), 0.0);
    const bool blw = FvcBelow(x, m, i);   // (below the walk: today's face, line-3y)
    // ray_face_own: per J blended toward the donor's E_old by the cell's opacity,
    // q = 1 - e^-tau (tau: twice HcTauW's half-cell depth): an opaque donor's face
    // light is made in its surface layer, not by its E (a cell mean, which differs from
    // the rays' centre J there), so a steady face carries the rays' flux fy itself; a thin donor's light
    // is its E's (E = J steady), which keeps E determined where chi ~ 0
    // (mgj, merged lateral groups: per the group's mean J, FaceBracket)
    Real dl = fmax(mgj ? x.w(m,CLW_Z,k-dk,j-dj,i-di) : jl,
                   fmin(rmn*el, x.w(m,CLW_Y,k-dk,j-dj,i-di)));
    Real dr = fmax(mgj ? x.w(m,CLW_Z,k,j,i) : jr, fmin(rmn*er, x.w(m,CLW_Y,k,j,i)));
    // (TEST TRK_EQ: S held by the gas's T is part of that light: per J of an opaque cell a held
    // body's faces lost E/J - 1, 9 % of all they send at depth 2 a cell; a28ad916b344f0794)
    if ((x.bfq || seq) && !blw) {
      Real wl, wr, tg[4];
      HcTauW(x, n, m, k, j, i, wl, wr, tg);
      // (the blend on the ratio E_old / J, dl (el/dl)^q: scale-free, a thin cell's
      // change q ln(el/dl), not q (el - dl): where the moments' E exceeds the rays' J
      // by orders (a beam's edge in vacuum) a linear blend by q ~ 1e-10 still moved
      // dl by 1e-4 (idort_beams flux_err 6e-8 -> 3.7e-4))
      const Real ql = -expm1(-2.0*tg[0]), qr = -expm1(-2.0*tg[1]);
      if (el > 0.0 && dl > 0.0) dl *= exp(ql*log(el/dl));
      if (er > 0.0 && dr > 0.0) dr *= exp(qr*log(er/dr));
    }
    // Under ray_fvc the walk books each face's own light, its exit value, so a face's
    // flux over the donor's cell-mean J is not bounded by 1: a diagonal beam's edge cell
    // has its exit face lit and half its volume, F / (c J) = sqrt 2, and a cap at 1 raised
    // its E to F / c (idort_beams lum_top 1.10). The M-matrix needs only the upwind signs:
    // a cell's out-fluxes are its column's off-diagonals, the diagonal exceeds them. The
    // solver takes the uncapped g+- at the capped form's speed with the coarse correction
    // in E^k's shape (MgShape, USER 12-21). Without ray_fvc the rays' face sums are the
    // cells' own and g+- stays capped at 1
    Real gp = (x.ffv && !blw) ? hp/dl : fmin(hp/dl, 1.0);
    Real gm = (x.ffv && !blw) ? hm/dr : fmax(hm/dr, -1.0);
    if ((jl > 0.0 && hp > dl) || (jr > 0.0 && hm < -dr)) {   // (counted capped or not)
      ClampCount(x.ccnt, VET_CC_G);
    }
    if (sfl) {
      gp += fs.gl;
      gm -= fs.gr;
      if (!x.ffv || blw) {   // (the walk's own face light: no bound, as above)
        gp = fmin(gp, 1.0);
        gm = fmax(gm, -1.0);
      }
    }
    if (jl > 0.0) x.fc[n](m,CLF_HP,k,j,i) = gp;
    if (jr > 0.0) x.fc[n](m,CLF_HM,k,j,i) = gm;
    if (blw ? x.fina : x.fin) {   // face_in: less light into a thick cell; more: FaceSource
      const int f0 = FiSlot(x.cub);
      int sl = 2*n + 1, sr = 2*n;
      Real sg = 1.0;
      if (x.cub) {
        sl = CsSlot(x, n, m, k, j, i, k-dk, j-dj, i-di, false, sg);
        sr = CsSlot(x, n, m, k, j, i, k, j, i, false, sg);
      }
      const Real ql = fmin(x.cs(m,f0+sl,k-dk,j-dj,i-di), 0.0);
      const Real qr = fmin(x.cs(m,f0+sr,k,j,i), 0.0);
      if (jl > 0.0) x.fc[n](m,CLF_HP,k,j,i) = fmax(gp + ql, 0.0);
      if (jr > 0.0) x.fc[n](m,CLF_HM,k,j,i) = fmin(gm - qr, 0.0);
    }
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
  auto hc = ScratchView<DvceArray5D<Real>>("cln_thinh", nmb1 + 1, 1, cs.extent_int(2),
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
  par_for("cln_thinh", DevExeSpace(), 0, nmb1, ks - o3, ke + o3, js - o2, je + o2, is - 1,
          ie + 1, thinh);
  // (one exchange with the opacities; cubed sphere: always, seam ghost opacities from the
  // neighbour's cells: single-valued faces)
  GhostDefer(hc, 0, 1, 1, false);
  if (fop || pmy_pack->pmesh->use_cubed_sphere) {
    GhostFill(opac, 0, opac.extent_int(1), false);
  } else {
    GhostFlush();
  }
  // (a ghost across a 2:1 interface: the norm of the mean vectors, as a cell of that size
  // has, not the mean of the finer cells' norms)
  if (pmy_pack->pmesh->layered) {
    auto rl = pmy_pack->pmesh->play->Roles();
    par_for("cln_thinl", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (rl(2*m + s, 0) != 0) thinh(m, k, j, s ? ie + 1 : is - 1);
    });
  }

  const SolveArgs xf = MakeArgs();
  const FaceTabGrid gf{nmb1, ks, ke, js, je, is, ie};
  WithCase(xf, [&](auto c) {
    FaceCoefDir<0>(c.As(px), gf, x1f, mbc, hc, f0x1, c1lo, c1hi);
    if (xf.nf > 1) FaceCoefDir<1>(c.As(px), gf, x1f, mbc, hc, f0x2, c1lo, c1hi);
    if (xf.nf > 2) FaceCoefDir<2>(c.As(px), gf, x1f, mbc, hc, f0x3, c1lo, c1hi);
  });
  if (cln_fsf) LayerMatch(cln_fc1, CLF_W);   // (layers: the coarse cell's w, CellThinW)
  WithCase(xf, [&](auto c) {
    FaceTabDir<0>(c.As(px), gf);
    if (xf.nf > 1) FaceTabDir<1>(c.As(px), gf);
    if (xf.nf > 2) FaceTabDir<2>(c.As(px), gf);
  });
  // each cell's stress share g (CellStressShare, FaceCross) of its own faces' w, then
  // the ghosts' (a ghost's far faces are not built here); layers: the coarse cell's own
  // g on the fine side (constant ghosts)
  {
    WithCase(xf, [&](auto c) {GshareCells(c.As(px), gf);});
    const bool lc = cln_layc;
    cln_layc = true;
    GhostFill(cln_w, CLW_GS, 1, 0, 1);
    cln_layc = lc;
  }
}

//----------------------------------------------------------------------------------------
//! \fn DvceArray5D<Real> RadiationVet::KirchShare
//! \brief n, w of VetRhoShare (slots 0, 1) of every active cell, from the
//! stage's rho (a third slot holds ln rho and its ghosts): one number for the solver's
//! faces and the rays' segments, whatever direction they cross the cell in

DvceArray5D<Real> RadiationVet::KirchShare() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  static DvceArray5D<Real> *rs = nullptr;
  auto uh = FluidRef::Get(pmy_pack).u0;
  if (!rs) {
    rs = new DvceArray5D<Real>("cln_rsh", nmb1 + 1, 3, uh.extent_int(2), uh.extent_int(3),
                               uh.extent_int(4));
  }
  auto r = *rs;
  par_for("cln_rho", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    r(m,2,k,j,i) = log(uh(m,IDN,k,j,i));
  });
  GhostFill(r, 2, 1, true);
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  const int kph = KirchPhi();
  par_for("cln_rsh", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real n = 0.0, w = 0.0;
    for (int d = 0; d < nd; ++d) {
      const int di = (d == 0), dj = (d == 1), dk = (d == 2);
      const bool lo = !IsBoundaryFace(x, d, m, k, j, i);
      const bool hi = !IsBoundaryFace(x, d, m, k + dk, j + dj, i + di);
      Real a = lo ? r(m,2,k,j,i) - r(m,2,k-dk,j-dj,i-di) : 0.0;
      Real b = hi ? r(m,2,k+dk,j+dj,i+di) - r(m,2,k,j,i) : 0.0;
      if (d == 0 && x.geo) {   // (a stretched x1: per length, times the cell's width)
        const Real h = x.x1f(m,i+1) - x.x1f(m,i);
        if (lo) a *= h/(x.x1v(m,i) - x.x1v(m,i-1));
        if (hi) b *= h/(x.x1v(m,i+1) - x.x1v(m,i));
      }
      VetRhoShare(kph, lo ? a : b, hi ? b : a, n, w);
    }
    r(m,0,k,j,i) = n;
    r(m,1,k,j,i) = w;
  });
  return r;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::KirchFaces
//! \brief each inner face's optical depth between its two centres over t_L + t_R, chi
//! following T on the way (VetKirch), from the stage's opacities and T (StageOpacity)

void RadiationVet::KirchFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto op = opac;
  const int n3 = op.extent_int(2), n2 = op.extent_int(3), n1 = op.extent_int(4);
  if (cln_kd.extent_int(0) != nmb1 + 1) {
    cln_kd = DvceArray5D<Real>("cln_kd", nmb1 + 1, 3, n3, n2, n1);
  }
  auto c = ScratchView<DvceArray5D<Real>>("cln_kdc", nmb1 + 1, 5, n3, n2, n1);
  auto f = cln_kd;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto w = cln_w;
  auto iw_ = iw;
  const bool fb = cln_feedback;   // (held gas: the T that the rays take)
  const int otype = opacity_type;
  const VetOpacTab ot = otab;
  const Real kp = kappa_p, kev = kappa_e, kf = kappa_f, ks_ = kappa_s;
  const Real rref = opac_rho_ref, tref = opac_t_ref, aa = opac_a, bb = opac_b;
  const bool kph = KirchPhi(), thl = (std::getenv("TRK_TH") != nullptr);
  DvceArray5D<Real> rs;
  if (kph) rs = KirchShare();
  par_for("cln_kdc", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = uh(m,IDN,k,j,i), t = fb ? w(m,CLW_T,k,j,i) : iw_(m,VET_IW_TP,k,j,i);
    c(m,0,k,j,i) = log(fmax(op(m,VET_OP_T,k,j,i), 1.0e-300));
    c(m,1,k,j,i) = 4.0*log(fmax(t, 1.0e-300));
    c(m,4,k,j,i) = log(fmax(fb ? w(m,CLW_EK,k,j,i) : iw_(m,VET_IW_EN,k,j,i), 1.0e-300));
    c(m,2,k,j,i) = log(fmax(op(m,VET_OP_T,k,j,i), 1.0e-300)/d);
    c(m,3,k,j,i) = VetKapSlope(otype, ot, eos, d, t, kp, kev, kf, ks_, rref, tref, aa, bb);
    if (kph) c(m,3,k,j,i) = VetRhoSlope(c(m,3,k,j,i), rs(m,0,k,j,i), rs(m,1,k,j,i));
  });
  GhostFill(c, 0, 5, true);
  Kokkos::deep_copy(DevExeSpace(), f, 1.0);
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  for (int dir = 0; dir < 3; ++dir) {
    if (dir == 1 && !pmy_pack->pmesh->multi_d) continue;
    if (dir == 2 && !pmy_pack->pmesh->three_d) continue;
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for("cln_kd", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      if (IsBoundaryFace(x, dir, m, k, j, i)) {return;}
      const int kl = k - dk, jl = j - dj, il = i - di;
      Real wl, wr, tg[4], hw[2];
      HcTauW(x, dir, m, k, j, i, wl, wr, tg, hw);
      // (the ghosts' opacity is not filled yet: chi from c)
      if (thl) {
        f(m,dir,k,j,i) = VetKirchL(c(m,0,kl,jl,il), c(m,1,kl,jl,il), c(m,4,kl,jl,il),
                                   c(m,2,kl,jl,il), c(m,3,kl,jl,il), c(m,0,k,j,i),
                                   c(m,1,k,j,i), c(m,4,k,j,i), c(m,2,k,j,i), c(m,3,k,j,i),
                                   hw[0]*exp(c(m,0,kl,jl,il)), hw[1]*exp(c(m,0,k,j,i)));
        return;
      }
      f(m,dir,k,j,i) = VetKirch(c(m,0,kl,jl,il), c(m,1,kl,jl,il), c(m,2,kl,jl,il),
                                c(m,3,kl,jl,il), c(m,0,k,j,i), c(m,1,k,j,i),
                                c(m,2,k,j,i), c(m,3,k,j,i), hw[0]*exp(c(m,0,kl,jl,il)),
                                hw[1]*exp(c(m,0,k,j,i)));
    });
  }
  // (TEST: how many faces it moves, once a step)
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
    std::cout << "<rad_vet> TRK_KD cycle " << nc << " solver faces " << n0
              << " | depth off t_a + t_b by > 1 % " << n1p << " | > 10 % " << n10
              << " | ratio " << 1.0/li << " .. " << hi << std::endl;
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
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
  CsLateralStress(CLW_EK);
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  const FaceTabGrid g{nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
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
  // merged lateral groups (MlatSolve): a donor's E is its group's mean, so the lines' face
  // light is taken per the group's mean J (a member's own J puts F J_group/J_member
  // through the face: of first order in the light's change across the group)
  const bool mgj = x.mg && x.ffv;
  if (mgj) {
    SolveFor("cln_groupj", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      x.w(m,CLW_Z,k,j,i) = fmax(x.cs(m,CLN_JR,k,j,i), 0.0);
    });
    MlatMean(CLW_Z);
    GhostFill(cln_w, CLW_Z, 1);
  }
  const SolveArgs *px = DevArgs(x, 0);
  const FaceTabGrid g{nmb1, ks, ke, js, je, is, ie};
  SolveArgs xg = x;
  xg.feedback = cln_feedback;
  auto x3v = pmy_pack->pcoord->x3v;
  WithCase(xg, [&](auto c) {
    const auto *p = c.template As<5>(px);
    SbracketDir<0>(p, g, mgj, x3v);
    if (x.nf > 1) SbracketDir<1>(p, g, mgj, x3v);
    if (x.nf > 2) SbracketDir<2>(p, g, mgj, x3v);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceHold
//! \brief TRK_FF = 2, after a sweep and before the opacities are renewed: what the lines' sum
//! through each face is above the face law's flux at the depths the lines saw (FaceLight)

void RadiationVet::FaceHold() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (cln_ffd.extent_int(0) != nmb1 + 1) {
    cln_ffd = DvceArray5D<Real>("cln_ffd", nmb1 + 1, 3, cln_s.extent_int(2),
                                cln_s.extent_int(3), cln_s.extent_int(4));
  }
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  const FaceTabGrid g{nmb1, indcs.ks, indcs.ke, indcs.js, indcs.je, indcs.is, indcs.ie};
  auto x3v = pmy_pack->pcoord->x3v;
  auto d = cln_ffd;
  WithCase(x, [&](auto c) {
    const auto *p = c.template As<5>(px);
    FaceHoldDir<0>(p, g, x3v, d);
    if (x.nf > 1) FaceHoldDir<1>(p, g, x3v, d);
    if (x.nf > 2) FaceHoldDir<2>(p, g, x3v, d);
  });
  cln_ffhave = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ApplyOperator
//! \brief w(dst) = A w(src) over the active cells; src's exchange overlaps the inner
//! cells (the cross flux is the xdonor's, in the right-hand side)

void RadiationVet::ApplyOperator(const int src, const int dst) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  auto wa = (src < cln_w.ns) ? cln_w.s : cln_w.o;   // (src's array, CLW_NS)
  const int ws = (src < cln_w.ns) ? src : src - cln_w.ns;
  // (the 19-point stencil reads the first ghost layer only: an exchange of depth 1)
  GhostFill(wa, ws, 1, true, 1, 1);
  const std::function<void()> fin = [&]() {GhostFill(wa, ws, 1, true, 2);};
  // (the operator from its rows, PreconditionerSetup)
  auto w = cln_w;
  auto st = cln_st;
  const bool md = pmy_pack->pmesh->multi_d, td = pmy_pack->pmesh->three_d;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  const bool s7 = cln_st7;   // (7-point rows: the slots past 6 are zero, not read)
  auto f = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real a = 0.0;
#pragma unroll
    for (int s = 0; s < (s7 ? 7 : CLN_ST); ++s) {
      int dk, dj, di;
      StOff(s, dk, dj, di);
      if ((dj != 0 && !md) || (dk != 0 && !td) || (cub && dk*dk + dj*dj + di*di > 1)) {
        continue;   // (no such neighbour)
      }
      a += st(m,s,k-ks,j-js,i-is)*w(m,src,k+dk,j+dj,i+di);
    }
    w(m,dst,k,j,i) = a;
  };
  OverlapFor("cln_apply_st", pmy_pack, true, f, fin);
  LayerOperatorMatch(src, dst);
  MlatMean(dst);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerOperatorMatch
//! \brief layered mesh: a coarse cell at a layer interface takes, in w(dst) = A w(src),
//! the mean of the fine sub-faces' flux of w(src) through the interface in place of its
//! own (the operator's form of LayerMatch), so A moves E across the interface by one
//! flux per fine sub-face; no-op otherwise

void RadiationVet::LayerOperatorMatch(const int src, const int dst) {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb = pmy_pack->nmb_thispack;
  cln_lay = ScratchView<DvceArray5D<Real>>("cln_lay", nmb, 2,
                                            id.nx3 + 2*id.ng*pm->three_d,
                                            id.nx2 + 2*id.ng, id.nx1 + 2*id.ng + 1);
  SolveArgs x = MakeArgs();
  x.fwc = true;
  const SolveArgs *px = DevArgs(x, 0);
  auto lay = cln_lay;
  auto rl = pm->play->Roles();
  auto w = cln_w;
  par_for("cln_layf", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) == 0) return;
    const int i = s ? ie + 1 : is;
    const Real f = FaceFlux(*px, src, 0, m, k, j, i, false);
    lay(m,0,k,j,i) = f;
    lay(m,1,k,j,i) = f;
  });
  pm->play->FixFlux(cln_lay, 0, 1);   // the coarse faces: the fine sub-faces' mean
  const Real h = x.h;
  par_for("cln_layc", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) != 2) return;
    const int i = s ? ie : is, f = s ? ie + 1 : is;
    w(m,dst,k,j,i) += (s ? h : -h)*DivW(*px, 0, m, k, j, i, s)*
                      (lay(m,0,k,j,f) - lay(m,1,k,j,f));
  });
}

//----------------------------------------------------------------------------------------
//! \fn void PcCells
//! \brief PreconditionerSetup's cells: the operator's rows st (ApplyOperator) and the
//! preconditioner's, one pass over the face weights

template <typename SA>
static void PcCells(const SA *px, const FaceTabGrid &g, const DvceArray5D<Real> &st_,
                    const int nst) {
  auto st = st_;
  SolveFor<0, 3>("cln_pcsetup", g.nmb1, g.ks, g.ke, g.js, g.je, g.is, g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // (in device memory: no per-thread copy)
    {
      Real c[CLN_ST];
      StencilRow(x, m, k, j, i, c);
      for (int s = 0; s < nst; ++s) st(m,s,k-g.ks,j-g.js,i-g.is) = c[s];
    }
    Real al_p, ar_p, al_m, ar_m;
    // (the pass's face weights, CLF_QL: FaceWeights' x.fwc read, without its body)
    auto qw = [&](const int d, const int kf, const int jf, const int iff, Real &al,
                  Real &ar) {
      al = x.fc[d](m,CLF_QL,kf,jf,iff);
      ar = x.fc[d](m,CLF_QL+1,kf,jf,iff);
    };
    qw(0, k, j, i+1, al_p, ar_p);
    qw(0, k, j, i, al_m, ar_m);
    const Real qr = x.feedback ? x.w(m,CLW_RY,k,j,i) : 1.0;   // (1 - r)
    // (the work, RightHandSide; the books' source)
    const Real pd = x.w(m,CLW_PD,k,j,i) - BookSource(x, m, k, j, i);
    Real a0 = 1.0 + x.h*x.c*x.op(m,VET_OP_E,k,j,i)*qr + pd +
              x.h*InvDx(x, 0, m)*(al_p - ar_m);
    x.w(m,CLW_AM,k,j,i) = -x.h*InvDx(x, 0, m)*al_m;
    x.w(m,CLW_AP,k,j,i) = x.h*InvDx(x, 0, m)*ar_p;
    if (x.geo) {   // (A_f/V weights, DivW)
      const Real wp = DivW(x, 0, m, k, j, i, 1), wm = DivW(x, 0, m, k, j, i, 0);
      a0 = 1.0 + x.h*x.c*x.op(m,VET_OP_E,k,j,i)*qr + pd + x.h*(wp*al_p - wm*ar_m);
      x.w(m,CLW_AM,k,j,i) = -x.h*wm*al_m;
      x.w(m,CLW_AP,k,j,i) = x.h*wp*ar_p;
    }
    // (an open x1 face's second weight is the inner neighbour's, EndFace)
    const bool zl = EndFace(x, 0, m, k, j, i) > 0, zh = EndFace(x, 0, m, k, j, i+1) < 0;
    if (zl || zh) {
      Real &lo = x.w(m,CLW_AM,k,j,i), &hi = x.w(m,CLW_AP,k,j,i);
      const Real a = zl ? lo : 0.0, b = zh ? hi : 0.0;
      lo += b - a;
      hi += a - b;
    }
    if (x.multi_d) {
      qw(1, k, j+1, i, al_p, ar_p);
      qw(1, k, j, i, al_m, ar_m);
      a0 += x.geo ? x.h*(DivW(x, 1, m, k, j, i, 1)*al_p -
                         DivW(x, 1, m, k, j, i, 0)*ar_m)
                  : x.h*InvDx(x, 1, m)*(al_p - ar_m);
      const bool cv = x.geo;
      x.w(m,CLW_TM,k,j,i) = -x.h*al_m*(cv ? DivW(x, 1, m, k, j, i, 0) : InvDx(x, 1, m));
      x.w(m,CLW_TM+1,k,j,i) = x.h*ar_p*(cv ? DivW(x, 1, m, k, j, i, 1) : InvDx(x, 1, m));
    }
    if (x.three_d) {
      qw(2, k+1, j, i, al_p, ar_p);
      qw(2, k, j, i, al_m, ar_m);
      const bool cv = x.geo;
      a0 += cv ? x.h*(DivW(x, 2, m, k, j, i, 1)*al_p -
                      DivW(x, 2, m, k, j, i, 0)*ar_m)
               : x.h*InvDx(x, 2, m)*(al_p - ar_m);
      x.w(m,CLW_TM+2,k,j,i) = -x.h*al_m*(cv ? DivW(x, 2, m, k, j, i, 0) : InvDx(x, 2, m));
      x.w(m,CLW_TM+3,k,j,i) = x.h*ar_p*(cv ? DivW(x, 2, m, k, j, i, 1) : InvDx(x, 2, m));
    }
    x.w(m,CLW_A0,k,j,i) = a0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PreconditionerSetup
//! \brief preconditioner coefficients: the x1-line tridiagonal part of A plus the
//! diagonal of its x2, x3 parts (cross terms left to Krylov); for the mg also the x2, x3
//! couplings and the coarse levels.  Also the face weights and the operator rows

void RadiationVet::PreconditionerSetup() {
  const radvet::PhaseMark ph_mark("ph:mom_setup");
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto op = opac;
  // the face weights of the pass, once per face for ApplyOperator (x.fwc): RhsFaces left
  // them (cln_fwq), else here
  CLEAN_HIPX(const SolveArgs *pxw = DevArgs(x, 0);)
  const bool fwq = cln_fwq && x.xq >= 0;
  cln_fwq = false;
  // (layered mesh: a coarse interface face takes its fine sub-faces' mean, LayerMatch in
  // WriteBack, as the rows do; X's ghosts there carry X's slope, the rows' E_k's.  The
  // faces' source stays in CLF_QL + 2, CLF_SR: RealFacesDir)
  cln_phir = cln_phirk && fwq;
  for (int dir = 0; !fwq && dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    SolveFor<0, 3>("cln_fwc", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      CLEAN_HIPX(const SolveArgs &x = *pxw;)   // (in device memory: no per-thread copy)
      FaceWeights(x, dir, m, k, j, i, fc(m,CLF_QL,k,j,i), fc(m,CLF_QL+1,k,j,i));
      fc(m,CLF_QL+2,k,j,i) = (x.xq >= 0) ? 0.0 :   // (FaceCross)
          -(1.0 - fc(m,CLF_W,k,j,i))*HrDiffusion(x, dir, m, k, j, i);
    });
  }
  x.fwc = true;
  const SolveArgs *px = DevArgs(x, 0);
  auto st = cln_st;
  // (xq >= 0 off the cubed sphere: the rows' cross factor is 0, so the 7-point rows;
  // slots 7.. are not written and ApplyOperator does not read them)
  cln_st7 = x.xq >= 0 && !x.cub;
  const int nst = cln_st7 ? 7 : CLN_ST;
  if (cln_st.extent_int(1) < nst) {RadVetFatal("the operator's rows: 7 slots held");}
  const FaceTabGrid g{nmb1, ks, ke, js, je, is, ie};
  x.fwc = false;   // (the case alone: the rows read the stored weights)
  WithCase(x, [&](auto c) {PcCells(c.As(px), g, st, nst);});
  CoarseSetup();
}

//----------------------------------------------------------------------------------------
//! \fn MgLevel RadiationVet::GetMgLevel
//! \brief level l of the mg: 0 the mesh (cln_w), l > 0 cln_mg[l-1]; scalar
//! rows in cln_w's slot order (AM, A0, AP, scratch) on every level

MgLevel RadiationVet::GetMgLevel(const int l) {
  MgLevel lv;
  lv.lev = l;
  if (l == 0) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    lv.u = cln_w;
    lv.o[0] = indcs.is;
    lv.o[1] = indcs.js;
    lv.o[2] = indcs.ks;
    lv.n[0] = indcs.nx1;
    lv.n[1] = indcs.nx2;
    lv.n[2] = indcs.nx3;
    lv.a0 = CLW_A0;
  } else {
    lv.u = cln_mg[l-1];
    for (int d = 0; d < 3; ++d) {
      lv.o[d] = 0;
      lv.n[d] = cln_mgn[l-1][d];
    }
    lv.a0 = CLS_A0;
  }
  const int nb[3] = {pmy_pack->pmesh->mb_indcs.nx1, pmy_pack->pmesh->mb_indcs.nx2,
                     pmy_pack->pmesh->mb_indcs.nx3};
  for (int d = 0; d < 3; ++d) {   // (layout_tile; default the MeshBlock)
    lv.t[d] = cln_mgt[0] ? cln_mgt[d]*lv.n[d]/nb[d] : lv.n[d];
  }
  const int tm = (l == 0) ? CLW_TM : CLS_TM;
  lv.sm[0] = lv.a0 - 1;
  lv.sp[0] = lv.a0 + 1;
  for (int d = 1; d < 3; ++d) {
    lv.sm[d] = tm + 2*(d-1);
    lv.sp[d] = tm + 2*(d-1) + 1;
  }
  return lv;
}

//----------------------------------------------------------------------------------------
//! \fn Real MgShape
//! \brief P's entry of mesh cell (k,j,i) (level 0, f): E^k over the mean of E^k on the
//! cell's r[1] x r[2] (x2,x3) aggregate (E^k floored at e_floor), so that P carries a
//! coarse correction in the shape of the Newton iterate; 1 for a uniform E^k

KOKKOS_INLINE_FUNCTION
Real MgShape(const MgLevel &f, const int (&r)[3], const Real efl, const int m,
             const int k, const int j, const int i) {
  const int k0 = f.o[2] + (k - f.o[2])/r[2]*r[2], j0 = f.o[1] + (j - f.o[1])/r[1]*r[1];
  Real s = 0.0;
  for (int a2 = 0; a2 < r[2]; ++a2) {
    for (int a1 = 0; a1 < r[1]; ++a1) {
      s += fmax(fabs(f.u(m,CLW_EK,k0+a2,j0+a1,i)), efl);
    }
  }
  const Real e = fmax(fabs(f.u(m,CLW_EK,k,j,i)), efl);
  return (s > 0.0) ? e*(r[1]*r[2])/s : 1.0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CoarseSetup
//! \brief coarse rows of the mg, Galerkin R A P over 2 x 2 (x2,x3) aggregates at fixed
//! x1 within a MeshBlock (a tile), R the aggregate's sum; in-aggregate couplings go onto
//! the diagonal.  Curved meshes: the mesh rows weighted by cell volume.  P from the
//! first coarse level to the mesh takes the shape of the Newton iterate E^k within the
//! aggregate (MgShape: E^k over its aggregate mean), deeper levels constant: where E
//! varies by orders of magnitude across an aggregate (beam and shadow edges of thin
//! gas) a constant correction puts the dark cells' share into the lit ones; the light
//! the walk books past the donor's mean (g > 1) made that 2.3x the Krylov count

void RadiationVet::CoarseSetup() {
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int nlev = static_cast<int>(cln_mg.size()) + 1;
  const bool curv = pmy_pack->pmesh->use_spherical_polar ||
                    pmy_pack->pmesh->use_cubed_sphere;
  auto vol = pmy_pack->pcoord->volume;
  for (int lc = 1; lc < nlev; ++lc) {
    const MgLevel f = GetMgLevel(lc-1), c = GetMgLevel(lc);
    const int r[3] = {1, f.n[1]/c.n[1], f.n[2]/c.n[2]};
    const bool vw = (lc == 1) && curv;
    const bool sh = (lc == 1);   // (P of the mesh: E^k's shape, MgShape)
    const Real efl = e_floor;

    par_for("cls_galerkin", DevExeSpace(), 0, nmb1, 0, c.n[2]-1, 0, c.n[1]-1,
            0, c.n[0]-1,
    KOKKOS_LAMBDA(const int m, const int kc, const int jc, const int ic) {
      Real a0 = 0.0, am[3] = {0.0, 0.0, 0.0}, ap[3] = {0.0, 0.0, 0.0};
      for (int a2 = 0; a2 < r[2]; ++a2) {
        for (int a1 = 0; a1 < r[1]; ++a1) {
          const int k = f.o[2] + r[2]*kc + a2, j = f.o[1] + r[1]*jc + a1;
          const int i = f.o[0] + ic;
          const int a[3] = {0, a1, a2};
          const int pos[3] = {ic%f.t[0], (j - f.o[1])%f.t[1], (k - f.o[2])%f.t[2]};
          const Real v = vw ? vol(m,k,j,i) : 1.0;
          // (A P: each coefficient times P's entry of its column's cell; a neighbour
          // past the tile's edge: its coupling is not read, P 1)
          const Real p0 = sh ? MgShape(f, r, efl, m, k, j, i) : 1.0;
          a0 += v*f.u(m,f.a0,k,j,i)*p0;
          for (int d = 0; d < 3; ++d) {
            if (f.n[d] == 1) continue;
            const int dk = (d == 2), dj = (d == 1), di = (d == 0);
            const Real pl = (sh && pos[d] > 0) ?
                            MgShape(f, r, efl, m, k-dk, j-dj, i-di) : 1.0;
            const Real ph = (sh && pos[d] < f.t[d] - 1) ?
                            MgShape(f, r, efl, m, k+dk, j+dj, i+di) : 1.0;
            const Real lo = v*f.u(m,f.sm[d],k,j,i)*pl, hi = v*f.u(m,f.sp[d],k,j,i)*ph;
            if (a[d] > 0) {
              a0 += lo;
            } else {
              am[d] += lo;
            }
            if (a[d] < r[d] - 1) {
              a0 += hi;
            } else {
              ap[d] += hi;
            }
          }
        }
      }
      c.u(m,c.a0,kc,jc,ic) = a0;
      for (int d = 0; d < 3; ++d) {
        c.u(m,c.sm[d],kc,jc,ic) = am[d];
        c.u(m,c.sp[d],kc,jc,ic) = ap[d];
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LineSolve
//! \brief u(dst) = L^{-1} u(src), L the x1-line tridiagonal part, on the lines of colour
//! col = (j + k) mod 2 (-1: all), with the neighbours of colour != col and <= lim on the
//! RHS.  j, k counted from the nearer edge, so the sweep is
//! mirror-symmetric about the x2, x3 midplanes.  GPU: parallel cyclic reduction, one team
//! per line; host: Thomas

void RadiationVet::LineSolve(const MgLevel &lv, const int src, const int dst,
                             const int col, const int lim) {
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const MgLevel l = lv;
  const int is = l.o[0], ie = l.o[0] + l.n[0] - 1, cp = l.a0 + 2;
  auto w = l.u;
  const int n1 = l.t[1], n2 = l.t[2];   // (positions in the line's tile)
  const int t0 = l.t[0];   // (layout_tile_x1: the line's x1 segments, uncoupled)
  const int c0 = col;
  auto cl = KOKKOS_LAMBDA(int pj, int pk) {   // (the line's colour)
    pj %= n1;
    pk %= n2;
    return ((2*pj >= n1 ? n1 - 1 - pj : pj) + (2*pk >= n2 ? n2 - 1 - pk : pk)) % 2;
  };
  auto on = KOKKOS_LAMBDA(const int pj, const int pk) {   // (a neighbour on the rhs)
    const int c = cl(pj, pk);
    return c != c0 && c <= lim;
  };

  if (!std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>) {
    // (n2 the lines along x2; t2 the tile's along x3, as the host's Thomas)
    const int nx = l.n[0], n2 = l.n[1], n32 = l.n[2]*l.n[1], t2 = l.t[2];
    int nround = 0;
    while ((1 << nround) < nx) ++nround;
    // (one row per lane: a team of nx rounded to a warp, double-buffered in scratch, one
    // barrier per round; the rows' arithmetic is that of the host's PCR, so bitwise)
    int ts = std::min(1024, (nx + 31)/32*32);
    // (a colour: one team per line of that colour, from a list built once per level)
    int nt = (nmb1 + 1)*n32;
    DvceArray1D<int> ll;
    if (col >= 0) {
      const std::array<int, 7> key = {nt, n2, n1, l.t[2], 2, c0, l.o[1]};
      auto it = cln_pcrl.find(key);
      if (it == cln_pcrl.end()) {
        std::vector<int> h;
        for (int q = 0; q < nt; ++q) {
          const int pk = (q % n32)/n2;
          if (cl(q % n32 - pk*n2, pk) == c0) h.push_back(q);
        }
        DvceArray1D<int> d("cln_pcrl", h.size());
        auto hm = Kokkos::create_mirror_view(d);
        for (size_t q = 0; q < h.size(); ++q) hm(q) = h[q];
        Kokkos::deep_copy(d, hm);
        it = cln_pcrl.emplace(key, d).first;
      }
      ll = it->second;
      nt = ll.extent_int(0);
    }
    const bool lst = (col >= 0);
    // the factorization of this level's lines (SolveBiCGStab: cln_pcrf_on): made with the
    // first solve of the colour (fst), read by the rest (fac); its rows' arithmetic is
    // that of the full PCR below, so both are bitwise the full PCR
    const int64_t nall = static_cast<int64_t>(nmb1 + 1)*n32;
    const int nlev = static_cast<int>(cln_mg.size()) + 1;
    bool fst = false, fac = false;
    Real *fb = nullptr;
    if (cln_pcrf_on && col >= 0) {
      if (static_cast<int>(cln_pcrf_ok.size()) != 2*nlev) cln_pcrf_ok.assign(2*nlev, 0);
      // (each level's part at its offset: the levels below it first)
      const auto &id = pmy_pack->pmesh->mb_indcs;
      int64_t off = 0;
      for (int q = 0; q < l.lev; ++q) {
        off += (q == 0) ? PcrFactorReals(id.nx1, static_cast<int64_t>(nmb1 + 1)*id.nx3*
                                                 id.nx2) + 64
                        : PcrFactorReals(cln_mgn[q-1][0], static_cast<int64_t>(nmb1 + 1)*
                                         cln_mgn[q-1][2]*cln_mgn[q-1][1]) + 64;
      }
      // (5-D as the other carves: an arena move drops and re-carves them all)
      auto all = ScratchView<DvceArray5D<Real>>("cln_pcrf", PcrFactorNeed(), 1, 1, 1, 1);
      fb = all.data() + off;
      fac = cln_pcrf_ok[2*l.lev + col] != 0;
      fst = !fac;
      cln_pcrf_ok[2*l.lev + col] = 1;
    }
    const int64_t fpl = static_cast<int64_t>(nround)*nx;   // (one line's per round)
    // multipliers f, g of row q, round rd, line ln; the final diagonal
    auto fi = KOKKOS_LAMBDA(const int64_t ln, const int rd, const int q) {
      return (ln*nround + rd)*nx + q;
    };
    const int64_t gof = nall*fpl, bof = 2*nall*fpl;
    if (fac) {
      // the cached solve: the right-hand side's rounds only (r double-buffered)
      const size_t scr2 = ScrArray1D<Real>::shmem_size(2*nx);
      static std::map<std::pair<size_t, int>, int> tcap2;
      int ts2 = ts;
      for (;;) {
        auto pol = Kokkos::Experimental::require(
            Kokkos::TeamPolicy<DevExeSpace>(DevExeSpace(), nt, ts2),
            Kokkos::Experimental::WorkItemProperty::HintLightWeight);
        const int lv0 = TeamScratchLevel(scr2, 0, pol.team_size());
        pol.set_scratch_size(lv0, Kokkos::PerTeam(scr2));
        auto body = KOKKOS_LAMBDA(TeamMember_t tm) {
          ScrArray1D<Real> sr(tm.team_scratch(lv0), 2*nx);
          const int ln = lst ? ll(tm.league_rank()) : tm.league_rank();
          const int m = ln/n32;
          const int pk = (ln - m*n32)/n2, pj = ln - m*n32 - pk*n2;
          const int k = l.o[2] + pk, j = l.o[1] + pj;
          if (col >= 0 && cl(pj, pk) != c0) return;   // (team-uniform)
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            const int i = is + q;
            Real r = w(m,src,k,j,i);
            if (lim >= 0) {
              if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
              if (pj%n1 < n1 - 1 && on(pj+1, pk)) r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
              if (pk%t2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
              if (pk%t2 < t2 - 1 && on(pj, pk+1)) r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
            }
            sr(q) = r;
          });
          tm.team_barrier();
          int o = 0;
          for (int rd = 0, s = 1; rd < nround; ++rd, s *= 2) {
            const int d = nx - o;
            Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
              Real r = sr(o + q);
              if (q >= s) r += fb[fi(ln, rd, q)]*sr(o + q - s);
              if (q + s < nx) r += fb[gof + fi(ln, rd, q)]*sr(o + q + s);
              sr(d + q) = r;
            });
            tm.team_barrier();
            o = d;
          }
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            w(m,dst,k,j,is+q) = sr(o + q)/fb[bof + static_cast<int64_t>(ln)*nx + q];
          });
        };
        auto it = tcap2.find(std::make_pair(scr2, ts2));
        if (it == tcap2.end()) {
          it = tcap2.emplace(std::make_pair(scr2, ts2),
                             pol.team_size_max(body, Kokkos::ParallelForTag())).first;
        }
        if (ts2 > 32 && it->second < ts2) {
          ts2 = std::max(32, it->second/32*32);
          continue;
        }
        AthFor("cln_pcr2f", pol, body);
        break;
      }
      return;
    }
    const size_t scr = ScrArray1D<Real>::shmem_size(8*nx);
    // (the line of team r: m, j, k, and its rows loaded into the team's scratch sw)
    auto ld = KOKKOS_LAMBDA(const TeamMember_t &tm, const ScrArray1D<Real> &sw, int &m,
                            int &k, int &j) {
      const int q = lst ? ll(tm.league_rank()) : tm.league_rank();
      m = q/n32;
      const int pk = (q - m*n32)/n2, pj = q - m*n32 - pk*n2;
      k = l.o[2] + pk;
      j = l.o[1] + pj;
      if (col >= 0 && cl(pj, pk) != c0) return false;   // (team-uniform)
      Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
        const int i = is + q;
        Real r = w(m,src,k,j,i);
        if (lim >= 0) {
          if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
          if (pj%n1 < n1 - 1 && on(pj+1, pk)) r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
          if (pk%t2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
          if (pk%t2 < t2 - 1 && on(pj, pk+1)) r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
        }
        sw(q) = (q%t0 > 0) ? w(m,l.sm[0],k,j,i) : 0.0;
        sw(nx + q) = w(m,l.a0,k,j,i);
        sw(2*nx + q) = (q%t0 < t0 - 1) ? w(m,l.sp[0],k,j,i) : 0.0;
        sw(3*nx + q) = r;
      });
      tm.team_barrier();
      return true;
    };
    // (a team no larger than this kernel launches with: sm_80 cannot take 1024 here,
    // its registers; each row's arithmetic is the same at any team size)
    static std::map<std::pair<size_t, int>, int> tcap;
    // (light-weight launch: the body as a kernel argument, not in constant memory,
    // whose reuse makes the host wait for the previous such kernel at every launch)
    for (;;) {
      auto pol = Kokkos::Experimental::require(
          Kokkos::TeamPolicy<DevExeSpace>(DevExeSpace(), nt, ts),
          Kokkos::Experimental::WorkItemProperty::HintLightWeight);
      const int lv0 = TeamScratchLevel(scr, 0, pol.team_size());
      pol.set_scratch_size(lv0, Kokkos::PerTeam(scr));
      auto body = KOKKOS_LAMBDA(TeamMember_t tm) {
        ScrArray1D<Real> sw(tm.team_scratch(lv0), 8*nx);
        int m, k, j;
        if (!ld(tm, sw, m, k, j)) return;
        const int64_t ln = lst ? ll(tm.league_rank()) : tm.league_rank();
        int o = 0;
        for (int rd = 0, s = 1; rd < nround; ++rd, s *= 2) {
          const int d = 4*nx - o;
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            Real a = 0.0, b = sw(o + nx + q), c = 0.0, r = sw(o + 3*nx + q);
            if (q >= s) {
              const Real f = -sw(o + q)/sw(o + nx + q - s);
              a = f*sw(o + q - s);
              b += f*sw(o + 2*nx + q - s);
              r += f*sw(o + 3*nx + q - s);
              if (fst) fb[fi(ln, rd, q)] = f;
            }
            if (q + s < nx) {
              const Real g = -sw(o + 2*nx + q)/sw(o + nx + q + s);
              c = g*sw(o + 2*nx + q + s);
              b += g*sw(o + q + s);
              r += g*sw(o + 3*nx + q + s);
              if (fst) fb[gof + fi(ln, rd, q)] = g;
            }
            sw(d + q) = a;
            sw(d + nx + q) = b;
            sw(d + 2*nx + q) = c;
            sw(d + 3*nx + q) = r;
          });
          tm.team_barrier();
          o = d;
        }
        Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
          w(m,dst,k,j,is+q) = sw(o + 3*nx + q)/sw(o + nx + q);
          if (fst) fb[bof + static_cast<int64_t>(ln)*nx + q] = sw(o + nx + q);
        });
      };
      auto it = tcap.find(std::make_pair(scr, ts));
      if (it == tcap.end()) {
        it = tcap.emplace(std::make_pair(scr, ts),
                          pol.team_size_max(body, Kokkos::ParallelForTag())).first;
      }
      if (ts > 32 && it->second < ts) {
        ts = std::max(32, it->second/32*32);
        continue;
      }
#if defined(KOKKOS_ENABLE_CUDA)
      // (a team of <= 384: launch bounds of 3 teams per SM, <= 56 registers, where 61
      // left 2 (34 % occupancy); register allocation only: bitwise)
      if (ts <= 384) {
        auto pl = Kokkos::Experimental::require(
            Kokkos::TeamPolicy<DevExeSpace, Kokkos::LaunchBounds<384, 3>>(DevExeSpace(),
                                                                         nt, ts),
            Kokkos::Experimental::WorkItemProperty::HintLightWeight);
        pl.set_scratch_size(lv0, Kokkos::PerTeam(scr));
        AthFor("cln_pcr2", pl, body);
        break;
      }
#endif
      AthFor("cln_pcr2", pol, body);
      break;
    }
    return;
  }
  par_for("cln_thomas", DevExeSpace(), 0, nmb1, l.o[2], l.o[2]+l.n[2]-1,
          l.o[1], l.o[1]+l.n[1]-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int pj = j - l.o[1], pk = k - l.o[2];
    if (col >= 0 && cl(pj, pk) != c0) return;
    Real cprev = 0.0, dprev = 0.0;
    for (int i = is; i <= ie; ++i) {
      const Real am = ((i - is)%t0 > 0) ? w(m,l.sm[0],k,j,i) : 0.0;
      const Real ap = ((i - is)%t0 < t0 - 1) ? w(m,l.sp[0],k,j,i) : 0.0;
      Real r = w(m,src,k,j,i);
      if (lim >= 0) {
        if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
        if (pj%n1 < n1 - 1 && on(pj+1, pk)) r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
        if (pk%n2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
        if (pk%n2 < n2 - 1 && on(pj, pk+1)) r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
      }
      const Real den = w(m,l.a0,k,j,i) - am*cprev;
      cprev = ap/den;
      dprev = (r - am*dprev)/den;
      w(m,cp,k,j,i) = cprev;
      w(m,dst,k,j,i) = dprev;
    }
    for (int i = ie-1; i >= is; --i) {
      w(m,dst,k,j,i) -= w(m,cp,k,j,i)*w(m,dst,k,j,i+1);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VCycle
//! \brief u(dst) = M^{-1} u(src) on level l of the mg: z0 = red-black x1-line
//! sweep, r1 = R (r - A z0) (volume-weighted on curved meshes), z = z0 + P z1 with z1
//! from level l+1; the coarsest level only sweeps.  solver_sweep: &1 a second even
//! pass, &2 a post-sweep (odd, then even)

void RadiationVet::VCycle(const int l, const int src, const int dst) {
  const radvet::PhaseMark ph_mark("ph:mom_mg" + std::to_string(l));
  const MgLevel f = GetMgLevel(l);
  LineSolve(f, src, dst, 0, -1);
  LineSolve(f, src, dst, 1, 1);
  if (l == static_cast<int>(cln_mg.size())) return;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const MgLevel c = GetMgLevel(l+1);
  const int r[3] = {1, f.n[1]/c.n[1], f.n[2]/c.n[2]};
  const bool vw = (l == 0) && (pmy_pack->pmesh->use_spherical_polar ||
                                pmy_pack->pmesh->use_cubed_sphere);
  auto vol = pmy_pack->pcoord->volume;

  // (solver_mg_operator: the mesh's residual with the operator's own rows, but for a
  // layer interface's flux match.  The couplings below end at the tile's (MeshBlock's)
  // edges, so the last residuals sat there: m35 91 % of the worst cells within two
  // cells of an edge)
  const bool full = cln_mgop && l == 0;
  if (full) GhostFill(cln_w, dst, 1, 0, 1);
  auto st = cln_st;
  const int ns = cln_st7 ? 7 : CLN_ST;
  const bool md = pmy_pack->pmesh->multi_d, td = pmy_pack->pmesh->three_d;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  par_for("cls_restrict", DevExeSpace(), 0, nmb1, 0, c.n[2]-1, 0, c.n[1]-1, 0, c.n[0]-1,
  KOKKOS_LAMBDA(const int m, const int kc, const int jc, const int ic) {
    Real s = 0.0;
    for (int a2 = 0; a2 < r[2]; ++a2) {
      for (int a1 = 0; a1 < r[1]; ++a1) {
        const int k = f.o[2] + r[2]*kc + a2, j = f.o[1] + r[1]*jc + a1;
        const int i = f.o[0] + ic;
        Real y = 0.0;
        for (int q = 0; q < ns && full; ++q) {   // (as ApplyOperator)
          int dk, dj, di;
          StOff(q, dk, dj, di);
          if ((dj != 0 && !md) || (dk != 0 && !td) ||
              (cub && dk*dk + dj*dj + di*di > 1)) {continue;}
          y += st(m,q,k-f.o[2],j-f.o[1],ic)*f.u(m,dst,k+dk,j+dj,i+di);
        }
        const int pos[3] = {ic%f.t[0], (j - f.o[1])%f.t[1], (k - f.o[2])%f.t[2]};
        if (!full) y = f.u(m,f.a0,k,j,i)*f.u(m,dst,k,j,i);
        for (int d = 0; d < 3 && !full; ++d) {
          const int dk = (d == 2), dj = (d == 1), di = (d == 0);
          if (pos[d] > 0) y += f.u(m,f.sm[d],k,j,i)*f.u(m,dst,k-dk,j-dj,i-di);
          if (pos[d] < f.t[d] - 1) y += f.u(m,f.sp[d],k,j,i)*f.u(m,dst,k+dk,j+dj,i+di);
        }
        s += (vw ? vol(m,k,j,i) : 1.0)*(f.u(m,src,k,j,i) - y);
      }
    }
    c.u(m,CLS_B,kc,jc,ic) = s;
  });
  VCycle(l+1, CLS_B, CLS_X);
  const bool sh = (l == 0);   // (CoarseSetup's P: E^k's shape on the mesh)
  const Real efl = e_floor;
  par_for("cls_prolong", DevExeSpace(), 0, nmb1, f.o[2], f.o[2]+f.n[2]-1,
          f.o[1], f.o[1]+f.n[1]-1, f.o[0], f.o[0]+f.n[0]-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real p = sh ? MgShape(f, r, efl, m, k, j, i) : 1.0;
    f.u(m,dst,k,j,i) += p*c.u(m,CLS_X,(k - f.o[2])/r[2],(j - f.o[1])/r[1],i - f.o[0]);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Precondition
//! \brief w(dst) = M^{-1} w(src) (VCycle)

void RadiationVet::Precondition(const int src, const int dst) {
  VCycle(0, src, dst);
  MlatMean(dst);
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::SolveBiCGStab
//! \brief right-preconditioned BiCGStab for A X = B from the given X (cln_w); returns
//! the iteration count, negative if not converged

int RadiationVet::SolveBiCGStab() {
  const radvet::PhaseMark ph_mark("ph:mom_krylov");
  // the line solves' factorization: made anew in each linear solve, dropped at its end
  // (its memory is the arena's solver region, ray scratch outside the solve)
  struct PcrfScope {
    RadiationVet *p;
    explicit PcrfScope(RadiationVet *q) : p(q) {
      p->cln_pcrf_on = true;
      std::fill(p->cln_pcrf_ok.begin(), p->cln_pcrf_ok.end(), 0);
    }
    ~PcrfScope() {
      p->cln_pcrf_on = false;
      std::fill(p->cln_pcrf_ok.begin(), p->cln_pcrf_ok.end(), 0);
    }
  } pcrf_scope(this);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  WorkVec w = cln_w;
  const int nc = 1;
  // the budget, in the Newton passes (a single solve keeps solver_tol in its
  // own norm): the rows over their gross terms S (RightHandSide), W A X = W B with
  // W = 1/S, right-preconditioned by M^-1 W^-1, so that every norm below is the budget's
  // (cln_ewr -3: the closure pass, in that norm to 0.1 newton_conv_max)
  const bool bud = cln_bon && (cln_ewr > -1.5 || cln_ewr < -2.5);
  const int sx = CLW_X, sb = bud ? CLW_BW : CLW_B;
  const int sr = CLW_R, sr0 = CLW_R0;
  const int sp = CLW_P, sv = CLW_V;
  const int ss = CLW_S, sq = CLW_Q;
  const int sy = CLW_Y, sz = CLW_Z;

  // w(dst) = sa w(a) + sb w(b)
  auto axpby = [&](const int dst, const int a, const Real sa, const int b,
                   const Real sb_) {
    par_for("cln_axpby", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int c = 0; c < nc; ++c) {
        w(m,dst+c,k,j,i) = sa*w(m,a+c,k,j,i) + sb_*w(m,b+c,k,j,i);
      }
    });
  };
  // w(dst) = w(a) * w(s)^p
  auto scale = [&](const int dst, const int a, const int s, const Real p) {
    par_for("cln_scale", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,dst,k,j,i) = (p > 0.0) ? w(m,a,k,j,i)*w(m,s,k,j,i) : w(m,a,k,j,i)/w(m,s,k,j,i);
    });
  };
  auto apply = [&](const int src, const int dst) {
    ApplyOperator(src, dst);
    if (bud) scale(dst, dst, CLW_SE, -1.0);
  };
  auto precondition = [&](const int src, const int dst) {
    if (bud) {
      scale(CLW_PW, src, CLW_SE, 1.0);
      Precondition(CLW_PW, dst);
    } else {
      Precondition(src, dst);
    }
  };
  MlatMean(CLW_X);
  if (bud) scale(CLW_BW, CLW_B, CLW_SE, -1.0);
  auto dots = [&](const int n, const std::array<int, 4> ab) {
    return GlobalDots(w, nc, n, ab);
  };

  // (re)start from the true residual with r0 = r.  A breakdown (r0.r at rounding level,
  // r0.v or omega zero) restarts; a second one right after a restart fails.  Updates and
  // their dots share a pass (GlobalSums); four reductions per iteration.  Convergence of
  // the recursive residual is confirmed on the true one (<= 10 tol), else restart
  Real rho = 1.0, alpha = 1.0, omega = 1.0, rr = 0.0, r0r0 = 0.0, rho_new = 0.0, bb = 0.0;
  int it0 = 0;
  // max_i |r_i| of the vector a sum pass just formed, in the same
  // reduction (GlobalSumsMax); rmx of r, smx of s
  const bool mn = bud;
  Real rmx = 0.0, smx = 0.0;
  auto gr = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return fabs(w(m,sr,k,j,i));
  };
  auto gs = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return fabs(w(m,ss,k,j,i));
  };
  Real rcm = -1.0, scm = -1.0;   // (GlobalSumsMax's h: none formed)
  // (g, h: device lambdas made above; none may be defined inside this generic lambda)
  auto sums = [&](const char *nm, const int n, const auto &f, const auto &g,
                  const auto &h) {
    if (!mn) {
      const auto d = GlobalSums(pmy_pack, nm, n, f);
      return std::array<Real, 4>{d[0], d[1], 0.0, -1.0};
    }
    return GlobalSumsMax(pmy_pack, nm, n, f, g, h, false);
  };
  auto restart = [&](const int it, const bool force = false) {
    if (it == it0 + 1 && !force) return false;
    apply(sx, sr);
    const int n = (it < 0) ? 2 : 1;
    const auto d = sums("cln_dot_rst", n,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      for (int c = 0; c < nc; ++c) {   // (r = b - A x, r0 = r, p = v = 0)
        w(m,sr+c,k,j,i) = 1.0*w(m,sb+c,k,j,i) + -1.0*w(m,sr+c,k,j,i);
        w(m,sr0+c,k,j,i) = 1.0*w(m,sr+c,k,j,i) + 0.0*w(m,sr+c,k,j,i);
        w(m,sp+c,k,j,i) = 0.0*w(m,sr+c,k,j,i) + 0.0*w(m,sr+c,k,j,i);
        w(m,sv+c,k,j,i) = 0.0*w(m,sr+c,k,j,i) + 0.0*w(m,sr+c,k,j,i);
        s0 += w(m,sr+c,k,j,i)*w(m,sr+c,k,j,i);
        if (n > 1) s1 += w(m,sb+c,k,j,i)*w(m,sb+c,k,j,i);
      }
    }, gr, gr);
    rmx = d[2];
    rcm = d[3];
    rho = alpha = omega = 1.0;
    rr = r0r0 = rho_new = d[0];
    if (it < 0) bb = d[1];
    it0 = it;
    return true;
  };
  restart(-1);
  Real tol = cln_tol*fmax(std::sqrt(bb), 1.0e-300);
  // the budget's tests on max_i |r_i|, the norm of the pass's own test
  // (an L2 norm above sqrt(N) t has its max above t: not reduced)
  const Real sqn = std::sqrt(static_cast<Real>(pmy_pack->pmesh->nmb_total)*
                             (ie - is + 1)*(je - js + 1)*(ke - ks + 1));

  // Eisenstat-Walker forcing (choice 2, safeguarded) on |r0|, the Newton residual of the
  // pass in the budget's norm
  if (bud && cln_ewr < -2.5) {
    tol = 0.1*((cln_acc > 0.0) ? cln_acc : cln_bmax);
    // at least a factor 10 below the start, which a quiet surface leaves below 0.1
    // newton_conv_max (0 iterations, and a time error of 0)
    tol = fmin(tol, 0.1*fmax(rmx, cln_tol_nl));
  } else if (bud) {
    const Real r0 = mn ? rmx : std::sqrt(rr);
    Real eta = 0.1;
    if (cln_ewr > 0.0) {
      eta = 0.9*SQR(r0/cln_ewr);
      if (0.9*SQR(cln_eta) > 0.1) eta = fmax(eta, 0.9*SQR(cln_eta));
      eta = fmin(eta, 0.1);
    }
    cln_ewr = r0;
    cln_eta = eta;
    // (newton_acc: a pass that may be the last one to the accuracy itself.  The new state
    // takes the fluxes of X, so what is left of a row's residual goes into the cell's E)
    tol = (cln_acc > 0.0 && cln_last) ? 0.5*cln_acc : fmax(eta*r0, 0.1*cln_tolb);
  }
  // not with the budget: also
  // require max_i |r_i|/(a_i E_i) <= cnorm, a_i the diagonal, E_i the max of E^k and |X|
  // over the stencil (an M-matrix row's round-off bound, Oettli-Prager), since the |b|
  // test alone leaves faint regions unconverged.  If this stalls with the global test
  // met, it is at round-off: converged
  constexpr Real cnt = 1.0e-10;
  const Real efl = e_floor;
  auto conv = [&](const int s, const Real r2, const Real vm, const Real t,
                  const Real hm) {
    if (!(std::sqrt(r2) <= t) && !(mn && std::sqrt(r2) <= sqn*t && vm <= t)) {
      return false;
    }
    if (bud) return true;
    if (!bud) GhostFill(w, sx, 1, 0, 1);   // (X's ghosts: those of the last apply of X)
    Real a = 0.0;
    const int dj = pmy_pack->pmesh->multi_d, dk = pmy_pack->pmesh->three_d;
    // (a flat range; a max is order-independent)
    const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
    Kokkos::parallel_reduce("cln_cnorm", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx, Real &mx) {
      const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
      const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
      Real e = fmax(w(m,CLW_EK,k,j,i), efl);
      for (int o = -1; o <= 1; o += 2) {
        e = fmax(e, fmax(fabs(w(m,sx,k,j,i+o)), fabs(w(m,sx,k,j+o*dj,i))));
        e = fmax(e, fmax(fabs(w(m,sx,k+o*dk,j,i)), fabs(w(m,sx,k,j,i))));
      }
      mx = fmax(mx, fabs(w(m,s,k,j,i))/fmax(cnt*fabs(w(m,CLW_A0,k,j,i))*e, 1.0e-300));
    }, Kokkos::Max<Real>(a));
    return GlobalReduce(a, true) <= 1.0;
  };
  cln_rlin = rmx;
  if (conv(sr, rr, rmx, tol, rcm)) return 0;
  auto done = [&](const int it) {
    if (!restart(it, true)) return false;
    cln_rlin = rmx;
    return conv(sr, rr, rmx, ((cln_acc > 0.0 && cln_last) ? 2.0 : 10.0)*tol, rcm);
  };

  const Real eps = std::numeric_limits<Real>::epsilon();
  for (int it = 1; it <= cln_maxit; ++it) {
    if (!(fabs(rho_new) > eps*std::sqrt(r0r0*rr))) {
      if (restart(it)) continue;
      return -it;
    }
    const Real beta = (rho_new/rho)*(alpha/omega);
    rho = rho_new;
    par_for("cln_pupdate", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int c = 0; c < nc; ++c) {
        w(m,sp+c,k,j,i) = w(m,sr+c,k,j,i)
                          + beta*(w(m,sp+c,k,j,i) - omega*w(m,sv+c,k,j,i));
      }
    });
    precondition(sp, sy);
    apply(sy, sv);
    const Real r0v = dots(1, {sr0, sv, 0, 0})[0];
    if (!std::isfinite(r0v) || r0v == 0.0) {
      if (restart(it)) continue;
      return -it;
    }
    alpha = rho/r0v;
    const Real ma = -alpha;
    const auto ds = sums("cln_dot_s", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
      for (int c = 0; c < nc; ++c) {   // (s = r - alpha v)
        w(m,ss+c,k,j,i) = 1.0*w(m,sr+c,k,j,i) + ma*w(m,sv+c,k,j,i);
        s0 += w(m,ss+c,k,j,i)*w(m,ss+c,k,j,i);
      }
    }, gs, gs);
    const Real s2 = ds[0];
    smx = ds[2];
    scm = ds[3];
    if (conv(ss, s2, smx, tol, scm)) {
      axpby(sx, sx, 1.0, sy, alpha);
      if (done(it)) return it;
      continue;
    }
    precondition(ss, sz);
    apply(sz, sq);
    const auto d = dots(2, {sq, sq, sq, ss});
    omega = (d[0] > 0.0) ? d[1]/d[0] : 0.0;
    const Real al_ = alpha, om = omega;
    const auto e = sums("cln_dot_x", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      for (int c = 0; c < nc; ++c) {
        w(m,sx+c,k,j,i) += al_*w(m,sy+c,k,j,i) + om*w(m,sz+c,k,j,i);
        w(m,sr+c,k,j,i) = w(m,ss+c,k,j,i) - om*w(m,sq+c,k,j,i);
        s0 += w(m,sr+c,k,j,i)*w(m,sr+c,k,j,i);
        s1 += w(m,sr0+c,k,j,i)*w(m,sr+c,k,j,i);
      }
    }, gr, gr);
    rr = e[0];
    rho_new = e[1];
    rmx = e[2];
    rcm = e[3];
    if (conv(sr, rr, rmx, tol, rcm) && done(it)) return it;
    if (omega == 0.0 && !restart(it)) return -it;
  }
  cln_capr = {std::sqrt(rr), tol};   // (for the cap warning of PassSolve)
  return -cln_maxit;
}

}  // namespace radvet
