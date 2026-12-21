#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx.hpp
//! \brief rad_vet/ray_jiang_lean: Jiang's ray on today's sweep.  vgd_dir holds the 126 GLL
//! directions' LOCAL components (mu, mu_theta, mu_phi, w) in each cell's (e_r, e_theta,
//! e_phi) (ScLocSet); a reader's Cartesian n is its cell's (N); the foot reads the same
//! index d (a turned ray, typ 3: the mirror Mir(d), mu -> -mu, final after the inward
//! pass); the cell's curvature is Jiang's (2021) first-order upwind angular flux, taken
//! explicitly at the foot (the tables: rays/sc_jlx.cpp):
//!   I_foot' = (1 - Cc) I_d,foot + sc ds Gain(neighbours at the foot),
//!   C = Loss ds (path factor ir = Lr/ds, ChordLr), Cc = min(C, 1), sc = 1/C where C > 1.
//! One device helper shared by the plain-shell kernel (vet_foot_shell) and the general
//! kernel (sc_sph_sweep_body.inc), so both see the same arithmetic.

#include <cmath>

#include <Kokkos_Core.hpp>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_jlx_rec.hpp"

namespace radvet {

struct ScJlx {
  bool on = false;
  int wb = 0;
  ScJlxRec rec;                 // (ScJlxTables: amu, g, ow, up, oi)
  DvceArray1D<int> rg, mi;     // (d): its ring; its mirror (ring 15 - r, the same node)
  DvceArray2D<Real> dir;       // (vgd_dir: local mu, mt, mp, w)
  DvceArray4D<Real> tg;        // (vgd_trig (m, k - wb, j - wb, {st, ct, sp, cp}))
  // the mu map: cm(i, ring) the share of the ring's mu cell that the exact vacuum
  // map sends below the ring (into ring r + 1's psi cells, ow; the rings further down
  // folded into r + 1), replacing Jiang's a_mu Lr; < 0: no image (a turning ring), a_mu Lr
  bool mr = false;
  DvceArray2D<Real> cm;      // (rows lv ni + i: x1 level lv's shell i, ScLocMuTable's)
  int ni = 0, nl = 1;
  DvceArray1D<int> xf;       // (vgd_x1f: the block's level in bits 3..)
  // the map's image over several rings (a long chord: the shell's dr/r large, the ray
  // near its tangent): ring r's share sent below goes to rings r+1, r+2, r+3 (and beyond,
  // folded into r+3) by the exact map's shares hk(row, r, k-1), each read over its own
  // psi cells (oq, wq), not all of it to ring r+1
  static constexpr int kK = 3, kX = 8;
  DvceArray3D<Real> hk, wq;
  DvceArray3D<int> oq;

  // a reader's Cartesian direction at band cell (m, k, j)
  KOKKOS_INLINE_FUNCTION
  void N(const int m, const int k, const int j, const int d, Real &nx, Real &ny,
         Real &nz) const {
    ScLocCart(dir(d,0), dir(d,1), dir(d,2), tg(m,k-wb,j-wb,0), tg(m,k-wb,j-wb,1),
              tg(m,k-wb,j-wb,2), tg(m,k-wb,j-wb,3), nx, ny, nz);
  }
  KOKKOS_INLINE_FUNCTION bool In(const int d) const {return dir(d,0) < 0.0;}
  KOKKOS_INLINE_FUNCTION int Mir(const int d) const {return mi(d);}

  // int ds/r over the straight chord from the foot (radius rf, the line's mu there muf)
  // to the cell (r, mu), without the radial ray's cancellation
  KOKKOS_INLINE_FUNCTION
  static Real ChordLr(const Real r, const Real mu, const Real rf, const Real muf) {
    return (mu < 0.0) ? log((rf - rf*muf)/(r - r*mu)) : log((r + r*mu)/(rf + rf*muf));
  }

  // the foot's mix factors of reader d: path factor ir (Lr/ds), cot theta of the reader's
  // cell, chord ds, trn (typ 3: no mu term, mirrors read)
  KOKKOS_INLINE_FUNCTION
  void Mix(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
           Real &Cc, Real &sc, const int i = -1, const int m = 0) const {
    const Real Cm = Cmu(d, i, m, trn);
    const Real Cx = (Cm >= 0.0) ? (Cm + rec.Loss(d, rg(d), ir, cot, false)*ds)
                                : rec.Loss(d, rg(d), ir, cot, !trn)*ds;
    Cc = fmin(Cx, 1.0);
    sc = (Cx > 1.0) ? 1.0/Cx : 1.0;
  }
  // the full sphere (ScSweepPol's general kernel): Mix, and where it clamps (C > 1: the axis rows, |cot theta| ~
  // 2/dtheta, the psi rate far above one cell a chord) the mu and psi parts capped apart,
  // mu first, so the psi exchange (no net change in a psi-flat field) does not dilute the
  // mu transfer: Cc = sm Cmu + sc Cpsi <= 1, At<LB, true>'s gain sm cmu Ibar + sc psi
  // gain.  Unclamped: sm = sc = 1, Mix's numbers
  KOKKOS_INLINE_FUNCTION
  void MixP(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
            Real &Cc, Real &sc, Real &sm, const int i = -1, const int m = 0) const {
    Mix(d, ir, cot, ds, trn, Cc, sc, i, m);
    sm = sc;
    if (!(sc < 1.0)) {return;}
    const Real Cm = Cmu(d, i, m, trn);
    const Real cu = trn ? 0.0 : ((Cm >= 0.0) ? Cm : rec.amu(rg(d))*ir*ds);
    const Real cp = rec.g(ScJlxRec::S(cot),d)*fabs(cot)*ir*ds;
    const Real cu1 = fmin(cu, 1.0), cp1 = fmin(cp, 1.0 - cu1);
    Cc = cu1 + cp1;
    sm = (cu > 0.0) ? cu1/cu : 1.0;
    sc = (cp > 0.0) ? cp1/cp : 1.0;
  }
  // (the exact map's share, or -1: Jiang's rate)
  KOKKOS_INLINE_FUNCTION
  Real Cmu(const int d, const int i, const int m, const bool trn) const {
    if (!(mr && !trn && i >= 0)) {return -1.0;}
    return cm(((nl > 1) ? (xf(m) >> 3)*ni : 0) + i, rg(d));
  }

  // the mixed foot light at one place from that place's values fq(q) (q: the index read,
  // the mirror already taken for a turned ray): (1 - Cc) I_d + sc ds Gain
  // (LB: ray_jiang_lean_limb compiled in; a separate instantiation, so the lean
  // kernels without the key hold none of it)
  // (PO: MixP's mu scale sm, ScSweepPol's general kernel only)
  template <bool LB = false, bool PO = false, class FQ>
  KOKKOS_INLINE_FUNCTION
  Real At(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
          const Real Cc, const Real sc, const FQ &fq, const int i = -1,
          const int m = 0, const Real sm = 1.0) const {
    const int dr = trn ? mi(d) : d;
    return (1.0 - Cc)*fq(dr) + G<LB, PO>(d, ir, cot, ds, trn, sc, fq, i, m, Cc, sm);
  }
  // At's gain part alone: sc (cmu Ibar + ds psi gain) from fq, one loop for either mu
  // rule: cmu = Cm (the map's share) or Jiang's ds a_mu Lr/ds; a
  // turned ray: no mu part, its psi neighbour's mirror
  template <bool LB = false, bool PO = false, class FQ>
  KOKKOS_INLINE_FUNCTION
  Real G(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
         const Real sc, const FQ &fq, const int i = -1, const int m = 0,
         const Real Cc = 1.0, const Real sm = 1.0) const {
    const Real Cm = Cmu(d, i, m, trn);
    const Real cmu = trn ? 0.0 : ((Cm >= 0.0) ? Cm : ds*rec.amu(rg(d))*ir);
    Real ib = 0.0;
    // (the image's further rings: hk's share beyond r+1, 0 where the image stays in r+1;
    // then the r+1 read alone, as before, bit for bit)
    const int rw = (mr && !trn && i >= 0 && Cm > 0.0) ?
                   ((nl > 1) ? (xf(m) >> 3)*ni : 0) + i : -1;
    const int rr0 = rg(d);
    const Real h2 = (rw >= 0) ? hk(rw,rr0,1) + hk(rw,rr0,2) : 0.0;
    for (int e = 0; !trn && e < 4; ++e) {
      const int q = rec.oi(d,e);
      if (q < 0) {break;}
      ib += rec.ow(d,e)*fq(q);
    }
    [[maybe_unused]] const Real ib0 = ib;   // (ray_jiang_lean_turn_jr: the ring r+1 read alone)
    if (h2 > 0.0) {
      Real hs = hk(rw,rr0,0), ia = hs*ib;
      for (int k = 1; k < kK; ++k) {
        const Real hq = hk(rw,rr0,k);
        if (!(hq > 0.0)) {continue;}
        Real ik = 0.0;
        for (int x = 0; x < kX; ++x) {
          const int q = oq(d,k,x);
          if (q < 0) {break;}
          ik += wq(d,k,x)*fq(q);
        }
        ia += hq*ik;
        hs += hq;
      }
      ib = ia/hs;
    }
    const int s = ScJlxRec::S(cot), u = rec.up(s,d);
    const Real ip = (u >= 0) ? fq(trn ? mi(u) : u) : 0.0;
    // (ray_jiang_lean_limb: the limb ring's parts as two levels; the own part's change
    // enters with At's weight 1 - Cc)
    if constexpr (LB) {
    // (ray_jiang_lean_limb: the ring cut by the core's limb at the foot as two levels,
    // the ring cut by the turning mu its turned share from the mirror; built-once
    // weights lt, a few loads per reader)
    const int rr = rg(d);
    const int row = (lk && Cm >= 0.0 && i >= 1 && rr <= 7) ?
                    ((nl > 1) ? (xf(m) >> 3)*ni : 0) + i : -1;
    if (row >= 0 && lt(row,rr,4) > 0.0) {   // (one load: the reader's flag)
      const Real ft = lt(row,rr,0), wo = lt(row,rr,1), f1 = lt(row,rr,2);
      {
        const Real ik = fq(d);
        Real own = ik, low = ib;
        if (wo >= 0.0) {   // (ring rr straddles: its bottom part)
          const Real id = fmin(ib, ik);
          own = id + (ik - id)*wo;
        }
        if (f1 >= 0.0) {   // (ring rr+1 straddles: its top slice, lit as ring rr)
          Real il = ik, id = (ib - f1*il)/(1.0 - f1);
          if (id < 0.0) {il = ib/f1; id = 0.0;}
          if (il < ib) {il = ib; id = ib;}
          const Real pl = lt(row,rr,3);
          low = pl*il + (1.0 - pl)*id;
        }
        Real g0;
        if constexpr (PO) {
          // (where MixP clamps: the psi neighbour's own part changes as this one's, the
          // psi exchange keeps the own-part change, weight 1 - sm Cmu, so the axis rows'
          // clamp loses none; unclamped: the wedge's arithmetic)
          const Real cps = (sc < 1.0) ? sc*(ds*(rec.g(s,d)*fabs(cot))*ir) : 0.0;
          g0 = sm*(cmu*low) + sc*(ds*(rec.g(s,d)*fabs(cot)*ip)*ir) +
               (1.0 - Cc + cps)*(own - ik);
        } else {
          g0 = sc*(cmu*low + ds*(rec.g(s,d)*fabs(cot)*ip)*ir) + (1.0 - Cc)*(own - ik);
        }
        if (!(ft > 0.0)) {return g0;}
        Real at = (1.0 - Cc)*ik + g0;
        if (tj) {
          // (ray_jiang_lean_turn_jr, TEST: the straddling ring's part above mu_t by
          // Jiang's a_mu rate, as with the turn off (its whole C from rec.Loss with the
          // mu term, the r+1 read ib0, no map image, no limb parts); the turned share
          // below stays the mirror's.  No new reads: ib0 and ip are read above)
          const Real CJ = rec.Loss(d, rr, ir, cot, true)*ds;
          const Real CcJ = fmin(CJ, 1.0), scJ = (CJ > 1.0) ? 1.0/CJ : 1.0;
          at = (1.0 - CcJ)*ik +
               scJ*(ds*rec.amu(rr)*ir*ib0 + ds*(rec.g(s,d)*fabs(cot)*ip)*ir);
        }
        // (ray_jiang_lean_turn_own: the turned share from the reader cell's own mirror,
        // fq(kOwn + q): that line turned inside the reader's shell and never reached the
        // foot's; its light is its inward branch at this radius, final after the inward
        // pass, exact in vacuum by symmetry.  Off: the mirror at the foot)
        const Real im = to ? fq(kOwn + mi(d)) : fq(mi(d));
        return (1.0 - ft)*at + ft*im - (1.0 - Cc)*ik;
      }
    }
    }
    if constexpr (PO) {
      return sm*(cmu*ib) + sc*(ds*(rec.g(s,d)*fabs(cot)*ip)*ir);
    } else {
      return sc*(cmu*ib + ds*(rec.g(s,d)*fabs(cot)*ip)*ir);
    }
  }
  // ray_jiang_lean_limb (bit 8): the rings' mu cell edges (the first shell's split, the
  // marks); lt(row, r, 0..3) its built-once profile per Cm row and outward ring
  // (ScLocMuTable: ft, wo, f1, pl)
  bool lb = false;   // (limb: the core's limb edge, the first shell's split)
  bool tu = false;   // (ray_jiang_lean_turn: the turned share from the mirror)
  bool lk = false;   // (either: the table lt exists)
  // ray_jiang_lean_turn_own (TEST key): the turned share's mirror read at the reader's
  // own cell, index kOwn + q to G's reader fq (every lean fq maps it to the own cell)
  bool to = false;
  // ray_jiang_lean_turn_jr (TEST key): the turning ring's part above mu_t by Jiang's
  // rate instead of the map row (bit 32768 of vgd_jlx_mu)
  bool tj = false;
  static constexpr int kOwn = 1 << 20;
  Kokkos::Array<Real, 17> eg;
  DvceArray3D<Real> lt;

  // the periodic theta wedge [ta, tb) (lean needs periodic theta): a back chord that leaves
  // it continues in the image with the same (r, theta, phi) components (a periodic seam
  // in the local frame, the geo tests' reference theta_wrap); r along the line is the same
  // (the radial component is kept), so only the foot's angles move
  Real ta = 0.0, tb = 0.0;
  bool tw = false;
  // the back chord from X (Cartesian) along -n over ds: its foot F; where it crosses a
  // theta wall first, the image line's foot, and sh the period to add to its theta so that
  // the band's rows (beyond the wall: the periodic image) continue linearly.  false: no wrap.
  // cot (when given, wrapped): the reader's cot theta in, the chord's mean cot theta out
  // (the psi part of Jiang's angular term turns the direction at the rate cot theta of
  // where the line runs: beyond the crossing that is the image side, the other wall's
  // sign; the reader's own cot over the whole chord over-turned the image part)
  KOKKOS_INLINE_FUNCTION
  bool Wrap(const Real x0, const Real y0, const Real z0, const Real nx, const Real ny,
            const Real nz, const Real ds, Real &fx, Real &fy, Real &fz, Real &sh,
            Real *cot = nullptr) const {
    sh = 0.0;
    if (!tw) {return false;}
    const Real rf = sqrt(fx*fx + fy*fy + fz*fz);
    const Real tf = acos(fmin(fmax(fz/rf, -1.0), 1.0));
    const Real xn = x0*nx + y0*ny + z0*nz, r2 = x0*x0 + y0*y0 + z0*z0;
    // (the chord can leave the wedge and come back within ds: theta along a line has one
    // extremum.  Decided on the roots, not on the foot's theta, wherever the foot lies
    // within the chord's angular reach ds / r_min of a wall)
    // (the segment's nearest point to the centre: the line's closest approach at s = X.n
    // if inside the segment, else an end)
    const Real rho = (xn > 0.0 && xn < ds) ? sqrt(fmax(r2 - xn*xn, 0.0))
                                           : fmin(sqrt(r2), rf);
    const Real reach = ds/fmax(rho, 1.0e-300);
    if (tf >= ta + reach && tf < tb - reach) {return false;}
    Real sw = -1.0;
    bool lo = false;
    for (int w = 0; w < 2; ++w) {   // (the first crossing of either wall's cone)
      const Real tw0 = (w == 0) ? ta : tb, cw = cos(tw0), c2 = cw*cw;
      // (z0 - s nz)^2 = c^2 |X - s n|^2 on the nappe sign(z) = sign(c)
      const Real qa = nz*nz - c2, qb = 2.0*(c2*xn - z0*nz), qc = z0*z0 - c2*r2;
      auto tryt = [&](const Real t) {
        if (!(t > 0.0) || t > ds) {return;}
        if (fabs(cw) > 1.0e-12 && (z0 - t*nz)*cw < 0.0) {return;}
        if (sw < 0.0 || t < sw) {sw = t; lo = (w == 0);}
      };
      if (fabs(qa) > 1.0e-14) {
        const Real dsc = qb*qb - 4.0*qa*qc;
        if (dsc >= 0.0) {
          const Real sq = sqrt(dsc), qq = -0.5*(qb + ((qb < 0.0) ? -sq : sq));
          tryt(qq/qa);
          if (qq != 0.0) {tryt(qc/qq);}
        }
      } else if (qb != 0.0) {
        tryt(-qc/qb);
      }
    }
    const Real tw0 = lo ? ta : tb;
    if (sw < 0.0) {return false;}
    const Real px = x0 - sw*nx, py = y0 - sw*ny, pz = z0 - sw*nz;
    const Real rw = sqrt(px*px + py*py + pz*pz), ph = atan2(py, px);
    const Real sp = sin(ph), cp = cos(ph);
    const Real st = sin(tw0), ct = cos(tw0);
    // (the components along e_r, e_theta, e_phi at the crossing)
    const Real ur = nx*st*cp + ny*st*sp + nz*ct, ut = nx*ct*cp + ny*ct*sp - nz*st;
    const Real up = -nx*sp + ny*cp;
    sh = lo ? (ta - tb) : (tb - ta);
    const Real t1 = tw0 - sh, s1 = sin(t1), c1 = cos(t1);
    const Real mx = ur*s1*cp + ut*c1*cp - up*sp, my = ur*s1*sp + ut*c1*sp + up*cp;
    const Real mz = ur*c1 - ut*s1;
    const Real rest = ds - sw;
    fx = rw*s1*cp - rest*mx;
    fy = rw*s1*sp - rest*my;
    fz = rw*c1 - rest*mz;
    if (cot != nullptr && ds > 0.0) {
      // (the image part's cot at its midpoint, the reader's part's: the reader's own)
      const Real hx = rw*s1*cp - 0.5*rest*mx, hy = rw*s1*sp - 0.5*rest*my;
      const Real hz = rw*c1 - 0.5*rest*mz;
      const Real ci = hz/fmax(sqrt(hx*hx + hy*hy), 1.0e-300);
      *cot = (sw*(*cot) + rest*ci)/ds;
    }
    return true;
  }
};

class RadiationVet;
// the helper of a run with ray_jiang_lean (off without it); makes ScJlxTables once
// (rays/sc_jlx.cpp)
ScJlx ScJlxMake(RadiationVet *pr, const Real ta, const Real tb);   // (ta, tb: x2min, x2max)

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
