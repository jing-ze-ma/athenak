#ifndef RAD_VET_SOLVE_RAD_VET_FLUX_ROWS_HPP_
#define RAD_VET_SOLVE_RAD_VET_FLUX_ROWS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux_rows.hpp
//! \brief the kernels of a given E's fluxes: the cell F rows (HrRow) and the faces'
//! launchers.  They compile in files of their own beside each other (nvcc takes one
//! thread a file): rad_vet_flux_rows.cpp, rad_vet_flux_faces.cpp

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void HrPiFacesDir
//! \brief HrCellFlux's face momentum fluxes (sph and the slab): the
//! three HrPi of each face normal to n into pq, n a template argument (one face body per
//! kernel, as RhsFacesDir); the same operations in the same order

struct HrFaceGrid {int nmb1, is, js, ks, n1, n2, n3;};

template <int n, typename SA>
void HrPiFacesDir(const SA *px, const int e, const DvceArray5D<Real> &pq,
                  const HrFaceGrid &g);

//----------------------------------------------------------------------------------------
//! \fn void HrFluxX1Faces
//! \brief x.bkff: the energy flux of E = work vector e
//! through each x1 face of a cell with a thin share (CellThinW), once for its two cells,
//! into slot fx of pq: HrRow's target of the radial F.  The other faces are not written

template <typename SA>
void HrFluxX1Faces(const SA *px, const int e, const DvceArray5D<Real> &pq,
                   const int fx, const HrFaceGrid &g);

//----------------------------------------------------------------------------------------
//! \fn bool MeanOfFaces
//! \brief true where the thin share's F along c is the mean of the cell's two faces'
//! energy fluxes and not c E g of a lagged g: a reflecting face along c (rl, rh: that
//! side gives 0, FaceSource's F = 0), every geometry (sp, the slab, the cubed sphere's
//! radial axis).  A cell at an open x1 end likewise, where no x.bkff takes the
//! mean in every cell (a slab): its outward half range is that of the light out through
//! the face (EndOut), H+ at the face beside H- at the centre, too little by .3 of its
//! depth

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool MeanOfFaces(const SA &x, const int c, const int m, const int k, const int j,
                 const int i, bool &rl, bool &rh) {
  rl = rh = false;
  if (x.loc != 0) return false;
  const bool end = !x.bkff && c == 0 && (i == x.is || i == x.ie);
  if (!(x.rfl || end) || c >= x.nf) return false;
  const int p = c ? (c == 1 ? j : k) : i;
  rl = p == (c ? (c == 1 ? x.js : x.ks) : x.is) && FaceBc(x, m, 2*c) == VET_IBC_REFLECT;
  rh = p == (c ? (c == 1 ? x.je : x.ke) : x.ie) &&
       FaceBc(x, m, 2*c + 1) == VET_IBC_REFLECT;
  const int p0 = end ? FaceBc(x, m, 0) : VET_IBC_PERIODIC;
  const int p1 = end ? FaceBc(x, m, 1) : VET_IBC_PERIODIC;
  const bool ol = i == x.is && p0 != VET_IBC_PERIODIC && IsOpenFace(x, m, 0);
  const bool oh = i == x.ie && p1 != VET_IBC_PERIODIC && IsOpenFace(x, m, 1);
  return rl || rh || ol || oh;
}

//----------------------------------------------------------------------------------------
//! \fn Real ThinBlend
//! \brief a cell row's F with the thin share w of the rays' own flux T = tg: the
//! telegraph row's f1 at w = 0, T exactly at w = 1.  dd = q + chi_T/c.  The whole row,
//! its drag too, and a pull to T at the light's crossing rate sw = sx/(1 - w):
//! F (dd + w sw) = dd f1 + w sw T, so the momentum it adds, w sw (T - F), has no opacity
//! in it: with the drag in the pull, chi_T/c (T - F) grew with the cell's optical depth
//! (cells 1e3 deep below clear gas, w .01: 3 % of L/c).  sw is continuous into w = 1's
//! F = T: a jump there loses the sdirk2 order where w reaches 1.  One quotient (times
//! 1 - w), not f1 + dF: f1 = (q F^n - div Pi + a E)/dd is huge where w = 1 makes it
//! irrelevant (a dark cell: div Pi 1e8 x T), and f1 + (T - f1) kept its round-off,
//! eps |f1|, which depends on the layout of the MeshBlocks

KOKKOS_INLINE_FUNCTION
Real ThinBlend(const Real w, const Real sx, const Real dd, const Real f1,
               const Real tg) {
  if (!(w < 1.0)) return tg;
  if (!(w > 0.0)) return f1;
  return ((1.0 - w)*dd*f1 + w*sx*tg)/((1.0 - w)*dd + w*sx);
}

//----------------------------------------------------------------------------------------
//! \struct HrRow
//! \brief HrCellFlux's rows: the cell F of cell t of the pack, ps, pa the sums of the
//! radial momentum the thin share adds, pz of the L_z it takes off the rows (R V dd dF).
//! SA: SolveArgs, or CaseArgs' one case

template <typename SA>
struct HrRow {
  SA x;
  int e, is, js, ks, n1, n2, n3;
  Real q, h;
  bool stg, slopes;
  DvceArray5D<Real> u0_, inc, kk, pf, pq;   // (pf, pq: the faces' momentum fluxes)
  int fx = 0;    // (pq's slot of the x1 faces' energy flux, HrFluxX1Faces)

  // the thin share's target along c at a wall or an open end (MeanOfFaces)
  KOKKOS_INLINE_FUNCTION
  bool WallTarget(const int c, const int m, const int k, const int j, const int i,
                  Real &tg) const {
    bool rl, rh;
    if (!MeanOfFaces(x, c, m, k, j, i, rl, rh)) return false;
    tg = 0.5*(rl ? 0.0 : FaceFlux(x, e, c, m, k, j, i, true)) + 0.5*(rh ? 0.0 :
         FaceFlux(x, e, c, m, k + (c == 2), j + (c == 1), i + (c == 0), true));
    return true;
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int t) const {
    Real ps = 0.0, pa = 0.0, pz = 0.0;
    (*this)(t, ps, pa, pz);
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int t, Real &ps, Real &pa, Real &pz) const {
    const bool lay = x.lay;   // (as HrCellFlux's)
    const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
    const int m = t/(n1*n2*n3);
    // (F^n: u0's, the stage's old vector; cs: Cartesian from the frame of y)
    Real fn[3];
    for (int c = 0; c < 3; ++c) {
      fn[c] = u0_(m,VET_F1+c,k,j,i) + (stg ? inc(m,VET_T2_F1+c,k,j,i) : 0.0);
    }
    ToHydroFrame(x, m, k, j, i, fn, true);
    // (the thin share, 0 < w < 1, pulls F to T at the cell's light crossing, sx = 1/(c dl)
    // of all its faces (CellThinW), beside the whole row (ThinBlend), sw = sx/(1 - w):
    //  F (q + chi_T/c + w sw) = q F^n + ae - div Pi + w sw T,
    // T = c E g: a static state's F at any dt (WB); w = 1: F = T.  ae: chi_T a E/c and
    // the beta term)
    const Real ct0 = x.op(m,VET_OP_T,k,j,i)/x.c, dd0 = q + ct0;
    Real kr[3];
    const bool kd = KdRow(x, m, k, j, i, kr);   // (chi along each axis)
    Real sx;
    const Real w = CellThinW(x, m, k, j, i, sx);
    // (x.bkff: the target's x1 faces' energy fluxes fl (face i), fh (face i + 1), made
    // and read only where w != 0)
    const bool nfx = x.bkff && w != 0.0;
    const Real fl = nfx ? pq(m,fx,k,j,i) : 0.0, fh = nfx ? pq(m,fx,k,j,i+1) : 0.0;
    Real ae[3];
    for (int c = 0; c < 3; ++c) {
      const Real ct = (kd && !x.cub) ? ct0*kr[c] : ct0;
      ae[c] = x.feedback ? ct*x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i) +
                           HrBeta(x, e, c, m, k, j, i) : 0.0;
    }
    Real dvc[3];
    for (int c = 0; c < 3; ++c) {
      const Real ct = (kd && !x.cub) ? ct0*kr[c] : ct0, dd = q + ct;
      Real dv = 0.0;
      for (int dir = 0; dir < x.nf; ++dir) {
        const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
        Real ph, pl;
        if (lay && dir == 0) {   // (pf: slot 2 times sin on sph)
          const Real sn = (x.sph && c == 2) ? x.tg(m,2,j) : 1.0;
          ph = pf(m,c,k,j,i+1)/sn;
          pl = pf(m,c,k,j,i)/sn;
        } else {   // (the face kernels' HrPi)
          ph = pq(m,3*dir+c,k+dk,j+dj,i+di);
          pl = pq(m,3*dir+c,k,j,i);
        }
        dv += x.geo ? DivW(x, dir, m, k, j, i, 1)*HrLever(x, dir, c, m, j, i, 1)*ph -
                      DivW(x, dir, m, k, j, i, 0)*HrLever(x, dir, c, m, j, i, 0)*pl
                    : (ph - pl)*InvDx(x, dir, m);
      }
      dv -= HrCurv(x, e, c, m, k, j, i);
      dvc[c] = dv;
      const Real fo = fn[c];
      // (the comoving source chi_T (F - a E)/c, a = v + D v (AdvectiveCoefficients), and
      // the beta term HrBeta, as the face rows: a moving opaque cell carries a E)
      x.fcell(m,c,k,j,i) = (q*fo - dv + ae[c])/dd;
    }
    if (kd && x.feedback && !x.cub) {   // (the sideways drag)
      Real g[3], xf[3], d[3];
      DragAxes(x, static_cast<const Real (*)[3]>(nullptr), m, k, j, i, g);
      for (int c = 0; c < 3; ++c) {
        xf[c] = x.fcell(m,c,k,j,i) - x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i);
      }
      SideDragSolve(q, ct0, kr, g, xf, d);
      for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) += d[c];
    }
    for (int c = 0; c < 3; ++c) {
      const Real dd = q + ((kd && !x.cub) ? ct0*kr[c] : ct0), fo = fn[c];
      // (sph, slab: the thin share w of the rays' own flux factor times c E, all
      // faces' w (CellThinW); its momentum is not exact (the thin-share exception);
      // sph phi's L_z: ring, as cs)
      if (!x.cub) {   // (sph and the slab)
        Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,c,k,j,i);
        // (tg is read only where w != 0: a thick cell (w = 0) skips the face fluxes, two
        // FaceFlux calls per cell with x.bkff; the same bits)
        if (w == 0.0 || WallTarget(c, m, k, j, i, tg)) {
        } else if (x.bkff && c == 0) {
          // (x.bkff: the area mean of its x1 faces' energy fluxes; in vacuum
          // r^2 F is kept to second order across the cell)
          const Real al = x.area[0](m,k,j,i), ah = x.area[0](m,k,j,i+1);
          tg = (al*fl + ah*fh)/(al + ah);
        }
        const Real f1 = x.fcell(m,c,k,j,i), fw = ThinBlend(w, sx, dd, f1, tg);
        const Real df = fw - f1;
        x.fcell(m,c,k,j,i) = fw;
        const Real v = CellVolume(x, m, k, j, i), a = (c == 0) ? v*df*h*dd : 0.0;
        ps += a;
        pa += fabs(a);
        if (c == 2 && x.sph) pz += x.x1v(m,i)*x.tg(m,2,j)*v*dd*df;
      }
      if (slopes && !x.cub) kk(m,VET_T2_F1+c,k,j,i) = (x.fcell(m,c,k,j,i) - fo)/h;
    }
    if (!x.cub) return;
    // (cs: the thin share of all three components, the rays' g in the frame of y
    // (CsFrame): no phi symmetry holds a vacuum cell's F_phi; phi's L_z: ring)
    Real qf[3][3], rh[3];
    const Real rc = CsFrame(x, m, k, j, i, qf);
    for (int c = 0; c < 3; ++c) rh[c] = qf[0][c];
    // (cs, L_z: each face's torque with its own lever in place of the rows', CsTorque:
    // the difference goes into F_phi, so L_z telescopes; radial momentum unchanged)
    Real dl = 0.0;
    const Real v = CellVolume(x, m, k, j, i);
    const Real xc = x.x1v(m,i)*rh[0], yc = x.x1v(m,i)*rh[1];
    for (int dir = 0; dir < x.nf; ++dir) {
      for (int s = 0; s < 2; ++s) {
        const bool x1l = lay && dir == 0;
        const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
        const Real p0 = x1l ? pf(m,0,k,j,iff) : pq(m,3*dir,kf,jf,iff);
        const Real p1 = x1l ? pf(m,1,k,j,iff) : pq(m,3*dir+1,kf,jf,iff);
        dl += (s ? 1.0 : -1.0)*CsTorque(x, dir, m, k, j, i, s, v, xc, yc, p0, p1,
                                        x1l ? &pf(m,3,k,j,iff) : nullptr);
      }
    }
    // (as a force density in the rows, before the thin share: the gas's absorption of it
    // included)
    const Real dq = dl/(v*rc*dd0);
    for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) -= dq*qf[2][c];
    // (cs: the rows sum the faces' closed vector areas, so a force along r over the
    // cell's curved r faces comes out short by |S|/A = 1 - O(dxi^2); as a radial
    // component, the gas's, sph's and F's own meaning, its div Pi takes the whole area A.
    // Along r_hat: no torque, L_z unchanged)
    {
      Real sv[3], sa;
      const Real af = CsFaceS(x, 0, m, k, j, i, 0, sv, sa);
      const Real dr = (af/sa - 1.0)*(dvc[0]*rh[0] + dvc[1]*rh[1] + dvc[2]*rh[2])/dd0;
      for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) -= dr*rh[c];
    }
    Real fwb[3];   // (each axis's blended F; F rebuilt from them below, not F1 + dF)
    Real fx1[3], xf[3];
    for (int b = 0; b < 3; ++b) {
      fx1[b] = 0.0;
      for (int c = 0; c < 3; ++c) fx1[b] += qf[b][c]*x.fcell(m,c,k,j,i);
      const Real ct = kd ? ct0*kr[b] : ct0;
      if (kd) {   // (the row above at the cell's own chi: (dd0 F + (ct - ct0) a E)/dd)
        Real ab = 0.0;
        for (int c = 0; c < 3 && x.feedback; ++c) {
          ab += qf[b][c]*x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i);
        }
        fx1[b] = (dd0*fx1[b] + (ct - ct0)*ab)/(q + ct);
        xf[b] = fx1[b] - ab;
      }
    }
    if (kd && x.feedback) {   // (the sideways drag)
      Real g[3], d[3];
      DragAxes(x, qf, m, k, j, i, g);
      SideDragSolve(q, ct0, kr, g, xf, d);
      for (int b = 0; b < 3; ++b) fx1[b] += d[b];
    }
    for (int b = 0; b < 3; ++b) {
      const Real fb = fx1[b], dd = q + (kd ? ct0*kr[b] : ct0);
      Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,b,k,j,i);
      // (a reflecting x1 face: the radial axis's target as sp's and the slab's; the
      // frame's r_hat is the x1 faces' normal; no lateral walls on the cubed sphere)
      // (x.bkff: the radial axis's target the area mean of the cell's two x1
      // faces' energy fluxes, as sp's: the cell's mean F, not c E times the
      // centre rays' flux factor; in vacuum r^2 F is kept across the cell)
      // (tg read only where w != 0, as the sph / slab rows)
      if (b == 0 && w != 0.0 && !WallTarget(0, m, k, j, i, tg) && x.bkff) {
        const Real al = x.ae0(m,k,j,i), ah = x.ae0(m,k,j,i+1);
        tg = (al*fl + ah*fh)/(al + ah);
      }
      fwb[b] = ThinBlend(w, sx, dd, fb, tg);
      const Real df = fwb[b] - fb;
      const Real a = v*df*h*dd;
      if (b == 0) {ps += a; pa += fabs(a);}
      if (b == 2) pz += rc*v*dd*df;
    }
    for (int c = 0; c < 3; ++c) {   // (qf orthonormal: F = sum_b F_b qf_b)
      x.fcell(m,c,k,j,i) = fwb[0]*qf[0][c] + fwb[1]*qf[1][c] + fwb[2]*qf[2][c];
    }
    Real sl[3];   // (the slopes in the frame of y, as u0's F)
    for (int c = 0; c < 3; ++c) {
      sl[c] = (x.fcell(m,c,k,j,i) - fn[c])/h;
    }
    ToHydroFrame(x, m, k, j, i, sl);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) = sl[c];
  }
};

//! \brief HrRow's launch over the nt cells (the kernels compile in part 2); prt: with the
//! printed sums dp
template <typename SA>
void HrRowRun(const HrRow<SA> &row, const int nt, const bool prt, Real *dp);

//----------------------------------------------------------------------------------------
//! \fn void HrFaceFDir
//! \brief HrFaceF's faces normal to n, n and the args' type template arguments (as
//! RhsFacesDir): F = Phi, the memory F_v = the flux at w = 0 (args xz) and its slope

template <int n, typename SA, typename SZ>
void HrFaceFDir(const SA *px, const SZ *pz, const HrFaceGrid &g, const bool dok,
                const int kd, const bool phr);

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_FLUX_ROWS_HPP_
