#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOK_LOC_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOK_LOC_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_loc.hpp
//! \brief <rad_vet>/ray_book_local: ray_book in ray_local's frame (sc_book_loc.inc).  A
//! ray's light is walked along its own straight line, from where it starts (its foot on
//! a centre sphere, a mesh face) to the reader's centre, through every cell the line
//! crosses: the theta cones, the phi half planes and the radial face spheres, each at its
//! own root, and the cell's centre sphere as a split (S linear in r on either side of it).
//! The line's geometry is the same in every column of a theta row: the reader's column
//! is put at phi = 0.  The cells and books are those of sc_book_sph.hpp (BKS_*, ScBkCell).

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_book_sph.hpp"

namespace radvet {

//! the two shells a line may cross (lo, lo + 1), in units of the reader's radius r
struct ScBkLCells {
  // (scalar pairs, chosen by s: a runtime index into arrays would put them in local
  // memory on a GPU)
  Real rl0, rl1, rh0, rh1, rc0, rc1;   // low, high face and centre radius over r
  Real fu0, fu1;                       // (r/r_ii)^2: the books of shell ii are in its unit
  Real dr0, dr1;                       // its width over r
  int o0, o1;                          // its first cell in the books and gas (-1: none)
  int lo, c2, c3, k;          // the lower shell; the band's rows; the reader's column
  ScBkIx ix;                  // the band cells' numbering
  // the widths; theta of band row jj = x2a + (jo + jj + 1/2) dx2 (global: the same bits on
  // every layout)
  Real x2a, dx2, dx3;
  int jo;
  KOKKOS_INLINE_FUNCTION Real Th(const Real jj) const {
    return x2a + (static_cast<Real>(jo) + jj + 0.5)*dx2;
  }
  KOKKOS_INLINE_FUNCTION Real Rl(const int s) const {return s ? rl1 : rl0;}
  KOKKOS_INLINE_FUNCTION Real Rh(const int s) const {return s ? rh1 : rh0;}
  KOKKOS_INLINE_FUNCTION Real Rc(const int s) const {return s ? rc1 : rc0;}
  KOKKOS_INLINE_FUNCTION Real Fu(const int s) const {return s ? fu1 : fu0;}
  KOKKOS_INLINE_FUNCTION Real Dr(const int s) const {return s ? dr1 : dr0;}
  KOKKOS_INLINE_FUNCTION int O(const int s) const {return s ? o1 : o0;}
};

//! the gas of a book cell: chi per unit of its shell's radius (over the volume factor),
//! S at the centre and at the low and high face; Doppler along the line's Cartesian n
struct ScBkLGas {
  DvceArray2D<Real> g;
  bool fm = false, dop = false;
  Real n0 = 0.0, n1 = 0.0, n2 = 0.0;
  KOKKOS_INLINE_FUNCTION Real G(const int q, const int f) const {
    return fm ? g(f,q) : g(q,f);
  }
  KOKKOS_INLINE_FUNCTION
  void operator()(const int q, Real &chi, Real &s, Real &sl, Real &sh) const {
    chi = G(q,0), s = G(q,1), sl = G(q,2), sh = G(q,3);
    if (dop) {
      const Real l = (1.0 - (n0*G(q,4) + n1*G(q,5) + n2*G(q,6)))/G(q,7);
      const Real l4 = 1.0/SQR(SQR(l));
      chi *= l;
      s *= l4;
      sl *= l4;
      sh *= l4;
    }
  }
};

//! ray_book_vd in the local frame: a piece's direction label, the set's direction nearest
//! to the line's own direction in the frame of the cell it is in (a line's local
//! direction turns from cell to cell: the reader's own label would book the light of a
//! foot's direction as its own); its ring by the rings' mu cells (edges me, from mu = 1),
//! its azimuth cell in the ring (offsets off)
struct ScBkLDirs {
  Kokkos::Array<Real, 17> me;
  Kokkos::Array<int, 17> off;
  KOKKOS_INLINE_FUNCTION
  int Lab(const Real mr, const Real mt, const Real mp) const {
    int r = 0;
    while (r < 15 && mr < me[r+1]) {++r;}
    const int nr = off[r+1] - off[r];
    if (nr == 1) {return off[r];}
    Real ps = atan2(mp, mt);
    if (ps < 0.0) {ps += 2.0*M_PI;}
    const int kq = static_cast<int>(ps*nr/(2.0*M_PI));
    return off[r] + ((kq < nr) ? kq : (nr - 1));
  }
};

//! ray_book_vd: label q's factor 1/(W v_q) of book cell (ii, jj) (its own coverage v_q by
//! the pieces labelled q, phi-free: f(m, ii, jj, q)), so that J = sum over the covered
//! directions of w_q <I>_q / W; d0 >= 0: the unit pass by labels (label q's J into slot
//! q - d0, d0 .. d0 + BKS_N - 1, every other book dropped); off: one volume factor a cell
struct ScBkLVd {
  DvceArray4D<Real> f;
  ScBkLDirs dr;
  int m = 0, d0 = -1;
  int js = -1;   // (ray_book_local_jown: J booked by labels only in shell C.lo + js)
  // (ray_book_local_jown, a ray in two parts: both book J under the reader's own
  // direction lab, each at jw = the parts' mean length over its own, so that a label's
  // mean holds the parts by their shares, not by their lengths)
  int lab = -1;
  Real jw = 1.0;
  bool on = false;
  KOKKOS_INLINE_FUNCTION bool Lab() const {return on || d0 >= 0;}
};

//! the band cell (kk, jj) a point p lies in (the reader's column at phi = 0)
KOKKOS_INLINE_FUNCTION
void ScBkLPlace(const ScBkLCells &C, const Real p[3], int &kk, int &jj) {
  const Real rp = sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
  const Real th = acos(fmin(fmax(p[2]/rp, -1.0), 1.0)), ph = atan2(p[1], p[0]);
  jj = static_cast<int>(floor((th - C.Th(0.0))/C.dx2 + 0.5));
  kk = C.k + static_cast<int>(floor(ph/C.dx3 + 0.5));
}

//! S at radius x (over r) in shell s of C: linear in r from the centre to either face
KOKKOS_INLINE_FUNCTION
Real ScBkLS(const ScBkLCells &C, const int s, const Real x, const Real sc, const Real sl,
            const Real sh) {
  const Real rc = C.Rc(s);
  if (x >= rc) {
    const Real f = fmin(fmax((x - rc)/(C.Rh(s) - rc), 0.0), 1.0);
    return sc + (sh - sc)*f;
  }
  const Real f = fmin(fmax((rc - x)/(rc - C.Rl(s)), 0.0), 1.0);
  return sc + (sl - sc)*f;
}

//! the walk: light a enters at p (units of r) going along the unit n for a length U, in
//! cell (ii, kk, jj); every piece books its J, every side crossed its one-sided flux in
//! the cell the light leaves (weight ap).  On return a is the light at the end and
//! (ii, kk, jj) the end cell.  false: the line left the two shells or the band, or more
//! than kMax pieces (nothing more booked)
//! ray_book_local_table: a walk's pieces, recorded (the end of each piece and the side
//! the line crosses there: 0 .. 5 as BKS_X1 + w, 6 the centre sphere, -1 the end, -2 the
//! walk failed) and read back (ScBkLWalkT: the same numbers, so the same bits)
struct ScBkLNoRec {
  KOKKOS_INLINE_FUNCTION void operator()(const Real, const int) const {}
};
struct ScBkLRec {
  double *u = nullptr;
  int8_t *w = nullptr;
  int n = 0;
  KOKKOS_INLINE_FUNCTION void operator()(const Real ub, const int ww) {
    if (u != nullptr) {u[n] = ub; w[n] = static_cast<int8_t>(ww);}
    ++n;
  }
};

template <class AD, class RC = ScBkLNoRec>
KOKKOS_INLINE_FUNCTION
bool ScBkLWalk(const AD &add, const ScBkLGas &gas, const ScBkLCells &C, const Real p[3],
               const Real n[3], const Real U, const Real ap, int &ii, int &kk, int &jj,
               Real &a, const ScBkLVd &vd = ScBkLVd(), RC *rec = nullptr,
               const Real dl = 0.0) {
  const Real pn = p[0]*n[0] + p[1]*n[1] + p[2]*n[2];
  const Real pp = p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
  // (a root counts beyond the current place; the surface just crossed only clearly
  // beyond it, its other root)
  const Real tl = 1.0e-12, tw = 1.0e-9;
  Real u = 0.0;
  int lw = -1;
  // ray_book_local_blend: the remap's change dl = a_own - a at the foot, carried as
  // D(s) = dl T(s) (1 - s/U) (T the line's transmission from the foot), 0 at the reader
  Real tr = 1.0;
  for (int it = 0; it < 4096; ++it) {
    const int s = ii - C.lo;
    if (s < 0 || s > 1 || C.O(s) < 0 || kk < 0 || kk >= C.c3 || jj < 0 || jj >= C.c2) {
      if (rec != nullptr) {(*rec)(0.0, -2);}
      return false;
    }
    Real ub = U;
    int w = -1;
    // the spheres: 0 the low face, 1 the high face, 6 the centre (a split)
    for (int f = 0; f < 3; ++f) {
      const int id = (f == 2) ? 6 : f;
      const Real R = (f == 0) ? C.Rl(s) : ((f == 1) ? C.Rh(s) : C.Rc(s));
      const Real cq = pp - R*R, ds = pn*pn - cq;
      if (!(ds >= 0.0)) {continue;}
      const Real q = -(pn + copysign(sqrt(ds), pn));
      const Real lo = u + ((id == lw) ? tw : tl);
      if (q > lo && q < ub && q < U - tl) {ub = q; w = id;}
      if (q != 0.0) {
        const Real x = cq/q;
        if (x > lo && x < ub && x < U - tl) {ub = x; w = id;}
      }
    }
    // the theta cones of row jj: 2 low, 3 high ((P_z)^2 = c^2 |P|^2 on the cone's nappe)
    for (int f = 2; f < 4; ++f) {
      const Real c = cos(C.Th(jj + ((f == 3) ? 0.5 : -0.5)));
      const Real A = n[2]*n[2] - c*c, B = p[2]*n[2] - c*c*pn, Cc = p[2]*p[2] - c*c*pp;
      // (B^2 - A C = c^2 G, without the cancellation of the large terms)
      const Real G = n[2]*n[2]*pp + p[2]*p[2] - 2.0*p[2]*n[2]*pn - c*c*(pp - pn*pn);
      if (!(G >= 0.0)) {continue;}
      const Real q = -(B + copysign(fabs(c)*sqrt(G), B));
      const Real r0 = (A != 0.0) ? q/A : -1.0, r1 = (q != 0.0) ? Cc/q : -1.0;
      const Real lo = u + ((f == lw) ? tw : tl);
      for (int e = 0; e < 2; ++e) {
        const Real x = e ? r1 : r0;
        if (!(x > lo && x < ub && x < U - tl)) {continue;}
        if (!((p[2] + x*n[2])*c > 0.0) && fabs(c) > 1.0e-12) {continue;}
        ub = x;
        w = f;
      }
    }
    // the phi half planes of column kk: 4 low, 5 high
    for (int f = 4; f < 6; ++f) {
      if (f == lw) {continue;}
      const Real pf = (kk - C.k + ((f == 5) ? 0.5 : -0.5))*C.dx3;
      const Real sf = sin(pf), cf = cos(pf);
      const Real h1 = -sf*n[0] + cf*n[1];
      if (h1 == 0.0) {continue;}
      const Real x = (sf*p[0] - cf*p[1])/h1;
      if (!(x > u + tl && x < ub && x < U - tl)) {continue;}
      if (!(cf*(p[0] + x*n[0]) + sf*(p[1] + x*n[1]) > 0.0)) {continue;}
      ub = x;
      w = f;
    }
    if (rec != nullptr) {(*rec)(ub, w);}
    // the piece [u, ub] in the cell
    const int q = C.O(s) + C.ix(kk, jj);
    Real chi, sc, sl, sh;
    gas(q, chi, sc, sl, sh);
    const Real ra = sqrt(fmax(pp + 2.0*u*pn + u*u, 0.0));
    const Real rb = sqrt(fmax(pp + 2.0*ub*pn + ub*ub, 0.0));
    const Real sa = ScBkLS(C, s, ra, sc, sl, sh), sb = ScBkLS(C, s, rb, sc, sl, sh);
    const Real len = ub - u;
    Real dsrc = 0.0;   // (ray_book_local_blend: the remap's gain in this piece)
    if (len > 0.0) {
      Real me, ex, w0;
      ScBkCell(chi*len/C.Rc(s), sa, sb, a, me, ex, w0);
      const Real sm = 0.5*(sa + sb);
      Real amt = ap*C.Fu(s)*(len/C.Dr(s))*(me + sm + w0*(sc - sm));
      if (dl != 0.0) {
        const Real tb = tr*ex, da = dl*tr*(1.0 - u/U), db = dl*tb*(1.0 - ub/U);
        amt += ap*C.Fu(s)*(len/C.Dr(s))*0.5*(da + db);
        dsrc = -dl*0.5*(tr + tb)*(len/U);
        tr = tb;
      }
      if (vd.Lab() && vd.js >= 0 && s != vd.js) {
        // (ray_book_local_jown: a piece outside its reader's own shell books no J)
      } else if (vd.Lab()) {
        // (the piece's label in its cell's frame: the reader's column at phi = 0)
        const Real th = C.Th(jj), ph = (kk - C.k)*C.dx3;
        const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
        const Real mr = n[0]*st*cp + n[1]*st*sp + n[2]*ct;
        const Real mt = n[0]*ct*cp + n[1]*ct*sp - n[2]*st, mp = -n[0]*sp + n[1]*cp;
        const int lb = (vd.lab >= 0) ? vd.lab : vd.dr.Lab(mr, mt, mp);
        if (vd.d0 >= 0) {
          if (lb >= vd.d0 && lb < vd.d0 + BKS_N) {add(q, lb - vd.d0, amt*vd.jw);}
        } else {
          add(q, BKS_J, amt*vd.jw*vd.f(vd.m,ii,jj,lb));
        }
      } else {
        add(q, BKS_J, amt);
      }
    }
    if (dsrc != 0.0 && vd.d0 < 0) {add(q, BKS_S, ap*C.Fu(s)*dsrc);}
    u = ub;
    if (w < 0) {return true;}
    if (w == 6) {lw = 6; continue;}
    // the side crossed: BKS_X1 + w (low, high x1 | x2 | x3), out of this cell
    if (vd.d0 < 0) {
      add(q, BKS_X1 + w, ap*C.Fu(s)*((dl != 0.0) ? a + dl*tr*(1.0 - u/U) : a));
    }
    if (w == 0) {--ii;} else if (w == 1) {++ii;} else if (w == 2) {--jj;}
    else if (w == 3) {++jj;} else if (w == 4) {--kk;} else {++kk;}
    lw = w ^ 1;
  }
  if (rec != nullptr) {(*rec)(0.0, -2);}
  return false;
}

//! ray_book_local_table: ScBkLWalk with its pieces e0 .. e1 - 1 read from the table (no
//! roots), the same bookings
template <class AD, class UV, class WV>
KOKKOS_INLINE_FUNCTION
bool ScBkLWalkT(const AD &add, const ScBkLGas &gas, const ScBkLCells &C, const Real p[3],
                const Real n[3], const Real ap, int &ii, int &kk, int &jj, Real &a,
                const ScBkLVd &vd, const UV &uv, const WV &wv, const int e0, const int e1,
                const Real dl = 0.0, const Real U = 1.0) {
  const Real pn = p[0]*n[0] + p[1]*n[1] + p[2]*n[2];
  const Real pp = p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
  Real u = 0.0;
  Real tr = 1.0;   // (ray_book_local_blend: as ScBkLWalk)
  for (int e = e0; e < e1; ++e) {
    const int w = wv(e);
    const int s = ii - C.lo;
    if (w == -2 || s < 0 || s > 1 || C.O(s) < 0 || kk < 0 || kk >= C.c3 || jj < 0 ||
        jj >= C.c2) {
      return false;
    }
    const Real ub = uv(e);
    const int q = C.O(s) + C.ix(kk, jj);
    Real chi, sc, sl, sh;
    gas(q, chi, sc, sl, sh);
    const Real ra = sqrt(fmax(pp + 2.0*u*pn + u*u, 0.0));
    const Real rb = sqrt(fmax(pp + 2.0*ub*pn + ub*ub, 0.0));
    const Real sa = ScBkLS(C, s, ra, sc, sl, sh), sb = ScBkLS(C, s, rb, sc, sl, sh);
    const Real len = ub - u;
    Real dsrc = 0.0;   // (ray_book_local_blend: the remap's gain in this piece)
    if (len > 0.0) {
      Real me, ex, w0;
      ScBkCell(chi*len/C.Rc(s), sa, sb, a, me, ex, w0);
      const Real sm = 0.5*(sa + sb);
      Real amt = ap*C.Fu(s)*(len/C.Dr(s))*(me + sm + w0*(sc - sm));
      if (dl != 0.0) {
        const Real tb = tr*ex, da = dl*tr*(1.0 - u/U), db = dl*tb*(1.0 - ub/U);
        amt += ap*C.Fu(s)*(len/C.Dr(s))*0.5*(da + db);
        dsrc = -dl*0.5*(tr + tb)*(len/U);
        tr = tb;
      }
      if (vd.Lab() && vd.js >= 0 && s != vd.js) {
        // (ray_book_local_jown: a piece outside its reader's own shell books no J)
      } else if (vd.Lab()) {
        // (the piece's label in its cell's frame: the reader's column at phi = 0)
        const Real th = C.Th(jj), ph = (kk - C.k)*C.dx3;
        const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
        const Real mr = n[0]*st*cp + n[1]*st*sp + n[2]*ct;
        const Real mt = n[0]*ct*cp + n[1]*ct*sp - n[2]*st, mp = -n[0]*sp + n[1]*cp;
        const int lb = (vd.lab >= 0) ? vd.lab : vd.dr.Lab(mr, mt, mp);
        if (vd.d0 >= 0) {
          if (lb >= vd.d0 && lb < vd.d0 + BKS_N) {add(q, lb - vd.d0, amt*vd.jw);}
        } else {
          add(q, BKS_J, amt*vd.jw*vd.f(vd.m,ii,jj,lb));
        }
      } else {
        add(q, BKS_J, amt);
      }
    }
    if (dsrc != 0.0 && vd.d0 < 0) {add(q, BKS_S, ap*C.Fu(s)*dsrc);}
    u = ub;
    if (w < 0) {return true;}
    if (w == 6) {continue;}
    if (vd.d0 < 0) {
      add(q, BKS_X1 + w, ap*C.Fu(s)*((dl != 0.0) ? a + dl*tr*(1.0 - u/U) : a));
    }
    if (w == 0) {--ii;} else if (w == 1) {++ii;} else if (w == 2) {--jj;}
    else if (w == 3) {++jj;} else if (w == 4) {--kk;} else {++kk;}
  }
  return false;
}

//! a share's way on the foot's shell from its corner cell (kc, jc) to the foot's (kf,
//! jf): half along either axis first where both differ (as ScBkRead's rest)
template <class AD>
KOKKOS_INLINE_FUNCTION
void ScBkLWay(const AD &add, const int o, const ScBkIx &ix, const int kc, const int jc,
              const int kf, const int jf, const Real y) {
  const int dk = kf - kc, dj = jf - jc, gk = (dk > 0) ? 1 : -1, gj = (dj > 0) ? 1 : -1;
  const Real h = (dk != 0 && dj != 0) ? 0.5*y : y;
  for (int e = 0; e < 2; ++e) {
    const int kr = e ? kf : kc, jr = e ? jc : jf;
    if (dj != 0 && (e == 0 || dk != 0)) {
      for (int q = jc; q != jf; q += gj) {add(o + ix(kr, q), BKS_X2 + (gj > 0), h);}
    }
    if (dk != 0 && (e == 0 || dj != 0)) {
      for (int q = kc; q != kf; q += gk) {add(o + ix(q, jr), BKS_X3 + (gk > 0), h);}
    }
  }
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOK_LOC_HPP_
