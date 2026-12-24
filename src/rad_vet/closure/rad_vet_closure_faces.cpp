//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_faces.cpp
//! \brief the rays' sums and half ranges on faces.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn int FvMirror
//! \brief leaving direction of d0 .. d0+nd-1 nearest the mirror image n - 2 (n . t) t of
//! incoming d at a wall (sg t outward; -1: d not incoming); u = |n . t|.  Ties within
//! 1e-12 take the first (CPU/GPU independent)

KOKKOS_INLINE_FUNCTION
int FvMirror(const DvceArray2D<Real> &dir_, const int d0, const int nd, const int d,
             const Real t[3], const Real sg, Real &u) {
  const Real nt = dir_(d,0)*t[0] + dir_(d,1)*t[1] + dir_(d,2)*t[2];
  u = fabs(nt);
  int r = -1;
  if (!(sg*nt < 0.0)) return r;
  const Real v[3] = {dir_(d,0) - 2.0*nt*t[0], dir_(d,1) - 2.0*nt*t[1],
                     dir_(d,2) - 2.0*nt*t[2]};
  Real bd = -2.0;
  for (int e = d0; e < d0 + nd; ++e) {
    const Real et = dir_(e,0)*t[0] + dir_(e,1)*t[1] + dir_(e,2)*t[2];
    const Real dt = v[0]*dir_(e,0) + v[1]*dir_(e,1) + v[2]*dir_(e,2);
    if (sg*et > 0.0 && dt > bd + 1.0e-12) {bd = dt; r = e;}
  }
  return r;
}

//----------------------------------------------------------------------------------------
//! \struct RayCarry
//! \brief ray_slope: the intensity of direction n at the low x1 face of a cell from its
//! values at the centres of the column's two cells (0: below the face, 1: above), by the
//! sweep's own segment (source rule slope): iu carried on to the face (VetSegFaceI), io
//! traced back to it.  Alike in one dimension at any optical depth; their mean by the
//! distances (v) is second order where the light varies sideways.  io's share falls with
//! both cells' depths (an opaque cell shines by its own light) and where its own cell is
//! the thicker one.  A moving gas: each cell's chi Gamma, S Gamma^-4 (ScLab).  sph: the
//! path of the ray between the two radii (to its turning point where it has none)

struct RayCarry {
  Real ch[2], s[2], b[2][3], sb[2], h[2], rc[2], rf = 0.0;
  bool dop, sph;
  template <typename V, typename VX>
  KOKKOS_INLINE_FUNCTION
  RayCarry(const bool on, const V &cw, const VX &x1v, const VX &x1f, const bool dop_,
           const bool sph_, const int m, const int k, const int j, const int i) :
           dop(dop_), sph(sph_) {
    if (on) {rf = x1f(m,i);}   // (off: nothing read)
    for (int u = 0; on && u < 2; ++u) {
      const int iu = i - 1 + u;
      ch[u] = exp(cw(m,0,k,j,iu));
      s[u] = exp(cw(m,1,k,j,iu));
      rc[u] = x1v(m,iu);
      h[u] = fabs(rf - rc[u]);
      sb[u] = 1.0;
      for (int c = 0; c < 3; ++c) {b[u][c] = dop ? Real(cw(m,2+c,k,j,iu)) : 0.0;}
      if (dop) {sb[u] = sqrt(1.0 - (SQR(b[u][0]) + SQR(b[u][1]) + SQR(b[u][2])));}
    }
  }
  // (mu: n . the face's normal, along +x1).  The upwind / downwind cell's values by
  // selects, not by a run-time index into the member arrays (which put them in local
  // memory: the face-sum kernels' 464-496 B stack frames); the same operations
  KOKKOS_INLINE_FUNCTION
  void operator()(const Real il, const Real ir, const Real mu, const Real nx,
                  const Real ny, const Real nz, Real &f, Real &v, Real &tr) const {
    Real l0, l1;
    Paths(mu, l0, l1);
    (*this)(il, ir, mu, l0, l1, nx, ny, nz, f, v, tr);
  }
  // the ray's paths from the two centres to the face: alike for a ring's directions
  KOKKOS_INLINE_FUNCTION
  void Paths(const Real mu, Real &l0, Real &l1) const {
    const Real am = fmax(fabs(mu), 1.0e-12);
    if (sph) {
      const Real zf = rf*am, p2 = SQR(rf) - SQR(zf);
      l0 = fabs(zf - sqrt(fmax(SQR(rc[0]) - p2, 0.0)));
      l1 = fabs(zf - sqrt(fmax(SQR(rc[1]) - p2, 0.0)));
    } else {
      l0 = h[0]/am;
      l1 = h[1]/am;
    }
  }
  KOKKOS_INLINE_FUNCTION
  void operator()(const Real il, const Real ir, const Real mu, const Real l0,
                  const Real l1, const Real nx, const Real ny, const Real nz, Real &f,
                  Real &v, Real &tr) const {
    const bool u0 = (mu > 0.0);   // (u = 0: the upwind cell is cell 0, below the face)
    Real c0 = ch[0], c1 = ch[1], t0 = s[0], t1 = s[1];
    if (dop) {
      const Real g0 = (1.0 - (nx*b[0][0] + ny*b[0][1] + nz*b[0][2]))/sb[0];
      c0 *= g0;
      t0 /= SQR(SQR(g0));
      const Real g1 = (1.0 - (nx*b[1][0] + ny*b[1][1] + nz*b[1][2]))/sb[1];
      c1 *= g1;
      t1 /= SQR(SQR(g1));
    }
    const Real cu = u0 ? c0 : c1, co = u0 ? c1 : c0, lu = u0 ? l0 : l1, lo = u0 ? l1 : l0;
    const Real tu = u0 ? t0 : t1, to = u0 ? t1 : t0, hhu = u0 ? h[0] : h[1];
    const Real hu = cu*lu, h0 = co*lo, iu = u0 ? il : ir, io = u0 ? ir : il;
    const Real sf = VetSegFace(iu, tu, to, hu, h0, 4);
    // both halves deeper than 2^-(54+8): with no light above 2^8 f, what passes them is
    // below half the last digit of f (53 bits) and 1 - ex = 1: the same bits, no exp
    constexpr Real hd = (Kokkos::Experimental::digits_v<Real> + 9)*0.6931471805599454;
    if (hu > hd && h0 > hd) {
      const Real g = 1.0/hu;
      const Real fd = ScPos(g*tu + (1.0 - g)*sf);
      if (fmax(iu, io) < 256.0*fd) {
        f = fd;
        v = fd;
        tr = 0.0;
        return;
      }
    }
    Real ex, w0, wu;
    VetSegW(hu, ex, w0, wu);
    const Real exu = ex;   // (= exp(-hu): p's factor, not evaluated twice)
    tr = iu*ex;
    f = ScPos(tr + wu*tu + w0*sf);
    const Real q = hhu/(h[0] + h[1])*((h0 > hu) ? hu/h0 : 1.0);
    VetSegW(h0, ex, w0, wu);
    const Real p = q*exu*ex;
    v = (1.0 - p*ex)*f + p*ScPos(io - wu*sf - w0*to);
  }
  // ray_jiang_lean: the cells' beta in the face's basis e (rows), so that operator()
  // takes the direction's components in that basis (n . b = l . (e b))
  KOKKOS_INLINE_FUNCTION
  void Turn(const Real e[3][3]) {
    for (int u = 0; dop && u < 2; ++u) {
      Real t[3];
      for (int r = 0; r < 3; ++r) {
        t[r] = e[r][0]*b[u][0] + e[r][1]*b[u][1] + e[r][2]*b[u][2];
      }
      for (int r = 0; r < 3; ++r) {b[u][r] = t[r];}
    }
  }
  // the face's sums q (energy, momentum) from those of the carried light sf, of the means
  // sv and the two centres' net fluxes hl, hr: the share e of sf, the transport solution
  // at a beam's edge, as RayFaceDepth's (in empty space the face's flux is the same);
  // energy: times the cells' area ratios, for the share x of the light that comes from
  // the centres (what a cell emits on the way starts near the face)
  KOKKOS_INLINE_FUNCTION
  void Sum(const Real sf[4], const Real sv[4], const Real hl, const Real hr,
           const Real x, Real q[4]) const {
    const int u = (sf[0] > 0.0) ? 0 : 1;
    const Real rcu = u ? rc[1] : rc[0], rco = u ? rc[0] : rc[1];   // (selects, as above)
    const Real gu = 1.0 + x*(SQR(rcu/rf) - 1.0), go = 1.0 + x*(SQR(rco/rf) - 1.0);
    const Real w = (u ? h[1] : h[0])/(h[0] + h[1]);
    const Real gl = hl*(u ? go : gu), gr = hr*(u ? gu : go);
    // (the mean of area x flux, not the product of the means)
    const Real gf = sf[0]*gu, gv = sv[0]*(gu + w*(go - gu)) +
                                   w*(1.0 - w)*(go - gu)*(u ? hl - hr : hr - hl);
    const Real m = fmax(fabs(gl), fabs(gr));
    const Real dh = fmax(fabs(gl - gr), fabs(gf - gv));
    const Real e = (m > 0.0) ? fmin(dh/m, 1.0) : 1.0;
    q[0] = e*gf + (1.0 - e)*gv;
    for (int c = 1; c < 4; ++c) {q[c] = e*sf[c] + (1.0 - e)*sv[c];}
  }
};

//----------------------------------------------------------------------------------------
//! \struct RayIntensity
//! \brief sc ray intensities in the mesh layout without a copy: vgd_i, the first ghost
//! layer from gl (side 0: j = js - 1, 1: k = ks - 1; six: also 2, 3 high j, k and 4, 5
//! low, high i; x1g: 2, 3 low, high i)

struct RayIntensity {
  RadiationVet::ScRag vi;
  DvceArray5D<Real> gl;
  int ok, og, ks, js;
  bool six = false;
  int ke = 0, je = 0, is = 0, ie = 0;
  bool x1g = false;
  // the ghost side of (k, j, i) or -1, and its two indices
  KOKKOS_INLINE_FUNCTION
  int Side(const int k, const int j, const int i, int &r, int &t) const {
    if (j < js || (six && j > je)) {r = k - ks; t = i; return (j < js) ? 0 : 2;}
    if (k < ks || (six && k > ke)) {r = j - js; t = i; return (k < ks) ? 1 : 3;}
    if ((six || x1g) && (i < is || i > ie)) {
      r = k - ks;
      t = j - js;
      return ((i < is) ? 4 : 5) - (six ? 0 : 2);
    }
    return -1;
  }
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int m, const int d, const int k, const int j, const int i) const {
    int r, t;
    const int s = Side(k, j, i, r, t);
    return (s >= 0) ? gl(m,d,s,r,t) : vi(m,d,k+ok,j+og,i);
  }
  KOKKOS_INLINE_FUNCTION
  DirRow At(const int m, const int k, const int j, const int i) const {
    int r, t;
    const int s = Side(k, j, i, r, t);
    if (s >= 0) return DirRow{&gl(m,0,s,r,t), static_cast<int64_t>(gl.stride(1))};
    return ScDirRow(vi, m, k+ok, j+og, i);
  }
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceHalf
//! \brief cubed-sphere sc rays: each face's half-range sums J_L, J_R, H+_L, H-_R about
//! its normal (cln_fh), accumulated set by set after each sweep from vgd_i (or, for a
//! version-5 restart, cln_fvi from row fo); union rows o of dv; zero: first set

void RadiationVet::FaceHalf(const DvceArray2D<Real> &dv, const int o,
                            const bool zero, const int fo) {
  if (fvc_wire) {   // (dbg_fvc_wire: the walk replaces it; cln_fh NaN)
    if (cln_fh.extent_int(0) != pmy_pack->nmb_thispack) {
      RV_REALLOC(cln_fh, pmy_pack->nmb_thispack, 12, cln_s.extent_int(2),
                 cln_s.extent_int(3), cln_s.extent_int(4));
    }
    Kokkos::deep_copy(DevExeSpace(), cln_fh, std::numeric_limits<Real>::quiet_NaN());
    return;
  }
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, n = vgd_n, nmb1 = pmy_pack->nmb_thispack - 1;
  if (cln_fh.extent_int(0) != nmb1 + 1) {
    RV_REALLOC(cln_fh, nmb1 + 1, 12, cln_s.extent_int(2), cln_s.extent_int(3),
                    cln_s.extent_int(4));
  }
  auto fh = cln_fh;
  auto fi = cln_fvi;
  auto gn = cln_gn;
  // ray_local (locf 2): each side's light about N in its own cell's frame
  const bool lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  const int ok = vgd_w - ks, og = vgd_w - js;
  // the swept set in vgd_i plus ghost layers; a version-5 restart's in cln_fvi
  const bool fv = cln_fvi.extent_int(0) > 0;
  const RayIntensity gi{vgd_i, cln_gdgl, vgd_w - ks, vgd_w - indcs.ng, ks, js, true, ke,
                        je, is, ie};
  for (int dir = 0; dir < 3; ++dir) {
    if (dir == 1 && !pmy_pack->pmesh->multi_d) continue;
    if (dir == 2 && !pmy_pack->pmesh->three_d) continue;
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveForK("cln_facehalf", nmb1, ks, ke+dk, js, je+dj, is, ie+di,   // HIP: k fastest
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int kl = k - dk, jl = j - dj, il = i - di;
      // J_L, J_R, H+_L, H-_R as scalars: nvcc -O3 miscompiles a runtime-indexed local
      Real jl0 = zero ? 0.0 : fh(m,4*dir,k,j,i), jr0 = zero ? 0.0 : fh(m,4*dir+1,k,j,i);
      Real hp0 = zero ? 0.0 : fh(m,4*dir+2,k,j,i), hm0 = zero ? 0.0 : fh(m,4*dir+3,k,j,i);
      // the two cells' intensity rows once
      const DirRow gl_ = fv ? DirRow{nullptr, 0} : gi.At(m, kl, jl, il);
      const DirRow gr_ = fv ? DirRow{nullptr, 0} : gi.At(m, k, j, i);
      Real el[3][3], er[3][3];
      if (lcs) {
        ScLocCsCell(cr_, lp_, m, kl+ok, jl+og, el);
        ScLocCsCell(cr_, lp_, m, k+ok, j+og, er);
      }
#pragma unroll 4   // (several rays in flight on hipcc)
      for (int e = 0; e < n; ++e) {
        const int d = o + e;
        Real mu = 0.0, mr = 0.0;
        if (lcs) {
          Real nl[3], nr[3];
          ScLocToCart(dv(d,0), dv(d,1), dv(d,2), el, nl);
          ScLocToCart(dv(d,0), dv(d,1), dv(d,2), er, nr);
          for (int b = 0; b < 3; ++b) {
            mu += nl[b]*gn.At<CLG_N>(m,3*dir+b,k,j,i);
            mr += nr[b]*gn.At<CLG_N>(m,3*dir+b,k,j,i);
          }
        } else {
          for (int b = 0; b < 3; ++b) mu += dv(d,b)*gn.At<CLG_N>(m,3*dir+b,k,j,i);
          mr = mu;
        }
        const Real il_ = fv ? fi(m,fo+e,kl,jl,il) : gl_[e];
        const Real ir_ = fv ? fi(m,fo+e,k,j,i) : gr_[e];
        const Real wl = dv(d,3)*il_, wr = dv(d,3)*ir_;
        jl0 += wl;
        jr0 += wr;
        if (mu > 0.0) hp0 += wl*mu;
        if (!(mr > 0.0)) hm0 += wr*mr;
      }
      fh(m,4*dir,k,j,i) = jl0;
      fh(m,4*dir+1,k,j,i) = jr0;
      fh(m,4*dir+2,k,j,i) = hp0;
      fh(m,4*dir+3,k,j,i) = hm0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real Contrast
//! \brief weight of an emitting cell of half depth tt beside one of half depth tr: 1 for
//! a thick cell beside a thin one, 0 (with its slope) where it is no thicker, so nothing
//! acts in a laterally uniform medium

KOKKOS_INLINE_FUNCTION
Real Contrast(const Real tt, const Real tr) {
  return (tt > tr) ? SQR(expm1(tr - tt))*exp(-tr) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayFaceIn
//! \brief face_in: the half range of a thin cell R toward a thick neighbour L at their
//! face in place of R's centre.  A ray of slope a_b (lateral cells per cell crossed) that
//! reaches the face entered R through its side along b from a fraction p_b of the face,
//! p_1 = a_1 z (1 - a_2 z/2), z = min(1, 1/a_1, 1/a_2); where that side's neighbour T is
//! thick the ray carries T's source S, not the intensity at R's centre:
//!   N = H_f - H_R = Contrast_f sum_d w mu_d sum_b p_b Contrast_T (S_T - I_R(d)),
//! Contrast_f of the thick cell ahead: every weight goes to 0 smoothly.  S no more than
//! the rays' J of T, which rises with T's light after a start.  Slots FiSlot: N/J of R,
//! as all the closure's moments; the face flux takes N itself, a source (FaceInSource):
//! the light passes R, so as a share of R's E (dark at a start, E ~ t) it was wrong by
//! O(1) in the first steps, a first-order rest in time.  The same for every geometry: R's
//! own face normals, the cell's widths V/A, chi and S of the ray exchange.  Only cells
//! with a thick neighbour both ahead and beside do any work

void RadiationVet::RayFaceIn() {
  // (under the ray cut the faces below the walk take face_in: line-3y, FvcBelow)
  if (fvc_wire && !(vgd_fvc && fvc_cut)) {   // (dbg_fvc_wire: the walk's face sums carry it; face_in slots NaN)
    FvcWirePoisonSlots(FiSlot(pmy_pack->pmesh->use_cubed_sphere), CLN_NFI);
    return;
  }
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb = pmy_pack->nmb_thispack;
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  const int n = vgd_n, og = vgd_w - indcs.ng, ok = vgd_w - ks;
  const int f0 = FiSlot(pmy_pack->pmesh->use_cubed_sphere);
  auto cs = cln_s;
  auto cv_ = vray_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  // ray_local: dir_ holds the cell's own components (sp, locf 1); cs (2): in the cell's
  // panel frame, to Cartesian first
  const bool loc = (vgd_locf == 1), lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  auto x2v = pmy_pack->pcoord->x2v;
  auto x3v = pmy_pack->pcoord->x3v;
  GhostFill(cln_s, CLN_JR, 1, true, 0, 1);
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  const SolveArgs *px = DevArgs(x, 3);
  if (!cln_fin_n.is_allocated()) {
    cln_fin_n = Kokkos::View<int, DevMemSpace>("cln_fin_n");
  }
  Kokkos::parallel_reduce("cln_face_in",
                          Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nk*nj*ni),
  KOKKOS_LAMBDA(const int t, int &act) {
    const SolveArgs &x = *px;
    const int i = is + t%ni, j = js + (t/ni)%nj, k = ks + (t/(ni*nj))%nk;
    const int m = t/(ni*nj*nk);
    for (int s = 0; s < 6; ++s) {cs(m,f0+s,k,j,i) = 0.0;}
    const Real jr = cs(m,CLN_J,k,j,i);
    if (!(jr > 0.0)) {return;}
    // the contrast and S of the six neighbours, the cell's widths
    Real g[6] = {0.0}, sn[6] = {0.0}, h[3] = {1.0, 1.0, 1.0};
    const Real ch = exp(cv_(m,0,k,j,i));
    bool any = false;
    for (int b = 0; b < x.nf; ++b) {
      const int di = (b == 0), dj = (b == 1), dk = (b == 2);
      h[b] = 2.0*x.vol(m,k,j,i)/(x.area[b](m,k,j,i) + x.area[b](m,k+dk,j+dj,i+di));
      const Real tr = 0.5*h[b]*ch;
      for (int s = 0; s < 2; ++s) {
        if (IsBoundaryFace(x, b, m, k + s*dk, j + s*dj, i + s*di)) {continue;}
        const int q = 2*s - 1;
        g[2*b+s] = Contrast(0.5*h[b]*exp(cv_(m,0,k+q*dk,j+q*dj,i+q*di)), tr);
        sn[2*b+s] = fmin(exp(cv_(m,1,k+q*dk,j+q*dj,i+q*di)),
                         fmax(cs(m,CLN_JR,k+q*dk,j+q*dj,i+q*di), 0.0));
        any = any || (g[2*b+s] > 1.0e-6);
      }
    }
    if (!any) {return;}
    bool on[6] = {false};
    any = false;
    for (int s = 0; s < 2*x.nf; ++s) {   // a face: a thick side besides its own cell?
      Real l = 0.0;
      for (int c = 0; c < 2*x.nf; ++c) {
        if (c/2 != s/2) l = fmax(l, g[c]);
      }
      on[s] = (g[s]*l > 1.0e-8);
      any = any || on[s];
    }
    if (!any) {return;}
    ++act;
    Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (x.sph) {LocalBasis(x2v(m,j), x3v(m,k), e);}
    if (x.cub) {CsFamily(x, m, k, j, i, e);}
    const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
    Real sa[6] = {0.0}, sc[6] = {0.0};
    Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (lcs) {ScLocCsCell(cr_, lp_, m, k+ok, j+og, ec);}
    for (int d = 0; d < n; ++d) {
      Real nu[3], nc[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
      if (lcs) {ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nc);}
      for (int b = 0; b < 3; ++b) {
        nu[b] = loc ? dir_(d,b) : nc[0]*e[b][0] + nc[1]*e[b][1] + nc[2]*e[b][2];
      }
      const Real iv = r[d], w = dir_(d,3);
      for (int a = 0; a < x.nf; ++a) {
        const int s = 2*a + (nu[a] > 0.0);
        const Real mu = fabs(nu[a]);
        if (!on[s] || !(mu > 0.0)) {continue;}
        const int b1 = (a + 1)%3, b2 = (a + 2)%3;
        const Real a1 = (b1 < x.nf) ? fabs(nu[b1])/mu*h[a]/h[b1] : 0.0;
        const Real a2 = (b2 < x.nf) ? fabs(nu[b2])/mu*h[a]/h[b2] : 0.0;
        const Real z = 1.0/fmax(fmax(a1, a2), 1.0);
        const int c1 = 2*b1 + (nu[b1] < 0.0), c2 = 2*b2 + (nu[b2] < 0.0);   // (upstream)
        const Real p1 = (a1 > 0.0) ? a1*z*(1.0 - 0.5*a2*z)*g[c1] : 0.0;
        const Real p2 = (a2 > 0.0) ? a2*z*(1.0 - 0.5*a1*z)*g[c2] : 0.0;
        sa[s] += w*mu*(((a1 > 0.0) ? p1*sn[c1] : 0.0) + ((a2 > 0.0) ? p2*sn[c2] : 0.0));
        sc[s] += w*mu*(p1 + p2)*iv;
      }
    }
    for (int s = 0; s < 2*x.nf; ++s) {
      if (!on[s]) {continue;}
      // (times the face's own contrast: 0 as the neighbour ahead becomes no thicker)
      cs(m,f0+s,k,j,i) = g[s]*(sa[s] - sc[s])/jr;
    }
  }, Kokkos::Sum<int, DevMemSpace>(cln_fin_n));
  if (cln_verbose > 0) {
    int na = 0;
    Kokkos::deep_copy(na, cln_fin_n);
    const Real a = GlobalReduce(static_cast<Real>(na), false);
    const Real b = GlobalReduce(static_cast<Real>(nmb*nk*nj*ni), false);
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> face_in: cycle %d, %.0f of %.0f cells (%.2e)\n",
                  pmy_pack->pmesh->ncycle, a, b, a/b);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayFaceSums
//! \brief ray face fluxes (CLN_FX, F2, F3, F1): sum_d w (n_d . A_f) I_f / A_f and the
//! stress columns in the face basis, A_f the exact closed vector area.
//! Lateral faces carry the upwind intensity; r faces either the rays' own upwind fluxes
//! (rr) or the cell balances marched from the inner face (outer = inner + V chi (S - J,
//! -H) - lateral outflow). A reflecting top
//! spreads the remainder over the column. Cubed sphere: Cartesian momentum

void RadiationVet::RayFaceSums() {
  // (ray_fvc under the ray cut, line-3y: the walk's rows keep its books; this makes the
  // sums of the faces below the walk only (FvcBelow's: cell i below fvc_wcb(m)))
  const bool fwc = vgd_fvc && fvc_cut;
  if (fvc_wire && !fwc) {   // (dbg_fvc_wire: the walk replaces it; its outputs NaN, rays/sc_fvc_wire)
    FvcWirePoisonSlots(CLN_F2, 12);
    if (pmy_pack->pmesh->use_cubed_sphere && cln_s.extent_int(1) > CLN_FH) {
      FvcWirePoisonSlots(CLN_FH, std::min(CLN_KP, cln_s.extent_int(1)) - CLN_FH);
    }
    return;
  }
  BookX1Finish();   // (ray_book_lite on sp / cs: the sweep's x1 crossings)
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto fcb_ = fwc ? fvc_wcb : DvceArray1D<int>();
  const int isw = is;
  auto wk = [=] KOKKOS_FUNCTION (const int m, const int i) -> bool {
    return fwc && (i - isw) >= fcb_(m);
  };
  const int n = vgd_n, og = vgd_w - indcs.ng, ok = vgd_w - ks;
  auto vi_ = vgd_i;
  auto fi_ = cln_fvi;
  auto dir_ = vgd_dir;
  // ray_local: direction d's Cartesian components where its light is taken, from its
  // local components in that place's basis e (a face's: today's face basis)
  const bool loc = (vgd_locf == 1);
  auto cart = [=] KOKKOS_FUNCTION (const int d, const Real e[3][3], Real nv[3]) {
    if (loc) {
      ScLocCartE(dir_(d,0), dir_(d,1), dir_(d,2), e, nv);
    } else {
      for (int c = 0; c < 3; ++c) {nv[c] = dir_(d,c);}
    }
  };
  // ray_local on cs (locf 2): a cell's light in the cell's own panel frame (band
  // position (m, kb, jb), rays/sc_loc_frame.hpp); at a face each side's leaving light
  // in its own frame (two panels at a seam share no face basis)
  const bool lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  auto cellf = [=] KOKKOS_FUNCTION (const int m, const int kb, const int jb,
                                    Real ec[3][3]) {
    if (lcs) {
      ScLocCsCell(cr_, lp_, m, kb, jb, ec);
    } else {
      for (int b = 0; b < 3; ++b) {
        for (int c = 0; c < 3; ++c) ec[b][c] = (b == c) ? 1.0 : 0.0;
      }
    }
  };
  // direction d's Cartesian n: cs local in the cell frame ec, else cart (face basis e)
  auto cartC = [=] KOKKOS_FUNCTION (const int d, const Real e[3][3], const Real ec[3][3],
                                    Real nv[3]) {
    if (lcs) {
      ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nv);
    } else {
      cart(d, e, nv);
    }
  };
  auto cw_ = vgd_cs;
  auto x3f = pmy_pack->pcoord->xx3f;
  auto x3v = pmy_pack->pcoord->x3v;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto m3_ = vgd_m3;
  auto w3_ = vgd_w3;
  const bool wint = vgd_wint;
  auto cs = cln_s;
  const bool f1 = cln_s.extent_int(1) > CLN_F1 &&   // the cubed sphere's CLN_F1
                  pmy_pack->pmesh->use_cubed_sphere;
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  // args in device memory: light launches
  cln_gdx = DevArgs(x, 3);
  const SolveArgs *px = cln_gdx;
  // nx3 = 1 (axisymmetric): no phi boundary; the low phi face's upwind cell is the cell
  // itself through the wall map, the high face carries the low one's sums in its basis
  const bool axi = !pmy_pack->pmesh->three_d && x.sph;
  // (axi: the cell's phi width w; ray_foot = overlap folds 3-D columns of the rays' width
  // dw (ScInit), the band's next column the cell turned by dw; else dw = w)
  const auto &msz = pmy_pack->pmesh->mesh_size;
  const bool fo = axi && vgd_lg.on;
  const Real w = msz.x3max - msz.x3min, dw = fo ? vgd_lg.dx3 : w;
  const Real sw = std::sin(0.5*w)/(0.5*w), sdw = std::sin(0.5*dw)/(0.5*dw);
  auto bnd = [=] KOKKOS_FUNCTION (const int dir, const int m, const int k, const int j,
                                  const int i) {
    const SolveArgs &x = *px;
    return !(axi && dir == 2) && IsBoundaryFace(x, dir, m, k, j, i);
  };
  // inner face: no flux if reflecting, else outward beams from the emission (VetBcEmit)
  // or the first cell, inward beams from the first cell
  const bool open = (ibc_x1min != VET_IBC_REFLECT);
  const bool emi = VetBcEmit();
  const Real iemit = VetBathLo();
  const Real ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  const bool rwsc[2] = {!open, ibc_x1max == VET_IBC_REFLECT};
  auto bmi = ibm_i;
  const int bmn = ibm_nr, bmr[4] = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  // intensities in the mesh layout with ghosts (re-indexed by the wall map at a periodic
  // seam)
  const int ns2 = 1, doff = 0;
  // gl (sp: no reflecting top): vgd_i itself plus exchanged first ghost layers, low
  // theta, phi only (cubed sphere, six: all faces; x1g, several radial MeshBlocks without
  // the sweep's r faces: also low, high r), in direction chunks
  const bool six = x.cub && vgd_nb1 == 1 && !cln_scmem;
  const bool gl = (x.sph && !axi && pmy_pack->pmesh->three_d && !cln_scmem) || six;
  const bool x1g = gl && !six && vgd_nb1 > 1;
  RayIntensity gi{vi_, DvceArray5D<Real>(), ok, og, ks, js, six, ke, je, is, ie, x1g};
  if (gl) {
    const int ng = indcs.ng;
    // cubed sphere: chunks of clean_halo_vars/4, the build's largest scratch
    const int nc = std::min(n, six ? std::max(cln_hmax/4, 1) : cln_hmax);
    const int nt = std::max(ke - ks + 1, je - js + 1);
    // persistent scratch; gl's unwritten rows stay zero, ch is written before read
    const int ns = six ? 6 : (x1g ? 4 : 2), nl = std::max(cs.extent_int(4), je - js + 1);
    if (marena_gl >= 0) {
      cln_gdgl = DvceArray5D<Real>(marena.data() + marena_gl, nmb1 + 1, n, ns, nt, nl);
      Kokkos::deep_copy(DevExeSpace(), cln_gdgl, 0.0);
    } else {
      cln_gdgl = ScratchView<DvceArray5D<Real>>("cln_gd_gl", nmb1 + 1, n, ns, nt, nl);
    }
    gi.gl = cln_gdgl;
    // over (six) cln_st off the arena, or the arena above the intensities, where it
    // fits: dead here
    const std::size_t nch = static_cast<std::size_t>(nmb1 + 1)*nc*cs.extent_int(2)*
                            cs.extent_int(3)*cs.extent_int(4);
    const bool ost = six && cln_st.span() >= nch && !MemArenaIn(cln_st.data());
    Real *const oa = MemArenaBuild(nch);
    if (oa != nullptr) ScratchMap<DvceArray5D<Real>>().erase("cln_gd_ch");
    Real *const at = ost ? cln_st.data() : oa;
    const int c3 = cs.extent_int(2), c2 = cs.extent_int(3), c1 = cs.extent_int(4);
    auto ch = (at != nullptr) ? DvceArray5D<Real>(at, nmb1 + 1, nc, c3, c2, c1)
            : six ?
              DvceArray5D<Real>("cln_gd_ch", nmb1 + 1, nc, c3, c2, c1)
            : ScratchView<DvceArray5D<Real>>("cln_gd_ch", nmb1 + 1, nc, c3, c2, c1);
    auto gg = gi.gl;
    for (int d0 = 0; d0 < n; d0 += nc) {
      const int nd = std::min(nc, n - d0);
      // only the ng layers the exchange reads
      SolveFor("cln_gd_chc", nmb1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        if (j >= js + ng && j <= je - ng && k >= ks + ng && k <= ke - ng &&
            !((six || x1g) && (i < is + ng || i > ie - ng))) {
          return;
        }
        const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
        for (int c = 0; c < nd; ++c) ch(m,c,k,j,i) = r[d0+c];
      });
      GhostFill(ch, 0, nd, true, 0, 1);   // glc, glr read the first layer
      par_for("cln_gd_glc", DevExeSpace(), 0, nmb1, 0, nd - 1, 0, nt - 1, is, ie,
      KOKKOS_LAMBDA(const int m, const int c, const int t, const int i) {
        if (t <= ke - ks) gg(m,d0+c,0,t,i) = ch(m,c,ks+t,js-1,i);
        if (t <= je - js) gg(m,d0+c,1,t,i) = ch(m,c,ks-1,js+t,i);
        if (six && t <= ke - ks) gg(m,d0+c,2,t,i) = ch(m,c,ks+t,je+1,i);
        if (six && t <= je - js) gg(m,d0+c,3,t,i) = ch(m,c,ke+1,js+t,i);
      });
      if (!six && !x1g) continue;
      const int sx = six ? 4 : 2;   // the low r side's row
      par_for("cln_gd_glr", DevExeSpace(), 0, nmb1, 0, nd - 1, ks, ke, js, je,
      KOKKOS_LAMBDA(const int m, const int c, const int k, const int j) {
        gg(m,d0+c,sx,k-ks,j-js) = ch(m,c,k,j,is-1);
        gg(m,d0+c,sx+1,k-ks,j-js) = ch(m,c,k,j,ie+1);
      });
    }
  } else {
    if (cln_fvi.extent_int(1) != ns2*n) {
      RV_REALLOC(cln_fvi, nmb1 + 1, ns2*n, cs.extent_int(2),
                      cs.extent_int(3), cs.extent_int(4));
    }
    fi_ = cln_fvi;
    SolveFor("cln_gd_copy", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int d = 0; d < n; ++d) fi_(m,doff+d,k,j,i) = vi_(m,d,k+ok,j+og,i);
    });
    GhostFill(cln_fvi, doff, n);
  }
  // the walls that turn the set: the factors of the wall cells (ScWallFac) with their
  // ghosts, by side; a seam face's incoming outward beams take them
  const bool wfo = vgd_wf.on;
  DvceArray5D<Real> wf_;
  auto gs_ = vgd_wf.gs;
  auto br_ = vgd_mrt.c;
  if (wfo) {
    wf_ = DvceArray5D<Real>("cln_gd_wf", nmb1 + 1, 4, cs.extent_int(2), cs.extent_int(3),
                            cs.extent_int(4));
    Kokkos::deep_copy(DevExeSpace(), wf_, 1.0);
    if (vgd_wf.sl.is_allocated()) {
      auto c_ = vgd_wsc;
      const ScWallFac wf = vgd_wf;
      par_for("cln_gd_wfs", DevExeSpace(), 0, nmb1, 0, 3, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int s, const int k, const int j, const int i) {
        const int r = wf.sl(m,k-ks,j-js,s);
        if (r > 0) {wf_(m,s,k,j,i) = wf.Scale(r, ScDirRow(vi_, m, k+ok, j+og, i));}
      });
    }
    GhostFill(wf_, 0, 4, true, 0, 1);
  }
  auto inten = [=] KOKKOS_FUNCTION (const int m, const int d, const int k, const int j,
                                    const int i) {
    return gl ? gi(m,d,k,j,i) : fi_(m,doff+d,k,j,i);
  };
  // vector area of the low face normal to dir and the local basis there
  auto face = [=] KOKKOS_FUNCTION (const int dir, const int m, const int k, const int j,
                                   const int i, Real a[3], Real e[3][3]) {
    const SolveArgs &x = *px;
    FaceVector(x, x3f, dir, m, k, j, i, a);
    Real pf = (dir == 2) ? x3f(m,k) : x3v(m,k);
    if (axi && dir < 2) {
      // nx3 = 1, the axisymmetric cell: overlap, w/dw 3-D cells of width dw (horizontal
      // parts sinc(dw/2)/sinc(w/2)); corners, the local frame at the cell's phi (|A|
      // e(phi_c), 1/sinc(w/2)); the phi faces alike (at phi_c -+ dw/2, w/dw; corners at
      // the cell's edges, 1/sinc(w/2)), so the cell's vector areas still close
      a[0] *= (fo ? sdw : 1.0)/sw;
      a[1] *= (fo ? sdw : 1.0)/sw;
    } else if (axi) {
      const Real g = sqrt(a[0]*a[0] + a[1]*a[1])*(fo ? w/dw : 1.0/sw);
      if (fo) pf = x3v(m,ks) + ((k > ks) ? 0.5 : -0.5)*dw;
      a[0] = -g*sin(pf);
      a[1] = g*cos(pf);
    }
    if (x.sph) {
      LocalBasis((dir == 1) ? x.x2f(m,j) : x.x2v(m,j), pf, e);
      return;
    }
    for (int b = 0; b < 3; ++b) {
      for (int c = 0; c < 3; ++c) e[b][c] = (b == c) ? 1.0 : 0.0;
    }
  };
  // beam of direction d through the low lateral face of vector area a (not a boundary);
  // gl: ro, ru the rows of the cell and its lower neighbour
  auto lat = [=] KOKKOS_FUNCTION (const int dir, const int m, const int k, const int j,
                                  const int i, const int d, const Real a[3],
                                  const DirRow &ro, const DirRow &ru) {
    const SolveArgs &x = *px;
    const Real f = dir_(d,0)*a[0] + dir_(d,1)*a[1] + dir_(d,2)*a[2];
    const int kl = k - (dir == 2), jl = j - (dir == 1);
    if (!(f > 0.0)) return f*(gl ? ro[d] : inten(m, d, k, j, i));
    if (axi && dir == 2) return f*inten(m, mp_(m,kl+ok,j+og,d), k, j, i);
    const bool seam = (dir == 1) ? (j == js && x.mbc(m,2) == BoundaryFlag::periodic)
                                 : (k == ks && x.mbc(m,4) == BoundaryFlag::periodic);
    if (!seam || wl_(m,kl+ok,jl+og) == 0)
      return f*(gl ? ru[d] : inten(m, d, kl, jl, i));
    if (!wint) {
      const int e = mp_(m,kl+ok,jl+og,d);
      return f*(gl ? ru[e] : inten(m, e, kl, jl, i));
    }
    Real v = 0.0;
    for (int t = 0; t < m3_.nt; ++t) {
      v += w3_(m,kl+ok,jl+og,d,t)*inten(m, m3_(m,kl+ok,jl+og,d,t), kl, jl, i);
    }
    if (wfo && gs_(m,kl+ok,jl+og) >= 0 && br_(m,kl+ok,jl+og,d) != 0) {
      v *= wf_(m,gs_(m,kl+ok,jl+og),kl,jl,i);
    }
    return f*v;
  };
  // (ray_local: lat with the face basis ef, its own kernel below)
  auto latL = [=] KOKKOS_FUNCTION (const int dir, const int m, const int k, const int j,
                                  const int i, const int d, const Real a[3],
                                  const Real ef[3][3], const DirRow &ro,
                                  const DirRow &ru) {
    const SolveArgs &x = *px;
    Real nv[3];
    cart(d, ef, nv);
    const Real f = nv[0]*a[0] + nv[1]*a[1] + nv[2]*a[2];
    const int kl = k - (dir == 2), jl = j - (dir == 1);
    if (!(f > 0.0)) return f*(gl ? ro[d] : inten(m, d, k, j, i));
    if (axi && dir == 2) return f*inten(m, mp_(m,kl+ok,j+og,d), k, j, i);
    const bool seam = (dir == 1) ? (j == js && x.mbc(m,2) == BoundaryFlag::periodic)
                                 : (k == ks && x.mbc(m,4) == BoundaryFlag::periodic);
    if (!seam || wl_(m,kl+ok,jl+og) == 0)
      return f*(gl ? ru[d] : inten(m, d, kl, jl, i));
    if (!wint) {
      const int e = mp_(m,kl+ok,jl+og,d);
      return f*(gl ? ru[e] : inten(m, e, kl, jl, i));
    }
    Real v = 0.0;
    for (int t = 0; t < m3_.nt; ++t) {
      v += w3_(m,kl+ok,jl+og,d,t)*inten(m, m3_(m,kl+ok,jl+og,d,t), kl, jl, i);
    }
    if (wfo && gs_(m,kl+ok,jl+og) >= 0 && br_(m,kl+ok,jl+og,d) != 0) {
      v *= wf_(m,gs_(m,kl+ok,jl+og),kl,jl,i);
    }
    return f*v;
  };
  // vet_gd_wall_sym / vet_gd_theta_seam_sym: a seam face's sums q averaged with those
  // seen from the other side (own beams exact, incoming via the mirrored wall map)
  const bool wsx = vgd_wsx, wst = vgd_wst;
  const Real wsc = cos(vgd_wsw), wss = sin(vgd_wsw);
  auto mi_ = vgd_mir;
  auto mz_ = vgd_mirz;
  auto seam2 = [=] KOKKOS_FUNCTION (const int dir, const int m, const int k, const int j,
                                    const int i, const Real a[3], const Real e[3][3],
                                    const Real ar, Real q[4]) {
    const SolveArgs &x = *px;
    const int p = (dir == 2) ? 1 : 0;
    if (!(p ? wsx : wst) || (p ? (k != ks) : (j != js)) ||
        x.mbc(m, p ? 4 : 2) != BoundaryFlag::periodic ||
        wl_(m,k-p+ok,j-1+p+og) == 0) {return;}
    // the other side's face vector b and basis eb: phi, rotated about z by W; theta,
    // Z = diag(1, 1, -1): b = -Z a, eb = (Z e_r, -Z e_theta, Z e_phi)
    Real b[3], eb[3][3], s[4] = {0.0}, qb[4];
    for (int c = 0; c < 3; ++c) {
      const Real zc = (c == 2) ? -1.0 : 1.0;
      b[c] = p ? ((c == 0) ? wsc*a[0] - wss*a[1] : (c == 1) ? wss*a[0] + wsc*a[1] : a[2])
               : -zc*a[c];
      for (int t = 0; t < 3; ++t) {
        eb[t][c] = p ? ((c == 0) ? wsc*e[t][0] - wss*e[t][1]
                                 : (c == 1) ? wss*e[t][0] + wsc*e[t][1] : e[t][2])
                     : ((t == 1) ? -zc : zc)*e[t][c];
      }
    }
    const int kl = k - p, jl = j - 1 + p;
    for (int d = 0; d < n; ++d) {
      const Real f = dir_(d,0)*b[0] + dir_(d,1)*b[1] + dir_(d,2)*b[2];
      const int dm = p ? mi_(d) : mz_(d);
      Real v = (f > 0.0) ? inten(m, d, kl, jl, i) : 0.0;
      for (int t = 0; t < m3_.nt && !(f > 0.0); ++t) {
        const int r = m3_(m,kl+ok,jl+og,dm,t);
        v += w3_(m,kl+ok,jl+og,dm,t)*inten(m, p ? mi_(r) : mz_(r), k, j, i);
      }
      // (the other side's ghost: this cell's light, by the wall it lies at)
      if (wfo && !(f > 0.0) && gs_(m,kl+ok,jl+og) >= 0 && br_(m,kl+ok,jl+og,dm) != 0) {
        v *= wf_(m,2*p,k,j,i);
      }
      const Real w = dir_(d,3)*f*v;
      s[0] += w;
      for (int t = 0; t < 3; ++t) s[1+t] += w*dir_(d,t);
    }
    for (int t = 0; t < 4; ++t) {
      qb[t] = (t == 0) ? s[0]/ar
                       : (eb[t-1][0]*s[1] + eb[t-1][1]*s[2] + eb[t-1][2]*s[3])/ar;
      q[t] = 0.5*(q[t] + qb[t]);
    }
  };
  // beam sums through the face per unit area (basis e, area ar)
  auto add = [=] KOKKOS_FUNCTION (const Real e[3][3], const Real ar, const int d,
                                  const Real f, Real q[4]) {
    const Real w = dir_(d,3)*f/ar;
    q[0] += w;
    for (int b = 0; b < 3; ++b) {
      q[1+b] += w*(dir_(d,0)*e[b][0] + dir_(d,1)*e[b][1] + dir_(d,2)*e[b][2]);
    }
  };
  // the same with Cartesian momentum, projected and divided by ar once per face (proj)
  auto addc = [=] KOKKOS_FUNCTION (const int d, const Real f, Real s[4]) {
    const Real w = dir_(d,3)*f;
    s[0] += w;
    for (int c = 0; c < 3; ++c) s[1+c] += w*dir_(d,c);
  };
  auto addcL = [=] KOKKOS_FUNCTION (const int d, const Real ef[3][3], const Real f,
                                   Real s[4]) {
    const Real w = dir_(d,3)*f;
    Real nv[3];
    cart(d, ef, nv);
    s[0] += w;
    for (int c = 0; c < 3; ++c) s[1+c] += w*nv[c];
  };
  // (cs local: n from the cell frame ec)
  auto addcC = [=] KOKKOS_FUNCTION (const int d, const Real e[3][3], const Real ec[3][3],
                                    const Real f, Real s[4]) {
    const Real w = dir_(d,3)*f;
    Real nv[3];
    cartC(d, e, ec, nv);
    s[0] += w;
    for (int c = 0; c < 3; ++c) s[1+c] += w*nv[c];
  };
  auto proj = [=] KOKKOS_FUNCTION (const Real e[3][3], const Real ar, const Real s[4],
                                   Real q[4]) {
    // (a face of area 0, the pole's theta face: carries nothing, no 0/0)
    if (!(ar > 0.0)) {for (int c = 0; c < 4; ++c) q[c] = 0.0; return;}
    q[0] = s[0]/ar;
    for (int b = 0; b < 3; ++b) q[1+b] = (e[b][0]*s[1] + e[b][1]*s[2] + e[b][2]*s[3])/ar;
  };
  // a mirror r face, per unit area: no energy, twice the normal momentum of cell ic's
  // beams that hit it (sign sg), no tangential part
  auto mirror = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i,
                                     const int ic, const Real sg, Real q[4]) {
    const SolveArgs &x = *px;
    Real a[3], e[3][3], w[4] = {0.0}, nf[3], wn = 0.0;
    face(0, m, k, j, i, a, e);
    for (int d = 0; d < n; ++d) {
      const Real f = dir_(d,0)*a[0] + dir_(d,1)*a[1] + dir_(d,2)*a[2];
      const Real tr = inten(m, d, k, j, ic);
      if (sg*f > 0.0) add(e, x.area[0](m,k,j,i), d, 2.0*f*tr, w);
    }
    for (int b = 0; b < 3; ++b) nf[b] = NumFaceDirs(x, b, 0, m, k, j, i);
    for (int b = 0; b < 3; ++b) wn += w[1+b]*nf[b];
    q[0] = 0.0;
    for (int b = 0; b < 3; ++b) q[1+b] = wn*nf[b];
  };
  // with gl: a cell's low lateral faces and low r face in one pass over the directions
  // (cln_gd_fs), each sum in the order of the separate kernels; r boundaries,
  // cubed-sphere high faces and seams in kernels of their own
  // (cs local: the separate lateral and r face kernels, each side in its own frame)
  const bool fs = gl && !axi && !lcs;
  // ray_book_lat (sp): the sweep's books (cln_fadd 4 - 11, ScBookLat: each line's light
  // less the face's upwind light) added to the upwind sums; a boundary face none
  const bool bkl = vgd_bkl && vgd_blite && vgd_jlx && x.sph &&
                   cln_fadd.extent_int(0) > nmb1 && cln_fadd.extent_int(1) >= 12;
  // a lateral face of cell (k,j,i): the low (up 0), or cubed sphere the MeshBlock's high
  // one (CLN_FH of its last cell)
  auto latf = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i,
                                   const int dir, const int up) {
    const SolveArgs &x = *px;
    const int kf = k + up*(dir == 2), jf = j + up*(dir == 1);
    Real q[4], sc[4] = {0.0}, a[3], e[3][3];
    face(dir, m, kf, jf, i, a, e);
    const bool bd = bnd(dir, m, kf, jf, i);
    const Real ar = x.area[dir](m,kf,jf,i);
    const DirRow ro = gl ? gi.At(m, kf, jf, i) : DirRow{nullptr, 0};
    const DirRow ru = (gl && !bd) ? gi.At(m, kf - (dir == 2), jf - (dir == 1), i)
                                    : DirRow{nullptr, 0};
    if (lcs) {
      // each side's leaving light in its own frame (no seam maps on cs).  The two sides'
      // sets are rings about their own cells' r_hat, not symmetric about this face's
      // normal (the gnomonic grid is not orthogonal: least at a panel's centre, most at
      // its edges), so their half moments about a, sum w max(+-n.a, 0), differ: an
      // isotropic field's two half fluxes did not cancel (geo_exact_cs uniform_w E
      // 2.5e-3 through the thin share).  Each side's sums are scaled to the isotropic
      // half moment |a|/4: an isotropic field's face flux exactly 0 (the r faces: one
      // set, the column's, exact already)
      const int kl = kf - (dir == 2), jl = jf - (dir == 1);
      Real eo[3][3], eu[3][3];
      cellf(m, kf+ok, jf+og, eo);
      cellf(m, kl+ok, jl+og, eu);
      // (the momentum likewise: each side's isotropic momentum flux, sum w (n.a) n, set to
      // a/6 through the side's flux-weighted mean light: P.a of an isotropic field exact)
      Real so[4] = {0.0, 0.0, 0.0, 0.0}, su[4] = {0.0, 0.0, 0.0, 0.0}, hmo = 0.0, hmu = 0.0;
      Real mo[3] = {0.0, 0.0, 0.0}, mu3[3] = {0.0, 0.0, 0.0};
      for (int d = 0; d < n && !bd; ++d) {
        Real no[3], nu[3];
        ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), eo, no);
        ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), eu, nu);
        const Real fo = no[0]*a[0] + no[1]*a[1] + no[2]*a[2];
        const Real fu = nu[0]*a[0] + nu[1]*a[1] + nu[2]*a[2];
        if (!(fo > 0.0)) {
          addcC(d, e, eo, fo*(gl ? ro[d] : inten(m, d, kf, jf, i)), so);
          hmo -= dir_(d,3)*fo;
          for (int c = 0; c < 3; ++c) {mo[c] += dir_(d,3)*fo*no[c];}
        }
        if (fu > 0.0) {
          addcC(d, e, eu, fu*(gl ? ru[d] : inten(m, d, kl, jl, i)), su);
          hmu += dir_(d,3)*fu;
          for (int c = 0; c < 3; ++c) {mu3[c] += dir_(d,3)*fu*nu[c];}
        }
      }
      const Real hq = 0.25*sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
      const Real zo = (hmo > 0.0) ? hq/hmo : 1.0, zu = (hmu > 0.0) ? hq/hmu : 1.0;
      const Real io = (hmo > 0.0) ? -so[0]/hmo : 0.0, iu = (hmu > 0.0) ? su[0]/hmu : 0.0;
      sc[0] = zo*so[0] + zu*su[0];
      for (int c = 0; c < 3; ++c) {
        sc[1+c] = so[1+c] + io*(a[c]/6.0 - mo[c]) + su[1+c] + iu*(a[c]/6.0 - mu3[c]);
      }
    } else {
      for (int d = 0; d < n; ++d) {
        addc(d, bd ? 0.0 : lat(dir, m, kf, jf, i, d, a, ro, ru), sc);
      }
    }
    proj(e, ar, sc, q);
    if (!bd && !up) {seam2(dir, m, kf, jf, i, a, e, ar, q);}
    const int nf = up ? CLN_FH + 4*(dir - 1) : ((dir == 1) ? CLN_F2 : CLN_F3);
    for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,nf+c,k,j,i) = q[c];
  };
  for (int dir = 1; dir < 3 && !fs; ++dir) {
    if (!x.sph && dir >= x.nf) continue;
    SolveForK("cln_gd_lat", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      latf(m, k, j, i, dir, 0);
      if (px->cub && ((dir == 1) ? j == je : k == ke)) latf(m, k, j, i, dir, 1);
    });
  }
  // (ray_book_lite: its additive face terms on the finished lateral sums, cln_fadd; a
  // host-side test: nothing launched without them)
  auto fadd_lat = [&]() {
    if (cln_fadd.extent_int(0) <= nmb1 || cln_fadd.extent_int(1) < 12) return;
    auto fa = cln_fadd;
    const bool cub = x.cub;
    par_for("cln_gd_fadd", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (wk(m, i)) {return;}
      const bool z2 = bkl && bnd(1, m, k, j, i), z3 = bkl && bnd(2, m, k, j, i);
      for (int c = 0; c < 4; ++c) {
        cs(m,CLN_F2+c,k,j,i) += z2 ? 0.0 : fa(m,4+c,k,j,i);
        cs(m,CLN_F3+c,k,j,i) += z3 ? 0.0 : fa(m,8+c,k,j,i);
      }
      // (cubed sphere: a MeshBlock's high faces in its last cells, CLN_FH)
      if (cub && j == je) {for (int c = 0; c < 4; ++c) cs(m,CLN_FH+c,k,j,i) += fa(m,4+c,k,j+1,i);}
      if (cub && k == ke) {for (int c = 0; c < 4; ++c) cs(m,CLN_FH+4+c,k,j,i) += fa(m,8+c,k+1,j,i);}
    });
  };
  if (!fs) fadd_lat();
  if (!fs) GhostFill(cln_s, CLN_F2, 4);
  if (!fs) GhostFill(cln_s, CLN_F3, 4);
  // rr (spherical polar, Cartesian slab): r faces carry the rays' own upwind fluxes, not
  // the balance march, which loses the diffusion flux of thick cells in V chi (S - J)
  const bool rr = x.sph || (vgd_slab == 1);
  // (ray_slope: both cells' light at the r face, RayCarry; not the slab)
  const bool car = cln_rslope && (x.sph || x.cub), dop = ScDop(), sph = x.sph || x.cub;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  // (ray_jiang_lean: rflux as cln_gd_fs_lj; the cubed sphere: ray_local's, vgd_locf 2)
  const bool jl = vgd_jlx && (vgd_locf == 1);
  auto rflux = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i,
                                    Real q[4]) {
    const SolveArgs &x = *px;
    Real a[3], e[3][3], sc[4] = {0.0}, sv[4] = {0.0};
    Real hl = 0.0, hr = 0.0, xa = 0.0, xb = 0.0;
    face(0, m, k, j, i, a, e);
    // (ray_jiang_lean: as cln_gd_fs_lj, to the last bit: the face vector in the face's
    // basis al, dir_'s local components read in it, the sums in it)
    Real al[3] = {a[0], a[1], a[2]};
    if (jl) {
      for (int r = 0; r < 3; ++r) {al[r] = e[r][0]*a[0] + e[r][1]*a[1] + e[r][2]*a[2];}
    }
    // reflecting x1 face: mirror images of the leaving beams (FvMirror), scaled so the
    // face returns the energy it receives
    const int ic = (i == is) ? is : ie;
    const Real sg = (i == is) ? -1.0 : 1.0, an = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
    const Real t[3] = {a[0]/an, a[1]/an, a[2]/an};
    const bool msc = IsBoundaryFace(x, 0, m, k, j, i) && rwsc[i != is];
    Real sm = 1.0, ho = 0.0, hm = 0.0, u;
    for (int d = 0; d < n && msc; ++d) {
      const int r = FvMirror(dir_, 0, n, d, t, sg, u);
      if (r < 0) ho += dir_(d,3)*u*inten(m, d, k, j, ic);
      if (r >= 0) hm += dir_(d,3)*u*inten(m, r, k, j, ic);
    }
    if (ho > 0.0 && hm > 0.0) sm = ho/hm;
    const DirRow rl = gl ? gi.At(m, k, j, i - 1) : DirRow{nullptr, 0};
    const DirRow rh = gl ? gi.At(m, k, j, i) : DirRow{nullptr, 0};
    const bool cy = car && !IsBoundaryFace(x, 0, m, k, j, i);
    // (as the inner faces' kernel, to the last bit)
    const Real ia = 1.0/an;
    RayCarry at(cy, cw_, x1v, x1f, dop, sph, m, k+ok, j+og, i);
    if (jl && cy) {at.Turn(e);}
    Real ec[3][3];   // (cs local: the column's frame, both cells of an r face)
    cellf(m, k+ok, j+og, ec);
    Real mul = -2.0, l0 = 0.0, l1 = 0.0;   // (jl: the ring's mu and paths)
    for (int d = 0; d < n; ++d) {
      Real nv[3];
      if (jl) {
        for (int c = 0; c < 3; ++c) {nv[c] = dir_(d,c);}
      } else {
        cartC(d, e, ec, nv);
      }
      const Real f = nv[0]*al[0] + nv[1]*al[1] + nv[2]*al[2];
      Real iv = gl ? ((f > 0.0) ? rl[d] : rh[d])
                   : inten(m, d, k, j, (f > 0.0) ? i - 1 : i);
      if (cy) {
        Real v, tr;
        const Real il = gl ? rl[d] : inten(m, d, k, j, i - 1);
        const Real ir = gl ? rh[d] : inten(m, d, k, j, i);
        if (jl) {
          if (nv[0] != mul) {mul = nv[0]; at.Paths(mul, l0, l1);}
          at(il, ir, mul, l0, l1, nv[0], nv[1], nv[2], iv, v, tr);
        } else {
          at(il, ir, f*ia, nv[0], nv[1], nv[2], iv, v, tr);
        }
        xa += dir_(d,3)*fabs(f)*tr;
        xb += dir_(d,3)*fabs(f)*iv;
        hl += dir_(d,3)*f*il;
        hr += dir_(d,3)*f*ir;
        if (jl) {
          addc(d, f*v, sv);
        } else {
          addcC(d, e, ec, f*v, sv);
        }
      }
      if (IsBoundaryFace(x, 0, m, k, j, i)) {   // the sweep's x1 boundary
        const Real s0 = exp(cw_(m,1,k+ok,j+og,is));
        iv = (i == is) ? ((f > 0.0) ? (emi ? iemit : s0) : iv)
                       : ((f > 0.0) ? iv : ihi);
        for (int q = 0; q < bmn && i == is && f > 0.0; ++q) {
          if (d == bmr[q]) iv += bmi(m,q,(bmi.extent_int(2) > 1) ? k - ks : 0,j - js);
        }
        const int r = msc ? FvMirror(dir_, 0, n, d, t, sg, u) : -1;
        if (r >= 0) iv = sm*inten(m, r, k, j, ic);
      }
      if (jl) {
        addc(d, f*iv, sc);
      } else {
        addcC(d, e, ec, f*iv, sc);
      }
    }
    // the face's sums, not per area (ray_jiang_lean: already in the face's basis)
    auto pr = [&](const Real sx[4], Real qx[4]) {
      if (jl) {
        for (int c = 0; c < 4; ++c) qx[c] = sx[c]/1.0;
      } else {
        proj(e, 1.0, sx, qx);
      }
    };
    pr(sc, q);
    if (cy) {
      const Real sf[4] = {q[0], q[1], q[2], q[3]};
      Real w[4];
      pr(sv, w);
      at.Sum(sf, w, hl, hr, (xb > 0.0) ? fmin(xa/xb, 1.0) : 1.0, q);
    }
  };
  auto xf_ = vgd_x1f;
  auto qb_ = vgd_x1b;
  auto qr_ = vgd_x1r;
  const int nj = je - js + 1, nkj = (ke - ks + 1)*nj;
  // the rays' r face fluxes rf, all faces at once (the columns only read them); cubed
  // sphere: above the lowest face, no march there
  const bool rf_on = rr || x.cub;
  const int nk = ke - ks + 1, i1 = 0;   // (every r face from rflux, the lowest too)
  // (over the arena above the intensities where it fits, as cln_gd_ch)
  const int rm = rf_on ? nmb1 + 1 : 1, rk = rf_on ? nk : 1, rj = rf_on ? nj : 1;
  const int ri = rf_on ? ie - is + 2 : 1;
  Real *const oa = MemArenaBuild(static_cast<std::size_t>(rm)*4*rk*rj*ri);
  if (oa != nullptr) ScratchMap<DvceArray5D<Real>>().erase("cln_gd_rf");
  DvceArray5D<Real> rf = (oa != nullptr) ? DvceArray5D<Real>(oa, rm, 4, rk, rj, ri)
                       : ScratchView<DvceArray5D<Real>>("cln_gd_rf", rm, 4, rk, rj, ri);
  Kokkos::deep_copy(DevExeSpace(), rf, 0.0);
  if (fs) {
    if (!loc) {
    SolveForK<ATHENA_LB_GD_FS>("cln_gd_fs", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const bool rb = (i == is);
      Real a1[3], a2[3], a0[3] = {0.0}, e[3][3], q[4];
      Real s1[4] = {0.0}, s2[4] = {0.0}, s0[4] = {0.0}, sv[4] = {0.0};
      Real hl = 0.0, hr = 0.0, xa = 0.0, xb = 0.0;
      const bool b1 = bnd(1, m, k, j, i), b2 = bnd(2, m, k, j, i);
      const DirRow ro = gi.At(m, k, j, i);
      const DirRow u1 = b1 ? DirRow{nullptr, 0} : gi.At(m, k, j - 1, i);
      const DirRow u2 = b2 ? DirRow{nullptr, 0} : gi.At(m, k - 1, j, i);
      const DirRow rl = rb ? DirRow{nullptr, 0} : gi.At(m, k, j, i - 1);
      FaceVector(x, x3f, 1, m, k, j, i, a1);
      FaceVector(x, x3f, 2, m, k, j, i, a2);
      if (!rb) FaceVector(x, x3f, 0, m, k, j, i, a0);
      const RayCarry at(car && !rb, cw_, x1v, x1f, dop, sph, m, k+ok, j+og, i);
      const Real ia = rb ? 0.0 : 1.0/sqrt(a0[0]*a0[0] + a0[1]*a0[1] + a0[2]*a0[2]);
      for (int d = 0; d < n; ++d) {
        addc(d, b1 ? 0.0 : lat(1, m, k, j, i, d, a1, ro, u1), s1);
        addc(d, b2 ? 0.0 : lat(2, m, k, j, i, d, a2, ro, u2), s2);
        if (!rb) {
          const Real f = dir_(d,0)*a0[0] + dir_(d,1)*a0[1] + dir_(d,2)*a0[2];
          Real iv = (f > 0.0) ? rl[d] : ro[d], v;
          if (car) {
            Real tr;
            at(rl[d], ro[d], f*ia, dir_(d,0), dir_(d,1), dir_(d,2), iv, v, tr);
            xa += dir_(d,3)*fabs(f)*tr;
            xb += dir_(d,3)*fabs(f)*iv;
            addc(d, f*v, sv);
            hl += dir_(d,3)*f*rl[d];
            hr += dir_(d,3)*f*ro[d];
          }
          addc(d, f*iv, s0);
        }
      }
      face(1, m, k, j, i, a1, e);
      proj(e, x.area[1](m,k,j,i), s1, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F2+c,k,j,i) = q[c];
      face(2, m, k, j, i, a2, e);
      proj(e, x.area[2](m,k,j,i), s2, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F3+c,k,j,i) = q[c];
      if (rb) return;
      face(0, m, k, j, i, a0, e);
      proj(e, 1.0, s0, q);
      if (car) {
        const Real sf[4] = {q[0], q[1], q[2], q[3]};
        Real w[4];
        proj(e, 1.0, sv, w);
        at.Sum(sf, w, hl, hr, (xb > 0.0) ? fmin(xa/xb, 1.0) : 1.0, q);
      }
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) = q[c];
    });
    } else if (vgd_jlx) {
    // ray_jiang_lean: today's kernel in each face's own basis e (face): the face vector
    // turned into it once per face (e a), dir_'s local components then read as that
    // basis's, the sums already in it (no projection), RayCarry's beta turned alike;
    // ray_local's cln_gd_fs_loc's numbers (n . a = l . (e a), e e^T = 1) at today's cost
    SolveForKK<ATHENA_LB_GD_FS_LOC>("cln_gd_fs_lj", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const bool rb = (i == is);
      Real a1[3], a2[3], a0[3] = {0.0}, e[3][3], q[4];
      Real s1[4] = {0.0}, s2[4] = {0.0}, s0[4] = {0.0}, sv[4] = {0.0};
      Real hl = 0.0, hr = 0.0, xa = 0.0, xb = 0.0;
      const bool b1 = bnd(1, m, k, j, i), b2 = bnd(2, m, k, j, i);
      const DirRow ro = gi.At(m, k, j, i);
      const DirRow u1 = b1 ? DirRow{nullptr, 0} : gi.At(m, k, j - 1, i);
      const DirRow u2 = b2 ? DirRow{nullptr, 0} : gi.At(m, k - 1, j, i);
      const DirRow rl = rb ? DirRow{nullptr, 0} : gi.At(m, k, j, i - 1);
      auto turn = [&](const int dir, Real a[3]) {   // (a in the face's basis)
        Real v[3];
        face(dir, m, k, j, i, v, e);
        for (int r = 0; r < 3; ++r) {a[r] = e[r][0]*v[0] + e[r][1]*v[1] + e[r][2]*v[2];}
      };
      turn(1, a1);
      turn(2, a2);
      RayCarry at(car && !rb, cw_, x1v, x1f, dop, sph, m, k+ok, j+og, i);
      if (!rb) {
        turn(0, a0);
        if (car) {at.Turn(e);}
      }
      Real mul = -2.0, l0 = 0.0, l1 = 0.0;   // (the ring's mu = n . e_r and paths)
      for (int d = 0; d < n; ++d) {
        addc(d, b1 ? 0.0 : lat(1, m, k, j, i, d, a1, ro, u1), s1);
        addc(d, b2 ? 0.0 : lat(2, m, k, j, i, d, a2, ro, u2), s2);
        if (!rb) {
          const Real f = dir_(d,0)*a0[0] + dir_(d,1)*a0[1] + dir_(d,2)*a0[2];
          Real iv = (f > 0.0) ? rl[d] : ro[d], v;
          if (car) {
            Real tr;
            const Real mu = dir_(d,0);
            if (mu != mul) {mul = mu; at.Paths(mu, l0, l1);}
            at(rl[d], ro[d], mu, l0, l1, mu, dir_(d,1), dir_(d,2), iv, v, tr);
            xa += dir_(d,3)*fabs(f)*tr;
            xb += dir_(d,3)*fabs(f)*iv;
            addc(d, f*v, sv);
            hl += dir_(d,3)*f*rl[d];
            hr += dir_(d,3)*f*ro[d];
          }
          addc(d, f*iv, s0);
        }
      }
      // (the sums in the face's basis: e = 1)
      auto pj = [&](const Real ar, const Real sx[4], Real qx[4]) {
        if (!(ar > 0.0)) {for (int c = 0; c < 4; ++c) qx[c] = 0.0; return;}
        for (int c = 0; c < 4; ++c) qx[c] = sx[c]/ar;
      };
      pj(x.area[1](m,k,j,i), s1, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F2+c,k,j,i) = q[c];
      pj(x.area[2](m,k,j,i), s2, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F3+c,k,j,i) = q[c];
      if (rb) return;
      pj(1.0, s0, q);
      if (car) {
        const Real sf[4] = {q[0], q[1], q[2], q[3]};
        Real w[4];
        pj(1.0, sv, w);
        at.Sum(sf, w, hl, hr, (xb > 0.0) ? fmin(xa/xb, 1.0) : 1.0, q);
      }
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) = q[c];
    });
    } else {   // (ray_local: the faces' bases, its own kernel: today's registers kept)
    SolveForKK<ATHENA_LB_GD_FS_LOC>("cln_gd_fs_loc", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const bool rb = (i == is);
      Real a1[3], a2[3], a0[3] = {0.0}, e[3][3], q[4];
      Real e1[3][3], e2[3][3], e0[3][3];   // (the faces' bases: ray_local's directions)
      Real s1[4] = {0.0}, s2[4] = {0.0}, s0[4] = {0.0}, sv[4] = {0.0};
      Real hl = 0.0, hr = 0.0, xa = 0.0, xb = 0.0;
      const bool b1 = bnd(1, m, k, j, i), b2 = bnd(2, m, k, j, i);
      const DirRow ro = gi.At(m, k, j, i);
      const DirRow u1 = b1 ? DirRow{nullptr, 0} : gi.At(m, k, j - 1, i);
      const DirRow u2 = b2 ? DirRow{nullptr, 0} : gi.At(m, k - 1, j, i);
      const DirRow rl = rb ? DirRow{nullptr, 0} : gi.At(m, k, j, i - 1);
      face(1, m, k, j, i, a1, e1);
      face(2, m, k, j, i, a2, e2);
      if (!rb) face(0, m, k, j, i, a0, e0);
      const RayCarry at(car && !rb, cw_, x1v, x1f, dop, sph, m, k+ok, j+og, i);
      const Real ia = rb ? 0.0 : 1.0/sqrt(a0[0]*a0[0] + a0[1]*a0[1] + a0[2]*a0[2]);
      for (int d = 0; d < n; ++d) {
        addcL(d, e1, b1 ? 0.0 : latL(1, m, k, j, i, d, a1, e1, ro, u1), s1);
        addcL(d, e2, b2 ? 0.0 : latL(2, m, k, j, i, d, a2, e2, ro, u2), s2);
        if (!rb) {
          Real nv[3];
          cart(d, e0, nv);
          const Real f = nv[0]*a0[0] + nv[1]*a0[1] + nv[2]*a0[2];
          Real iv = (f > 0.0) ? rl[d] : ro[d], v;
          if (car) {
            Real tr;
            at(rl[d], ro[d], f*ia, nv[0], nv[1], nv[2], iv, v, tr);
            xa += dir_(d,3)*fabs(f)*tr;
            xb += dir_(d,3)*fabs(f)*iv;
            addcL(d, e0, f*v, sv);
            hl += dir_(d,3)*f*rl[d];
            hr += dir_(d,3)*f*ro[d];
          }
          addcL(d, e0, f*iv, s0);
        }
      }
      face(1, m, k, j, i, a1, e);
      proj(e, x.area[1](m,k,j,i), s1, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F2+c,k,j,i) = q[c];
      face(2, m, k, j, i, a2, e);
      proj(e, x.area[2](m,k,j,i), s2, q);
      for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_F3+c,k,j,i) = q[c];
      if (rb) return;
      face(0, m, k, j, i, a0, e);
      proj(e, 1.0, s0, q);
      if (car) {
        const Real sf[4] = {q[0], q[1], q[2], q[3]};
        Real w[4];
        proj(e, 1.0, sv, w);
        at.Sum(sf, w, hl, hr, (xb > 0.0) ? fmin(xa/xb, 1.0) : 1.0, q);
      }
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) = q[c];
    });
    }
    for (int dir = 1; dir < 3; ++dir) {
      const bool kp = (dir == 2), sm = kp ? wsx : wst;   // a seam's sums, both sides
      for (int up = 0; up < 2; ++up) {
        if (up ? !x.cub : !sm) continue;
        par_for("cln_gd_lats", DevExeSpace(), 0, nmb1, 0, (kp ? nj : nk) - 1, is, ie,
        KOKKOS_LAMBDA(const int m, const int t, const int i) {
          const int k = kp ? (up ? ke : ks) : ks + t, j = kp ? js + t : (up ? je : js);
          if (up) {
            latf(m, k, j, i, dir, 1);
          } else if (!bnd(dir, m, k, j, i)) {
            const SolveArgs &x = *px;
            const int nf = kp ? CLN_F3 : CLN_F2;
            Real a[3], e[3][3], q[4];
            for (int c = 0; c < 4; ++c) q[c] = cs(m,nf+c,k,j,i);
            face(dir, m, k, j, i, a, e);
            seam2(dir, m, k, j, i, a, e, x.area[dir](m,k,j,i), q);
            for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,nf+c,k,j,i) = q[c];
          }
        });
      }
    }
    fadd_lat();
    GhostFill(cln_s, CLN_F2, 4);
    GhostFill(cln_s, CLN_F3, 4);
    par_for("cln_gd_rb", DevExeSpace(), 0, nmb1, i1, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int b, const int k, const int j) {
      const int i = b ? ie + 1 : is;
      Real q[4];
      rflux(m, k, j, i, q);
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) = q[c];
    });
  } else if (rf_on) {
    SolveForK("cln_gd_rf", nmb1, ks, ke, js, je, is + i1, ie + 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real q[4];
      rflux(m, k, j, i, q);
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) = q[c];
    });
  }
  // (ray_book_lite: its additive x1 face terms on the finished r face fluxes, cln_fadd)
  if (rf_on && cln_fadd.extent_int(0) > nmb1) {
    auto fa = cln_fadd;
    par_for("cln_gd_faddr", DevExeSpace(), 0, nmb1, ks, ke, js, je, is + i1, ie + 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int c = 0; c < 4; ++c) rf(m,c,k-ks,j-js,i-is) += fa(m,c,k,j,i);
    });
  }
  if (cln_laydbg && rf_on && !vgd_fvc) {   // (each side's own sums at its end faces)
    DvceArray5D<Real> own("lay_own", nmb1 + 1, 1, cs.extent_int(2), cs.extent_int(3),
                          cs.extent_int(4));
    par_for("lay_own", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      const int i = s ? ie + 1 : is;
      own(m,0,k,j,i) = rf(m,0,k-ks,j-js,i-is)/(px->area[0](m,k,j,i));
    });
    LayerBook(own);
  }
  // the lateral faces' part of cell (k,j,i): their sums into q
  auto latg = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i,
                                   const Real e[3][3], Real q[4]) {
    const SolveArgs &x = *px;
    Real a[3], ef[3][3];
    for (int dir = 1; dir < 3; ++dir) {
      const int nf = (dir == 1) ? CLN_F2 : CLN_F3;
      for (int up = 0; up < 2; ++up) {
        const int kk = k + (up && dir == 2), jj = j + (up && dir == 1);
        if (bnd(dir, m, kk, jj, i)) continue;
        face(dir, m, kk, jj, i, a, ef);
        const Real sg = (up ? -1.0 : 1.0)*x.area[dir](m,kk,jj,i);
        const int kc = (axi && dir == 2) ? k : kk;
        q[0] += sg*cs(m,nf,kc,jj,i);
        for (int b = 0; b < 3; ++b) {
          for (int c = 0; c < 3; ++c) {
            const Real r = sg*cs(m,nf+1+c,kc,jj,i)*(ef[c][0]*e[b][0] +
                           ef[c][1]*e[b][1] + ef[c][2]*e[b][2]);
            q[1+b] += r;
          }
        }
      }
    }
  };
  // rr without a reflecting top: no march, one thread per cell; the columns then only
  // close their ends
  // (rrc: the r faces are the rays' own on sp, the slab and the cubed sphere alike: the
  // cubed sphere's lowest face too, which took the old march start (each beam's own cell
  // light, an unscaled mirror, and under ray_jiang_lean dir_'s panel-local components
  // against a Cartesian area))
  const bool rrc = rr || x.cub;
  const bool cel = rrc && ibc_x1max != VET_IBC_REFLECT;
  if (cel) {
    SolveFor("cln_gd_cel", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      for (int c = 0; c < 4 && !wk(m, i); ++c) {
        cs(m,CLN_FX+c,k,j,i) = rf(m,c,k-ks,j-js,i-is)/x.area[0](m,k,j,i);
      }
    });
  }
  // the level below's column sums are read only without the rays' r-face fluxes or
  // with a reflecting top
  const bool colx = !rrc || ibc_x1max == VET_IBC_REFLECT;
  for (int lev = 0; lev < vgd_nb1; ++lev) {
    if (lev > 0 && colx) ScX1Pass(true);
    SolveForCol("cln_gd_col", nmb1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const SolveArgs &x = *px;
      Real a[3], e[3][3], q[4] = {0.0};
      const bool in = (xf_(m) & 1);
      const int kj = (k - ks)*nj + j - js;
      face(0, m, k, j, is, a, e);
      for (int d = 0; open && in && !rrc && d < n; ++d) {   // rrc: rf below
        const Real f = dir_(d,0)*a[0] + dir_(d,1)*a[1] + dir_(d,2)*a[2];
        const Real iv = (emi && f > 0.0) ? iemit : inten(m, d, k, j, is);
        add(e, x.area[0](m,k,j,is), d, f*iv, q);
      }
      if (in && !open && !rrc) mirror(m, k, j, is, is, -1.0, q);
      for (int c = 0; c < 4; ++c) {
        q[c] = in ? q[c]*x.area[0](m,k,j,is) : qr_(m,c*nkj + kj);
      }
      for (int c = 0; c < 4 && rrc; ++c) q[c] = rf(m,c,k-ks,j-js,0);
      const Real vb = in ? 0.0 : qr_(m,4*nkj + kj);   // the column's volume below
      for (int i = is; i <= ie && !cel; ++i) {
        for (int c = 0; c < 4 && !wk(m, i); ++c) cs(m,CLN_FX+c,k,j,i) = q[c]/x.area[0](m,k,j,i);
        if (x.cub || rr) {   // the face fluxes are the rays'
          for (int c = 0; c < 4; ++c) q[c] = rf(m,c,k-ks,j-js,i+1-is);
          continue;
        }
        // the exchange V chi (S - J, -H_b) and the lateral outflow of the cell
        const Real chi = x.vol(m,k,j,i)*exp(cw_(m,0,k+ok,j+og,i));
        const Real s0 = exp(cw_(m,1,k+ok,j+og,i));
        for (int d = 0; d < n; ++d) {
          const Real di = dir_(d,3)*inten(m, d, k, j, i);
          q[0] += chi*(dir_(d,3)*s0 - di);
          for (int b = 0; b < 3; ++b) {
            q[1+b] -= chi*di*(dir_(d,0)*e[b][0] + dir_(d,1)*e[b][1] + dir_(d,2)*e[b][2]);
          }
        }
        latg(m, k, j, i, e, q);
      }
      for (int c = 0; c < 4 && cel; ++c) q[c] = rf(m,c,k-ks,j-js,ie+1-is);
      if (xf_(m) & 4) {
        // reflecting top: the remainder at the wall (all but the mirror's momentum)
        // spread over the column by volume, so no energy leaves (lower levels: below)
        Real qw[4];
        mirror(m, k, j, ie + 1, ie, 1.0, qw);
        for (int c = 0; c < 4; ++c) q[c] -= qw[c]*x.area[0](m,k,j,ie+1);
        Real vt = vb, vc = vb;
        for (int i = is; i <= ie; ++i) vt += x.vol(m,k,j,i);
        for (int i = is + (in ? 1 : 0); i <= ie; ++i) {
          if (i > is) vc += x.vol(m,k,j,i-1);
          for (int c = 0; c < 4; ++c) {
            cs(m,CLN_FX+c,k,j,i) -= q[c]*vc/(vt*x.area[0](m,k,j,i));
          }
        }
        for (int c = 0; c < 4; ++c) qb_(m,c*nkj + kj) = q[c];
        qb_(m,4*nkj + kj) = vt;
        qb_(m,5*nkj + kj) = vb;
        for (int c = 0; c < 4; ++c) q[c] = qw[c]*x.area[0](m,k,j,ie+1);
      }
      for (int c = 0; c < 4; ++c) {
        if (f1) cs(m,CLN_F1+c,k,j,is) = cs(m,CLN_FX+c,k,j,is);
        if (f1) cs(m,CLN_F1+c,k,j,ie) = q[c]/x.area[0](m,k,j,ie+1);
        if (!(xf_(m) & 4)) qb_(m,c*nkj + kj) = q[c];
      }
      if (!(xf_(m) & 4)) {
        Real v = vb;
        for (int i = is; i <= ie; ++i) v += x.vol(m,k,j,i);
        qb_(m,4*nkj + kj) = v;
        qb_(m,5*nkj + kj) = vb;
      }
    });
  }
  // reflecting top over several levels: remainder and volumes handed down, each level
  // takes its share
  for (int lev = vgd_nb1 - 2; lev >= 0 && ibc_x1max == VET_IBC_REFLECT; --lev) {
    ScX1Pass(false);
    par_for("cln_gd_top", DevExeSpace(), 0, nmb1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const SolveArgs &x = *px;
      if ((xf_(m) >> 3) != lev) return;
      const int kj = (k - ks)*nj + j - js;
      // the level's own volume below, slot 5 of its up march: bitwise the sums of one
      // MeshBlock along x1
      const Real vt = qr_(m,4*nkj + kj);
      Real vc = qb_(m,5*nkj + kj);
      for (int c = 0; c < 5; ++c) qb_(m,c*nkj + kj) = qr_(m,c*nkj + kj);
      for (int i = is; i <= ie + 1; ++i) {
        if (i > is) vc += x.vol(m,k,j,i-1);
        for (int c = 0; c < 4; ++c) {
          const Real qc = qr_(m,c*nkj + kj);
          if (i <= ie) cs(m,CLN_FX+c,k,j,i) -= qc*vc/(vt*x.area[0](m,k,j,i));
          if (i == is && f1) cs(m,CLN_F1+c,k,j,is) = cs(m,CLN_FX+c,k,j,is);
          if (i == ie + 1 && f1) {
            cs(m,CLN_F1+c,k,j,ie) -= qc*vc/(vt*x.area[0](m,k,j,ie+1));
          }
        }
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BookX1Zero
//! \brief ray_book_lite on sp / cs (ray_jiang_lean), at a sweep's start: cln_fadd (the r
//! face sums' additive terms, RayFaceSums; 4 slots, E and 3 momentum) zeroed, the shell
//! ring vgd_bxr sized, the face vectors' arguments to the device once (BookX1Shell makes
//! each face's vector itself).  The inward pass books a face's terms in the cell below
//! it, BookX1Mid moves them onto the face's own cell (i + 1; across a MeshBlock's x1 edge
//! through one ghost exchange), the outward pass adds its own (the cell's low face) and
//! BookX1Finish exchanges the edge faces again, so both MeshBlocks of a face hold its sum

void RadiationVet::BookX1Zero() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nsl = vgd_bkl ? 12 : 4;   // (ray_book_lat: also the low x2, x3 faces)
  if (cln_fadd.extent_int(0) != nmb || cln_fadd.extent_int(1) != nsl ||
      cln_fadd.extent_int(2) != cln_s.extent_int(2) ||
      cln_fadd.extent_int(3) != cln_s.extent_int(3) ||
      cln_fadd.extent_int(4) != cln_s.extent_int(4)) {
    RV_REALLOC(cln_fadd, nmb, nsl, cln_s.extent_int(2), cln_s.extent_int(3),
               cln_s.extent_int(4));
  }
  if (vgd_bxr.extent_int(0) != 2*nmb || vgd_bxr.extent_int(1) != n ||
      vgd_bxr.extent_int(2) != indcs.nx3 || vgd_bxr.extent_int(3) != indcs.nx2) {
    RV_REALLOC(vgd_bxr, 2*nmb, n, indcs.nx3, indcs.nx2);
  }
  Kokkos::deep_copy(DevExeSpace(), cln_fadd, 0.0);
  Kokkos::deep_copy(DevExeSpace(), vgd_bxr, 0.0);   // (BookX1Shell zeroes what it read)
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  vgd_bxpx = DevArgs(x, 6);   // (slot 6: no other user)
  const auto &msz = pmy_pack->pmesh->mesh_size;
  vgd_bxax = !pmy_pack->pmesh->three_d && x.sph;
  const bool fo = vgd_bxax && vgd_lg.on;
  const Real w = msz.x3max - msz.x3min, dw = fo ? vgd_lg.dx3 : w;
  const Real sw = std::sin(0.5*w)/(0.5*w), sdw = std::sin(0.5*dw)/(0.5*dw);
  vgd_bxaf = (fo ? sdw : 1.0)/sw;
  Kokkos::fence();   // (the shells' sums run on the sweep stream)
  vgd_bx_open = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BookX1Shell
//! \brief shell i of pass inw (x1 level lv), after its rays: per cell, over this pass's
//! rays in ray order, sum_d w_d f_d dI_d (1, n_d), f_d = n_d . al of the face the rays
//! crossed (low face outward, high face inward; al: rflux's face vector in the face
//! basis, to the last bit), dI_d the ray's light at its crossing less the upwind
//! centre's (vgd_bxr); into the cell's slots 0 - 3 (inward: set, BookX1Mid moves them;
//! outward: added).  cur: on the sweep stream (sp), else the default one (cs)

void RadiationVet::BookX1Shell(const int i, const int l, const int lv, const bool inw,
                               const bool cur) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, ib = l & 1;
  const int ks = indcs.ks, js = indcs.js;
  auto dir_ = vgd_dir;
  auto rg_ = vgd_bxr;
  auto x1f_ = vgd_x1f;
  auto fa = cln_fadd;
  const int ifa = inw ? (i + 1) : i;
  // (cubed sphere, ray_local's frames (locf 2): n_d Cartesian from the cell's panel
  // frame, Cartesian sums, as rflux's cartC / addcC; band index = mesh + vgd_w - ks)
  const bool lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  const int okb = vgd_w - ks, ojb = vgd_w - js;
  const SolveArgs *px = vgd_bxpx;
  const bool axi = vgd_bxax;
  const Real af = vgd_bxaf;
  auto x3f = pmy_pack->pcoord->xx3f;
  auto x3v = pmy_pack->pcoord->x3v;
  par_for("vet_book_x1s", cur ? vgd_cur : DevExeSpace(), 0, nmb - 1, ks, indcs.ke, js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    if ((x1f_(m) >> 3) != lv) {return;}
    // (rflux's face(0, ...) and ray_jiang_lean's al = e a, to the last bit)
    const SolveArgs &x = *px;
    Real a[3], e[3][3], al[3];
    FaceVector(x, x3f, 0, m, k, j, ifa, a);
    if (axi) {
      a[0] *= af;
      a[1] *= af;
    }
    if (x.sph) {
      LocalBasis(x.x2v(m,j), x3v(m,k), e);
      for (int r = 0; r < 3; ++r) {al[r] = e[r][0]*a[0] + e[r][1]*a[1] + e[r][2]*a[2];}
    } else {
      for (int r = 0; r < 3; ++r) {al[r] = a[r];}
    }
    Real q[4] = {0.0, 0.0, 0.0, 0.0}, ec[3][3];
    if (lcs) {ScLocCsCell(cr_, lp_, m, k + okb, j + ojb, ec);}
    // (the column's loads first, kU at a time, then the sums in d order: the same sum,
    // bitwise; the loads no longer wait on the previous direction's zeroing store)
    constexpr int kU = 16;
    for (int d0 = 0; d0 < n; d0 += kU) {
      Real dlu[kU];
      for (int u = 0; u < kU; ++u) {
        const int d = d0 + u;
        dlu[u] = (d < n && ScInward(dir_(d,0)) == inw) ? rg_(ib*nmb + m,d,k-ks,j-js) : 0.0;
      }
      for (int u = 0; u < kU; ++u) {
        const int d = d0 + u;
        const Real dl = dlu[u];
        if (dl == 0.0) {continue;}
        rg_(ib*nmb + m,d,k-ks,j-js) = 0.0;   // (a ray not swept in the slot's next shell: 0)
        Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        if (lcs) {ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nv);}
        const Real wf = dir_(d,3)*(nv[0]*al[0] + nv[1]*al[1] + nv[2]*al[2])*dl;
        q[0] += wf;
        for (int c = 0; c < 3; ++c) {q[1+c] += wf*nv[c];}
      }
    }
    if (inw) {
      for (int c = 0; c < 4; ++c) {fa(m,c,k,j,i) = q[c];}
    } else {
      for (int c = 0; c < 4; ++c) {fa(m,c,k,j,i) += q[c];}
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BookX1Mid
//! \brief between a sweep's passes: the inward pass's terms of face i + 1, booked in cell
//! i, moved onto cell i + 1 (the face's own; is from the x1 neighbour's ie through one
//! ghost exchange, 0 at a boundary: no rays come in from below the lowest shell)

void RadiationVet::BookX1Mid() {
  if (!vgd_bx_open || cln_fadd.extent_int(0) == 0) {return;}
  Kokkos::fence();   // (the last inward shell's sums, sweep stream)
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = indcs.is, ie = indcs.ie;
  auto fa = cln_fadd;
  // (the ghosts below is: no inward pass wrote there; whatever the exchange leaves at a
  // physical boundary is no face term of this MeshBlock's)
  par_for("vet_book_x1g", DevExeSpace(), 0, nmb - 1, 0, 3, 0, cln_fadd.extent_int(2) - 1,
          0, cln_fadd.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int j) {
    fa(m,c,k,j,is-1) = 0.0;
  });
  GhostFill(cln_fadd, 0, 4, false, 0, 1);
  par_for("vet_book_x1m", DevExeSpace(), 0, nmb - 1, 0, 3, indcs.ks, indcs.ke, indcs.js,
          indcs.je,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int j) {
    for (int i = ie + 1; i >= is; --i) {fa(m,c,k,j,i) = fa(m,c,k,j,i-1);}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BookX1Finish
//! \brief before the r face sums read cln_fadd: face i's term is cell i's (is .. ie); a
//! MeshBlock's top face ie + 1 from the x1 neighbour's is (its outward rays and this
//! block's inward ones, which BookX1Mid sent it), through one ghost exchange.  Once per
//! sweep

void RadiationVet::BookX1Finish() {
  if (!vgd_bx_open || cln_fadd.extent_int(0) == 0) {return;}
  vgd_bx_open = false;
  Kokkos::fence();   // (the last shell's sums, sweep stream)
  GhostFill(cln_fadd, 0, 4, false, 0, 1);
}

}  // namespace radvet
