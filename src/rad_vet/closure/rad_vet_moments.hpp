#ifndef RAD_VET_CLOSURE_RAD_VET_MOMENTS_HPP_
#define RAD_VET_CLOSURE_RAD_VET_MOMENTS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_moments.hpp
//! \brief kernels shared by the closure files: moments into the closure slots,
//! realizability, face and local vectors, direction rows.

#include <cstdint>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void StoreMoments
//! \brief a cell's closure from its ray moments q (CLN_*, not normalised): D = K/J,
//! h+- = H+-/J, k+ = K+/J (slots kb = KpSlot ..; off the cubed sphere k-^1 before it),
//! C1 = <|I - S|>/J; J = 0: isotropic,
//! marked for the fill; a moment that is not finite: J and the mark NaN (ClosureFill).
//! rmin > 0 (closure_ray_min): the rays' share s of the closure is a
//! C1 smoothstep in log10(J/(rmin E)) over [-1, 1]: s = 0 (fill only) at J <= 0.1 rmin E,
//! 1 at J >= 10 rmin E; the mark holds s, J is stored as s J, and ClosureFill blends
//! s (rays) + (1 - s) (fill).  (A hard switch at J = rmin E flipped cells near it pass to
//! pass: the t9 steady-start floor.)  q: an array, or MomentLine (each slot read once,
//! where it is written: no copy of a cell's moments)

template <typename Q>
KOKKOS_INLINE_FUNCTION
void StoreMoments(const DvceArray5D<Real> &cs, const DvceArray5D<Real> &valid,
                  const Q &q, const int m, const int k, const int j,
                  const int i, const int kb, const int nq = CLN_N,
                  const Real e = 0.0, const Real rmin = 0.0) {
  // nq = CLN_NQ: q also holds the cs k- rows; a layout without k+ slots: see InitArrays
  const int nf = FiSlot(kb == CLN_KP), nk = (nq > CLN_N) ? 18 : 9;
  const int ns = (cs.extent_int(1) < nf) ? cs.extent_int(1) : nf;
  const Real qj = q[CLN_J];
  Real sh = 1.0;
  if (rmin > 0.0 && qj > 0.0) {
    const Real u = fmin(fmax(0.5*(log10(qj/(rmin*fmax(e, 1.0e-300))) + 1.0), 0.0), 1.0);
    sh = u*u*(3.0 - 2.0*u);
  }
  Real t = qj;   // (finite if every cell moment is; not the face sums: 0/0 at a pole's
                 // face of area 0)
  auto cell = [&](const int n) {
    const Real v = q[n];
    t += v;
    return v;
  };
  // (J relative to E: a denormal J in a deep shadow gave ij = Inf and 0 x Inf = NaN in a
  // symmetric-zero D_ab)
  const bool rays = qj > fmax(1.0e-30*e, 1.0e-300) && sh > 0.0;
  const Real ij = rays ? 1.0/qj : 0.0;
  if (rays) {
    for (int a = 0; a < 6; ++a) cs(m,CLN_D11+a,k,j,i) = cell(CLN_D11+a)*ij;
    for (int a = 0; a < 3; ++a) {
      cs(m,CLN_HP+a,k,j,i) = fmax(cell(CLN_HP+a)*ij, 0.0);
      cs(m,CLN_HM+a,k,j,i) = fmin(cell(CLN_HM+a)*ij, 0.0);
    }
    for (int n = KmSlot(kb); n < kb + nk && n < ns; ++n) cs(m,n,k,j,i) = cell(n)*ij;
    cs(m,CLN_C1,k,j,i) = fmax(cell(CLN_C1)*ij, 0.0);
    cs(m,CLN_J,k,j,i) = sh*qj;
    valid(m,0,k,j,i) = sh;
  } else {
    for (int n = 0; n < nq; ++n) t += (n < nf && n != CLN_J && CellMoment(n, kb)) ? q[n]
                                                                                  : 0.0;
  }
  // (face_in, RayFaceIn: 0 in a cell without rays)
  for (int n = nf; n < cs.extent_int(1); ++n) {
    const Real v = (n < nq) ? cell(n) : 0.0;
    cs(m,n,k,j,i) = (rays && sh*qj > 0.0) ? v/qj : 0.0;
  }
  const bool fin = Kokkos::isfinite(t);
  if (!rays || !fin) {
    for (int a = 0; a < 3; ++a) {
      cs(m,CLN_D11+a,k,j,i) = 1.0/3.0;
      cs(m,CLN_D11+3+a,k,j,i) = 0.0;
      cs(m,CLN_HP+a,k,j,i) = 0.25;
      cs(m,CLN_HM+a,k,j,i) = -0.25;
    }
    for (int n = KmSlot(kb); n < kb + nk && n < ns; ++n) {   // (k-^1_1 = 1/6)
      cs(m,n,k,j,i) = ((n < kb) ? n == CLN_KMX : ((n - kb)%9)%4 == 0) ? 1.0/6.0 : 0.0;
    }
    for (int n = nf; n < cs.extent_int(1); ++n) cs(m,n,k,j,i) = 0.0;
    cs(m,CLN_C1,k,j,i) = 1.0;
    cs(m,CLN_J,k,j,i) = valid(m,0,k,j,i) = fin ? 0.0 : NAN;
  }
  // fixed trip count: q indices known at compile time, q stays in registers
  for (int n = CLN_F2; n < CLN_KP; ++n) {
    if (n < ns && n < KmSlot(kb)) cs(m,n,k,j,i) = q[n];
  }
}

//----------------------------------------------------------------------------------------
//! \struct LineShare
//! \brief closure_line_limit: a cell's shares of the closure line's step (1: the line),
//! its own for its moments, the smaller of the two cells' for a face's sums, so that a
//! face takes the same from both sides (cubed sphere: also held as a high face).
//! Beside each its G = J_a/J_b, the light's strength at the line's first set over the
//! last one's, for a face of both cells' sum J_L + J_R, by which its sums are read
//! (FaceRayK): the share is of the change of shape, b G - a, alone

struct LineShare {
  Real c = 1.0, l[3] = {1.0, 1.0, 1.0}, h[2] = {1.0, 1.0};
  Real gc = 1.0, gl[3] = {1.0, 1.0, 1.0}, gh[2] = {1.0, 1.0};
  KOKKOS_INLINE_FUNCTION LineShare() {}
  KOKKOS_INLINE_FUNCTION
  LineShare(const DvceArray5D<Real> &a, const bool cub, const int m, const int k,
            const int j, const int i) {
    c = a(m,0,k,j,i);
    const bool d2 = a.extent_int(3) > 1, d3 = a.extent_int(2) > 1;
    l[0] = fmin(c, a(m,0,k,j,i-1));
    l[1] = d2 ? fmin(c, a(m,0,k,j-1,i)) : c;
    l[2] = d3 ? fmin(c, a(m,0,k-1,j,i)) : c;
    h[0] = (cub && d2) ? fmin(c, a(m,0,k,j+1,i)) : c;
    h[1] = (cub && d3) ? fmin(c, a(m,0,k+1,j,i)) : c;
    const Real ja = a(m,1,k,j,i), jb = a(m,2,k,j,i);
    auto g = [&](const int kn, const int jn, const int in) {
      const Real s = jb + a(m,2,kn,jn,in);
      return (s > 0.0) ? (ja + a(m,1,kn,jn,in))/s : 1.0;
    };
    gc = (jb > 0.0) ? ja/jb : 1.0;
    gl[0] = g(k, j, i-1);
    gl[1] = d2 ? g(k, j-1, i) : gc;
    gl[2] = d3 ? g(k-1, j, i) : gc;
    gh[0] = (cub && d2) ? g(k, j+1, i) : gc;
    gh[1] = (cub && d3) ? g(k+1, j, i) : gc;
  }
  // slot n's share, and in g its G
  KOKKOS_INLINE_FUNCTION Real operator()(const int n, Real &g) const {
    const int d = (n >= CLN_F2 && n < CLN_FX) ? 1 : ((n >= CLN_FX && n < CLN_F3) ? 0 :
                  ((n >= CLN_F3 && n < CLN_JR) ? 2 : -1));
    const int u = (n >= CLN_FH && n < CLN_F1) ? (n - CLN_FH)/4 : -1;   // (off the cs: c)
    g = (d >= 0) ? gl[d] : ((u >= 0) ? gh[u] : gc);
    return (d >= 0) ? l[d] : ((u >= 0) ? h[u] : c);
  }
};

//----------------------------------------------------------------------------------------
//! \struct MomentLine
//! \brief the ray moments of one cell on the line in time b + w (b - a) through two sets,
//! read slot by slot (q[n]; 0 past the ns slots held): a full cell vector is some 60
//! doubles a thread on the stack.  sh: closure_line_limit's shares (1: the line) of the
//! change of shape b G - a; the light's strength stays on the line, or neighbouring cells
//! with other shares would read their face's sum against J of another strength (a uniform
//! box that E fills from 1 to 146 in a step: E off by 1e-3, then 1e-2)
//! rep: the latest set c's cell moments instead (all: its face sums too)
//! rat (closure_line_ratio, Sizes): the light's size s and what is measured in it apart.
//! s: J for the cell's moments, itself for CLN_JR, a face sum's |momentum flux| for its
//! four (one value from both sides of the face).  The ratios to s go on their lines (at the
//! share sh).  s falls as s_b (s_b/s_a)^w, the course of light that leaves (> 0 however
//! fast it falls; on the raw line it goes through 0 where it loses half in a step, and
//! every ratio to it with it), and rises on its line (the power would square the jump of a
//! front).  Second order in time either way; the two meet at s_a = s_b with the same value
//! and slope (d ln s/d(s_b/s_a) = w of both), so nothing jumps at the change

struct MomentLine {
  const HistArr5D &a, &b, &c;
  int m, k, j, i, ns, kb;
  Real w;
  bool rep = false, all = false;
  LineShare sh = {};
  bool rat = false;
  Real zr[8] = {}, zf[8] = {};   // (of each size s: s_b/s_a, s/s_b)

  // the size slot n is measured in: the cell's J 0, CLN_JR 1, the face sums' 2 ..
  KOKKOS_INLINE_FUNCTION int Size(const int n) const {
    if (CellMoment(n, kb)) return 0;
    return (n == CLN_JR) ? 1 : 2 + (n - ((n < CLN_JR) ? CLN_F2 : CLN_F2 + 1))/4;
  }
  KOKKOS_INLINE_FUNCTION void Weight(const Real v) {
    w = v;
    for (int z = 0; rat && z < 8; ++z) {
      zf[z] = (zr[z] < 1.0) ? pow(zr[z], w) : 1.0 + w*(1.0 - 1.0/zr[z]);
    }
  }
  KOKKOS_INLINE_FUNCTION void Sizes() {
    rat = true;
    auto set = [&](const int z, const Real sa, const Real sb) {
      zr[z] = (sa > 0.0 && sb > 0.0) ? sb/sa : 1.0;   // (dark at one of the times: the line)
    };
    set(0, a(m,CLN_J,k,j,i), b(m,CLN_J,k,j,i));
    zr[1] = 1.0;
    if (ns > CLN_JR) set(1, a(m,CLN_JR,k,j,i), b(m,CLN_JR,k,j,i));
    auto p = [&](const HistArr5D &c, const int n) {
      return sqrt(SQR(Real(c(m,n+1,k,j,i))) + SQR(Real(c(m,n+2,k,j,i))) +
                  SQR(Real(c(m,n+3,k,j,i))));
    };
    for (int z = 2; z < 8; ++z) {
      const int n = CLN_F2 + 4*(z - 2) + (z > 4);
      zr[z] = 1.0;
      if (n + 3 < ns && !CellMoment(n, kb)) set(z, p(a, n), p(b, n));
    }
    Weight(w);
  }

  KOKKOS_INLINE_FUNCTION
  Real operator[](const int n) const {
    if (n >= ns) return 0.0;
    if (rep && (all || CellMoment(n))) return c(m,n,k,j,i);
    const Real vb = b(m,n,k,j,i), va = a(m,n,k,j,i);
    Real g;
    if (rat) {
      const int z = Size(n);
      return zf[z]*(vb + w*sh(n, g)*(vb - zr[z]*va));
    }
    const Real u = 1.0 - sh(n, g);
    return vb + w*(vb - va) - ((u > 0.0) ? w*u*(g*vb - va) : 0.0);
  }
};

//----------------------------------------------------------------------------------------
//! \fn void FaceVector
//! \brief exact vector area a of the low face of cell (k,j,i) normal to dir (spherical
//! polar exact, cubed sphere CsGeometry's, Cartesian along e_dir)

KOKKOS_INLINE_FUNCTION
void FaceVector(const SolveArgs &x, const DvceArray2D<Real> &x3f, const int dir,
                const int m, const int k, const int j, const int i, Real a[3]) {
  if (x.cub) {   // the exact closed face vectors of CsGeometry
    for (int c = 0; c < 3; ++c)
      a[c] = x.area[dir](m,k,j,i)*x.g.At<CLG_N>(m,3*dir+c,k,j,i);
    return;
  }
  if (!x.sph) {
    for (int c = 0; c < 3; ++c) a[c] = (c == dir) ? x.area[dir](m,k,j,i) : 0.0;
    return;
  }
  // a theta (phi) face reads only its own angle: no j+1 (k+1) edge in 1-D (2-D)
  const Real r1 = x.x1f(m,i), r2 = x.x1f(m,i+1), t1 = x.x2f(m,j);
  const Real t2 = (dir == 1) ? t1 : x.x2f(m,j+1);
  const Real p1 = x3f(m,k), p2 = (dir == 2) ? p1 : x3f(m,k+1);
  const Real hr = 0.5*(r2*r2 - r1*r1);
  if (dir == 0) {
    const Real s2 = 0.5*(t2 - t1) - 0.25*(sin(2.0*t2) - sin(2.0*t1));
    a[0] = r1*r1*s2*(sin(p2) - sin(p1));
    a[1] = r1*r1*s2*(cos(p1) - cos(p2));
    a[2] = r1*r1*0.5*(SQR(sin(t2)) - SQR(sin(t1)))*(p2 - p1);
  } else if (dir == 1) {
    a[0] = sin(t1)*hr*cos(t1)*(sin(p2) - sin(p1));
    a[1] = sin(t1)*hr*cos(t1)*(cos(p1) - cos(p2));
    a[2] = -sin(t1)*hr*sin(t1)*(p2 - p1);
  } else {
    a[0] = -hr*(t2 - t1)*sin(p1);
    a[1] = hr*(t2 - t1)*cos(p1);
    a[2] = 0.0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LocalBasis
//! \brief the local orthonormal basis (r_hat, theta_hat, phi_hat) at (th, ph)

KOKKOS_INLINE_FUNCTION
void LocalBasis(const Real th, const Real ph, Real e[3][3]) {
  const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
  e[0][0] = st*cp; e[0][1] = st*sp; e[0][2] = ct;
  e[1][0] = ct*cp; e[1][1] = ct*sp; e[1][2] = -st;
  e[2][0] = -sp;   e[2][1] = cp;    e[2][2] = 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn Real ThickI
//! \brief clean_ray_cut: intensity along n in a cell below the cut, the diffusion limit
//! I = J + 3 n . H of its E en and F f in the frame e (ThickFrame)

KOKKOS_INLINE_FUNCTION
void ThickFrame(const SolveArgs &x, const DvceArray2D<Real> &x3v, const int m,
                const int k, const int j, const int i, Real e[3][3]) {
  if (x.cub) {
    CsFrame(x, m, k, j, i, e);
  } else if (x.sph) {
    LocalBasis(x.x2v(m,j), x3v(m,k), e);
  } else {   // (Cartesian: the cell's E, F are in the global frame already)
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) e[a][b] = (a == b) ? 1.0 : 0.0;
  }
}

KOKKOS_INLINE_FUNCTION
Real ThickI(const Real e[3][3], const Real f[3], const Real en, const Real ic,
            const Real n[3]) {
  Real nf = 0.0;
  for (int b = 0; b < 3; ++b) nf += (n[0]*e[b][0] + n[1]*e[b][1] + n[2]*e[b][2])*f[b];
  const Real v = en + 3.0*ic*nf;
  return (v <= 0.0) ? 0.0 : v;   // (a NaN stays)
}

//----------------------------------------------------------------------------------------
//! \fn bool Realizable
//! \brief true if moments q (J > 0) are realisable: |H| <= J, K - H H^T/J PSD (to 1e-12).
//! ray_trk: an end cell's outward half range is the light through the mesh's x1 face
//! (TrkClosure), J and K the cell's own: its own H_r is not held.  Some H_r fits them if and
//! only if K and the level part of K - H H^T/J are PSD (the matrix of 1, n_r, n_a without
//! its entry 1, n_r)

template <typename Q>
KOKKOS_INLINE_FUNCTION
bool Realizable(const SolveArgs &x, const Q &q, const int m, const int k,
                const int j, const int i, const bool hk = false) {
  const Real ij = 1.0/q[CLN_J];
  Real s[3], h[3], a[3][3];
  for (int b = 0; b < 3; ++b) s[b] = (q[CLN_HP+b] + q[CLN_HM+b])*ij;
  RayFlux(x, m, k, j, i, s, h);
  a[0][0] = q[CLN_D11]*ij;
  a[1][1] = q[CLN_D11+1]*ij;
  a[2][2] = q[CLN_D11+2]*ij;
  a[0][1] = a[1][0] = q[CLN_D11+3]*ij;
  a[0][2] = a[2][0] = q[CLN_D11+4]*ij;
  a[1][2] = a[2][1] = q[CLN_D11+5]*ij;
  const bool end = x.trk && ((i == x.is && IsOpenFace(x, m, 0) &&
                              FaceBc(x, m, 0) != VET_IBC_PERIODIC) ||
                             (i == x.ie && FaceBc(x, m, 1) != VET_IBC_PERIODIC));
  const Real eps = 1.0e-12;
  if (end) {   // (K itself; with H_r = 0 below the level part alone holds H)
    const Real k0 = a[0][0]*a[1][1] - a[0][1]*a[0][1];
    const Real k1 = a[0][0]*a[2][2] - a[0][2]*a[0][2];
    const Real k2 = a[1][1]*a[2][2] - a[1][2]*a[1][2];
    const Real kd = a[0][0]*k2 - a[0][1]*(a[0][1]*a[2][2] - a[1][2]*a[0][2])
                    + a[0][2]*(a[0][1]*a[1][2] - a[1][1]*a[0][2]);
    if (k0 < -eps || k1 < -eps || kd < -eps) return false;
    a[0][1] = a[1][0] = a[0][2] = a[2][0] = h[0] = 0.0;
  }
  for (int b = 0; b < 3; ++b) {
    for (int c = 0; c < 3; ++c) a[b][c] -= h[b]*h[c];
  }
  // all principal minors of D - h h^T non-negative
  const Real m01 = a[0][0]*a[1][1] - a[0][1]*a[0][1];
  const Real m02 = a[0][0]*a[2][2] - a[0][2]*a[0][2];
  const Real m12 = a[1][1]*a[2][2] - a[1][2]*a[1][2];
  const Real det = a[0][0]*m12 - a[0][1]*(a[0][1]*a[2][2] - a[1][2]*a[0][2])
                   + a[0][2]*(a[0][1]*a[1][2] - a[1][1]*a[0][2]);
  // hk (cs): k+- about the families, P+-_b = n_b.k+-_b = <nu_b^2>+-, so
  // 0 <= P+_b <= h+_b and 0 <= P-_b <= -h-_b
  Real nd[3][3];
  if (hk) CsFamily(x, m, k, j, i, nd);
  for (int b = 0; b < 3 && hk; ++b) {
    Real pp = 0.0, pm = 0.0;
    for (int c = 0; c < 3; ++c) {
      pp += q[CLN_KP+3*b+c]*nd[b][c]*ij;
      pm += q[CLN_KMC+3*b+c]*nd[b][c]*ij;
    }
    if (pp < -eps || pm < -eps || pp > q[CLN_HP+b]*ij + eps ||
        pm > eps - q[CLN_HM+b]*ij) return false;
  }
  return (h[0]*h[0] + h[1]*h[1] + h[2]*h[2] <= 1.0 + eps) &&
         (a[0][0] >= -eps) && (a[1][1] >= -eps) && (a[2][2] >= -eps) &&
         (m01 >= -eps) && (m02 >= -eps) && (m12 >= -eps) && (det >= -eps);
}

//----------------------------------------------------------------------------------------
//! \struct RayFrame
//! \brief a cell's basis (sp: local; cubed sphere: the family normals nd) for its rays

struct RayFrame {
  bool sph = false, cub = false;
  Real st = 0.0, ct = 0.0, sp = 0.0, cp = 0.0, nd[3][3];
  KOKKOS_INLINE_FUNCTION
  RayFrame() {}   // (Cartesian)
  template <typename V2, typename V3>
  KOKKOS_INLINE_FUNCTION
  RayFrame(const SolveArgs &x, const V2 &x2v, const V3 &x3v, const int m, const int k,
           const int j, const int i) : sph(x.sph), cub(x.cub) {
    // spherical polar only: other meshes hold no angle arrays
    st = sph ? sin(x2v(m,j)) : 0.0;
    ct = sph ? cos(x2v(m,j)) : 0.0;
    sp = sph ? sin(x3v(m,k)) : 0.0;
    cp = sph ? cos(x3v(m,k)) : 0.0;
    if (cub) {CsFamily(x, m, k, j, i, nd);}
  }
};

//! a cell's raw ray moments in the CLN_* slots (not normalised), added up by direction:
//! J, K_bc = <I mu_b mu_c>, H+-_b = <I mu_b> over mu_b >< 0, K+-^d_b; C1 = <|I - S|>.
//! Cubed sphere: Cartesian D, half ranges about the families n_d
struct RaySums {
  Real q[CLN_N] = {0.0}, qm[9] = {0.0};   // (qm: the cubed sphere's k-, CLN_KMC)
  //! direction n's light a = weight x I, d1 = weight x |I - S|
  KOKKOS_INLINE_FUNCTION
  void Add(const RayFrame &f, const Real *n, const Real a, const Real d1, const int kb,
           const bool kp) {
    Real mu[3] = {n[0], n[1], n[2]}, nu[3];
    if (f.sph) {
      mu[0] = n[0]*f.st*f.cp + n[1]*f.st*f.sp + n[2]*f.ct;
      mu[1] = n[0]*f.ct*f.cp + n[1]*f.ct*f.sp - n[2]*f.st;
      mu[2] = -n[0]*f.sp + n[1]*f.cp;
    }
    q[CLN_J] += a;
    for (int b = 0; b < 3; ++b) {
      nu[b] = f.cub ? n[0]*f.nd[b][0] + n[1]*f.nd[b][1] + n[2]*f.nd[b][2] : mu[b];
      q[CLN_D11+b] += a*mu[b]*mu[b];
      if (!(nu[b] > 0.0)) {
        q[CLN_HM+b] += a*nu[b];
        for (int c = 0; c < 3 && f.cub; ++c) {qm[3*b+c] += a*mu[c]*nu[b];}
        continue;
      }
      q[CLN_HP+b] += a*nu[b];
      for (int c = 0; c < 3 && kp; ++c) {q[kb+3*b+c] += a*mu[c]*nu[b];}
    }
    for (int c = 0; c < 3 && !f.cub && !(nu[0] > 0.0); ++c) {
      q[CLN_KMX+c] += a*mu[c]*nu[0];
    }
    q[CLN_D11+3] += a*mu[0]*mu[1];
    q[CLN_D11+4] += a*mu[0]*mu[2];
    q[CLN_D11+5] += a*mu[1]*mu[2];
    q[CLN_C1] += d1;
  }
};

// one cell's directions as a strided row: the address once per cell (dummy: stride 0)
struct DirRow {
  Real *p;
  int64_t s;
  KOKKOS_INLINE_FUNCTION Real operator[](const int d) const {return p[d*s];}
};

KOKKOS_INLINE_FUNCTION
DirRow ScDirRow(const RadiationVet::ScRag &vi, const int m, const int kb, const int jb,
                const int i) {
  Real *p = &vi(m,0,kb,jb,i);
  return DirRow{p, (p == vi.d.data() + vi.dummy) ? 0 : 1};
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAD_VET_MOMENTS_HPP_
