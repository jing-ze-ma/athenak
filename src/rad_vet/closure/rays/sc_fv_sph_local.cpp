//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph_local.cpp
//! \brief <rad_vet>/ray_fv on sp, ray_fv_frame = local (frame A): finite-volume discrete
//! ordinates with directions fixed in the cell's frame, n = mu r + eta th + xi ph,
//! eta = s cos w, xi = s sin w, s = sqrt(1 - mu^2), on the (mu, w) product set (GL mu
//! ascending, w_k = (k + 1/2) 2 pi / nw); vgd_dir holds (mu, eta, xi, weight).
//!
//! Conservative streaming over the true curved cell (Liouville: the angular velocities
//! dmu/ds = (1 - mu^2)/r and dw/ds = -s sin w cot/r cancel div n at fixed (mu, w)):
//!   faces mu A_r, eta A_th, xi A_ph;
//!   mu edges (c_r / wt_m)(al_{m+1/2} I_m - al_{m-1/2} I_{m-1}), c_r = (A_r,hi - A_r,lo)/2,
//!     al_{m+1/2} - al_{m-1/2} = -2 wt_m mu_m (wt: the GL weight, sum 2);
//!   w edges v_e I_up(e), v_e = -s c_t b_e, c_t = A_th,hi - A_th,lo,
//!     b_{k+1/2} - b_{k-1/2} = cos w_k (b = 0 at w = 0, pi exactly).
//! A uniform isotropic field is exact per direction, and sum_d w_d T_d = 0 per cell, so
//! E = sum w I is the photon count of the faces alone.
//! Order: mu rings ascending; the w flow runs toward w = 0 where c_t > 0 (north rows) and
//! toward w = pi where c_t < 0 (south): the (cell, angle) graph has one 4-cycle across
//! the equator, broken by sweeping the north rows first: their eta < 0 inflow through the
//! equator (and a theta-periodic seam's inflow from a later row) is the previous build's.
//! Inside a phase four groups (sign mu, then the hemisphere's first / second eta sign)
//! share one r and theta order; one launch per level = r rank + theta rank + angle step,
//! one thread per (shell, row, direction) solving its periodic phi ring exactly (cyclic
//! bidiagonal: one pass for the closing value, one to write).
//! Space in deviation form: face = I_U + rho_U (S_D - S_U)/2 between swept cells, rho of
//! the upwind cell (uint8, k/255: both sides read the same value) cut in the sweep so a
//! face keeps half its upwind I and a cell's outflow corrections take at most half its
//! inflow + source (FVHOLO sweep3 rules), ray_fv_nit ring iterations; angle edges upwind.
//! Doppler: chi Gamma, S Gamma^-4 (Gamma of the local n in the gas's local beta).
//! Scope (as the lab sweep): one MeshBlock, one rank, ring off, open x1, periodic phi.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep)

#include <math.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"

namespace radvet {

namespace {

// angle table columns (vgd_fva_t): mu, eta, xi, al_hi/wt, al_lo/wt, -s b_lo, -s b_hi,
// the w neighbours below / above (as Real), the ring m, its GL weight wt
constexpr int FA_NT = 11;

struct ScFvLoc {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cs, iw, bf;
  DvceArray2D<Real> at, x1f, x2f, x3f, x2v, x3v;
  Kokkos::View<uint8_t ****, LayoutWrapper, DevMemSpace> rh;   // (d, k, j, i - is)
  DvceArray4D<Real> lg;   // (slot, k, i - is, d): the rows a lagged link reads, rho
  int j0s = -1;           // the first south row
  int is = 0, ie = 0, js = 0, je = 0, ks = 0, ke = 0, wb = 0, i0 = 0, n2 = 0, n3 = 0;
  int nw = 0, nit = 2;
  bool emi = false, per2 = false, dop = false;
  Real iemit = 0.0, ihi = 0.0, ic = 1.0;

  KOKKOS_INLINE_FUNCTION
  Real &I(const int d, const int k, const int j, const int i) const {
    return vi(0,d,k - ks + wb,j - js + wb,i);
  }
  KOKKOS_INLINE_FUNCTION
  Real Cs(const int v, const int k, const int j, const int i) const {
    return exp(cs(0,v,k - ks + wb,j - js + wb,i));
  }
  // Gamma of direction d in the gas of cell (k, j, i) (1 at rest)
  KOKKOS_INLINE_FUNCTION
  Real Gam(const int d, const int k, const int j, const int i) const {
    if (!dop) return 1.0;
    Real e[3][3];
    LocalBasis(x2v(0,j), x3v(0,k), e);
    Real nb = 0.0, b2 = 0.0;
    for (int b = 0; b < 3; ++b) {
      const Real v = e[b][0]*bf(0,0,k,j,i) + e[b][1]*bf(0,1,k,j,i) + e[b][2]*bf(0,2,k,j,i);
      nb += at(d,b)*v;
      b2 += v*v;
    }
    return (1.0 - nb)/sqrt(1.0 - b2);
  }
  KOKKOS_INLINE_FUNCTION
  Real Sd(const int d, const int k, const int j, const int i) const {
    const Real g = Gam(d, k, j, i);
    return Cs(1, k, j, i)/SQR(SQR(g));
  }
  KOKKOS_INLINE_FUNCTION
  Real Rho(const int d, const int k, const int j, const int i) const {
    return rh(d,k - ks,j - js,i - is)*(1.0/255.0);
  }
  KOKKOS_INLINE_FUNCTION
  bool Swept(const int i) const {return i >= is + i0 && i <= ie;}
  KOKKOS_INLINE_FUNCTION
  void Geo(const int k, const int j, const int i, Real &v, Real ar[2], Real ath[2],
           Real &aph) const {
    const Real r1 = x1f(0,i), r2 = x1f(0,i+1), t1 = x2f(0,j), t2 = x2f(0,j+1);
    const Real dp = x3f(0,k+1) - x3f(0,k), hr = 0.5*(r2*r2 - r1*r1);
    const Real dc = cos(t1) - cos(t2);
    Real s1 = sin(t1), s2 = sin(t2);
    if (fabs(s1) < 1.0e-15) s1 = 0.0;   // a pole
    if (fabs(s2) < 1.0e-15) s2 = 0.0;
    v = (r2*r2*r2 - r1*r1*r1)/3.0*dc*dp;
    ar[0] = r1*r1*dc*dp;
    ar[1] = r2*r2*dc*dp;
    ath[0] = s1*hr*dp;
    ath[1] = s2*hr*dp;
    aph = hr*(t2 - t1);
  }
  // the theta neighbour of row j (hi: across the high face); a periodic seam's image
  KOKKOS_INLINE_FUNCTION
  int Jn(const int j, const int hi) const {
    const int jn = j + (hi ? 1 : -1);
    if (jn < js) return per2 ? je : -1;
    if (jn > je) return per2 ? js : -1;
    return jn;
  }
  // the hemisphere phase of row j (0 north: swept first)
  KOKKOS_INLINE_FUNCTION
  int Ph(const int j) const {return (sin(x2f(0,j+1)) - sin(x2f(0,j)) > 0.0) ? 0 : 1;}
  // the lag slot of row j (a seam row or the first south row), -1 none
  KOKKOS_INLINE_FUNCTION
  int Slot(const int j) const {
    return (j == js) ? 0 : ((j == je) ? 1 : ((j == j0s) ? 2 : -1));
  }
  // row ju, read by row j along eta, is swept after j (the equator, a seam): the previous
  // build's I (vgd_i is the build's scratch in between, so the rows are kept in lg)
  KOKKOS_INLINE_FUNCTION
  bool Lagged(const int ju, const int j, const Real et) const {
    const int pu = Ph(ju), pj = Ph(j);
    return pu > pj || (pu == pj && ((et > 0.0) ? ju > j : ju < j));
  }
  // the r inflow value of cell (k, j, i), direction d (u = mu)
  KOKKOS_INLINE_FUNCTION
  Real Rin(const int d, const Real u, const int k, const int j, const int i,
           const Real sc) const {
    if (u > 0.0) {
      if (Swept(i - 1)) return I(d, k, j, i - 1) + 0.5*Rho(d, k, j, i - 1)*(sc - Sd(d, k, j,
                                                                                   i - 1));
      if (i0 > 0) {   // the ray cut: the cell below's diffusion-limit intensity
        const Real f[3] = {iw(0,VET_IW_F1,k,j,i-1), iw(0,VET_IW_F2,k,j,i-1),
                           iw(0,VET_IW_F3,k,j,i-1)};
        const Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        const Real nv[3] = {at(d,0), at(d,1), at(d,2)};
        return ThickI(e, f, iw(0,VET_IW_EN,k,j,i-1), ic, nv);
      }
      return emi ? iemit : sc;
    }
    if (i < ie) return I(d, k, j, i + 1) + 0.5*Rho(d, k, j, i + 1)*(sc - Sd(d, k, j, i + 1));
    return ihi;
  }
  // the parts of cell (k, j, i)'s balance that do not depend on its phi ring: num0 (source,
  // r / theta / angle inflows), den0 (all outflows incl. phi), the outflow areas a[3]
  // (r, theta, phi: |n.A|) and S differences ds[3] to the downstream cells
  KOKKOS_INLINE_FUNCTION
  void Fixed(const int d, const int k, const int j, const int i, Real &num, Real &den,
             Real a[3], Real ds[3], Real &sc) const {
    const Real u = at(d,0), et = at(d,1), xs = at(d,2);
    Real v, ar[2], ath[2], aph;
    Geo(k, j, i, v, ar, ath, aph);
    const Real g = Gam(d, k, j, i), chi = Cs(0, k, j, i)*g;
    sc = Cs(1, k, j, i)/SQR(SQR(g));
    const Real tn = td.In(sc, 0, d, k - ks + wb, j - js + wb, i);
    num = v*(chi*sc + td.q*tn);
    den = v*(td.q + chi);
    // r
    const int ou = (u > 0.0) ? 1 : 0;
    num += fabs(u)*ar[1 - ou]*Rin(d, u, k, j, i, sc);
    a[0] = fabs(u)*ar[ou];
    den += a[0];
    const int id = i + (ou ? 1 : -1);
    ds[0] = Swept(id) ? Sd(d, k, j, id) - sc : 0.0;
    // theta (the upwind row's face value; a pole has no area)
    const int ot = (et > 0.0) ? 1 : 0;
    const int ju = Jn(j, 1 - ot), jd = Jn(j, ot);
    // (a lagged link: the kept row and its rho; remade rows (rho < 0) a cut from the row
    // alone, face >= I_U/2)
    if (ju >= 0 && ath[1 - ot] != 0.0) {
      const bool lag = Lagged(ju, j, et);
      const Real iu = lag ? lg(Slot(ju),k - ks,i - is,d) : I(d, k, ju, i);
      const Real du = sc - Sd(d, k, ju, i);
      Real ru = lag ? lg(3 + Slot(ju),k - ks,i - is,d) : Rho(d, k, ju, i);
      if (ru < 0.0) ru = (du < 0.0) ? fmin(fmax(iu, 0.0)/(-du), 1.0) : 1.0;
      num += fabs(et)*ath[1 - ot]*(iu + 0.5*ru*du);
    }
    a[1] = fabs(et)*ath[ot];
    den += a[1];
    ds[1] = (jd >= 0) ? Sd(d, k, jd, i) - sc : 0.0;
    // phi: outflow here, the inflow is the ring's
    a[2] = fabs(xs)*aph;
    den += a[2];
    // mu edges: in from ring m - 1 (same w), out through m + 1/2
    const Real cr = 0.5*(ar[1] - ar[0]);
    den += cr*at(d,3);
    if (at(d,4) != 0.0) num += cr*at(d,4)*I(d - nw, k, j, i);
    // w edges: v_e = -s b_e c_t toward +w
    const Real ct = ath[1] - ath[0];
    const Real vl = at(d,5)*ct, vh = at(d,6)*ct;
    const int dl = static_cast<int>(at(d,7)), dh = static_cast<int>(at(d,8));
    if (vh > 0.0) den += vh;
    else if (vh < 0.0) num -= vh*I(dh, k, j, i);
    if (vl < 0.0) den -= vl;
    else if (vl > 0.0) num += vl*I(dl, k, j, i);
  }
  // rho of a cell from the iterate iv, its fixed inflow + source tot (FVHOLO rules)
  KOKKOS_INLINE_FUNCTION
  Real RhoCut(const Real iv, const Real tot, const Real a[3], const Real ds[3]) const {
    Real dw = 0.0, rho = 1.0;
    for (int c = 0; c < 3; ++c) dw += 0.5*a[c]*ds[c];
    if (dw > 0.5*tot) rho = (tot > 0.0) ? 0.5*tot/dw : 0.0;
    const Real ip = fmax(iv, 0.0);
    for (int c = 0; c < 3; ++c) {
      if (0.5*rho*ds[c] < -0.5*ip) rho = ip/(-ds[c]);
    }
    return fmin(fmax(floor(255.0*rho), 0.0), 255.0);
  }
  // the phi ring of (j, i) in direction d: nit iterations of (rho from the iterate,
  // exact cyclic solve); the ring's iterate lives in vi
  KOKKOS_INLINE_FUNCTION
  void Ring(const int d, const int j, const int i) const {
    const Real xs = at(d,2);
    const int st = (xs > 0.0) ? 1 : -1;
    const int k0 = (xs > 0.0) ? ks : ke;
    auto kn = [&](const int k, const int s) {
      const int q = k + s;
      return (q > ke) ? ks : ((q < ks) ? ke : q);
    };
    for (int it = 0; it < nit; ++it) {
      // rho of every ring cell from the current iterate
      for (int k = ks; k <= ke; ++k) {
        Real num, den, a[3], ds[3], sc;
        Fixed(d, k, j, i, num, den, a, ds, sc);
        const int ku = kn(k, -st);
        // the first iterate: S (vgd_i holds no earlier build's I)
        const Real iku = it ? I(d, ku, j, i) : Sd(d, ku, j, i);
        const Real ik = it ? I(d, k, j, i) : sc;
        const Real tot = num + a[2]*fmax(iku, 0.0);
        rh(d,k - ks,j - js,i - is) = static_cast<uint8_t>(RhoCut(ik, tot,
                                                                       a, ds));
      }
      // two marches: the closing value X, then the ring from X
      Real pp = 1.0, qq = 0.0, x = 0.0;
      for (int pass = 0; pass < 2; ++pass) {
        int k = k0;
        for (int t = 0; t < n3; ++t, k = kn(k, st)) {
          Real num, den, a[3], ds[3], sc;
          Fixed(d, k, j, i, num, den, a, ds, sc);
          const int ku = kn(k, -st);
          const Real ro = Rho(d, k, j, i), ru = Rho(d, ku, j, i);
          const Real c0 = num - 0.5*ro*(a[0]*ds[0] + a[1]*ds[1] + a[2]*ds[2]) +
                          a[2]*0.5*ru*(sc - Sd(d, ku, j, i));
          if (pass == 0) {
            pp = a[2]*pp/den;
            qq = (c0 + a[2]*qq)/den;
          } else {
            x = (c0 + a[2]*x)/den;
            I(d, k, j, i) = x;
          }
        }
        if (pass == 0) x = (pp < 1.0) ? qq/(1.0 - pp) : qq;
      }
    }
  }
  // the value on the low face of cell (k, j, i) along a (0 r, 1 theta, 2 phi) carried by
  // direction d, as the sweep used it (deviation between swept cells, else upwind I)
  KOKKOS_INLINE_FUNCTION
  Real Face(const int d, const int a, const int k, const int j, const int i) const {
    const int kl = (a == 2) ? ((k > ks) ? k - 1 : ke) : k;
    const int jl = (a == 1) ? Jn(j, 0) : j, il = i - (a == 0);
    const bool up = at(d,a) > 0.0;
    if (a == 0 && i == is) {   // the mesh's inner face
      return up ? (emi ? iemit : Sd(d, k, j, i)) : I(d, k, j, i);
    }
    if (jl < 0) return up ? 0.0 : I(d, k, j, i);   // an open theta edge
    const bool sw = Swept(i) && Swept(il);
    const int ku = up ? kl : k, ju = up ? jl : j, iu = up ? il : i;
    const int kd = up ? k : kl, jd = up ? j : jl, id = up ? i : il;
    return I(d, ku, ju, iu) + (sw ? 0.5*Rho(d, ku, ju, iu)*(Sd(d, kd, jd, id) -
                                                         Sd(d, ku, ju, iu)) : 0.0);
  }
  // the rays' angle-edge Eddingtons of cell (k, j, i): D_perp (mu edges) and D_phph
  // (w edges), so that sum_d w n_d T_d = (-c_r J D_perp, ..., -c_t J D_phph (w part), ..)
  // exactly; -1 in a dark cell
  KOKKOS_INLINE_FUNCTION
  void EdgeD(const int k, const int j, const int i, const int n, Real g[2]) const {
    Real e = 0.0, pp = 0.0, pw = 0.0;
    const Real ct = sin(x2f(0,j+1)) - sin(x2f(0,j));
    for (int d = 0; d < n; ++d) {
      const Real wt = at(d,10), iv = I(d, k, j, i);
      e += 0.5*wt/nw*iv;
      if (at(d,9) > 0.0) {   // mu edge below ring m: I of ring m - 1
        pp += 0.5/nw*at(d,4)*wt*(at(d,0) - at(d - nw,0))*I(d - nw, k, j, i);
      }
      const int dl = static_cast<int>(at(d,7));   // w edge below k
      const Real iu = (at(d,5)*ct > 0.0) ? I(dl, k, j, i) : iv;
      pw += 0.5*wt/nw*(-at(d,5))*iu*(at(dl,1) - at(d,1));
    }
    g[0] = (e > 0.0) ? pp/e : -1.0;
    g[1] = (e > 0.0) ? pw/e : -1.0;
  }
  // the photon balance residual of cell (k, j, i), direction d, with the stored values
  KOKKOS_INLINE_FUNCTION
  Real Res(const int d, const int k, const int j, const int i, Real &ab) const {
    Real num, den, a[3], ds[3], sc;
    Fixed(d, k, j, i, num, den, a, ds, sc);
    const Real xs = at(d,2);
    const int ku = (xs > 0.0) ? ((k > ks) ? k - 1 : ke) : ((k < ke) ? k + 1 : ks);
    const Real ro = Rho(d, k, j, i), ru = Rho(d, ku, j, i);
    num += -0.5*ro*(a[0]*ds[0] + a[1]*ds[1] + a[2]*ds[2]) +
           a[2]*(I(d, ku, j, i) + 0.5*ru*(sc - Sd(d, ku, j, i)));
    ab = fabs(num) + den*fabs(I(d, k, j, i));
    return num - den*I(d, k, j, i);
  }
};

// the lagged rows after a sweep; n0: at a step's first sweep I^n's (S where not stored;
// tna: I^n made), a function of the restart state
void FvLocKeep(const ScFvLoc &f, const bool n0, const bool tna) {
  const int n = f.at.extent_int(0);
  auto tn = f.td;
  tn.q = 1.0;
  par_for("vet_fva_keep", DevExeSpace(), 0, 2, f.ks, f.ke, f.is + f.i0, f.ie, 0, n - 1,
  KOKKOS_LAMBDA(const int t, const int k, const int i, const int d) {
    const int j = (t == 0) ? f.js : ((t == 1) ? f.je : f.j0s);
    if (j < f.js) return;
    const Real s0 = f.Sd(d, k, j, i);
    const Real in = tna ? tn.In(s0, 0, d, k - f.ks + f.wb, j - f.js + f.wb, i) : s0;
    f.lg(t,k - f.ks,i - f.is,d) = n0 ? in : f.I(d, k, j, i);
    f.lg(3 + t,k - f.ks,i - f.is,d) = n0 ? -1.0 : f.Rho(d, k, j, i);
  });
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocSetup
//! \brief frame A's direction set (local components in vgd_dir), angle table and the
//! per (phase, group) direction steps (host, once)

void RadiationVet::ScFvLocSetup() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmu = vgd_gl_nmu, nw = vgd_gl_nphi, n = vgd_n;
  if (nmu < 2 || nw < 4 || nw % 2 != 0 || nmu*nw != n) {
    RadVetFatal("<rad_vet>/ray_fv_frame = local needs the product set: vet_gd_gl_nmu >= 2 "
                "and an even vet_gd_gl_nphi >= 4 (the set is rebuilt in the cell frame)");
  }
  // GL on [-1, 1], ascending
  std::vector<double> mu(nmu), wt(nmu);
  for (int q = 0; q < nmu; ++q) {
    double z = -std::cos(M_PI*(q + 0.75)/(nmu + 0.5)), pp = 1.0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int l = 1; l <= nmu; ++l) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0*l - 1.0)*z*p2 - (l - 1.0)*p3)/l;
      }
      pp = nmu*(z*p1 - p2)/(z*z - 1.0);
      const double dz = p1/pp;
      z -= dz;
      if (std::fabs(dz) < 1.0e-15) break;
    }
    mu[q] = z;
    wt[q] = 2.0/((1.0 - z*z)*pp*pp);
  }
  std::vector<double> al(nmu + 1, 0.0), bw(nw + 1, 0.0);
  for (int m = 0; m < nmu; ++m) al[m + 1] = al[m] - 2.0*wt[m]*mu[m];
  al[nmu] = 0.0;
  for (int k = 0; k < nw; ++k) bw[k + 1] = bw[k] + std::cos((k + 0.5)*2.0*M_PI/nw);
  bw[0] = bw[nw/2] = bw[nw] = 0.0;
  Kokkos::realloc(vgd_fva_t, n, FA_NT);
  auto ht = Kokkos::create_mirror_view(vgd_fva_t);
  auto hd = Kokkos::create_mirror_view(vgd_dir);
  for (int m = 0; m < nmu; ++m) {
    const double s = std::sqrt(std::max(1.0 - mu[m]*mu[m], 0.0));
    for (int k = 0; k < nw; ++k) {
      const int d = m*nw + k;
      const double w = (k + 0.5)*2.0*M_PI/nw;
      const double nv[3] = {mu[m], s*std::cos(w), s*std::sin(w)};
      for (int b = 0; b < 3; ++b) {hd(d,b) = nv[b]; ht(d,b) = nv[b];}
      hd(d,3) = 0.5*wt[m]/nw;
      ht(d,3) = al[m + 1]/wt[m];
      ht(d,4) = al[m]/wt[m];
      ht(d,5) = -s*bw[k];
      ht(d,6) = -s*bw[k + 1];
      ht(d,7) = m*nw + (k + nw - 1) % nw;
      ht(d,8) = m*nw + (k + 1) % nw;
      ht(d,9) = m;
      ht(d,10) = wt[m];
    }
  }
  Kokkos::deep_copy(vgd_fva_t, ht);
  Kokkos::deep_copy(vgd_dir, hd);
  // rows by hemisphere (sign of sin(th_hi) - sin(th_lo)), each in ascending j
  auto x2f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx2f);
  std::vector<int> rows[2];
  for (int j = indcs.js; j <= indcs.je; ++j) {
    const double c = std::sin(x2f(0,j+1)) - std::sin(x2f(0,j));
    rows[(c > 0.0) ? 0 : 1].push_back(j);
  }
  // per phase p, group g (sign mu: -, +; then the phase's first, second eta sign) the
  // steps (t, branch) -> d, -1 none; north: w from pi to 0, south: from 0 to pi
  const int h = nw/2;
  std::vector<int> ko[2];
  for (int t = 0; t < h; ++t) {
    ko[0].push_back(h - 1 - t);
    ko[0].push_back(h + t);
    ko[1].push_back(t);
    ko[1].push_back(nw - 1 - t);
  }
  vgd_fva_ng.assign(8, 0);
  std::vector<std::vector<int>> gs(8);
  for (int p = 0; p < 2; ++p) {
    for (int g = 0; g < 4; ++g) {
      const bool up = (g >= 2), first = (g % 2 == 0);
      std::vector<int> &v = gs[4*p + g];
      for (int m = 0; m < nmu; ++m) {
        if ((mu[m] > 0.0) != up) continue;
        // each branch in its own w order (an eta = 0 direction, nw/2 odd, sits on one
        // branch only: pairing the filtered ring would put it beside its downwind one)
        std::vector<int> br[2];
        for (int kk = 0; kk < nw; ++kk) {
          const int k = ko[p][kk];
          const bool eneg = std::cos((k + 0.5)*2.0*M_PI/nw) < 0.0;
          // the phase's first eta sign: north eta < 0, south eta > 0
          if ((eneg == (p == 0)) == first) br[kk % 2].push_back(m*nw + k);
        }
        // step t: the t-th direction of each branch (both leave the start together)
        for (size_t c = 0; c < std::max(br[0].size(), br[1].size()); ++c) {
          for (int b = 0; b < 2; ++b) v.push_back((c < br[b].size()) ? br[b][c] : -1);
        }
      }
      vgd_fva_ng[4*p + g] = static_cast<int>(v.size()/2);
    }
  }
  int mx = 1;
  for (auto &v : gs) mx = std::max<int>(mx, v.size()/2);
  Kokkos::realloc(vgd_fva_gd, 8, mx, 2);
  auto hg = Kokkos::create_mirror_view(vgd_fva_gd);
  Kokkos::deep_copy(hg, -1);
  for (int c = 0; c < 8; ++c) {
    for (size_t q = 0; q < gs[c].size(); ++q) hg(c,q/2,q % 2) = gs[c][q];
  }
  Kokkos::deep_copy(vgd_fva_gd, hg);
  const int nr = std::max<int>(std::max(rows[0].size(), rows[1].size()), 1);
  Kokkos::realloc(vgd_fva_rows, 2, nr);
  auto hr = Kokkos::create_mirror_view(vgd_fva_rows);
  vgd_fva_j0s = rows[1].empty() ? -1 : rows[1][0];
  vgd_fva_nr[0] = static_cast<int>(rows[0].size());
  vgd_fva_nr[1] = static_cast<int>(rows[1].size());
  for (int p = 0; p < 2; ++p) {
    for (size_t q = 0; q < rows[p].size(); ++q) hr(p,q) = rows[p][q];
  }
  Kokkos::deep_copy(vgd_fva_rows, hr);
  vgd_fva_ok = true;
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv frame local: %d x %d (mu, w) directions, rows north %d "
                "south %d, steps per group %d %d %d %d | %d %d %d %d\n", nmu, nw,
                vgd_fva_nr[0], vgd_fva_nr[1], vgd_fva_ng[0], vgd_fva_ng[1], vgd_fva_ng[2],
                vgd_fva_ng[3], vgd_fva_ng[4], vgd_fva_ng[5], vgd_fva_ng[6], vgd_fva_ng[7]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocMake
//! \brief the frame-A rule struct (pf: a ScFvLoc) from the current state

void RadiationVet::ScFvLocMake(void *pf) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  if (!vgd_fva_ok) ScFvLocSetup();
  ScFvLoc &f = *static_cast<ScFvLoc *>(pf);
  f.vi = vgd_i;
  f.td = ScTd();
  f.cs = vgd_cs;
  f.iw = iw;
  f.bf = vray_bf;
  f.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  f.at = vgd_fva_t;
  f.x1f = pmy_pack->pcoord->xx1f;
  f.x2f = pmy_pack->pcoord->xx2f;
  f.x3f = pmy_pack->pcoord->xx3f;
  f.x2v = pmy_pack->pcoord->x2v;
  f.x3v = pmy_pack->pcoord->x3v;
  f.is = indcs.is; f.ie = indcs.ie; f.js = indcs.js; f.je = indcs.je;
  f.ks = indcs.ks; f.ke = indcs.ke;
  f.n2 = indcs.nx2; f.n3 = indcs.nx3;
  f.wb = vgd_w;
  f.i0 = vgd_scut;
  f.nw = vgd_gl_nphi;
  f.nit = vgd_fv_nit;
  f.per2 = !vet_x2open;
  f.emi = VetBcEmit();
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.ic = 1.0/c_light;
  if (vgd_fva_rh.extent_int(0) != vgd_n) {
    Kokkos::realloc(vgd_fva_rh, vgd_n, f.n3, f.n2, indcs.nx1);
    Kokkos::deep_copy(vgd_fva_rh, 127);
  }
  f.rh = vgd_fva_rh;
  if (vgd_fva_lg.extent_int(3) != vgd_n) {
    Kokkos::realloc(vgd_fva_lg, 6, f.n3, indcs.nx1, vgd_n);
  }
  f.lg = vgd_fva_lg;
  f.j0s = vgd_fva_j0s;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFvSphLocal
//! \brief one frame-A sweep of every direction: north rows, then south rows; per phase
//! four groups, one launch per level over (step, theta rank, branch)

void RadiationVet::ScSweepFvSphLocal() {
  if (vgd_xff_prep) return;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(pm->nmb_total == 1 && global_variable::nranks == 1, " one MeshBlock;");
  need(!cln_ring, " ring = off;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT, " open x1 faces;");
  need(!vet_x3open, " periodic phi;");
  need(ibm_nr == 0, " no x1 beams (lab directions);");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv_frame = local (study) needs:" + lack);
  ScFvLoc f;
  ScFvLocMake(&f);
  const int n = vgd_n, nsh = f.ie - (f.is + f.i0) + 1;
  if (f.td.q < 0.0) {   // an accept: I^n
    par_for("vet_fva_acc", vgd_cur, 0, n - 1, f.ks, f.ke, f.js, f.je, f.is + f.i0, f.ie,
    KOKKOS_LAMBDA(const int d, const int k, const int j, const int i) {
      f.I(d, k, j, i) = f.td.In(f.Sd(d, k, j, i), 0, d, k - f.ks + f.wb, j - f.js + f.wb, i);
    });
    return;
  }
  // the lagged rows: the last sweep's; at a step's first sweep (a new time; a dt retry
  // restores vgd_fvs_t) remade from I^n, so neither they nor rho are restart state
  const bool tna = vgd_tds.is_allocated();
  if (vgd_fvs_n == 0 || (tna && pm->time != vgd_fvs_t)) FvLocKeep(f, true, tna);
  vgd_fvs_t = pm->time;
  vgd_hsweep += 1;
  vgd_fvs_n += 1;
  auto gd = vgd_fva_gd;
  auto rows = vgd_fva_rows;
  for (int sw = 0; sw < vgd_fv_nsw; ++sw) {
  for (int p = 0; p < 2; ++p) {
    const int nh = vgd_fva_nr[p];
    if (nh == 0) continue;
    for (int g = 0; g < 4; ++g) {
      const int c = 4*p + g, ng = vgd_fva_ng[c];
      if (ng == 0) continue;
      for (int lv = 0; lv < nsh + nh + ng - 2; ++lv) {
        par_for("vet_fva_sweep", vgd_cur, 0, ng - 1, 0, nh - 1, 0, 1,
        KOKKOS_LAMBDA(const int t, const int jr, const int br) {
          const int ir = lv - t - jr;
          const int d = gd(c,t,br);
          if (ir < 0 || ir >= nsh || d < 0) return;
          const int i = (f.at(d,0) > 0.0) ? f.is + f.i0 + ir : f.ie - ir;
          const int j = rows(p,(f.at(d,1) > 0.0) ? jr : nh - 1 - jr);
          f.Ring(d, j, i);
        });
      }
    }
  }
  FvLocKeep(f, false, tna);
  }
  if (vgd_fv_check) ScFvLocCheck(&f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocFaceSums
//! \brief frame A's face sums (in place of RayFaceSums): CLN_FX, F2, F3 of the low faces
//! sum_d w (n . a) I_f per unit area and the stress columns in the cell frame (the face's
//! local basis), CLN_G the angle-edge Eddingtons for HrCurv

void RadiationVet::ScFvLocFaceSums() {
  ScFvLoc f;
  ScFvLocMake(&f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n;
  auto cs = cln_s;
  auto dir = vgd_dir;
  cln_gdx = DevArgs(MakeArgs(), 3);
  par_for("vet_fva_fs", DevExeSpace(), indcs.ks, indcs.ke, indcs.js, indcs.je, indcs.is,
          indcs.ie,
  KOKKOS_LAMBDA(const int k, const int j, const int i) {
    for (int a = 0; a < 3; ++a) {
      Real q[4] = {0.0, 0.0, 0.0, 0.0};
      for (int d = 0; d < n; ++d) {
        const Real w = dir(d,3)*f.at(d,a)*f.Face(d, a, k, j, i);
        q[0] += w;
        for (int b = 0; b < 3; ++b) q[1+b] += w*f.at(d,b);
      }
      const int s = (a == 0) ? CLN_FX : ((a == 1) ? CLN_F2 : CLN_F3);
      for (int c = 0; c < 4; ++c) cs(0,s+c,k,j,i) = q[c];
    }
    Real g[2];
    f.EdgeD(k, j, i, n, g);
    cs(0,CLN_G,k,j,i) = g[0];
    cs(0,CLN_G+1,k,j,i) = g[1];
  });
  GhostFill(cln_s, CLN_F2, 4);
  GhostFill(cln_s, CLN_F3, 4);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocCheck
//! \brief <rad_vet>/ray_fv_check for frame A: per (shell, direction) photon balance with
//! the stored values (the lagged equator / seam inflows changed since they were read:
//! their defect shows here), max |I/S - 1|, the theta/phi spread of E per shell, I < 0

void RadiationVet::ScFvLocCheck(const void *pf) {
  const ScFvLoc f = *static_cast<const ScFvLoc *>(pf);
  const int n = vgd_n, i0 = f.is + f.i0;
  auto dir = vgd_dir;
  DvceArray2D<Real> sh("vet_fva_chk", f.ie + 1, 8);
  par_for("vet_fva_chk", vgd_cur, i0, f.ie, 0, 0,
  KOKKOS_LAMBDA(const int i, const int) {
    Real r = 0.0, a = 0.0, cm = 0.0, l = 0.0, ng = 0.0, emx = -1.0, emn = 1.0e300;
    Real smx = -1.0, smn = 1.0e300;
    for (int k = f.ks; k <= f.ke; ++k) {
      for (int j = f.js; j <= f.je; ++j) {
        Real e = 0.0;
        for (int d = 0; d < n; ++d) {
          Real ab;
          const Real res = f.Res(d, k, j, i, ab);
          r += res;
          a += ab;
          cm = fmax(cm, fabs(res)/fmax(ab, 1.0e-300));
          l = fmax(l, fabs(f.I(d, k, j, i)/f.Sd(d, k, j, i) - 1.0));
          ng += (f.I(d, k, j, i) < 0.0) ? 1.0 : 0.0;
          e += dir(d,3)*f.I(d, k, j, i);
        }
        emx = fmax(emx, e);
        emn = fmin(emn, e);
        smx = fmax(smx, f.Cs(1, k, j, i));
        smn = fmin(smn, f.Cs(1, k, j, i));
      }
    }
    sh(i,0) = r;
    sh(i,1) = a;
    sh(i,2) = cm;
    sh(i,3) = l;
    sh(i,4) = ng;
    sh(i,5) = (emx - emn)/fmax(fabs(emx), 1.0e-300);
    sh(i,6) = (smx - smn)/fmax(fabs(smx), 1.0e-300);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sh);
  Real bal = 0.0, cell = 0.0, lsum = 0.0, neg = 0.0, spr = 0.0, sps = 0.0;
  for (int i = i0; i <= f.ie; ++i) {
    bal = std::max(bal, std::fabs(h(i,0))/h(i,1));
    cell = std::max(cell, h(i,2));
    lsum = std::max(lsum, h(i,3));
    neg += h(i,4);
    spr = std::max(spr, h(i,5));
    sps = std::max(sps, h(i,6));
  }
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv local check (sweep %d): per shell balance max %.2e, per "
                "(cell, dir) max %.2e, max |I/S - 1| %.2e, E spread per shell %.2e (S "
                "%.2e), I < 0: %.0f (q %.3e cut %d)\n", vgd_fvs_n, bal, cell, lsum, spr, sps,
                neg, f.td.q, f.i0);
  }
}

}  // namespace radvet
