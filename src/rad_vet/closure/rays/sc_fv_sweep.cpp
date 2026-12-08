//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sweep.cpp
//! \brief <rad_vet>/ray_fv: the Cartesian slab's rays as upwind finite-volume discrete
//! ordinates (FV-DO) in place of the short characteristics.
//!
//! Per direction n the cell average I solves
//!   (q + chi) I + sum_a (|n_a|/dx_a) (Phi_out,a - Phi_in,a) = chi S + q I^n,
//! q = 1/(c h) (ScTdK; 0 steady), one face value Phi per face, U, D its upwind and
//! downwind cells:
//!   Phi = I_U [(1 + w)/2 (1 + theta_U) + (1 - w)/2 (E_D/E_U) (1 + theta_D)],
//! w = 1/(1 + alpha min(chi_U, chi_D) dx) the thick-face weight (IDORT closure_weight;
//! alpha = 0: upwind): the face blends U's reconstruction with D's, the downwind cell's
//! value taken as U's intensity times the moments' ratio E_D/E_U.  theta is the
//! MC-limited relative slope of E toward the face (|theta| <= 1).  Every shape comes from
//! the state the rays read (iw: the stage's E), none from an earlier ray build, and the
//! face is linear in I_U with coefficients >= 0, so I >= 0 by construction.  The photon
//! balance of every direction telescopes.  At a ray cut the inflow is the diffusion-limit
//! intensity E + 3 n . F/c (ThickI) of the cell below, the face's one value.  The sweep
//! runs the diagonal planes of the upwind order; the closure's face sums (CLN_FX, F2,
//! F3) are the same face values (ScFvFaceSums).
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_closure.cpp (TraceRays)

#include <math.h>

#include <algorithm>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"

namespace radvet {

namespace {

// the FV-DO cell and face rules, shared by the sweep and the face sums
struct ScFv {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cs, iw;   // ln chi, ln S (band); the rays' state E, F
  DvceArray2D<Real> dir;
  DvceArray4D<Real> bmi;      // the inner x1 face's beams (ImplBeamInit)
  Kokkos::Array<int, 4> bmr;
  Kokkos::Array<Real, 3> dx;
  Kokkos::Array<int, 3> nx;
  Kokkos::Array<bool, 3> per;
  int is = 0, js = 0, ks = 0, i0 = 0, wb = 0, nax = 2, bmn = 0;   // (i0: vgd_scut)
  bool emi = false, bfc = false, slp = true;
  Real iemit = 0.0, ihi = 0.0, alpha = 0.0, ic = 1.0;

  KOKKOS_INLINE_FUNCTION
  Real I(const int d, const int c[3]) const {
    return vi(0,d,c[2] + wb,c[1] + wb,c[0] + is);
  }
  KOKKOS_INLINE_FUNCTION
  Real Chi(const int c[3]) const {return exp(cs(0,0,c[2] + wb,c[1] + wb,c[0] + is));}
  KOKKOS_INLINE_FUNCTION
  Real S(const int c[3]) const {return exp(cs(0,1,c[2] + wb,c[1] + wb,c[0] + is));}
  // the neighbour of c on side hi of axis a; false at a mesh face (x1, open) or the cut
  KOKKOS_INLINE_FUNCTION
  bool Nb(const int a, const int hi, int c[3]) const {
    c[a] += hi ? 1 : -1;
    if (c[a] >= ((a == 0) ? i0 : 0) && c[a] < nx[a]) return true;
    if (!per[a]) return false;
    c[a] = (c[a] < 0) ? nx[a] - 1 : 0;
    return true;
  }
  KOKKOS_INLINE_FUNCTION
  Real E(const int c[3]) const {
    return fmax(iw(0,VET_IW_EN,c[2] + ks,c[1] + js,c[0] + is), 0.0);
  }
  // theta of cell c toward its face on side s (+1 high, -1 low) of axis a
  KOKKOS_INLINE_FUNCTION
  Real Th(const int c[3], const int a, const Real s) const {
    int lo[3] = {c[0], c[1], c[2]}, hi[3] = {c[0], c[1], c[2]};
    if (!slp || !Nb(a, 0, lo) || !Nb(a, 1, hi)) return 0.0;
    const Real p0 = E(c), dl = p0 - E(lo), dr = E(hi) - p0;
    if (!(dl*dr > 0.0) || !(p0 > 0.0)) return 0.0;
    const Real sg = fmin(fmin(2.0*fabs(dl), 2.0*fabs(dr)), 0.5*fabs(dl + dr));
    return fmin(sg/(2.0*p0), 1.0)*((dl > 0.0) ? s : -s);
  }
  KOKKOS_INLINE_FUNCTION
  Real W(const Real ca, const Real cb, const int a) const {
    return 1.0/(1.0 + alpha*fmin(ca, cb)*dx[a]);
  }
  // the coefficient of I_U in the face value (U = u, D = w; axis a, side s of u)
  KOKKOS_INLINE_FUNCTION
  Real Fc(const int u[3], const int w[3], const int a, const Real s,
          const Real ww) const {
    const Real eu = E(u), q = (eu > 0.0) ? E(w)/eu : 1.0;
    return 0.5*(1.0 + ww)*(1.0 + Th(u, a, s)) + 0.5*(1.0 - ww)*q*(1.0 + Th(w, a, -s));
  }
  // inflow through the mesh face of axis a (hi: the high face) of boundary cell c:
  // x1 below: at a ray cut the diffusion-limit intensity E + 3 n . F/c (ThickI) of the
  // cell below (one value for the sweep and the face sums); at the mesh face the
  // emission, else ScInnerFace's S_f + |n_1| (-dS/dx)/chi, plus beams; the bath above
  // (RayFaceSums); vacuum elsewhere
  KOKKOS_INLINE_FUNCTION
  Real Bc(const int d, const int a, const int hi, const int c[3]) const {
    if (a != 0) return 0.0;
    if (hi) return ihi;
    if (i0 > 0) {
      constexpr Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
      const int k = c[2] + ks, j = c[1] + js, i = i0 - 1 + is;
      const Real f[3] = {iw(0,VET_IW_F1,k,j,i), iw(0,VET_IW_F2,k,j,i),
                         iw(0,VET_IW_F3,k,j,i)};
      const Real n[3] = {dir(d,0), dir(d,1), dir(d,2)};
      return ThickI(e, f, fmax(iw(0,VET_IW_EN,k,j,i), 0.0), ic, n);
    }
    Real v = iemit;
    if (!emi) {
      const int b[3] = {i0 + 1, c[1], c[2]};
      const Real s0 = S(c), sb = S(b);
      v = fmax((bfc ? 1.5*s0 - 0.5*sb : s0) + fabs(dir(d,0))*(s0 - sb)/(dx[0]*Chi(c)),
               0.0);
    }
    for (int q = 0; q < bmn; ++q) {
      if (d == bmr[q]) v += bmi(0,q,(bmi.extent_int(2) > 1) ? c[2] : 0,c[1]);
    }
    return v;
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvMake
//! \brief the FV-DO rules of this pack (scope checks)

void RadiationVet::ScFvMake(void *pf) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(pm->nmb_total == 1 && global_variable::nranks == 1, " one MeshBlock;");
  need(!cln_ring, " ring = off;");
  need(!vet_x1per && ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT,
       " open x1 faces;");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv (study) needs:" + lack);
  ScFv &f = *static_cast<ScFv *>(pf);
  f.vi = vgd_i;
  f.td = ScTd();
  f.cs = vgd_cs;
  f.iw = iw;
  f.dir = vgd_dir;
  f.bmi = ibm_i;
  f.bmn = ibm_nr;
  for (int q = 0; q < 4; ++q) f.bmr[q] = ibm_ray[q];
  auto &sz = pmy_pack->pmb->mb_size.h_view(0);
  f.dx = {sz.dx1, sz.dx2, sz.dx3};
  f.nx = {indcs.nx1, indcs.nx2, indcs.nx3};
  f.per = {false, !vet_x2open, !vet_x3open};
  f.is = indcs.is;
  f.js = indcs.js;
  f.ks = indcs.ks;
  f.i0 = vgd_scut;
  f.wb = vgd_w;
  f.nax = (indcs.nx3 > 1) ? 3 : 2;
  f.emi = VetBcEmit();
  f.bfc = vet_bc_face;
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.alpha = vgd_fv_alpha;
  f.slp = vgd_fv_slopes;
  f.ic = 1.0/c_light;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFv
//! \brief one FV-DO sweep of every direction: the diagonal planes of each direction's
//! upwind order, one launch per plane

void RadiationVet::ScSweepFv() {
  if (vgd_xff_prep) return;
  vgd_hsweep += 1;
  ScFv f;
  ScFvMake(&f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, n1 = indcs.nx1, n2 = indcs.nx2, n3 = indcs.nx3, i0 = f.i0;
  // (above the ray cut only: below it the moments carry the diffusion form)
  for (int lv = 0; lv < n1 - i0 + n2 + n3 - 2; ++lv) {
    par_for("vet_fv_sweep", vgd_cur, 0, n3 - 1, 0, n2 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int a3, const int a2, const int d) {
      const int a1 = lv - a2 - a3;
      if (a1 < 0 || a1 >= n1 - i0) return;
      const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
      const int c[3] = {(nv[0] < 0.0) ? n1 - 1 - a1 : i0 + a1,
                        (nv[1] < 0.0) ? n2 - 1 - a2 : a2,
                        (nv[2] < 0.0) ? n3 - 1 - a3 : a3};
      const Real chi = f.Chi(c);
      const int kb = c[2] + f.wb, jb = c[1] + f.wb, ib = c[0] + f.is;
      const Real s0 = f.S(c), g = f.td.In(s0, 0, d, kb, jb, ib);
      Real iv = g;
      if (!(f.td.q < 0.0)) {
        Real num = chi*s0 + f.td.q*g, den = f.td.q + chi;
        for (int a = 0; a < f.nax; ++a) {
          if (nv[a] == 0.0) continue;
          const int up = (nv[a] > 0.0);   // the downwind side is high
          const Real s = up ? 1.0 : -1.0, ca = fabs(nv[a])/f.dx[a];
          int u[3] = {c[0], c[1], c[2]}, w[3] = {c[0], c[1], c[2]};
          num += ca*(f.Nb(a, 1 - up, u)
                     ? f.Fc(u, c, a, s, f.W(f.Chi(u), chi, a))*f.I(d, u)
                     : f.Bc(d, a, 1 - up, c));
          den += ca*(f.Nb(a, up, w) ? f.Fc(c, w, a, s, f.W(chi, f.Chi(w), a))
                                    : 1.0 + f.Th(c, a, s));
        }
        iv = num/den;
      }
      f.vi(0,d,kb,jb,ib) = iv;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvFaceSums
//! \brief the closure's face sums from the sweep's own face values: per unit area
//! sum_d w_d n_a Phi (1, n) through each cell's low face of axis a (CLN_FX, F2, F3)

void RadiationVet::ScFvFaceSums() {
  ScFv f;
  ScFvMake(&f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int n1 = indcs.nx1 - f.i0, n2 = indcs.nx2, nc = n1*n2*indcs.nx3;
  auto cs = cln_s;
  // one team per (cell, axis), lanes along the directions; the directions' fluxes in
  // team scratch, then the four sums
  using TP = Kokkos::TeamPolicy<>;
  using Scr = Kokkos::View<Real*, DevExeSpace::scratch_memory_space,
                           Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  const int vl = std::min(32, TP::vector_length_max());
  Kokkos::parallel_for("vet_fv_faces", TP(DevExeSpace(), 3*nc, 1, vl).set_scratch_size(
                       0, Kokkos::PerTeam(Scr::shmem_size(n))),
  KOKKOS_LAMBDA(const TP::member_type &tm) {
    const int t = tm.league_rank(), a = t % 3, ci = t/3;
    const int i = f.i0 + ci % n1, j = (ci/n1) % n2, k = ci/(n1*n2);
    const int b[3] = {i, j, k};
    int l[3] = {i, j, k};
    const bool in = (a < f.nax) && f.Nb(a, 0, l);
    const Real w = in ? f.W(f.Chi(l), f.Chi(b), a) : 1.0;
    Scr fl(tm.team_scratch(0), n);
    Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, n), [&](const int d) {
      const Real nv = (a < f.nax) ? f.dir(d,a) : 0.0;
      const Real sg = (nv > 0.0) ? 1.0 : -1.0;
      Real phi = 0.0;
      if (nv > 0.0) {
        phi = in ? f.Fc(l, b, a, sg, w)*f.I(d, l) : f.Bc(d, a, 0, b);
      } else if (nv < 0.0) {
        phi = (in ? f.Fc(b, l, a, sg, w) : 1.0 + f.Th(b, a, sg))*f.I(d, b);
      }
      fl(d) = f.dir(d,3)*nv*phi;
    });
    tm.team_barrier();
    const int sl = (a == 0) ? CLN_FX : ((a == 1) ? CLN_F2 : CLN_F3);
    for (int c = 0; c < 4; ++c) {
      Real q = 0.0;
      Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, n),
      [&](const int d, Real &u) {u += fl(d)*((c == 0) ? 1.0 : f.dir(d,c-1));}, q);
      Kokkos::single(Kokkos::PerTeam(tm), [&]() {cs(0,sl+c,k + ks,j + js,i + is) = q;});
    }
  });
  GhostFill(cln_s, CLN_F2, 4);
  GhostFill(cln_s, CLN_F3, 4);
}

}  // namespace radvet
