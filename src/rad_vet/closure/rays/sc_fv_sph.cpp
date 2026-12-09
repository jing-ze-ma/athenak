//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph.cpp
//! \brief <rad_vet>/ray_fv (study) on the spherical-polar mesh: the rays as first-order
//! upwind finite-volume discrete ordinates (FV-DO) in place of the short characteristics.
//!
//! Per direction n the cell average I solves
//!   (q + chi) V I + sum_f (n . A_f) Phi_f = V (chi S + q I^n),
//! A_f the outward exact vector area of the face (FaceVector, the moments' own), V the
//! cell volume: the faces close exactly (sum_f A_f = 0), so a uniform field is exact.
//! Phi_f between two swept cells is the deviation form FvsFace (rays/sc_fv_sph.hpp,
//! I >= 0 by construction), at the cut and the mesh's x1 faces the upwind value; the
//! same Phi_f is what RayFaceSums sums on every sp face.
//! Order: theta / phi faces have r-independent normals and the r faces of a column are
//! parallel, so a column's radial flow has one sign per direction; pass 1 sweeps the
//! inward columns top-down, pass 2 the outward ones bottom-up, level = shell offset +
//! the angular level La(j, k, d) inside the pass (longest path, host, once per set).
//! Inflow: the ray cut's face = ThickI of the cell below (as RayFaceSums reads it
//! there), the mesh's inner face = the emission or S, the top = the bath; a periodic
//! seam reads the image row through the trunk's wall map, lagged one sweep: the
//! boundary rows' intensities at the end of the last sweep (vgd_fvs_lg; at a step's
//! first sweep I^n's, the time-dependent rays' restart state, so a restart or a dt
//! retry sweeps as the run: FvsLag), so the order has no edge between directions;
//! RayFaceSums takes the same lagged value on both sides of a seam face.
//! A moving gas: chi Gamma_d, S Gamma_d^-4 per direction (FvsChiS).
//! Scope: one MeshBlock, one rank, ring off, periodic or polar theta.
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
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_fv_sph.hpp"

namespace radvet {

namespace {

// n . a, 0 below round-off of |a| (a face parallel to n carries no flux, so its sign is
// the same on every shell: the order and the sweep agree)
KOKKOS_INLINE_FUNCTION
Real NdotA(const Real n0, const Real n1, const Real n2, const Real a[3]) {
  const Real f = n0*a[0] + n1*a[1] + n2*a[2];
  return (fabs(f) > 1.0e-12*(fabs(a[0]) + fabs(a[1]) + fabs(a[2]))) ? f : 0.0;
}

// the FV-DO cell rule on sp (one MeshBlock, m = 0)
struct ScFvSph {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cx, iw;   // chi, S (band, vgd_fvs_cx); the rays' state E, F
  DvceArray4D<Real> gt;       // the face angle tables (FvsArea)
  DvceArray3D<Real> lg;       // (row slot, i, d): the boundary rows of the last sweep
  DvceArray5D<Real> bv;       // a moving gas's beta (VetRayBeta; dop)
  RadiationVet::ScTdK tn;     // I^n (tna: made), the rows at a step's first sweep
  DvceArray2D<Real> dir, x3v;
  DvceArray4D<Real> bmi;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> wl;
  Kokkos::View<int16_t ****, LayoutWrapper, DevMemSpace> mp;
  RadiationVet::ScWallTab<int16_t> m3;
  RadiationVet::ScWallTab<Real> w3;
  const SolveArgs *px = nullptr;
  Kokkos::Array<int, 4> bmr;
  int is = 0, ie = 0, js = 0, je = 0, ks = 0, ke = 0, wb = 0, i0 = 0, bmn = 0;
  int n2 = 0, n3 = 0;
  bool emi = false, wint = false, per2 = false, per3 = false, dop = false, tna = false;
  Real iemit = 0.0, ihi = 0.0, ic = 1.0;

  KOKKOS_INLINE_FUNCTION
  Real I(const int d, const int k, const int j, const int i) const {
    return vi(0,d,k - ks + wb,j - js + wb,i);
  }
  // direction d's chi Gamma, S Gamma^-4 of cell (k, j, i)
  KOKKOS_INLINE_FUNCTION
  void ChiS(const Real nv[3], const int k, const int j, const int i, Real &chi,
            Real &s) const {
    FvsChiS(bv, dop, 0, k, j, i, nv, cx(0,0,k - ks + wb,j - js + wb,i),
            cx(0,1,k - ks + wb,j - js + wb,i), chi, s);
  }
  // the image row's slot of the lateral face (a = 1 theta, 2 phi; hi: the cell's high
  // face) of a boundary cell, its ghost (band k, j) and image cell (k, j); -1: no seam
  // (row slots: theta js, je rows by k, then phi ks, ke rows by j)
  KOKKOS_INLINE_FUNCTION
  int Seam(const int a, const int hi, const int k, const int j, int &gk, int &gj,
           int &ik, int &ij) const {
    gk = k - ks + wb;
    gj = j - js + wb;
    ik = k;
    ij = j;
    if (a == 1) {
      if (!per2 || j != (hi ? je : js)) return -1;
      gj += hi ? 1 : -1;
      ij = hi ? js : je;
      return (1 - hi)*n3 + k - ks;
    }
    if (!per3 || k != (hi ? ke : ks)) return -1;
    gk += hi ? 1 : -1;
    ik = hi ? ks : ke;
    return 2*n3 + (1 - hi)*n2 + j - js;
  }
  // num, den of cell (k, j, i), direction d: I = num/den; ab = sum of the terms. Faces
  // between swept cells take FvsFace (rays/sc_fv_sph.hpp), the cut and the mesh's x1
  // faces first order; an outflow face where S falls is max(I + b ds, I/2): solved by
  // switching those faces to I/2 while I < 2 b |ds| (I only falls, at most 6 switches)
  KOKKOS_INLINE_FUNCTION
  void Cell(const int d, const int k, const int j, const int i, Real &num, Real &den,
            Real &ab) const {
    const SolveArgs &x = *px;
    const Real nv[3] = {dir(d,0), dir(d,1), dir(d,2)};
    const Real vol = x.vol(0,k,j,i);
    Real chi, s0;
    ChiS(nv, k, j, i, chi, s0);
    const Real g = td.In(s0, 0, d, k - ks + wb, j - js + wb, i);
    const Real gc = FvsBudget(x, 0, k, j, i, chi, s0);
    num = vol*(chi*s0 + td.q*g);
    den = vol*(td.q + chi);
    ab = num;
    Real fo[6], bo[6];
    int no = 0;
    for (int a = 0; a < 3; ++a) {
      for (int hi = 0; hi < 2; ++hi) {
        Real fa[3];
        const int kf = k + (a == 2)*hi, jf = j + (a == 1)*hi, i_f = i + (a == 0)*hi;
        FvsArea(x, gt, a, 0, kf, jf, i_f, fa);
        const Real f = (hi ? 1.0 : -1.0)*NdotA(nv[0], nv[1], nv[2], fa);
        if (f == 0.0) continue;
        int gk, gj, ik, ij;
        const int sl = (a == 0) ? -1 : Seam(a, hi, k, j, gk, gj, ik, ij);
        if (sl < 0) {
          ik = k + (a == 2)*(2*hi - 1);
          ij = j + (a == 1)*(2*hi - 1);
        }
        const int inb = i + (a == 0)*(2*hi - 1);
        const bool sw = (a != 0) || (inb >= is + i0 && inb <= ie);   // swept neighbour
        Real chn = 0.0, sn = 0.0;
        if (sw) ChiS(nv, ik, ij, inb, chn, sn);
        const Real dx = x.dxf[a](0,kf,jf,i_f);
        if (f > 0.0) {   // outflow: FvsFace(I) with U = this cell
          const Real ds = sn - s0, b = sw ? FvsShare(chi, chn, dx, ds, gc) : 0.0;
          if (b*ds < 0.0) {
            fo[no] = f;
            bo[no++] = -b*ds;
          } else {
            den += f;
            num -= f*b*ds;
          }
          continue;
        }
        Real u;
        if (a == 0) {
          u = Up1(d, nv, hi, k, j, i, s0);
        } else if (sl < 0) {
          u = I(d, ik, ij, i);
        } else {
          u = FvsSeamIn(wl, mp, m3, w3, wint, lg, 0, gk, gj, sl, i, d);
        }
        Real v = u;
        if (sw) {
          const Real ds = s0 - sn, gu = FvsBudget(x, 0, ik, ij, inb, chn, sn);
          v = FvsFace(u, FvsShare(chn, chi, dx, ds, gu), ds);
        }
        num -= f*v;
        ab -= f*v;
      }
    }
    // the faces where S falls: linear I - bo while I >= 2 bo, else I/2
    bool cut[6] = {false, false, false, false, false, false};
    for (int it = 0; it <= no; ++it) {
      Real nm = num, dn = den;
      for (int q = 0; q < no; ++q) {
        dn += cut[q] ? 0.5*fo[q] : fo[q];
        nm += cut[q] ? 0.0 : fo[q]*bo[q];
      }
      bool more = false;
      for (int q = 0; q < no; ++q) {
        if (!cut[q] && nm < 2.0*bo[q]*dn) {
          cut[q] = true;
          more = true;
        }
      }
      if (!more || it == no) {
        num = nm;
        den = dn;
        break;
      }
    }
  }
  // the inflow through the r face hi of cell (k, j, i)
  KOKKOS_INLINE_FUNCTION
  Real Up1(const int d, const Real nv[3], const int hi, const int k, const int j,
           const int i, const Real s0) const {
    if (hi) return (i < ie) ? I(d, k, j, i + 1) : ihi;
    if (i > is + i0) return I(d, k, j, i - 1);
    if (i0 > 0) {   // the ray cut: the cell below's diffusion-limit intensity
      Real e[3][3];
      const int b = i - 1;
      ThickFrame(*px, x3v, 0, k, j, b, e);
      const Real f[3] = {iw(0,VET_IW_F1,k,j,b), iw(0,VET_IW_F2,k,j,b),
                         iw(0,VET_IW_F3,k,j,b)};
      return ThickI(e, f, iw(0,VET_IW_EN,k,j,b), ic, nv);
    }
    Real v = emi ? iemit : s0;
    for (int q = 0; q < bmn; ++q) {
      if (d == bmr[q]) v += bmi(0,q,(bmi.extent_int(2) > 1) ? k - ks : 0,j - js);
    }
    return v;
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphOrder
//! \brief the per-direction angular levels of both passes (host, once per ray set):
//! vgd_fvs_nd[p] the level-sorted (j, k, d) codes, vgd_fvs_off[p] the level offsets

void RadiationVet::ScFvSphOrder() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n2 = indcs.nx2, n3 = indcs.nx3, n = vgd_n, is = indcs.is, js = indcs.js;
  const int ks = indcs.ks, wb = vgd_w;
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto x3f = pmy_pack->pcoord->xx3f;
  auto dir = vgd_dir;
  // n . A of the low faces at the first shell (the signs hold on every shell)
  DvceArray4D<Real> fl("vet_fvs_fl", 3, n3 + 1, n2 + 1, n);
  par_for("vet_fvs_fl", DevExeSpace(), 0, 2, 0, n3, 0, n2, 0, n - 1,
  KOKKOS_LAMBDA(const int a, const int k, const int j, const int d) {
    if ((a != 1 && j == n2) || (a != 2 && k == n3)) return;
    Real fa[3];
    FaceVector(*px, x3f, a, 0, ks + k, js + j, is + 1, fa);
    fl(a,k,j,d) = NdotA(dir(d,0), dir(d,1), dir(d,2), fa);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl);
  // FvsArea's angle tables (FaceVector's factors, mesh j, k up to the high faces)
  const int nmb = pmy_pack->nmb_thispack, nt3 = std::max(indcs.je, indcs.ke) + 2;
  Kokkos::realloc(vgd_fvs_gt, nmb, 2, nt3, 5);
  auto gt = vgd_fvs_gt;
  auto x2f = MakeArgs().x2f;
  const int jt = indcs.je, kt = indcs.ke;
  par_for("vet_fvs_gt", DevExeSpace(), 0, nmb - 1, 0, nt3 - 1,
  KOKKOS_LAMBDA(const int m, const int c) {
    if (c >= js && c <= jt + 1) {
      const Real t1 = x2f(m,c), t2 = (c <= jt) ? x2f(m,c+1) : t1;
      gt(m,0,c,0) = 0.5*(t2 - t1) - 0.25*(sin(2.0*t2) - sin(2.0*t1));
      gt(m,0,c,1) = SQR(sin(t2)) - SQR(sin(t1));
      gt(m,0,c,2) = t2 - t1;
      gt(m,0,c,3) = sin(t1);
      gt(m,0,c,4) = cos(t1);
    }
    if (c >= ks && c <= kt + 1) {
      const Real p1 = x3f(m,c), p2 = (c <= kt) ? x3f(m,c+1) : p1;
      gt(m,1,c,0) = sin(p2) - sin(p1);
      gt(m,1,c,1) = cos(p1) - cos(p2);
      gt(m,1,c,2) = p2 - p1;
      gt(m,1,c,3) = sin(p1);
      gt(m,1,c,4) = cos(p1);
    }
  });
  const bool per2 = !vet_x2open, per3 = !vet_x3open;
  // the graph over (j, k, d) inside the block; every seam inflow (slot, d) is lagged
  // one sweep (vgd_fvs_lg): measured on star_small, lagging all of them converges the
  // closure faster (9 first-step redos) than lagging only the cross-direction cycles
  // (12) at equal accuracy, and the levels drop 34 -> 15
  const int nn = n2*n3, nt = nn*n;
  std::vector<std::vector<int>> out(nt);
  std::vector<int> lev(nt, 0), deg(nt, 0), q(nt), pas(nt);
  for (int g = 0; g < nt; ++g) pas[g] = (h(0,(g % nn)/n2,g % n2,g/nn) > 0.0) ? 1 : 0;
  const int ns = 2*(n2 + n3);
  std::vector<char> lgd(ns*n, 0);
  int oi = 0;
  auto edge = [&](const int u, const int v) {
    if (pas[u] == 1 && pas[v] == 0) oi += 1;
    if (pas[u] == pas[v]) out[u].push_back(v);
  };
  for (int d = 0; d < n; ++d) {
    const int o = d*nn;
    // a seam face is read only by its inflow side: the low wrap face (f > 0) by row 0,
    // the high one (f < 0) by the last row
    for (int k = 0; k < n3; ++k) {
      for (int j = 0; j <= n2; ++j) {   // theta faces (low face of row j)
        const Real f = h(1,k,j,d);
        if (f == 0.0) continue;
        if (j > 0 && j < n2) {
          (f > 0.0) ? edge(o + k*n2 + j - 1, o + k*n2 + j)
                    : edge(o + k*n2 + j, o + k*n2 + j - 1);
        } else if (per2 && (j == 0) == (f > 0.0)) {
          lgd[((j == 0) ? k : n3 + k)*n + d] = 1;
        }
      }
    }
    for (int k = 0; k <= n3; ++k) {
      for (int j = 0; j < n2; ++j) {   // phi faces
        const Real f = h(2,k,j,d);
        if (f == 0.0) continue;
        if (k > 0 && k < n3) {
          (f > 0.0) ? edge(o + (k - 1)*n2 + j, o + k*n2 + j)
                    : edge(o + k*n2 + j, o + (k - 1)*n2 + j);
        } else if (per3 && (k == 0) == (f > 0.0)) {
          lgd[((k == 0) ? 2*n3 + j : 2*n3 + n2 + j)*n + d] = 1;
        }
      }
    }
  }
  // Kahn: longest path inside each pass
  for (int u = 0; u < nt; ++u) for (int v : out[u]) deg[v] += 1;
  int t = 0, hd = 0;
  for (int u = 0; u < nt; ++u) if (deg[u] == 0) q[t++] = u;
  while (hd < t) {
    const int u = q[hd++];
    for (int v : out[u]) {
      lev[v] = std::max(lev[v], lev[u] + 1);
      if (--deg[v] == 0) q[t++] = v;
    }
  }
  const int cyc = nt - t;
  int nlg = 0;
  for (char c : lgd) nlg += c;
  std::vector<std::vector<int>> cd(2), lv(2);
  for (int g = 0; g < nt; ++g) {
    cd[pas[g]].push_back(g);
    lv[pas[g]].push_back(lev[g]);
  }
  if (oi > 0 || cyc > 0) {
    RadVetFatal("<rad_vet>/ray_fv on sp: " + std::to_string(oi) + " outward -> inward "
                "faces, " + std::to_string(cyc) + " nodes on cycles (the two-pass order "
                "does not hold for this mesh and set)");
  }
  for (int p = 0; p < 2; ++p) {
    std::vector<int> o(cd[p].size());
    for (size_t c = 0; c < o.size(); ++c) o[c] = static_cast<int>(c);
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) {return lv[p][a] < lv[p][b];});
    const int lm = lv[p].empty() ? -1 : lv[p][o.back()];
    vgd_fvs_off[p].assign(lm + 2, 0);
    Kokkos::realloc(vgd_fvs_nd[p], std::max<size_t>(o.size(), 1), 2);
    auto hn = Kokkos::create_mirror_view(vgd_fvs_nd[p]);
    for (size_t c = 0; c < o.size(); ++c) {
      hn(c,0) = cd[p][o[c]];
      hn(c,1) = lv[p][o[c]];
      vgd_fvs_off[p][lv[p][o[c]] + 1] = static_cast<int>(c) + 1;
    }
    for (int l = 1; l <= lm + 1; ++l) {
      vgd_fvs_off[p][l] = std::max(vgd_fvs_off[p][l], vgd_fvs_off[p][l - 1]);
    }
    Kokkos::deep_copy(vgd_fvs_nd[p], hn);
  }
  vgd_fvs_alpha = vgd_alpha;
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv sp order: %d dirs, pass 1 %zu nodes %d levels, pass 2 "
                "%zu nodes %d levels, lagged seam inflows %d of %d\n", n, cd[0].size(),
                static_cast<int>(vgd_fvs_off[0].size()) - 1, cd[1].size(),
                static_cast<int>(vgd_fvs_off[1].size()) - 1, nlg, ns*n);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFvSph
//! \brief one FV-DO sweep of every direction on sp: inward pass, outward pass, one
//! launch per level over a contiguous slice of the level-sorted nodes

void RadiationVet::ScSweepFvSph() {
  if (vgd_xff_prep) return;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(pm->nmb_total == 1 && global_variable::nranks == 1, " one MeshBlock;");
  need(!cln_ring, " ring = off;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT, " open x1 faces;");
  need(!vet_x3open, " periodic phi;");
  need(!vet_x2open || vgd_pol, " periodic or polar theta;");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv on sp (study) needs:" + lack);
  if (vgd_fvs_alpha != vgd_alpha || vgd_fvs_off[0].empty()) ScFvSphOrder();
  ScFvSph f;
  f.bv = vray_bf;
  f.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  f.tn = ScTd();
  f.tn.q = 1.0;
  f.tna = vgd_tds.is_allocated();
  f.vi = vgd_i;
  f.td = ScTd();
  // chi, S of the band once per sweep (the cells read them for up to 6 neighbours and
  // every direction)
  Kokkos::realloc(Kokkos::WithoutInitializing, vgd_fvs_cx, vgd_cs.extent(0), 2,
                  vgd_cs.extent(2), vgd_cs.extent(3), vgd_cs.extent(4));
  auto cs = vgd_cs;
  auto cx = vgd_fvs_cx;
  par_for("vet_fvs_cx", vgd_cur, 0, cx.extent_int(0) - 1, 0, 1, 0, cx.extent_int(2) - 1,
          0, cx.extent_int(3) - 1, 0, cx.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int v, const int k, const int j, const int i) {
    cx(m,v,k,j,i) = exp(cs(m,v,k,j,i));
  });
  f.cx = cx;
  f.gt = vgd_fvs_gt;
  f.iw = iw;
  f.dir = vgd_dir;
  f.x3v = pmy_pack->pcoord->x3v;
  f.bmi = ibm_i;
  f.bmn = ibm_nr;
  for (int q = 0; q < 4; ++q) f.bmr[q] = ibm_ray[q];
  f.wl = vgd_wall;
  f.mp = vgd_map;
  f.m3 = vgd_m3;
  f.w3 = vgd_w3;
  f.wint = vgd_wint;
  f.px = DevArgs(MakeArgs(), 3);
  f.is = indcs.is; f.ie = indcs.ie; f.js = indcs.js; f.je = indcs.je;
  f.ks = indcs.ks; f.ke = indcs.ke;
  f.n2 = indcs.nx2; f.n3 = indcs.nx3;
  f.wb = vgd_w;
  f.i0 = vgd_scut;
  f.per2 = !vet_x2open;
  f.per3 = !vet_x3open;
  f.emi = VetBcEmit();
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.ic = 1.0/c_light;
  const int n = vgd_n, i0 = f.is + f.i0;
  // the lagged seam inflows read the boundary rows (vgd_i does not hold the rays
  // between builds): those of the last sweep, at a step's first sweep (a new time; a
  // dt retry restores vgd_fvs_t) I^n's (S where not stored; before I^n exists, S): a
  // function of the restart state
  const int ns = 2*(f.n2 + f.n3);
  bool first = (vgd_fvs_n == 0) || (f.tna && pm->time != vgd_fvs_t);
  if (vgd_fvs_lg.extent_int(0) != ns || vgd_fvs_lg.extent_int(1) != f.ie + 1) {
    Kokkos::realloc(vgd_fvs_lg, ns, f.ie + 1, n);
    first = true;
  }
  vgd_fvs_t = pm->time;
  f.lg = vgd_fvs_lg;
  if (first) {
    par_for("vet_fvs_lag", vgd_cur, 0, ns - 1, i0, f.ie, 0, n - 1,
    KOKKOS_LAMBDA(const int s, const int i, const int d) {
      const int a = (s < 2*f.n3) ? 1 : 2;
      const int hi = (a == 1) ? (s >= f.n3) : (s >= 2*f.n3 + f.n2);
      const int t = (a == 1) ? s - hi*f.n3 : s - 2*f.n3 - hi*f.n2;
      const int k = (a == 1) ? f.ks + t : (hi ? f.ke : f.ks);
      const int j = (a == 1) ? (hi ? f.je : f.js) : f.js + t;
      const int kb = k - f.ks + f.wb, jb = j - f.js + f.wb;
      const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
      Real chi, s0;
      f.ChiS(nv, k, j, i, chi, s0);
      f.lg(s,i,d) = f.tna ? f.tn.In(s0, 0, d, kb, jb, i) : s0;
    });
  }
  vgd_hsweep += 1;
  vgd_fvs_n += 1;
  const int nsh = f.ie - i0 + 1, nn = f.n2*f.n3;
  for (int p = 0; p < 2; ++p) {
    auto nd = vgd_fvs_nd[p];
    const auto &off = vgd_fvs_off[p];
    const int lm = static_cast<int>(off.size()) - 2;
    for (int lv = 0; lv < nsh + lm; ++lv) {
      const int b = off[std::max(lv - nsh + 1, 0)], e = off[std::min(lv, lm) + 1];
      if (e <= b) continue;
      Kokkos::parallel_for("vet_fvs_sweep", Kokkos::RangePolicy<>(vgd_cur, b, e),
      KOKKOS_LAMBDA(const int c) {
        const int code = nd(c,0), t = lv - nd(c,1), d = code/nn, r = code % nn;
        const int j = f.js + r % f.n2, k = f.ks + r/f.n2;
        const int i = p ? i0 + t : f.ie - t;
        const int kb = k - f.ks + f.wb, jb = j - f.js + f.wb;
        Real num, den, ab;
        if (f.td.q < 0.0) {
          const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
          Real chi, s0;
          f.ChiS(nv, k, j, i, chi, s0);
          f.vi(0,d,kb,jb,i) = f.td.In(s0, 0, d, kb, jb, i);
          return;
        }
        f.Cell(d, k, j, i, num, den, ab);
        f.vi(0,d,kb,jb,i) = num/den;
      });
    }
  }
  if (vgd_fv_check && !(f.td.q < 0.0)) ScFvSphCheck(&f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphKeep
//! \brief after a build's face sums (TraceRays): the boundary rows of this sweep, the
//! next sweep's lagged seam inflows (RayFaceSums read the rows this sweep read)

void RadiationVet::ScFvSphKeep() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n2 = id.nx2, n3 = id.nx3, w = vgd_w, n = vgd_n, ns = 2*(n2 + n3);
  auto lg = vgd_fvs_lg;
  auto vi = vgd_i;
  par_for("vet_fvs_keep", DevExeSpace(), 0, ns - 1, id.is + vgd_scut, id.ie, 0, n - 1,
  KOKKOS_LAMBDA(const int s, const int i, const int d) {
    const int a = (s < 2*n3) ? 1 : 2;
    const int hi = (a == 1) ? (s >= n3) : (s >= 2*n3 + n2);
    const int t = (a == 1) ? s - hi*n3 : s - 2*n3 - hi*n2;
    const int kb = (a == 1) ? t : hi*(n3 - 1), jb = (a == 1) ? hi*(n2 - 1) : t;
    lg(s,i,d) = vi(0,d,kb + w,jb + w,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphCheck
//! \brief <rad_vet>/ray_fv_check (study instrument): per (shell, direction) photon
//! balance of the stored intensities (residual / sum of the terms, round-off expected),
//! and max |I/S - 1| (0 in a uniform field)

void RadiationVet::ScFvSphCheck(const void *pf) {
  const ScFvSph f = *static_cast<const ScFvSph *>(pf);
  const int n = vgd_n, i0 = f.is + f.i0;
  DvceArray3D<Real> sh("vet_fvs_chk", f.ie + 1, n, 5);
  par_for("vet_fvs_chk", vgd_cur, i0, f.ie, 0, n - 1,
  KOKKOS_LAMBDA(const int i, const int d) {
    Real r = 0.0, a = 0.0, l = 0.0, cm = 0.0, ng = 0.0;
    for (int k = f.ks; k <= f.ke; ++k) {
      for (int j = f.js; j <= f.je; ++j) {
        Real num, den, ab;
        f.Cell(d, k, j, i, num, den, ab);
        const Real res = num - den*f.I(d, k, j, i);
        r += res;
        a += ab;
        const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
        Real chi, s0;
        f.ChiS(nv, k, j, i, chi, s0);
        l = fmax(l, fabs(f.I(d, k, j, i)/s0 - 1.0));
        cm = fmax(cm, fabs(res)/ab);
        ng += (f.I(d, k, j, i) < 0.0) ? 1.0 : 0.0;
      }
    }
    sh(i,d,0) = r;
    sh(i,d,1) = a;
    sh(i,d,2) = l;
    sh(i,d,3) = cm;
    sh(i,d,4) = ng;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sh);
  Real bal = 0.0, cell = 0.0, lsum = 0.0, neg = 0.0;
  for (int i = i0; i <= f.ie; ++i) {
    for (int d = 0; d < n; ++d) {
      bal = std::max(bal, std::fabs(h(i,d,0))/h(i,d,1));
      cell = std::max(cell, h(i,d,3));
      lsum = std::max(lsum, h(i,d,2));
      neg += h(i,d,4);
    }
  }
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv sp check (sweep %d): per (shell, dir) balance max %.2e, "
                "per cell max %.2e, max |I/S - 1| %.2e, I < 0: %.0f\n", vgd_fvs_n, bal, cell,
                lsum, neg);
  }
}

}  // namespace radvet
