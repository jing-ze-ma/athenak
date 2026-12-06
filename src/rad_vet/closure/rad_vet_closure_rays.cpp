//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_rays.cpp
//! \brief the closure of a cell (D, h+-, k+, C1) from the moments of the ray sweeps.
//!
//!  called from: rad_vet_closure.cpp, rad_vet_closure_ring.cpp, rays/sc_source.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_init.cpp

#include <algorithm>
#include <climits>
#include <cstdio>
#include <iostream>
#include <type_traits>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCut
//! \brief clean_ray_cut: first swept shell vray_icut (global min over columns); below
//! it the closure is the diffusion limit (ThickI, error O(R^2),
//! R = |grad S|/(chi S)).
//! A column's cut: 10 optical depths below its lowest cell with R >= ray_cut_r
//! or thinner than one optical depth.  Moves down at once, up after ray_cut_wait
//! builds (both in the restart file).  sc rays only.  Several MeshBlocks along x1: the
//! columns walked level by level (each level's first cell that stops the cut, then the
//! 10 optical depths back down the levels below), the same shell as one MeshBlock.
//! A layered mesh: the column states cross its 1:2 interfaces (ScX1Layer); a finer
//! side's 2 x 2 (2) columns under one coarse column send their reduction (the coarse
//! column searches on while one of them does, and walks on from the least depth of the
//! pending ones), a coarser side's column goes to each of its children

void RadiationVet::RayCut() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  vray_icut = 0;
  if (!cln_rcut_on || !cln_init) return;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, n1 = indcs.nx1;
  const int nk = ke - ks + 1, nj = je - js + 1, nf = pmy_pack->pmesh->three_d ? 3 :
                                                  (pmy_pack->pmesh->multi_d ? 2 : 1);
  SolveArgs x = MakeArgs();
  auto cs_ = vray_cs;
  const Real rr = cln_rcut_r;
  // several levels: a column's state per block (S 0 searching, 1 its cut found here, 2
  // found here, 10 optical depths not yet reached, 3 found below; T the optical depth so
  // far; A the first cell that stops the cut, n1 none), G its cut where found
  const int nst = vgd_nb1, nmb = pmy_pack->nmb_thispack, nkj = nk*nj;
  DvceArray2D<int> A_, S_, G_;
  DvceArray2D<Real> T_;
  if (nst > 1) {
    A_ = DvceArray2D<int>("cln_rca", nmb, nkj);
    S_ = DvceArray2D<int>("cln_rcs", nmb, nkj);
    G_ = DvceArray2D<int>("cln_rcg", nmb, nkj);
    T_ = DvceArray2D<Real>("cln_rct", nmb, nkj);
    Kokkos::deep_copy(G_, INT_MAX);
  }
  int lmin = n1;
  Kokkos::parallel_reduce("cln_raycut", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nk*nj),
  KOKKOS_LAMBDA(const int idx, int &lm) {
    const int m = idx/(nk*nj), k = ks + (idx/nj) % nk, j = js + idx % nj;
    auto tc = [&](const int i) {return exp(cs_(m,0,k,j,i))*(x.x1f(m,i+1) - x.x1f(m,i));};
    int i = is;
    for (; i <= ie && !(tc(i) < 1.0); ++i) {
      Real r2 = 0.0;
      for (int dir = 0; dir < nf; ++dir) {
        const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
        Real g = 0.0;
        for (int up = 0; up < 2; ++up) {
          const int s = up ? 1 : -1;
          if (IsBoundaryFace(x, dir, m, k + up*dk, j + up*dj, i + up*di)) continue;
          g = fmax(g, fabs(cs_(m,1,k+s*dk,j+s*dj,i+s*di) - cs_(m,1,k,j,i))/
                      x.dxf[dir](m,k+up*dk,j+up*dj,i+up*di));
        }
        r2 += g*g;
      }
      if (!(sqrt(r2) < rr*exp(cs_(m,0,k,j,i)))) break;
    }
    if (nst > 1) {A_(m,idx % (nk*nj)) = i - is; return;}
    int lc = i - is;
    for (Real t = 0.0; lc > 0 && t < 10.0;) t += tc(is + --lc);
    lm = (lc < lm) ? lc : lm;
  }, Kokkos::Min<int>(lmin));
  if (nst > 1) {
    const bool lay = vgd_x1lay;
    DvceArray2D<int> ro;
    if (lay) {ro = pmy_pack->pmesh->play->Roles();}
    const int ng = (nk > 1) ? 4 : 2;   // (the columns under one coarse column)
    auto gc = KOKKOS_LAMBDA(const int c, const int a) {
      return ((nk > 1 ? (c/nj) & ~1 : c/nj) + a/2)*nj + ((c % nj) & ~1) + a % 2;
    };
    auto xf_ = vgd_x1f;
    auto b_ = vgd_x1b;
    auto r_ = vgd_x1r;
    // the back walk of column (m, c) on its block from cell lc, optical depth t: the
    // cut found (t >= 10 or the mesh's first cell), else pending below
    auto walk = KOKKOS_LAMBDA(const int m, const int c, int lc, Real t, const int lv) {
      const int k = ks + c/nj, j = js + c % nj;
      for (; lc > 0 && t < 10.0;) {
        --lc;
        t += exp(cs_(m,0,k,j,is + lc))*(x.x1f(m,is + lc + 1) - x.x1f(m,is + lc));
      }
      const bool done = t >= 10.0 || lv == 0;
      if (done) {G_(m,c) = lv*n1 + lc;}
      S_(m,c) = done ? 1 : 2;
      T_(m,c) = t;
    };
    for (int lv = 0; lv < nst; ++lv) {   // up: the first stopping cell
      if (lv > 0) {ScX1Pass(true, 1);}
      par_for("cln_raycut_up", DevExeSpace(), 0, nmb - 1, 0, nkj - 1,
      KOKKOS_LAMBDA(const int m, const int c) {
        if ((xf_(m) >> 3) != lv) {return;}
        const int sb = (lv == 0 || r_(m,c) < 0.5) ? 0 : 1;
        if (sb == 0 && (A_(m,c) < n1 || lv == nst - 1)) {
          walk(m, c, A_(m,c), 0.0, lv);
        } else {
          S_(m,c) = (sb == 0) ? 0 : 3;
        }
        b_(m,c) = (S_(m,c) == 0) ? 0.0 : 1.0;
      });
      if (lay) {
        par_for("cln_raycut_upl", DevExeSpace(), 0, nmb - 1, 0, nkj - 1,
        KOKKOS_LAMBDA(const int m, const int c) {
          if ((xf_(m) >> 3) != lv || ro(2*m + 1,0) != 1) {return;}
          for (int a = 0; a < ng; ++a) {b_(m,c) = (S_(m,gc(c, a)) == 0) ? 0.0 : b_(m,c);}
        });
      }
    }
    for (int lv = nst - 2; lv >= 0; --lv) {   // down: the walk continued
      par_for("cln_raycut_dp", DevExeSpace(), 0, nmb - 1, 0, nkj - 1,
      KOKKOS_LAMBDA(const int m, const int c) {
        b_(m,c) = S_(m,c);
        b_(m,nkj + c) = T_(m,c);
        for (int a = 0; lay && ro(2*m,0) == 1 && a < ng; ++a) {
          const int g = gc(c, a);
          if (a == 0) {b_(m,c) = 1.0;}
          if (S_(m,g) == 2 && (b_(m,c) != 2.0 || T_(m,g) < b_(m,nkj + c))) {
            b_(m,c) = 2.0;
            b_(m,nkj + c) = T_(m,g);
          }
        }
      });
      ScX1Pass(false, 2);
      par_for("cln_raycut_dn", DevExeSpace(), 0, nmb - 1, 0, nkj - 1,
      KOKKOS_LAMBDA(const int m, const int c) {
        if ((xf_(m) >> 3) != lv || S_(m,c) != 0 || fabs(r_(m,c) - 2.0) > 0.5) {return;}
        walk(m, c, n1, r_(m,nkj + c), lv);
      });
    }
    Kokkos::parallel_reduce("cln_raycut_g", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkj),
    KOKKOS_LAMBDA(const int idx, int &lm) {
      const int g = G_(idx/nkj,idx % nkj);
      lm = (g < lm) ? g : lm;
    }, Kokkos::Min<int>(lmin));
  }
  lmin = -static_cast<int>(GlobalReduce(-lmin, true));
  lmin = std::max(0, std::min(lmin, pmy_pack->pmesh->mesh_indcs.nx1 - 2));
  const int prev = cln_rcut;
  cln_rcut_n = (lmin > cln_rcut && cln_rcut >= 0) ? cln_rcut_n + 1 : 0;
  if (lmin < cln_rcut || cln_rcut < 0 || cln_rcut_n >= cln_rcut_wait) {
    cln_rcut = lmin;
    cln_rcut_n = 0;
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && prev != cln_rcut) {
    std::cout << "CLEAN ray cut cycle " << pmy_pack->pmesh->ncycle << " shell "
              << prev << " -> " << cln_rcut << " (want " << lmin << ")" << std::endl;
  }
  pin_rcut_->SetInteger("rad_vet", "ray_cut_now", cln_rcut);
  pin_rcut_->SetInteger("rad_vet", "ray_cut_count", cln_rcut_n);
  vray_icut = cln_rcut;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureFromSc
//! \brief closure from the vet_gd intensities, mu_b = n . e_b in the cell's basis:
//! J = <I>, K_bc = <I mu_b mu_c>, H+-_b = <I mu_b> over mu_b >< 0, K+^d_b = <I mu_b mu_d>
//! over mu_d > 0, C1 = <|I - S|>/J.  Cubed sphere: Cartesian D, half ranges about the
//! family normals

void RadiationVet::ClosureFromSc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int n = vgd_n, og = vgd_w - indcs.ng, ok = vgd_w - ks;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto cw_ = vgd_cs;
  auto x2v = pmy_pack->pcoord->x2v;
  auto x3v = pmy_pack->pcoord->x3v;
  auto iw_ = iw;
  // (hrflux: the csc closure rays' state, csc_nx, in place of the sweep's array; the x1
  // half ranges of their outflow values I_o, channels oo + d, as plain angular sums on
  // every mesh: csc_lh's loss shares lowered h+ by 1-3 % in a star's thin zone, E high)
  const bool hr = csc_hr, hc = hr && !hr_gd;   // (hrflux_rays = gd: vgd_i, the cells')
  auto cnx_ = csc_nx;
  auto sr_ = csc_sr;
  auto cst_ = csc_k.st;
  const int coo = csc_k.oo;
  auto cs = cln_s;
  auto valid = cln_v;
  Real ray_min = cln_raymin;
  const bool hf = cln_rfh;   // (CLN_HO)
  const bool kp = cs.extent_int(1) > CLN_KP + 8;   // (k+, not CLN_HO)
  auto gn = cln_gn;
  // Cartesian slab: the raw moments J, K, H also into vet_cell (the vet_sc outputs)
  const bool slb = (vgd_slab == 1);
  auto vc_ = vet_cell;
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  // (in device memory, RayFaceSums)
  cln_gdx = DevArgs(x, 3);
  const SolveArgs *px = cln_gdx;
  // clean_ray_cut: below the cut vgd_i holds the diffusion limit (hrflux: csc_nx, CscStep)
  if (vgd_on && vray_icut > 0 && !hc) {
    const Real ic = 1.0/c_light;
    // (one team per cell, lanes along the directions: contiguous stores)
    // (several levels: each block its own cut cells, ScCutSet)
    const bool lev = (vgd_nb1 > 1);
    auto lcv_ = vgd_lcv;
    const int nc = lev ? indcs.nx1 : vray_icut, nj = je - js + 1, nk = ke - ks + 1;
    const int tsz =
        std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace> ? 1 : 32;
    Kokkos::parallel_for("cln_gd_thk",
                         Kokkos::TeamPolicy<>(DevExeSpace(), (nmb1 + 1)*nk*nj*nc, tsz),
    KOKKOS_LAMBDA(TeamMember_t tm) {
      const int t = tm.league_rank(), i = is + t % nc, j = js + (t/nc) % nj;
      const int k = ks + (t/(nc*nj)) % nk, m = t/(nc*nj*nk);
      if (lev && i - is >= lcv_(m)) return;
      const SolveArgs &x = *px;
      Real e[3][3];   // (the cell's frame, F and E once, not per direction)
      ThickFrame(x, x3v, m, k, j, i, e);
      const Real f[3] = {iw_(m,VET_IW_F1,k,j,i), iw_(m,VET_IW_F2,k,j,i),
                         iw_(m,VET_IW_F3,k,j,i)}, en = iw_(m,VET_IW_EN,k,j,i);
      const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n), [&](const int d) {
        const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        r.p[d*r.s] = ThickI(e, f, en, ic, nv);
      });
    });
  }
  SolveForK("cln_gd", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    // (spherical polar only: other meshes hold no angle arrays)
    const Real st = x.sph ? sin(x2v(m,j)) : 0.0, ct = x.sph ? cos(x2v(m,j)) : 0.0;
    const Real sp = x.sph ? sin(x3v(m,k)) : 0.0, cp = x.sph ? cos(x3v(m,k)) : 0.0;
    // (hrflux: the csc source csc_sr/chi, rebuilt each step, so a restart sees the same)
    const Real kt = hc ? iw_(m,VET_IW_KT,k,j,i) : 0.0;
    const Real s0 = !hc ? exp(cw_(m,1,k+ok,j+og,i)) : ((kt > 0.0) ? sr_(m,k,j,i)/kt : 0.0);
    // cubed sphere: Cartesian D, half ranges about the families n_d
    Real nd[3][3];
    if (x.cub) CsFamily(x, m, k, j, i, nd);
    Real q[CLN_N] = {0.0}, hp[3] = {0.0}, hm[3] = {0.0};   // (q in registers)
    Real qm[9] = {0.0};   // (hr, cs: k-, CLN_KMC)
    Real fh[3][3] = {{0.0}}, fl[3][3] = {{0.0}}, oh[3] = {0.0}, ol[3] = {0.0};
    for (int a = 0; a < 9 && hf; ++a) {   // (the normals of the high and low faces)
      fh[a/3][a%3] = gn.At<CLG_N>(m,a,k+(a/3 == 2),j+(a/3 == 1),i+(a/3 == 0));
      fl[a/3][a%3] = gn.At<CLG_N>(m,a,k,j,i);
    }
    const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
    // (hrflux: empty rays, sum w I = 0, take the outward half range; HrShapes counts)
    Real jt = 0.0;
    for (int d = 0; d < n && hc; ++d) jt += dir_(d,3)*cnx_(cst_(m,k,j,i),d);
    for (int d = 0; d < n; ++d) {
      const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
      Real mu[3] = {nx*st*cp + ny*st*sp + nz*ct, nx*ct*cp + ny*ct*sp - nz*st,
                    -nx*sp + ny*cp}, nu[3];
      for (int b = 0; b < 3; ++b) {
        if (!x.sph) mu[b] = dir_(d,b);
        nu[b] = x.cub ? nx*nd[b][0] + ny*nd[b][1] + nz*nd[b][2] : mu[b];
      }
      const Real nv[3] = {nx, ny, nz};
      const Real ie = (mu[0] > 0.0) ? 1.0 : 0.0;
      const Real iv = hc ? ((jt > 0.0) ? cnx_(cst_(m,k,j,i),d) : ie) : r[d];
      const Real a = dir_(d,3)*iv;
      const Real ao = hc ? dir_(d,3)*((jt > 0.0) ? cnx_(cst_(m,k,j,i),coo+d) : ie)
                         : a;   // (x1: I_o)
      q[CLN_J] += a;
      for (int b = 0; b < 3; ++b) {
        q[CLN_D11+b] += a*mu[b]*mu[b];
        const Real ab = (b == 0) ? ao : a;
        if (!(nu[b] > 0.0)) {
          hm[b] += ab*nu[b];
          for (int c = 0; c < 3 && hr && x.cub; ++c) qm[3*b+c] += ab*mu[c]*nu[b];
          continue;
        }
        hp[b] += ab*nu[b];
        for (int c = 0; c < 3 && kp; ++c) q[CLN_KP+3*b+c] += ab*mu[c]*nu[b];
      }
      for (int c = 0; c < 3 && hr && !(nu[0] > 0.0); ++c) q[CLN_KMX+c] += ao*mu[c]*nu[0];
      for (int b = 0; b < 3 && hf; ++b) {
        Real mh = 0.0, ml = 0.0;
        for (int c = 0; c < 3; ++c) {
          mh += dir_(d,c)*fh[b][c];
          ml += dir_(d,c)*fl[b][c];
        }
        if (mh > 0.0) oh[b] += a*mh;
        if (!(ml > 0.0)) ol[b] += a*ml;
      }
      q[CLN_D11+3] += a*mu[0]*mu[1];
      q[CLN_D11+4] += a*mu[0]*mu[2];
      q[CLN_D11+5] += a*mu[1]*mu[2];
      q[CLN_C1] += dir_(d,3)*fabs(iv - s0);
    }
    for (int b = 0; b < 3; ++b) {
      q[CLN_HP+b] = hp[b];
      q[CLN_HM+b] = hm[b];
    }
    q[CLN_JR] = q[CLN_J];
    for (int c = 0; c < 3 && hr; ++c) {
      q[CLN_KMX+c] = (q[CLN_J] > 0.0) ? q[CLN_KMX+c]/q[CLN_J] : 0.0;
    }
    // (Cartesian slab: the face sums the sweep made, ScSlabFaceSum)
    for (int c = 0; c < 4 && slb; ++c) {
      q[CLN_F2+c] = cs(m,CLN_F2+c,k,j,i);
      q[CLN_FX+c] = cs(m,CLN_FX+c,k,j,i);
      q[CLN_F3+c] = cs(m,CLN_F3+c,k,j,i);
      if (CLN_F1 + c < cs.extent_int(1)) {q[CLN_F1+c] = cs(m,CLN_F1+c,k,j,i);}
    }
    for (int c = 0; c < 10 && slb; ++c) {
      vc_(m,VETRAY_J+c,k,j,i) = (c == 0) ? q[CLN_J] : ((c < 7) ? q[CLN_D11+c-1]
                                                              : hp[c-7] + hm[c-7]);
    }
    // (cells the rays leave dark take the fill's closure, as the trunk's; csc's rays are
    // the state: kept)
    if (!hc && q[CLN_J] < ray_min*iw_(m,VET_IW_EN,k,j,i)) q[CLN_J] = 0.0;
    StoreMoments(cs, valid, q, m, k, j, i);
    for (int a = 0; a < 9 && hr && x.cub; ++a) {   // (k-, as StoreMoments' k+)
      cs(m,CLN_KMC+a,k,j,i) = (q[CLN_J] > 0.0) ? qm[a]/q[CLN_J] : ((a%4 == 0) ? 1.0/6.0
                                                                            : 0.0);
    }
    // vet_rotate_avg_ema_wb on the cubed sphere: FaceHalf's half ranges per cell,
    // each about the normal of the face it leaves through: CLN_HO + b = h+ out of the
    // high face of family b, CLN_HO + 3 + b = h- out of the low one (over the cell's J).
    // The ring carries them as cell moments, so a set change keeps a static state's; a
    // face takes its two cells' (a ghost's in its own axes, CsSlot)
    const bool ohk = cs(m,CLN_J,k,j,i) > 0.0 && q[CLN_JR] > 0.0;
    for (int b = 0; b < 3 && hf; ++b) {
      cs(m,CLN_HO+b,k,j,i) = ohk ? oh[b]/q[CLN_JR] : 0.25;
      cs(m,CLN_HO+3+b,k,j,i) = ohk ? ol[b]/q[CLN_JR] : -0.25;
    }
  });
  if (hr) HrShapes();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrShapes
//! \brief hrflux: each direction's share of the rays' outflow per unit J of its cell,
//! hr_q(d) = I_o,d/J, with ghosts (HrStream; as the x1 faces' CLN_HP, CLN_HM: the
//! slab's balance phi is 1 to round-off, and it is no restart state).  The tables of the
//! rays only are kept while csc_nx and csc_ph are (hr_have: the next step's first closure
//! reads the rays of the last HrSweep)

void RadiationVet::HrShapes() {
  const bool keep = hr_have;
  hr_have = true;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, oo = csc_k.oo, nmb = pmy_pack->nmb_thispack;
  if (hr_gd) {   // (gd rays: no tables, the faces take the cells' half ranges; sph: hr_g)
    const bool cub = pmy_pack->pmesh->use_cubed_sphere;   // (sp, cs and the slab: hr_g)
    Kokkos::realloc(hr_g, nmb, 3, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
    auto g_ = hr_g;
    auto cs = cln_s;
    if (cub) {   // (cs: the flux factor about the families, RayFlux, in the frame of y)
      const SolveArgs *px = DevArgs(MakeArgs(), 5);
      par_for("cln_hr_gdcs", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
              id.ie, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real s[3], h[3], q[3][3];
        for (int c = 0; c < 3; ++c) s[c] = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
        RayFlux(*px, m, k, j, i, s, h);
        CsFrame(*px, m, k, j, i, q);
        for (int c = 0; c < 3; ++c) {
          g_(m,c,k,j,i) = q[c][0]*h[0] + q[c][1]*h[1] + q[c][2]*h[2];
        }
      });
      return;
    }
    par_for("cln_hr_gd", DevExeSpace(), 0, nmb - 1, 0, 2, id.ks, id.ke, id.js, id.je, id.is,
            id.ie, KOKKOS_LAMBDA(const int m, const int c, const int k, const int j,
                                 const int i) {
      g_(m,c,k,j,i) = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
    });
    return;
  }
  if (!keep && (hr_q.extent_int(0) != nmb || hr_q.extent_int(1) != n)) {
    Kokkos::realloc(hr_q, nmb, n, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  }
  auto q_ = hr_q;
  auto cs = cln_s;
  auto cnx_ = csc_nx;
  auto st_ = csc_k.st;
  // (sph: times the balance phi, which the readers take, HrShapesSph)
  const bool sph = pmy_pack->pmesh->use_spherical_polar ||
                   pmy_pack->pmesh->use_cubed_sphere;   // (and cs)
  auto sd_ = csc_k.sd;
  auto ph_ = csc_ph;
  // (empty rays, sum w I = 0: the outward half range, as ClosureFromSc; counted)
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  const CscGeo g = csc_k.g;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  // (sph: the rays' flux factor along r and theta, the thin share of HrCellFlux)
  if (hr_g.extent_int(0) != nmb) {   // (and the slab: its thin share)
    Kokkos::realloc(hr_g, nmb, 3, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  auto g_ = hr_g;
  int ne = 0;
  if (!keep) {
  Kokkos::parallel_reduce("cln_hr_q", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int t, int &cnt) {
    const int i = is + t % nx1, j = js + (t/nx1) % nx2, k = ks + (t/(nx1*nx2)) % nx3;
    const int m = t/(nx1*nx2*nx3), s = st_(m,k,j,i);
    const Real jj = cs(m,CLN_JR,k,j,i);
    const int sd = sph ? sd_(m,k,j,i) : -1;
    Real jt = 0.0;
    for (int d = 0; d < n; ++d) jt += dir_(d,3)*cnx_(s,d);
    if (!(jt > 0.0)) ++cnt;
    Real fr[3][3], f2[3] = {0.0, 0.0, 0.0}, ja = 0.0;
    g.Row(g.Lv(m, i)).Frame(o_(m,0) + j - js, o_(m,1) + k - ks, fr);
    if (g.cs) {   // (r_hat, theta_hat = phi_hat x r_hat: the frame of y, CsFrame)
      Real *r = fr[0], *t = fr[1];
      g.Rh(o_(m,0) + j - js, o_(m,1) + k - ks, 0.0, 0.0, r);
      const Real rho = sqrt(r[0]*r[0] + r[1]*r[1]);
      t[0] = r[0]*r[2]/rho;
      t[1] = r[1]*r[2]/rho;
      t[2] = -rho;
      fr[2][0] = -r[1]/rho;   // (phi_hat)
      fr[2][1] = r[0]/rho;
      fr[2][2] = 0.0;
    }
    for (int d = 0; d < n; ++d) {
      const Real mr = fr[0][0]*dir_(d,0) + fr[0][1]*dir_(d,1) + fr[0][2]*dir_(d,2);
      const Real io = (jt > 0.0) ? cnx_(s,oo+d) : ((mr > 0.0) ? 1.0 : 0.0);
      const Real iv = dir_(d,3)*((jt > 0.0) ? cnx_(s,d) : ((mr > 0.0) ? 1.0 : 0.0));
      q_(m,d,k,j,i) = (jj > 0.0) ? io/jj : 0.0;
      if (sd >= 0) q_(m,d,k,j,i) *= ph_(sd,d);
      ja += iv;
      f2[0] += iv*mr;
      f2[1] += iv*(fr[1][0]*dir_(d,0) + fr[1][1]*dir_(d,1) + fr[1][2]*dir_(d,2));
      f2[2] += iv*(fr[2][0]*dir_(d,0) + fr[2][1]*dir_(d,1) + fr[2][2]*dir_(d,2));
    }
    for (int c = 0; c < 3; ++c) {   // (and phi; the slab's x, y, z: the thin share)
      g_(m,c,k,j,i) = (ja > 0.0) ? f2[c]/ja : 0.0;
    }
  }, Kokkos::Sum<int>(ne));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &ne, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (ne > 0 && global_variable::my_rank == 0) {
    std::printf("HRFLUX empty rays cycle %d: %d cells take the outward half range\n",
                pmy_pack->pmesh->ncycle, ne);
  }
  GhostFill(hr_q, 0, n);
  }
  if (sph) {   // (and cs)
    // (hr_q, and at first CLF_W and the work vectors, with the lateral band: HrBand)
    const int b = vgd_w, n1 = u0.extent_int(4), nw = cln_w.ns + cln_w.o.extent_int(1);
    auto bn = [&](DvceArray5D<Real> &a, const int c) {
      Kokkos::realloc(a, nmb, 1, nx3 + 2*b, nx2 + 2*b, c*n1);
    };
    if (hr_qb.extent_int(0) != nmb) bn(hr_qb, n);
    if (!keep) HrBand(hr_q, 0, n, hr_qb, 0, csc_rzx);
    hr_q = DvceArray5D<Real>();   // (sph, cs: read only through the band)
    if (hr_wb.extent_int(0) != nmb) {
      bn(hr_wb, 1 + nw);
      HrBand(cln_fc1.o, CLF_W - CLF_NS, 1, hr_wb, 0, csc_rzx);
      HrBand(cln_w.s, 0, cln_w.ns, hr_wb, 1, csc_rzx);
      HrBand(cln_w.o, 0, nw - cln_w.ns, hr_wb, 1 + cln_w.ns, csc_rzx);
    }
    // (the x1 ends' inflow the rays see, sum_d w_d B_d: an open face's known inflow)
    if (hr_b.extent_int(0) != nmb) {
      Kokkos::realloc(hr_b, nmb, 2, u0.extent_int(2), u0.extent_int(3));
    }
    auto b_ = hr_b;
    auto bt_ = csc_bt;
    auto x1f_ = vgd_x1f;
    const int ie = id.ie;
    par_for("cln_hr_b", DevExeSpace(), 0, nmb - 1, 0, 1, ks, id.ke, js, id.je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      const int sd = sd_(m,k,j,s ? ie : is);
      Real b = 0.0;
      for (int d = 0; d < n && sd >= 0 && (x1f_(m) & (1 + s)) != 0; ++d) {
        b += dir_(d,3)*bt_(sd,d);
      }
      b_(m,s,k,j) = b;
    });
    if (!keep) HrShapesSph();
    return;
  }
  if (!pmy_pack->pmesh->multi_d || keep) return;
  // the x2 faces' donor table (HrStream): its half reach, then the weights
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 5);
  int qm = 0;
  Kokkos::parallel_reduce("cln_hr_qm", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*id.nx1*(id.nx2 + 1)),
  KOKKOS_LAMBDA(const int t, int &mx) {
    const int i = id.is + t % id.nx1, j = id.js + (t/id.nx1) % (id.nx2 + 1);
    HrStreamVisit(*px, t/(id.nx1*(id.nx2 + 1)), id.ks, j, i,
                  [&](const int, const int, const int r, const int, const Real) {
      mx = (r < 0) ? ((-r > mx) ? -r : mx) : ((r + 1 > mx) ? r + 1 : mx);
    });
  }, Kokkos::Max<int>(qm));
  hr_qm = qm;
  const int q2 = 2*qm;
  if (hr_t.extent_int(0) != nmb || hr_t.extent_int(1) != 2*q2) {
    Kokkos::realloc(hr_t, nmb, 2*q2, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  }
  auto t_ = hr_t;
  par_for("cln_hr_t", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je + 1, id.is,
          id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int t = 0; t < 2*q2; ++t) t_(m,t,k,j,i) = 0.0;
    if (IsBoundaryFace(*px, 1, m, k, j, i)) return;
    HrStreamVisit(*px, m, k, j, i, [&](const int d, const int iu, const int r, const int jr,
                                       const Real a) {
      t_(m,((iu < i) ? 0 : q2) + r + qm,k,j,i) += a*q_(m,d,k,jr,iu);
    });
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrShapesSph
//! \brief hrflux, spherical polar: the lateral faces' share of the csc transfer
//! (hrflux/PLAN.md, phase 2).  Each gather pair (reader c <- donor u, CscVisit's a)
//! moves c w_d a phi_u (I_o/J)_u E_u: across u's x1 face (csc_lh's half ranges), then
//! along theta in the receiving shell at u's column, then along phi in c's row, so the
//! faces' divergence is the transfer.  hr_c: each reader's pairs per donor slot (p, J - j
//! + R, K - k + R), p = iu - i + 1, R = csc_rzx, for a chunk of shells; hr_s[0]: a theta
//! face's coefficients of E_u per unit area, slot (p, J - j_f + R) of its column;
//! hr_s[1]: a phi face's, slot (p, J - j + R, K - k_f + R).  Mirror theta walls: the
//! share beyond a wall stays with its donor (route C returns it to the same cell a step
//! later; csc_lh leaves it out).  hr_c and hr_q in the band layout (HrBand): readers and
//! donors beyond the MeshBlock from the band (global, wrapped: any layout, bitwise); a
//! phi wedge's and a theta seam's donors are their images (CscSeam)

void RadiationVet::HrShapesSph() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks, n1 = u0.extent_int(4);
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, R = csc_rzx, W = 2*R + 1;
  const int nc = 3*W*W, b = vgd_w, Rb = std::min(R, b);   // (Rb: the pairs' reach)
  const CscGeo g = csc_k.g;
  const CscK k_ = csc_k;
  const int n3t = g.n3 + 2*g.tg;
  auto rl = [&](DvceArray5D<Real> &a, const int s, const int n1) {
    if (a.extent_int(0) != nmb || a.extent_int(1) != s || a.extent_int(4) != n1) {
      Kokkos::realloc(a, nmb, s, u0.extent_int(2), u0.extent_int(3), n1);
    }
  };
  // (the readers' pairs in chunks of shells, a chunk's faces from them, kept by
  // HrCompact; slot nc: V; a chunk's tables within hrflux_table_mb per rank, the same
  // chunks on every rank)
  const int s0 = g.cs ? nc : 3*W;
  const double sh = 8.0*nmb*((id.nx3 + 2*b)*(id.nx2 + 2*b)*(nc + 1) +
                             1.0*u0.extent_int(2)*u0.extent_int(3)*(s0 + nc));   // (B/shell)
  int nch = static_cast<int>(std::min(1.0*((id.nx1 + 2)/3), hr_tmb*1048576.0/sh));
  nch = std::max(1, std::min(nch, static_cast<int>(INT_MAX/(1.0*nmb*u0.extent_int(2)*
                                                     u0.extent_int(3)*nc))));   // (par_for)
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &nch, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
#endif
  if (hr_c.extent_int(0) != nmb || hr_c.extent_int(4) != (nc + 1)*nch) {
    Kokkos::realloc(hr_c, nmb, 1, id.nx3 + 2*b, id.nx2 + 2*b, (nc + 1)*nch);
  }
  rl(hr_s[0], s0, nch);
  rl(hr_s[1], nc, nch);
  const int64_t cap = hr_sv[0].extent(0) + hr_sv[1].extent(0);
  hr_sn[0] = hr_sn[1] = 0;
  auto dir_ = vgd_dir;
  auto x1f_ = vgd_x1f;
  auto o_ = vgd_lg.o;
  auto cx1v = pmy_pack->pcoord->x1v;
  auto cx1f = pmy_pack->pcoord->xx1f;
  auto q_ = hr_qb;
  auto c_ = hr_c, t_ = hr_s[0], p_ = hr_s[1];
  const bool p2 = g.p2;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 5);
  for (int i0 = is; i0 <= ie; i0 += nch) {
  const int i1 = std::min(i0 + nch - 1, ie);
  CscFeet(i0 - is, i1 - is);
  par_for("cln_hr_c", DevExeSpace(), 0, nmb - 1, ks, id.ke, js, id.je, i0, i1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int kh = k - ks + b, jh = j - js + b, ii = i - i0;
    for (int s = 0; s < nc; ++s) c_(m,0,kh,jh,s*nch+ii) = 0.0;
    c_(m,0,kh,jh,nc*nch+ii) = px->vol(m,k,j,i);
    const int kg = o_(m,1) + k - ks, jg = o_(m,0) + j - js;
    for (int d = 0; d < n; ++d) {
      int jb, kb;
      const bool fq = ((x1f_(m) & 1) != 0) && i == is;
      const bool tq = ((x1f_(m) & 2) != 0) && i == ie;
      const int Sg = k_.Sv(m, k - ks, j - js, i - is, d, fq, tq);
      CscVisitF(g, dir_(d,0), dir_(d,1), dir_(d,2), m, i, jg, kg, fq, tq, cx1v, cx1f, Sg,
                k_.Feet(m, k - ks, j - js, i - is, d, Sg), nullptr, jb, kb,
                [&](const int iu, const int J, const int K, const Real a) {
        if (iu < 0) return;
        // (a theta seam's ghost: its image's interpolated directions; a phi wedge's: the
        // image in direction mu_s(d), CscReaders; cs: the donor in the panel's unfolded
        // lattice, always there within the reach, CscBuild)
        int Ju = J, Ku = K;
        const int kc = g.cs ? kg % g.n2 : kg;
        if (g.cs) ScCsUnfold(g.cm, kg/g.n2, kg/g.n2, K/g.n2, J, K % g.n2, Ju, Ku);
        const int kq = kh + Ku - kc, jq = jh + Ju - jg;
        Real q = 0.0;
        const int lv = g.Lv(m, i), n2r = g.n2 >> lv;   // (a layered mesh: the row's)
        if (g.tg && (J < 0 || J >= n2r)) {
          const int T = lv*2*g.tg + ((J < 0) ? J + g.tg : J - n2r + g.tg);
          const int64_t t = ((static_cast<int64_t>(T)*n3t + K + g.tg)*n + d)*3;
          for (int e = 0; e < 3; ++e) {
            if (k_.tm(t + e) >= 0) q += k_.tv(t + e)*q_(m,0,kq,jq,k_.tm(t + e)*n1+iu);
          }
        } else {
          const int n3r = g.n3 >> lv;
          const int e = g.sm ? k_.mu(g.sm + (K - CscGeo::Wrap(K, n3r))/n3r, d) : d;
          q = q_(m,0,kq,jq,e*n1+iu);
        }
        c_(m,0,kh,jh,(((iu - i + 1)*W + Ju - jg + R)*W + Ku - kc + R)*nch+ii) +=
            dir_(d,3)*a*q;
      });
    }
  });
  ScCsHalo(hr_c, 1, 0, (nc + 1)*nch - 1, true, Rb);   // (the readers beyond the block)
  if (g.cs) {
    for (int D = 1; D <= 2; ++D) HrShapesCsFaces(D, i0, i1, nch);
    HrCompact(1, i0, i1, s0);
    HrCompact(2, i0, i1, nc);
    continue;
  }
  // theta faces (k, jf): the pairs whose donor column is k and whose theta path from
  // row J to the reader's row crosses jf (+ upward).  One thread per (face, slot t =
  // (p, J - jf + R)): its readers in order, at most one pair each (the sum of the
  // reader-ordered face loop, term for term)
  par_for("cln_hr_st", DevExeSpace(), 0, nmb - 1, ks, id.ke, js, id.je + 1, 0, 3*W - 1,
          i0, i1,
  KOKKOS_LAMBDA(const int m, const int k, const int jf, const int t, const int i) {
    const int ii = i - i0, p = t/W, jd = jf + t % W - R;   // (the donor's row, unwrapped)
    const bool bf = IsBoundaryFace(*px, 1, m, k, jf, i);
    Real f = 0.0;
    for (int oj = -Rb; oj < Rb && !bf; ++oj) {
      const int jc = jf + oj, dj = jd - jc + R;   // (readers jf - Rb .. jf + Rb - 1)
      const Real sg = (jd < jf && jc >= jf) ? 1.0 : ((jc < jf && jd >= jf) ? -1.0 : 0.0);
      if (dj < 0 || dj >= W || sg == 0.0) continue;
      if (!p2 && (o_(m,0) + jc - js < 0 || o_(m,0) + jc - js >= (g.n2 >> g.Lv(m, i)))) {
        continue;
      }
      for (int ok = -Rb; ok <= Rb; ++ok) {
        const int kr = k + ok - ks + b, jr = jc - js + b;
        const Real v = c_(m,0,kr,jr,nc*nch+ii)/px->area[1](m,k,jf,i);
        const Real a = c_(m,0,kr,jr,((p*W + dj)*W + R - ok)*nch+ii);
        if (a != 0.0) f += sg*v*a;
      }
    }
    t_(m,t,k,jf,ii) = f;
  });
  // phi faces (kf, j): the pairs read in row j whose phi path from column K to the
  // reader's column crosses kf (+ along phi); one thread per (face, slot): a reader at
  // or above kf moves the donors s % W below kf - kc + R, one below kf from it on
  par_for("cln_hr_sp", DevExeSpace(), 0, nmb - 1, ks, id.ke + 1, js, id.je, 0, nc - 1, i0,
          i1,
  KOKKOS_LAMBDA(const int m, const int kf, const int j, const int t, const int i) {
    const int ii = i - i0, jr = j - js + b;
    const bool bf = IsBoundaryFace(*px, 2, m, kf, j, i);
    Real f = 0.0;
    for (int ok = -Rb; ok < Rb && !bf; ++ok) {
      const int kr = kf + ok - ks + b, dk = t % W - ok;
      if ((ok >= 0) ? (dk < 0 || dk >= R - ok) : (dk < R - ok || dk >= W)) continue;
      const Real v = c_(m,0,kr,jr,nc*nch+ii)/px->area[2](m,kf,j,i);
      const Real a = c_(m,0,kr,jr,(t - ok)*nch+ii);
      if (a != 0.0) f += ((ok >= 0) ? 1.0 : -1.0)*v*a;
    }
    p_(m,t,kf,j,ii) = f;
  });
  HrCompact(1, i0, i1, s0);
  HrCompact(2, i0, i1, nc);
  }
  if (hr_sv[0].extent(0) + hr_sv[1].extent(0) > cap && global_variable::my_rank == 0) {
    const double dn = 1.0*nmb*u0.extent_int(2)*u0.extent_int(3)*u0.extent_int(4);
    std::printf("<rad_vet> hrflux face tables (rank 0): %lld + %lld nonzero slots, %.4f "
                "and %.4f of dense, %.1f MB (dense %.1f MB, chunks of %d shells)\n",
                static_cast<long long>(hr_sn[0]), static_cast<long long>(hr_sn[1]),
                hr_sn[0]/(dn*s0), hr_sn[1]/(dn*nc),
                12.0*(hr_sv[0].extent(0) + hr_sv[1].extent(0))/1048576.0,
                8.0*dn*(s0 + nc)/1048576.0, nch);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrCompact
//! \brief hrflux, sph and cs: keep the faces along D (1: theta / xi, 2: phi / eta) of
//! shells i0 .. i1 from the chunk's dense table hr_s[D-1] (ns slots): each face's
//! nonzero slots (any bits but +0) in slot order, so HrStreamSph sums the same terms in
//! the same order.  hr_so: the face's start << 20 | count; the lists grow by chunk (to
//! the shells' estimate once, then kept)

void RadiationVet::HrCompact(const int D, const int i0, const int i1, const int ns) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int ks = id.ks, js = id.js, nmb = pmy_pack->nmb_thispack, ni = i1 - i0 + 1;
  const int nk = id.nx3 + (D == 2), nj = id.nx2 + (D == 1);
  if (ns >= (1 << 20)) {
    std::cout << "### FATAL ERROR <rad_vet> hrflux face tables: " << ns << " slots per face "
              << "(csc_rzx too large for HrCompact's count field)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (hr_so[D-1].extent_int(0) != nmb) {
    Kokkos::realloc(hr_so[D-1], nmb, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  }
  auto t_ = hr_s[D-1];
  auto o_ = hr_so[D-1];
  const int64_t b0 = hr_sn[D-1];
  int64_t nn = 0;
  Kokkos::parallel_scan("cln_hr_sn", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                        nmb*nk*nj*ni),
  KOKKOS_LAMBDA(const int f, int64_t &u, const bool fin) {
    const int ii = f % ni, j = js + (f/ni) % nj, k = ks + (f/(ni*nj)) % nk;
    const int m = f/(ni*nj*nk);
    int64_t c = 0;
    for (int s = 0; s < ns; ++s) {
      c += (t_(m,s,k,j,ii) != 0.0 || Kokkos::signbit(t_(m,s,k,j,ii))) ? 1 : 0;
    }
    if (fin) o_(m,k,j,i0 + ii) = ((b0 + u) << 20) | c;
    u += c;
  }, nn);
  const int64_t need = b0 + nn;
  if (need > static_cast<int64_t>(hr_sv[D-1].extent(0))) {
    const int64_t est = static_cast<int64_t>(1.05*need*id.nx1/(i1 - id.is + 1));
    Kokkos::resize(hr_sv[D-1], std::max(need, est));
    Kokkos::resize(hr_sx[D-1], std::max(need, est));
  }
  auto v_ = hr_sv[D-1];
  auto x_ = hr_sx[D-1];
  par_for("cln_hr_sf", DevExeSpace(), 0, nmb - 1, ks, ks + nk - 1, js, js + nj - 1, i0, i1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    int64_t q = o_(m,k,j,i) >> 20;
    for (int s = 0; s < ns; ++s) {
      const Real a = t_(m,s,k,j,i - i0);
      if (a != 0.0 || Kokkos::signbit(a)) {
        v_(q) = a;
        x_(q) = s;
        ++q;
      }
    }
  });
  hr_sn[D-1] = need;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrShapesCsFaces
//! \brief hrflux, cubed sphere: the faces along D (1: xi, 2: eta) of shells i0 .. i1 from
//! the readers' pairs (hr_c, each in its own panel's lattice; band readers from their
//! owners).  A pair (reader c <- donor u) moves laterally on an L path in c's panel's
//! unfolded lattice: along xi at u's eta row, then along eta at c's xi column (never
//! through the missing quadrant at a cube vertex: c's column is its panel's), so every
//! block sees one path per pair and a face shared by two blocks one value.  Each face's
//! table holds the coefficient of E_u per unit area, slot (p, J - j_f + R, K - k_f + R)
//! with u in this block's unfolded lattice (its band position).  Pairs whose donor falls
//! outside the slot box are counted (FATAL)

void RadiationVet::HrShapesCsFaces(const int D, const int i0, const int i1,
                                   const int nch) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks, R = csc_rzx, W = 2*R + 1, nc = 3*W*W, b = vgd_w;
  const int Rb = std::min(R, b), c2 = id.nx2 + 2*b, c3 = id.nx3 + 2*b;
  const CscGeo g = csc_k.g;
  const int N = g.n2;
  auto cr_ = vgd_csr;
  auto bl_ = vgd_csblk;
  auto c_ = hr_c, t_ = hr_s[D-1];
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 5);
  // global (panel, xi, eta) of band position (kk, jj): false in the missing quadrant
  auto glob = [=] KOKKOS_FUNCTION (const int m, const int kk, const int jj, int &q,
                                   int &a, int &t) {
    const Real v[3] = {cr_(m,kk,jj,0), cr_(m,kk,jj,1), cr_(m,kk,jj,2)};
    if (v[0]*v[0] + v[1]*v[1] + v[2]*v[2] == 0.0) return false;
    Real xi, eta;
    q = cubed_sphere::FindPanel(v);
    cubed_sphere::CartToPanel(q, v, xi, eta);
    a = static_cast<int>(floor((xi - g.x2a)/g.dx2));
    t = static_cast<int>(floor((eta - g.x2a)/g.dx2));
    return true;
  };
  int drop = 0;
  const int nmb = pmy_pack->nmb_thispack, ku = id.ke + 1 + (D == 2);
  const int ju = id.je + 1 + (D == 1);
  Kokkos::parallel_reduce("cln_hr_cs", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
      DevExeSpace(), {0, ks, js, i0}, {nmb, ku, ju, i1 + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &dr) {
    const int pm = bl_(m,0), j0 = bl_(m,1), k0 = bl_(m,2), ii = i - i0;
    for (int s = 0; s < nc; ++s) t_(m,s,k,j,ii) = 0.0;
    const int kh = k - ks + b, jh = j - js + b, kl = kh - (D == 2), jl = jh - (D == 1);
    int q1, a1, t1, q2, a2, t2;
    if (!glob(m, kl, jl, q1, a1, t1) || !glob(m, kh, jh, q2, a2, t2)) return;
    const Real af = px->area[D](m,k,j,i);
    // (the readers within Rb of the face, in the filled band)
    const int k9 = c3 - 1 - b + Rb, j9 = c2 - 1 - b + Rb;
    const int ka = (kh > b) ? kh - Rb : b - Rb, kz = (kh + Rb < k9) ? kh + Rb : k9;
    const int ja = (jh > b) ? jh - Rb : b - Rb, jz = (jh + Rb < j9) ? jh + Rb : j9;
    for (int kr = ka; kr <= kz; ++kr) {
      for (int jr = ja; jr <= jz; ++jr) {
        int qc, ac, tc, P1a, P1t, P2a, P2t;
        if (!glob(m, kr, jr, qc, ac, tc) ||
            !ScCsUnfold(g.cm, qc, qc, q1, a1, t1, P1a, P1t) ||
            !ScCsUnfold(g.cm, qc, qc, q2, a2, t2, P2a, P2t) ||
            abs(P2a - P1a) + abs(P2t - P1t) != 1) {
          continue;
        }
        // (an xi face in c's lattice is crossed only by pairs whose donor row is its row;
        // an eta face only by c's column: the other slots skipped)
        const bool xf = (P1t == P2t);
        if (!xf && P1a != ac) continue;
        if (xf && (P1t - tc + R < 0 || P1t - tc + R >= W)) continue;
        const Real v = c_(m,0,kr,jr,nc*nch+ii)/af;
        const int dk0 = xf ? P1t - tc + R : 0;
        for (int u = 0; u < (xf ? 3*W : nc); ++u) {   // (xf: the slots of row dk0)
          const int s = xf ? u*W + dk0 : u;
          const Real a = c_(m,0,kr,jr,s*nch+ii);
          if (a == 0.0) continue;
          const int au = ac + (s/W) % W - R, tu = tc + s % W - R;
          int sg = 0;
          if (xf) {   // (an xi face in c's lattice: the first leg, row tu)
            const int am = (P1a > P2a) ? P1a : P2a;
            if (P1t == tu && ((au < am && ac >= am) || (ac < am && au >= am))) {
              sg = ((ac > au) == (P2a > P1a)) ? 1 : -1;
            }
          } else {            // (an eta face: the second leg, column ac)
            const int tm = (P1t > P2t) ? P1t : P2t;
            if (P1a == ac && ((tu < tm && tc >= tm) || (tc < tm && tu >= tm))) {
              sg = ((tc > tu) == (P2t > P1t)) ? 1 : -1;
            }
          }
          if (sg == 0) continue;
          // (the donor: c's lattice -> its panel -> this block's band)
          int qu, au0, tu0, Jm, Km;
          ScCsFold(g.cm, g.nb, qc, au, tu, N, qu, au0, tu0);
          ScCsUnfold(g.cm, pm, pm, qu, au0, tu0, Jm, Km);
          const int dj = Jm - j0 + b - jh + R, dk = Km - k0 + b - kh + R;
          if (dj < 0 || dj >= W || dk < 0 || dk >= W) {
            ++dr;
            continue;
          }
          t_(m,((s/(W*W))*W + dj)*W + dk,k,j,ii) += sg*v*a;
        }
      }
    }
  }, Kokkos::Sum<int>(drop));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &drop, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (drop > 0) {
    std::cout << "### FATAL ERROR <rad_vet> hrflux (cubed sphere): " << drop << " face "
              << "pairs whose donor lies beyond the face table's reach" << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrBand
//! \brief hrflux, sph: components [c0, c0 + nc) of a(m, n, k, j, i) into channels o.. of
//! b(m, 0, k - ks + vgd_w, j - js + vgd_w, channel n1 + i), n1 = a's x1 extent, then b's
//! lateral band to depth ws from the owners' interiors (ScCsHalo: the raw global band,
//! keyed on the global cell, wrapped; any layout, exact copies)

void RadiationVet::HrBand(const DvceArray5D<Real> &a, const int c0, const int nc,
                          DvceArray5D<Real> &b, const int o, const int ws) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = a.extent_int(4), w = vgd_w, js = id.js, ks = id.ks;
  auto a_ = a;
  auto b_ = b;
  par_for("cln_hr_band", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nc - 1, ks,
          id.ke, js, id.je, 0, n1 - 1,
  KOKKOS_LAMBDA(const int m, const int v, const int k, const int j, const int i) {
    b_(m,0,k-ks+w,j-js+w,(o+v)*n1+i) = a_(m,c0+v,k,j,i);
  });
  ScCsHalo(b, 1, o*n1, (o + nc)*n1 - 1, true, ws);
}

}  // namespace radvet
