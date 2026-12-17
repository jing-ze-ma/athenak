//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_rays.cpp
//! \brief the closure of a cell (D, h+-, k+, C1) from the moments of the ray sweeps;
//! the ray cut below which the closure is the diffusion limit.

#include <algorithm>
#include <climits>
#include <cstdio>
#include <iostream>
#include <string>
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
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCut
//! \brief clean_ray_cut: first swept shell vray_icut (global min over columns); below it
//! the closure is the diffusion limit (ThickI, error O(R^2), R = |grad S|/(chi S)).
//! A column's cut: 10 optical depths below its lowest cell with R >= ray_cut_r or
//! thinner than one optical depth. Moves down at once, up after ray_cut_wait builds
//! (both in the restart file); ray_cut_step > 0: by at most that many shells per build.
//! ray_cut_thick > 0: cells with chi dr >= ray_cut_thick do not stop a column (R test).
//! Several MeshBlocks along x1: walked level by level, the same shell as one MeshBlock;
//! on a layered mesh the 2 x 2 (2) finer columns under one coarse column reduce to it
//! (ScX1Layer).  Never below the setup's bound cln_rcut_lo (ScHeadCut)

void RadiationVet::RayCut() {
  vray_icut = 0;
  vray_itgt = -1;
  if (!cln_rcut_on || !cln_init) return;
  int lmin = RayCutWant();
  if (lmin < cln_rcut_lo) {
    if (global_variable::my_rank == 0 && !cln_rcut_lw) {
      std::cout << "### WARNING <rad_vet> ray cut cycle " << pmy_pack->pmesh->ncycle
                << ": shell " << lmin << " wanted, held at " << cln_rcut_lo
                << " (ray_cut_floor: no ray band below it)" << std::endl;
    }
    cln_rcut_lw = true;
    lmin = cln_rcut_lo;
  }
  const int prev = cln_rcut;
  cln_rcut_n = (lmin > cln_rcut && cln_rcut >= 0) ? cln_rcut_n + 1 : 0;
  if (cln_rcut_step > 0 && cln_rcut >= 0) {
    // gradual: at most ray_cut_step shells per build; up only after ray_cut_wait builds
    // wanting it, then a step every build while it still does
    if (lmin < cln_rcut) {
      cln_rcut = std::max(lmin, cln_rcut - cln_rcut_step);
    } else if (lmin > cln_rcut && cln_rcut_n >= cln_rcut_wait) {
      cln_rcut = std::min(lmin, cln_rcut + cln_rcut_step);
      if (cln_rcut == lmin) {cln_rcut_n = 0;}
    }
  } else if (lmin < cln_rcut || cln_rcut < 0 || cln_rcut_n >= cln_rcut_wait) {
    cln_rcut = lmin;
    cln_rcut_n = 0;
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && prev != cln_rcut) {
    std::cout << "CLEAN ray cut cycle " << pmy_pack->pmesh->ncycle << " shell "
              << prev << " -> " << cln_rcut << " (want " << lmin << ")" << std::endl;
  }
  pin_rcut_->SetInteger("rad_vet", "ray_cut_now", cln_rcut);
  pin_rcut_->SetInteger("rad_vet", "ray_cut_count", cln_rcut_n);
  pin_rcut_->SetInteger("rad_vet", "ray_cut_want", lmin);
  vray_icut = cln_rcut;
  vray_itgt = lmin;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::RayCutWant
//! \brief the cut that ln chi, ln S of vray_cs ask for (RayCut), of all ranks; stop: the
//! lowest cell of the mesh that stops a column instead (no 10 optical depths; before
//! ScInit, any MeshBlocks along x1)

int RadiationVet::RayCutWant(const bool stop) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, n1 = indcs.nx1;
  const int nk = ke - ks + 1, nj = je - js + 1, nf = pmy_pack->pmesh->three_d ? 3 :
                                                  (pmy_pack->pmesh->multi_d ? 2 : 1);
  SolveArgs x = MakeArgs();
  auto cs_ = vray_cs;
  const Real rr = cln_rcut_r, thk = cln_rcut_thick;
  // several levels: a column's state per block (S 0 searching, 1 its cut found here, 2
  // found here, 10 optical depths not yet reached, 3 found below; T the optical depth so
  // far; A the first cell that stops the cut, n1 none), G its cut where found
  const int nst = stop ? 1 : vgd_nb1, nmb = pmy_pack->nmb_thispack, nkj = nk*nj;
  DvceArray2D<int> A_, S_, G_;
  DvceArray2D<Real> T_;
  if (nst > 1) {
    A_ = DvceArray2D<int>("cln_rca", nmb, nkj);
    S_ = DvceArray2D<int>("cln_rcs", nmb, nkj);
    G_ = DvceArray2D<int>("cln_rcg", nmb, nkj);
    T_ = DvceArray2D<Real>("cln_rct", nmb, nkj);
    Kokkos::deep_copy(G_, INT_MAX);
  }
  // (stop: each block's first shell in the mesh's x1 column)
  DvceArray1D<int> l0("cln_rcl0", stop ? nmb : 1);
  if (stop) {
    auto h = Kokkos::create_mirror_view(l0);
    for (int m = 0; m < nmb; ++m) {
      h(m) = n1*static_cast<int>(pmy_pack->pmesh->lloc_eachmb[pmy_pack->gids + m].lx1);
    }
    Kokkos::deep_copy(l0, h);
  }
  int lmin = stop ? pmy_pack->pmesh->mesh_indcs.nx1 : n1;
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
      // (ray_cut_thick > 0: a cell of chi dr >= it never stops the cut, the VET's
      // deviation from the diffusion limit O(R^2) there)
      if (!(sqrt(r2) < rr*exp(cs_(m,0,k,j,i))) && !(thk > 0.0 && tc(i) >= thk)) break;
    }
    if (stop) {
      if (i <= ie) {lm = Kokkos::min(lm, l0(m) + i - is);}
      return;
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
    const int ng = (nk > 1) ? 4 : 2;   // the columns under one coarse column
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
  return lmin;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScHeadCut
//! \brief before the rays' band and tables are sized (ScInit): with a geometric head
//! (mesh/x1_head_*) the cut's lower bound cln_rcut_lo = its cells + ray_cut_pad, if every
//! cell below it passes RayCut's test in the current state and a restart file's cut is
//! not below it; else 0 (every shell sized) and a warning.  A restart takes its file's
//! bound

void RadiationVet::ScHeadCut() {
  Mesh *pm = pmy_pack->pmesh;
  cln_rcut_lo = 0;
  const int nh = pm->X1HeadCells();
  if (nh <= 0 || !cln_rcut_on || !cln_init) return;
  const int lo = nh + cln_rcut_pad;
  const bool rst = (cln_rcut_lo_rst == lo);
  int stop = -1;
  if (!rst) {
    // the state's source in the build's work arrays, put back after
    auto kp = [](const DvceArray5D<Real> &a) {
      DvceArray5D<Real> b(Kokkos::view_alloc("cln_rcut_sv", Kokkos::WithoutInitializing),
                          a.layout());
      Kokkos::deep_copy(b, a);
      return b;
    };
    const DvceArray5D<Real> siw = kp(iw), sop = kp(opac), sob = kp(cln_opb);
    const bool it = cln_iwiter, os = cln_opsaved;
    PredictState();
    auto iw_ = iw;
    auto op_ = opac;
    auto &id = pm->mb_indcs;
    par_for("cln_headcut", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      iw_(m,VET_IW_KT,k,j,i) = op_(m,VET_OP_T,k,j,i);
    });
    // (before the first build vray_cs is a shape only, MemArenaTail: its own memory here)
    const DvceArray5D<Real> cs = vray_cs;
    if (cs.data() == nullptr) {
      vray_cs = DvceArray5D<Real>("vray_cs", cs.extent(0), cs.extent(1), cs.extent(2),
                                  cs.extent(3), cs.extent(4));
    }
    VetRaySource(false);
    stop = RayCutWant(true);
    vray_cs = cs;
    Kokkos::deep_copy(iw, siw);
    Kokkos::deep_copy(opac, sop);
    if (sob.size() == cln_opb.size()) {Kokkos::deep_copy(cln_opb, sob);}
    cln_iwiter = it;
    cln_opsaved = os;
  }
  if (rst || (stop >= lo && (cln_rcut < 0 || cln_rcut >= lo))) {
    cln_rcut_lo = lo;
    pin_rcut_->SetInteger("rad_vet", "ray_cut_floor", lo);
  }
  if (global_variable::my_rank != 0) return;
  if (cln_rcut_lo > 0) {
    std::cout << "<rad_vet> ray cut: no ray band or tables below shell " << lo
              << " (head " << nh << " + ray_cut_pad " << cln_rcut_pad << "; "
              << (rst ? std::string("the restart file's") :
                        "the state's lowest thin cell " + std::to_string(stop))
              << ")" << std::endl;
  } else {
    std::cout << "### WARNING <rad_vet> ray cut: the head's " << nh
              << " cells keep their ray band: the state's lowest thin cell " << stop
              << " or the file's cut " << cln_rcut << " lies below shell " << lo
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureFromSc
//! \brief closure from the ray intensities, mu_b = n . e_b in the cell's basis:
//! J = <I>, K_bc = <I mu_b mu_c>, H+-_b = <I mu_b> over mu_b >< 0, K+^d_b = <I mu_b mu_d>
//! over mu_d > 0, C1 = <|I - S|>/J. Cubed sphere: Cartesian D, half ranges about the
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
  auto bv_ = vray_bf;   // (the gas's beta: ScGam)
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  auto x3v = pmy_pack->pcoord->x3v;
  auto iw_ = iw;
  auto cs = cln_s;
  auto valid = cln_v;
  Real ray_min = cln_raymin;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  const bool kp = cs.extent_int(1) > kb + 8;   // k+
  // Cartesian slab: the raw moments J, K, H also into vet_cell (outputs)
  const bool slb = (vgd_slab == 1);
  // ray_strip: the one-sided face fluxes the sweep made, after the other slots
  const int f0 = FiSlot(false), nfs = cln_strip ? CLN_NFI : 0;
  const bool stm = cln_strip;   // (vgd_i: the light on the faces)
  auto vc_ = vet_cell;
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  // args in device memory, as RayFaceSums
  cln_gdx = DevArgs(x, 3);
  const SolveArgs *px = cln_gdx;
  // clean_ray_cut: below the cut vgd_i holds the diffusion limit
  if (vgd_on && vray_icut > 0) {
    const Real ic = 1.0/c_light;
    // one team per cell, lanes along the directions: contiguous stores;
    // several levels: each block its own cut cells (ScCutSet)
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
      Real e[3][3];   // the cell's frame, F and E once, not per direction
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
  const bool cutb = vgd_on && vray_icut > 0;
  auto lcs_ = vgd_lcv;   // (each block's first swept shell, ScCutSet)
  if (stm && cln_verbose > 1) {   // (the most light a face gives, over its cell's J)
    Real hm = 0.0, hn = 0.0;
    Kokkos::parallel_reduce("cln_gd_hm", Kokkos::MDRangePolicy<Kokkos::Rank<5>>(
                            DevExeSpace(), {0, ks, js, is, 0},
                            {nmb1 + 1, ke + 1, je + 1, ie + 1, CLN_NFI}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, const int c,
                  Real &u, Real &v) {
      const Real r = cs(m,CLN_J,k,j,i), h = (r > 0.0) ? fabs(cs(m,f0+c,k,j,i))/r : 0.0;
      u = fmax(u, h);
      v += (h > 1.0) ? 1.0 : 0.0;
    }, Kokkos::Max<Real>(hm), Kokkos::Sum<Real>(hn));
    std::cout << "<rad_vet> ray_strip cycle " << pmy_pack->pmesh->ncycle << " rank "
              << global_variable::my_rank << ": a face gives at most " << hm
              << " J, more than J at " << hn << " cell faces" << std::endl;
  }
  SolveForK("cln_gd", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    RaySums u;
    Real *q = u.q;
    // (ray_strip: the sweep has added them up, above the ray cut)
    const bool sum = stm && !(cutb && i - is < lcs_(m));
    if (sum) {
      for (int c = 0; c < f0; ++c) {q[c] = CellMoment(c, kb) ? cs(m,c,k,j,i) : 0.0;}
    } else {
      const RayFrame f(x, x2v, x3v, m, k, j, i);
      const Real s0 = exp(cw_(m,1,k+ok,j+og,i));
      const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
      for (int d = 0; d < n; ++d) {
        const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)}, iv = r[d];
        // (a moving gas: the direction's own S Gamma^-4)
        u.Add(f, nv, dir_(d,3)*iv,
              dir_(d,3)*fabs(iv - s0*ScGam4(bv_, dop_, m, k, j, i, nv[0], nv[1], nv[2])),
              kb, kp);
      }
    }
    q[CLN_JR] = q[CLN_J];
    // Cartesian slab: the face sums the sweep made (ScSlabFaceSum)
    for (int c = 0; c < 4 && (slb || nfs > 0); ++c) {
      q[CLN_F2+c] = cs(m,CLN_F2+c,k,j,i);
      q[CLN_FX+c] = cs(m,CLN_FX+c,k,j,i);
      q[CLN_F3+c] = cs(m,CLN_F3+c,k,j,i);
    }
    for (int c = 0; c < nfs; ++c) {q[f0+c] = cs(m,f0+c,k,j,i);}
    // (below the cut: the cell's own half ranges; at the cut face the sweep's)
    if (stm && !sum) {
      const int s[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
      const int f[3] = {CLN_FX, CLN_F2, CLN_F3};
      for (int b = 0; b < 3; ++b) {
        q[f0+2*b] = q[CLN_HM+b];
        if (b > 0 || !(q[f0+1] > 0.0)) {q[f0+2*b+1] = q[CLN_HP+b];}
        q[f[b]] = q[CLN_HP+b] + q[CLN_HM+b];
        for (int c = 0; c < 3; ++c) {q[f[b]+1+c] = q[CLN_D11+s[b][c]];}
      }
    }
    for (int c = 0; c < 10 && slb; ++c) {
      vc_(m,VETRAY_J+c,k,j,i) = (c == 0) ? q[CLN_J] : ((c < 7) ? q[CLN_D11+c-1]
                                                              : (q[c-1] + q[c+2]));
    }
    // cells the rays leave dark take the fill's closure (a smooth share, StoreMoments)
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, iw_(m,VET_IW_EN,k,j,i), ray_min);
    for (int a = 0; a < 9 && x.cub; ++a) {   // k-, as StoreMoments' k+
      cs(m,CLN_KMC+a,k,j,i) = (cs(m,CLN_J,k,j,i) > 0.0) ? u.qm[a]/q[CLN_J] :
                              ((a%4 == 0) ? 1.0/6.0 : 0.0);
    }
  });
  HrShapes();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrShapes
//! \brief the cells' half-range sums per face family into cln_fray (cubed sphere:
//! the rays' flux factor about the families in the frame of y, RayFlux)

void RadiationVet::HrShapes() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  {
    const bool cub = pmy_pack->pmesh->use_cubed_sphere;
    RV_REALLOC(cln_fray, nmb, 3, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
    auto g_ = cln_fray;
    auto cs = cln_s;
    if (cub) {
      const SolveArgs *px = DevArgs(MakeArgs(), 5);
      par_for("cln_hr_gdcs", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je,
              id.is, id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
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
    par_for("cln_hr_gd", DevExeSpace(), 0, nmb - 1, 0, 2, id.ks, id.ke, id.js, id.je,
            id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int c, const int k, const int j, const int i) {
      g_(m,c,k,j,i) = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
    });
    return;
  }
}

}  // namespace radvet
