//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_walls.cpp
//! \brief curved-mesh rays: x1 hand-over, mirrors, theta walls and poles.
//!
//!  called from: rad_vet_closure.cpp, rad_vet_closure_faces.cpp,
//!    rays/sc_setup.cpp, rays/sc_sph_globalband.cpp,
//!    rays/sc_sph_halo.cpp, rays/sc_sph_sweep.cpp
//!  calls into: rays/sc_sph_halo.cpp

#include <math.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
// the column's r_hat: spherical polar from vgd_trig, the cubed sphere its band cell's
// vgd_csr (k, j + w)
KOKKOS_INLINE_FUNCTION
void ScColR(const bool cub, const DvceArray4D<Real> &tg, const DvceArray4D<Real> &cr,
            const int m, const int k, const int j, const int w, Real r[3],
            const bool jlx = false) {
  if (jlx) {   // (ray_jiang_lean: the set's local components, r_hat = (1, 0, 0))
    r[0] = 1.0;
    r[1] = r[2] = 0.0;
    return;
  }
  if (cub) {
    for (int c = 0; c < 3; ++c) {r[c] = cr(m,k+w,j+w,c);}
    return;
  }
  r[0] = tg(m,k,j,0)*tg(m,k,j,3);
  r[1] = tg(m,k,j,0)*tg(m,k,j,2);
  r[2] = tg(m,k,j,1);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScVacCs
//! \brief ln chi, ln S (and beta) of the band cells beyond a vacuum wall of the mesh (sp
//! vet_gd_theta_wall = vacuum; the Cartesian slab's open x2, x3 faces) = the mesh's edge
//! cell's (zero gradient).  The wall may lie beyond the neighbour block: a band deeper
//! than a MeshBlock

void RadiationVet::ScVacCs(DvceArray5D<Real> &a, const int i0, const int i1) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, wb = vgd_w;
  const int c2 = indcs.nx2 + 2*wb, c3 = indcs.nx3 + 2*wb;
  const bool slb = (vgd_slab == 1);
  auto &msz = pmy_pack->pmesh->mesh_size;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  auto a_ = a;
  const int nv = ScDop() ? a.extent_int(1) : 2;   // (a moving gas: + beta)
  // x2, then x3 (a corner cell ends at the mesh's corner)
  for (int x = 2; x <= 3; ++x) {
    const bool two = (x == 2);
    if (!(two ? (vgd_thvac || (slb && vet_x2open)) : (slb && vet_x3open))) {continue;}
    const Real t0 = two ? msz.x2min : msz.x3min, t1 = two ? msz.x2max : msz.x3max;
    const int n = two ? indcs.nx2 : indcs.nx3;
    par_for("vet_vgd_vac_cs", vgd_cur, 0, nmb1, 0, nv - 1, 0, (two ? c3 : c2) - 1, 0,
            2*wb - 1, i0, i1,
    KOKKOS_LAMBDA(const int m, const int c, const int q, const int s, const int i) {
      const int p = (s < wb) ? s : (s + n);   // (the band row or column)
      // the mesh's first and last one in the band's index
      const int e0 = static_cast<int>(two ? lg_.Jw(mbsize, m, wb, t0)
                                          : lg_.Kw(mbsize, m, wb, t0));
      const int e1 = static_cast<int>(two ? lg_.Jw(mbsize, m, wb, t1)
                                          : lg_.Kw(mbsize, m, wb, t1)) - 1;
      if (p >= e0 && p <= e1) {return;}
      const int e = (p < e0) ? e0 : e1;
      if (two) {
        a_(m,c,q,p,i) = a_(m,c,q,e,i);
      } else {
        a_(m,c,p,q,i) = a_(m,c,e,q,i);
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScThMirCs
//! \brief vet_gd_theta_wall = mirror: ln chi, ln S of the theta ghost rows = their
//! mirror rows (after the exchange filled the phi band); beta (ScSource's r, theta,
//! phi) mirrored: -beta_theta

void RadiationVet::ScThMirCs(DvceArray5D<Real> &a, const int i0, const int i1) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const int wb = vgd_w, nx2 = indcs.nx2;
  const int c3 = indcs.nx3 + 2*vgd_w;
  auto a_ = a;
  const int nv = ScDop() ? a.extent_int(1) : 2;   // (a moving gas: + beta)
  par_for("vet_vgd_thmir_cs", vgd_cur, 0, nmb1, 0, nv - 1, 0, c3 - 1, 0,
          2*wb - 1, i0, i1,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int s, const int i) {
    const int g = (s < wb) ? s : (s - wb);
    const int j = (s < wb) ? (wb - 1 - g) : (wb + nx2 + g);
    const int jm = ScMirRow(g, s >= wb, wb, nx2);
    a_(m,c,k,j,i) = (c == 3) ? -a_(m,c,k,jm,i) : a_(m,c,k,jm,i);   // (beta_theta)
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCutSet
//! \brief the sweep's cut from the ray cut vray_icut (a shell of the mesh's x1 column):
//! one MeshBlock along x1, vgd_scut = vray_icut; several levels, level L's own cut
//! min(max(vray_icut - L nx1, 0), nx1) (nx1: below the cut, not swept), vgd_scut the
//! lowest over the swept levels, and each block's first swept shell (its inner face) in
//! vgd_lcv: its cut on the cut level or level 0, else -1

void RadiationVet::ScCutSet() {
  const int nmb = pmy_pack->nmb_thispack, n1 = pmy_pack->pmesh->mb_indcs.nx1;
  vgd_lcl.assign(vgd_nb1, 0);
  vgd_icl = vray_icut;
  vgd_scut = (vgd_nb1 > 1) ? n1 : vray_icut;
  for (int lv = 0; lv < vgd_nb1 && vgd_nb1 > 1; ++lv) {
    vgd_lcl[lv] = std::min(std::max(vray_icut - lv*n1, 0), n1);
    if (vgd_lcl[lv] < n1) {vgd_scut = std::min(vgd_scut, vgd_lcl[lv]);}
  }
  if (vgd_lcv.extent_int(0) != nmb) {RV_REALLOC(vgd_lcv, nmb);}
  auto h = Kokkos::create_mirror_view(vgd_lcv);
  for (int m = 0; m < nmb; ++m) {
    const int lv = vgd_x1lv[m], lc = (vgd_nb1 > 1) ? vgd_lcl[lv] : vray_icut;
    // (a cut on a block's inner face, lc 0 above level 0, is still that level's cut)
    h(m) = (lv == 0 || lc > 0 || lv*n1 == vray_icut) ? lc : -1;
  }
  Kokkos::deep_copy(vgd_lcv, h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScX1Hand
//! \brief several MeshBlocks along x1: the boundary shell of every level to the x1
//! ghost shell of the level above (up) or below, its band exchanged as a sweep shell; ch:
//! ScX1Layer's

void RadiationVet::ScX1Hand(const bool up, const int ch) {
  if (vgd_scut != 0) {ScFatal("several MeshBlocks along x1 need vray_icut = 0 (the "
                              "sweep from the inner face)");}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n, w = vgd_w;
  const int nx2 = indcs.nx2, nk = indcs.nx3*nx2;
  const int isrc = up ? indcs.ie : indcs.is, idst = up ? (indcs.is - 1) : (indcs.ie + 1);
  auto vi_ = vgd_i;
  auto b_ = vgd_x1b;
  auto r_ = vgd_x1r;
  par_for("vet_vgd_x1pack", vgd_cur, 0, nmb1, 0, n - 1, 0, nk - 1,
  KOKKOS_LAMBDA(const int m, const int d, const int t) {
    b_(m,d*nk + t) = vi_(m,d,w + t/nx2,w + t % nx2,isrc);
  });
  ScX1Pass(up, n, false, ch);
  par_for("vet_vgd_x1unpack", vgd_cur, 0, nmb1, 0, n - 1, 0, nk - 1,
  KOKKOS_LAMBDA(const int m, const int d, const int t) {
    vi_(m,d,w + t/nx2,w + t % nx2,idst) = r_(m,d*nk + t);
  });
  if (vgd_csg) {   // (the cs band: remote owners; on-rank ones are read directly)
    ScCsHalo(vgd_i, n, idst, idst, false);
    return;
  }
  ScHalo(vgd_i, n, idst, idst, w, true);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScTopMirror
//! \brief reflecting outer x1: the inflow of every inward direction at the top face =
//! the top cell's last-sweep intensity in the specular image n - 2 (n . r) r (nearest
//! set direction), scaled so the inflow returns the outflow's radial flux; the top
//! cell's isotropic E when there is no outflow yet

void RadiationVet::ScTopMirror() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n, w = vgd_w, ie = indcs.ie;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, ks = indcs.ks, js = indcs.js;
  auto dir_ = vgd_dir;
  auto tg_ = vgd_trig;
  auto cr_ = vgd_csr;
  const bool cub = vgd_csg;
  // ray_jiang_lean: dir_ holds local components; the specular image is mu -> -mu, the
  // same psi (ScJlx::Mir), which the nearest-image search below returns exactly
  const bool jlx_ = vgd_jlx;
  auto mp_ = vgd_rmap;
  if (mp_.extent_int(0) != nmb1 + 1) {
    RV_REALLOC(vgd_rmap, nmb1 + 1, nx3, nx2, n);
    mp_ = vgd_rmap;
  }
  // every sweep: a rotating set changes the directions
  par_for("vet_vgd_rmap", DevExeSpace(), 0, nmb1, 0, nx3 - 1, 0, nx2 - 1, 0, n - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
    Real r[3];
    ScColR(cub, tg_, cr_, m, k, j, w, r, jlx_);
    const Real mr = dir_(d,0)*r[0] + dir_(d,1)*r[1] + dir_(d,2)*r[2];
    Real best = -2.0;
    for (int q = 0; q < n; ++q) {
      Real c = 0.0;
      for (int a = 0; a < 3; ++a) {c += dir_(q,a)*(dir_(d,a) - 2.0*mr*r[a]);}
      if (c > best + 1.0e-12) {best = c; mp_(m,k,j,d) = q;}
    }
  });
  auto vi_ = vgd_i;
  auto iw_ = iw;
  auto xf_ = vgd_x1f;
  auto mb_ = vgd_mr;   // (cs: the sweep's branch, as ScInnerMirror)
  // the last build's top shell from its copy cln_top (rebuilt from I^n at a restart),
  // else the top cell's E. cln_top holds either every direction per cell or n1 per
  // packed slot
  auto fi_ = cln_top;
  const int n1 = fi_.extent_int(4), off = 0;
  const bool all = (fi_.extent_int(1) == n);
  const bool cp = cln_scmem && fi_.extent_int(0) == nmb1 + 1 && fi_.extent_int(1) > 0;
  const bool e1 = cln_scmem && !cp;
  par_for("vet_vgd_mirror", DevExeSpace(), 0, nmb1, 0, nx3 - 1, 0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    if (!(xf_(m) & 4)) {return;}
    auto top = [&](const int q) -> Real {
      if (!cp) {return vi_(m,q,k+w,j+w,ie);}
      return all ? fi_(m,off+q,k+ks,j+js,ie) : fi_(m,off+q/n1,k+ks,j+js,q % n1);
    };
    Real r[3];
    ScColR(cub, tg_, cr_, m, k, j, w, r, jlx_);
    Real hp = 0.0, hm = 0.0;
    for (int d = 0; d < n; ++d) {
      const Real mr = dir_(d,0)*r[0] + dir_(d,1)*r[1] + dir_(d,2)*r[2];
      if (cub ? !ScInward(mb_(m,k+w,j+w,d)) : !ScInward(mr)) {
        hp += dir_(d,3)*mr*top(d);
      } else {
        hm -= dir_(d,3)*mr*top(mp_(m,k,j,d));
      }
    }
    const Real e0 = iw_(m,VET_IW_EN,k+ks,j+js,ie);
    for (int d = 0; d < n; ++d) {   // outward ones are not read
      vi_(m,d,k+w,j+w,ie+1) = (hp > 0.0 && hm > 0.0 && !e1) ? hp/hm*top(mp_(m,k,j,d))
                                                            : e0;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScTopCopy
//! \brief cln_scmem: the top shell of this build's sweep into its slot of cln_top
//! for the next build's ScTopMirror

void RadiationVet::ScTopCopy() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n, w = vgd_w, ie = indcs.ie;
  const int ks = indcs.ks, js = indcs.js, n1 = cln_s.extent_int(4), nt = (n + n1 - 1)/n1;
  const int off = 0;
  if (cln_top.extent_int(0) != nmb1 + 1 || cln_top.extent_int(1) != nt) {
    RV_REALLOC(cln_top, nmb1 + 1, nt, cln_s.extent_int(2), cln_s.extent_int(3),
                    n1);
  }
  auto t_ = cln_top;
  auto vi_ = vgd_i;
  par_for("vet_vgd_top", DevExeSpace(), 0, nmb1, 0, indcs.nx3 - 1, 0, indcs.nx2 - 1, 0,
          n - 1, KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
    t_(m,off+d/n1,k+ks,j+js,d % n1) = vi_(m,d,k+w,j+w,ie);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScInnerMirror
//! \brief reflecting inner x1, after the inward pass: per column of the first shell,
//! inward radial flux / outward flux of its specular images (nearest set directions,
//! robust to round-off): the scale of the mirrored inner-face inflow (1 where either
//! vanishes)

void RadiationVet::ScInnerMirror() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n, w = vgd_w, is = indcs.is;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3;
  if (vgd_isc.extent_int(0) != nmb1 + 1) {RV_REALLOC(vgd_isc, nmb1 + 1, nx3, nx2);}
  auto dir_ = vgd_dir;
  auto tg_ = vgd_trig;
  auto cr_ = vgd_csr;
  const bool cub = vgd_csg;
  // ray_jiang_lean: dir_ holds local components; the specular image is mu -> -mu, the
  // same psi (ScJlx::Mir), which the nearest-image search below returns exactly
  const bool jlx_ = vgd_jlx;
  auto vi_ = vgd_i;
  auto mb_ = vgd_mr;   // (cs: the sweep's branch, as ray_foot = overlap may set it)
  auto xf_ = vgd_x1f;
  auto sc_ = vgd_isc;
  par_for("vet_vgd_imirror", DevExeSpace(), 0, nmb1, 0, nx3 - 1, 0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    sc_(m,k,j) = 1.0;
    if (!(xf_(m) & 1)) {return;}
    Real r[3];
    ScColR(cub, tg_, cr_, m, k, j, w, r, jlx_);
    Real hi = 0.0, ho = 0.0;
    for (int d = 0; d < n; ++d) {
      const Real mr = dir_(d,0)*r[0] + dir_(d,1)*r[1] + dir_(d,2)*r[2];
      if (cub ? ScInward(mb_(m,k+w,j+w,d)) : ScInward(mr)) {
        hi -= dir_(d,3)*mr*vi_(m,d,k+w,j+w,is);
        continue;
      }
      int dm = 0;
      Real best = -2.0;
      for (int q = 0; q < n; ++q) {
        // the nearest inward set direction: outward ones are swept only after this
        Real c = 0.0;
        for (int a = 0; a < 3; ++a) {c += dir_(q,a)*(dir_(d,a) - 2.0*mr*r[a]);}
        const Real mq = dir_(q,0)*r[0] + dir_(q,1)*r[1] + dir_(q,2)*r[2];
        const bool qi = cub ? ScInward(mb_(m,k+w,j+w,q)) : ScInward(mq);
        if (qi && c > best + 1.0e-12) {best = c; dm = q;}
      }
      ho += dir_(d,3)*mr*vi_(m,dm,k+w,j+w,is);
    }
    if (hi > 0.0 && ho > 0.0) {sc_(m,k,j) = hi/ho;}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScX1Pass
//! \brief vgd_x1b(m, :) of every MeshBlock to vgd_x1r of its x1 neighbour above (up)
//! or below: on-rank a copy on the sweep stream, else one message per block from and
//! into the device buffers (no host copy).  nv > 0: the records are nv intensities per
//! lateral cell (sums: the slab's 12 face-sum slots), 0 RayFaceSums' 6 column records;
//! all also cross the 1:2 interfaces of a layered mesh (ScX1Layer)

void RadiationVet::ScX1Pass(const bool up, const int nv, const bool sums, const int ch) {
  if (vgd_x1lay) {ScX1Layer(up, (nv <= 0) ? 6 : nv, sums, nv <= 0, ch);}
  const int nmb = pmy_pack->nmb_thispack, u = up ? 1 : 0;
  const int cnt = vgd_x1b.extent_int(1);
  auto b_ = vgd_x1b;
  auto r_ = vgd_x1r;
  auto sl_ = vgd_x1sl;
  par_for("vet_vgd_x1copy", vgd_cur, 0, nmb - 1, 0, cnt - 1,
  KOKKOS_LAMBDA(const int m, const int t) {
    const int s = sl_(u,m);
    if (s >= 0) {r_(m,t) = b_(s,t);}
  });
#if MPI_PARALLEL_ENABLED
  Mesh *pm = pmy_pack->pmesh;
  const int g0 = pmy_pack->gids, me = global_variable::my_rank;
  const size_t sb = b_.stride(0), sr = r_.stride(0);
  std::vector<MPI_Request> req;
  for (int m = 0; m < nmb; ++m) {
    const int gr = vgd_x1nb[2*m + u], gs = vgd_x1nb[2*m + 1 - u];
    if (req.empty() && ((gr >= 0 && pm->rank_eachmb[gr] != me) ||
                        (gs >= 0 && pm->rank_eachmb[gs] != me))) {
      vgd_cur.fence();   // (the pack, before a message reads it)
    }
    if (gr >= 0 && pm->rank_eachmb[gr] != me) {
      req.emplace_back();
      MPI_Isend(b_.data() + m*sb, cnt, MPI_ATHENA_REAL, pm->rank_eachmb[gr], gr,
                vgd_comm, &req.back());
    }
    if (gs >= 0 && pm->rank_eachmb[gs] != me) {
      req.emplace_back();
      MPI_Irecv(r_.data() + m*sr, cnt, MPI_ATHENA_REAL, pm->rank_eachmb[gs], g0 + m,
                vgd_comm, &req.back());
    }
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScX1Layer
//! \brief a layered mesh: the records across its 1:2 x1 interfaces (the x1 links stop
//! there), through the layer exchange (LayerBV::FillCC without slopes): a finer receiver
//! takes its coarse cell's intensities, a coarser one the mean of its 2x2 (2) children.
//! sums (the slab's F2, FX, F3 slots, per area): the interface face FX goes from a finer
//! sender as its sub-faces' mean, not from a coarser one (a finer side above the face
//! makes its own, from its exits; one below takes the coarse face); a lateral face
//! sum goes to the faces on it, a fine one's per-area mean (child-internal faces
//! dropped), a coarse one's value on its fine faces, on an internal one the mean of
//! the coarse faces beside it.  col (RayFaceSums' column records: the march's sums and
//! volumes, totals): a finer receiver takes its share 1/4 (1/2), a coarser one the sum.
//! ch >= 0 (3-D): a finer sender sends its child ch (2 k + j) of each 2x2 for all four:
//! a coarser receiver takes that child's value

void RadiationVet::ScX1Layer(const bool up, const int nv, const bool sums,
                             const bool col, const int ch) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nx2 = indcs.nx2, nk = indcs.nx3*nx2;
  const int ks = indcs.ks, js = indcs.js, ng = indcs.ng;
  const int isrc = up ? indcs.ie : indcs.is, idst = up ? (indcs.is - 1) : (indcs.ie + 1);
  const int side = up ? 0 : 1;   // (the receiver's side of the interface)
  const int c3 = (indcs.nx3 > 1) ? indcs.nx3 + 2*ng : 1;
  // (in chunks of at most kq components: the records and LayerBV's staging sized by
  // kq, not by the directions; made once, grown to the widest chunk; zero outside the
  // cells a chunk writes, which it zeroes again after its take: the pack's plane and
  // FillCC's ghost planes)
  constexpr int kq = 8;
  const int nvt = std::min(nv, kq);
  if (vgd_x1lay_t.extent_int(0) != nmb1 + 1 || vgd_x1lay_t.extent_int(1) < nvt ||
      vgd_x1lay_t.extent_int(2) != c3) {
    vgd_x1lay_t = DvceArray5D<Real>("vet_vgd_x1lay", nmb1 + 1, nvt, c3,
                                    indcs.nx2 + 2*ng, indcs.nx1 + 2*ng);
  }
  auto t_ = vgd_x1lay_t;
  auto b_ = vgd_x1b;
  auto r_ = vgd_x1r;
  auto ro = pm->play->Roles();
  const bool d3 = (indcs.nx3 > 1);
  // (the intensities handed inward: up false, nv the directions)
  const bool ib = !up && !sums && !col && nv == vgd_n;
  const int w = vgd_w;
  auto mr_ = vgd_mrt.a;   // (sph; the cubed sphere keeps vgd_mr over its band)
  const bool loc_ = vgd_loc;
  auto mc_ = vgd_mr;
  const bool csg = vgd_csg, ovl = (vgd_ov != nullptr) && !csg && !vgd_loc && !vgd_jlx;
  auto cs_ = vray_cs;
  auto bv_ = vray_bf;   // (the gas's beta: S Gamma^-4 of direction q, ScGam4)
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  auto dir_ = vgd_dir;
  // ray_jiang_lean: dir_ is local; S Gamma^-4 takes the cell's Cartesian n (sp: active
  // (k, j) of vgd_trig; the cubed sphere: its panel frame at band position (k, j) + w,
  // vgd_csr and vgd_lcp, as its sweep; it has no vgd_trig)
  const bool jlx_ = vgd_jlx;
  auto tg_ = vgd_trig;
  auto ccr_ = vgd_csr;
  auto clp_ = vgd_lcp;
  auto g4 = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                          const int q) -> Real {
    if (!dop_) {return 1.0;}
    Real nx = dir_(q,0), ny = dir_(q,1), nz = dir_(q,2);
    if (jlx_ && csg) {
      Real ef[3][3], nv[3];
      ScLocCsCell(ccr_, clp_, m, k - ks + w, j - js + w, ef);
      ScLocToCart(dir_(q,0), dir_(q,1), dir_(q,2), ef, nv);
      nx = nv[0];
      ny = nv[1];
      nz = nv[2];
    } else if (jlx_) {
      const int ka = k - ks, ja = j - js;
      ScLocCart(dir_(q,0), dir_(q,1), dir_(q,2), tg_(m,ka,ja,0), tg_(m,ka,ja,1),
                tg_(m,ka,ja,2), tg_(m,ka,ja,3), nx, ny, nz);
    }
    return ScGam4(bv_, dop_, m, k, j, i, nx, ny, nz);
  };
  // (sums, q/4 = 0 F2, 1 FX, 2 F3: a face family's faces of even index lie on the
  // coarse faces, the odd ones inside a coarse cell)
  const int is = indcs.is, ie = indcs.ie, n2g = indcs.nx2 + 2*ng;
  for (int q0 = 0; q0 < nv; q0 += kq) {
    const int nq = std::min(kq, nv - q0);
    par_for("vet_vgd_x1lay_pack", vgd_cur, 0, nmb1, 0, nq - 1, 0, nk - 1,
    KOKKOS_LAMBDA(const int m, const int qq, const int tc) {
      const int q = q0 + qq;
      const int t = (ch < 0 || ro(2*m + 1 - side,0) != 1) ? tc :
                    ((tc/nx2/2*2 + ch/2)*nx2 + (tc % nx2)/2*2 + ch % 2);
      const bool fs = sums && ro(2*m + 1 - side,0) == 1;   // (a finer sender)
      const bool on = (q < 4) ? ((t % nx2) % 2 == 0) : (!d3 || q < 8 || (t/nx2) % 2 == 0);
      const Real f = !sums ? 1.0 : ((q >= 4 && q < 8) ? (fs ? 1.0 : 0.0)
                   : (!fs ? 1.0 : ((q < 4 || d3) ? (on ? 2.0 : 0.0) : 1.0)));
      // (a sender down a 1:2 interface: its outward-branch directions are not this
      // pass's; a coarser one marks them -1 (ScX1Layer's take), a finer one sends its
      // cell's S, which the coarse mean reads where the coarse cell's branch is inward)
      const int k = ks + t/nx2, j = js + t % nx2;
      // (ray_local: the branch is the local mu, dir_(q, 0))
      const bool st = ib && ro(2*m,0) != 0 &&
          !ScInward(csg ? mc_(m,w + t/nx2,w + t % nx2,q)
                        : (loc_ ? dir_(q,0) : mr_(m,t/nx2,t % nx2,q)));
      Real &to = t_(m,qq,ks + tc/nx2,js + tc % nx2,isrc);
      // (ray_foot = overlap: the nearest direction swept inward; a theta wall's mix,
      // picked by the receiver's cells, can read it)
      if (st && ovl) {
        // (equally near ones, a mirror pair of the set: their mean, so that the pick
        // keeps the set's mirror)
        Real best = -2.0, sum = 0.0;
        int nb = 0;
        for (int r = 0; r < nv; ++r) {
          if (!ScInward(mr_(m,t/nx2,t % nx2,r))) {continue;}
          const Real c = dir_(q,0)*dir_(r,0) + dir_(q,1)*dir_(r,1) + dir_(q,2)*dir_(r,2);
          if (c > best + 1.0e-12) {best = c; sum = 0.0; nb = 0;}
          if (c > best - 1.0e-12) {sum += b_(m,r*nk + t); ++nb;}
        }
        to = (nb > 0) ? sum/nb : b_(m,q*nk + t);
        return;
      }
      to = !st ? f*b_(m,q*nk + t) : ((ro(2*m,0) == 2) ? -1.0 :
           exp(cs_(m,1,k,j,isrc))*g4(m, k, j, isrc, q));
    });
    pm->play->FillCC(t_, nullptr, -1, nullptr, 0, nq, false);
    par_for("vet_vgd_x1lay_take", vgd_cur, 0, nmb1, 0, nq - 1, 0, nk - 1,
    KOKKOS_LAMBDA(const int m, const int qq, const int t) {
      const int q = q0 + qq;
      if (ro(2*m + side,0) == 0) {return;}
      const bool on = (q < 4) ? ((t % nx2) % 2 == 0) : (!d3 || q < 8 || (t/nx2) % 2 == 0);
      const int k = ks + t/nx2, j = js + t % nx2;
      Real v = (sums && q >= 4 && q < 8 && ro(2*m + side,0) == 1) ? 0.0
                                                                  : t_(m,qq,k,j,idst);
      // (a finer receiver's face inside a coarse cell: the mean of the coarse faces on
      // either side, so its two children share the coarse cell's lateral divergence)
      if (sums && ro(2*m + side,0) == 1 && !on) {
        v = 0.5*(v + ((q < 4) ? t_(m,qq,k,j+1,idst) : t_(m,qq,k+1,j,idst)));
      }
      if (col) {v *= (ro(2*m + side,0) == 1) ? (d3 ? 0.25 : 0.5) : (d3 ? 4.0 : 2.0);}
      // (inward: a direction the coarse cell sweeps outward has no value yet; the finer
      // receiver takes the cell's S there, as the inward pass's own estimate)
      if (ib && v < 0.0) {
        v = exp(cs_(m,1,k,j,idst))*g4(m, k, j, idst, q);
      }
      r_(m,q*nk + t) = v;
    });
    par_for("vet_vgd_x1lay_zero", vgd_cur, 0, nmb1, 0, nq - 1, 0, c3*n2g - 1, 0, 2*ng,
    KOKKOS_LAMBDA(const int m, const int q, const int t, const int a) {
      const int i = (a < ng) ? (is - 1 - a) : ((a < 2*ng) ? (ie + 1 + a - ng) : isrc);
      t_(m,q,t/n2g,t % n2g,i) = 0.0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::ScPoleSlot
//! \brief pole slot of halo neighbour o of a block in theta row lx2 of nb2: 1 N, 2 S,
//! else 0

int RadiationVet::ScPoleSlot(const int o, const int lx2, const int nb2) const {
  if (!vgd_pol) {return 0;}
  const int oo = (o < 4) ? o : (o + 1);
  const int dj = oo%3 - 1;
  if (dj < 0 && lx2 == 0) {return 1;}
  if (dj > 0 && lx2 == nb2 - 1) {return 2;}
  return 0;
}

//----------------------------------------------------------------------------------------
//! \fn double RadiationVet::ScThetaDmin
//! \brief narrowest lateral spacing (arc on the unit sphere) for the band depth:
//! min of dtheta and sin(theta_lim) dphi, theta_lim = wedge limit or vet_gd_band_colat

double RadiationVet::ScThetaDmin() const {
  Mesh *pm = pmy_pack->pmesh;
  const int nx = pm->mesh_indcs.nx2;
  double dth = 1.0e300;
  for (int n = 0; n < nx; ++n) {
    dth = std::min(dth, ScThetaFace(pm, n + 1) - ScThetaFace(pm, n));
  }
  const double t0 = pm->mesh_size.x2min, t1 = pm->mesh_size.x2max;
  const double smin = vgd_pol ? std::sin(vgd_bcolat*M_PI/180.0)
                              : std::min(std::sin(t0), std::sin(t1));
  auto &mbs = pmy_pack->pmb->mb_size;
  // (the finest phi spacing: a layered rank's first block may be a coarse one)
  return std::min(dth, smin*vgd_lg.Dx3H(mbs, 0)/(pm->three_d ?
                           pm->LayF(pm->lloc_eachmb[pmy_pack->gids].lx1) : 1));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScThetaInit
//! \brief node table vgd_thn(m, band row), after vgd_w is known

void RadiationVet::ScThetaInit() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int w = vgd_w, nx2b = indcs.nx2, c2w = nx2b + 2*w;
  const int nx = pm->mesh_indcs.nx2;
  const double t0 = pm->mesh_size.x2min, t1 = pm->mesh_size.x2max;
  // global row J of a layer with lateral factor f (nx/f rows; within one period /
  // mirror of the mesh) -> theta
  auto nodeg = [&](const int J, const int f) -> double {
    const int nr = nx/f;
    auto node = [&](const int n) {
      return 0.5*(ScThetaFace(pm, f*n) + ScThetaFace(pm, f*(n + 1)));
    };
    if (J >= 0 && J < nr) {return node(J);}
    if (vgd_pol) {   // extended chart beyond a pole: the mirror row
      if (J < 0) {return -node(-1 - J);}
      return 2.0*M_PI - node(2*nr - 1 - J);
    }
    // periodic wedge: image of the other side's row
    if (J < 0) {return node(J + nr) - (t1 - t0);}
    return node(J - nr) + (t1 - t0);
  };
  vgd_thn_h.assign(static_cast<size_t>(nmb)*c2w, 0.0);
  RV_REALLOC(vgd_thn, nmb, c2w);
  auto tn_h = Kokkos::create_mirror_view(vgd_thn);
  const int g0 = pmy_pack->gids;
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[g0 + m];
    for (int jb = 0; jb < c2w; ++jb) {
      const int J = l.lx2*nx2b + (jb - w);
      const double v = nodeg(J, pm->LayF(l.lx1));
      vgd_thn_h[static_cast<size_t>(m)*c2w + jb] = v;
      tn_h(m,jb) = v;
    }
    for (int jb = 1; jb < c2w; ++jb) {
      if (!(tn_h(m,jb) > tn_h(m,jb-1))) {
        ScFatal("the theta node table is not increasing (block " +
                std::to_string(m) + ", band row " + std::to_string(jb) +
                "): the band is deeper than one period/mirror of the mesh");
      }
    }
  }
  Kokkos::deep_copy(vgd_thn, tn_h);
  // the pole slot table vgd_hpol is made by ScHaloInit (knows nb2)
  {
    const int c1 = indcs.nx1 + 2*indcs.ng;
    RV_REALLOC(vgd_wsd, 2, c1);
    auto wd_h = Kokkos::create_mirror_view(vgd_wsd);
    for (int i = 0; i < c1; ++i) {
      wd_h(0,i) = (i < static_cast<int>(vgd_wsi.size())) ? vgd_wsi[i] : 0;
      wd_h(1,i) = (i < static_cast<int>(vgd_wso.size())) ? vgd_wso[i] : 0;
    }
    Kokkos::deep_copy(vgd_wsd, wd_h);
  }
  if (global_variable::my_rank == 0) {
    double dmin = 1.0e300, dmax = 0.0;
    for (int n = 0; n < nx; ++n) {
      const double d = ScThetaFace(pm, n + 1) - ScThetaFace(pm, n);
      dmin = std::min(dmin, d);
      dmax = std::max(dmax, d);
    }
    std::cout << "<rad_vet> vet_gd: theta node table ("
              << (pm->use_grid_stretch_theta ? "STRETCHED theta" : "uniform theta")
              << ", rows " << dmin*180.0/M_PI << " .. " << dmax*180.0/M_PI << " deg)"
              << (vgd_pol ? "; FULL SPHERE: pole slots take the partner (lx2, lx3 + "
                            "nb3/2) with reversed rows, extended chart behind the axis, "
                            "band depth from vet_gd_band_colat = " : "")
              << (vgd_pol ? std::to_string(vgd_bcolat) + " deg (reads beyond the shell's"
                            " band are clamped and counted)" : std::string(""))
              << std::endl;
  }
}

}  // namespace radvet
