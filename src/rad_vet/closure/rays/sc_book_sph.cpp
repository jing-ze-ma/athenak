//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_sph.cpp
//! \brief <rad_vet>/ray_book on a spherical-polar wedge, the parts ray_book_local's
//! passes share (rays/sc_book_loc.inc, docs/vet_clean/RAY_BOOK.md): a shell's gas and
//! empty books (ScBkShell), the band's books folded to their cells across blocks and
//! ranks (ScBkLists, ScBkFold*), and their sums into the cells (ScBkClose*).

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_book_sph.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"

#include <Kokkos_Sort.hpp>

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkShell
//! \brief shell i's gas with its band; its books empty (pl >= 0: into plane pl, as
//! ray_book_local's x1 ghost shells, plane 2)

void RadiationVet::ScBkShell(const int i, const int pl) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack, is = indcs.is, ie = indcs.ie;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2;
  const int o = ((pl >= 0) ? pl : i % 2)*nmb*nc;
  auto g = B.gas;
  auto b = B.add.b;
  auto cv = vgd_cs;
  auto vf = B.vf;
  auto vk = B.vk;
  auto xf = vgd_x1f;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto x1v = pmy_pack->pcoord->x1v;
  const bool dop = ScDop(), sl = cln_rslope;
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  Kokkos::parallel_for("vet_bk_gas", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nc;
    int k, j;
    ix.KJ(c % nc, k, j);
    Real *gp = &g(o+c,0);
    const int64_t gs = 1;
    const Real ch = exp(cv(m,0,k,j,i)), s0 = exp(cv(m,1,k,j,i));
    const Real h0 = ch*(x1f(m,i+1) - x1f(m,i));
    gp[(0)*gs] = ch*x1v(m,i)/vf(vk(i),m,ix(k, j));   // (per radius, as the stems)
    gp[(1)*gs] = s0;
    // (the mesh's ends: a block's own end only where it is the mesh's, xf; several
    // MeshBlocks along x1 read the x1 ghost shells' gas beyond the others)
    const int ql = (xf(m) & 1) ? is : is - 2, qh = (xf(m) & 2) ? ie : ie + 2;
    for (int e = 0; e < 2; ++e) {
      const int q = i - 1 + 2*e, u = 2*i - q;
      Real sf = s0;
      if (sl && q >= ql && q <= qh) {
        const Real hn = exp(cv(m,0,k,j,q))*(x1f(m,q+1) - x1f(m,q));
        sf = ScCellFaceS(s0, exp(cv(m,1,k,j,q)), h0, hn,
                         ScOwnD0(cv, x1f, xf(m), 1, m, k, j, i, u, is, ie, s0));
      } else if (sl && u >= ql && u <= qh) {   // (the mesh's end: the other side's step)
        sf = fmax(1.5*s0 - 0.5*exp(cv(m,1,k,j,u)), 0.0);
      }
      gp[(2+e)*gs] = sf;
    }
    for (int e = 0; dop && e < 3; ++e) {gp[(4+e)*gs] = cv(m,2+e,k,j,i);}
    gp[(7)*gs] = dop ? ScBetaS(gp[(4)*gs], gp[(5)*gs], gp[(6)*gs]) : 1.0;
    for (int v = 0; v < BKS_N; ++v) {b(o+c,v) = 0;}
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::ScBkDepth
//! \brief how deep into the band the books of shell i reach: no deeper than the reads of
//! the shells around it (vgd_wsi, vgd_wso)

int RadiationVet::ScBkDepth(const int i) {
  // (ray_book_local: a walk goes where no read does, the last shells' light out through
  // the mesh's face, the top's inflow: the whole band)
  if (vgd_bkloc) {return vgd_w;}
  int d = 0;
  for (int q = i - 1; q <= i + 1; ++q) {
    if (q >= 0 && q < static_cast<int>(vgd_wsi.size())) {
      d = std::max(d, std::max(vgd_wsi[q], vgd_wso[q]));
    }
  }
  return std::min(d + 1, vgd_w);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLists
//! \brief several ranks: which band cells go to which rank, and what comes

void RadiationVet::ScBkLists() {
  ScBkSph &B = *vgd_bks;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, np = nmb*c3*c2;
  const int N2 = pm->mesh_indcs.nx2, N3 = pm->mesh_indcs.nx3;
  const ScBkIx ix = ScBkIxOf(B, c2, c3);
  if (!B.bad.is_allocated()) {B.bad = Kokkos::View<int, DevMemSpace>("vet_bk_bad");}
  Kokkos::deep_copy(B.bad, 0);
  RV_REALLOC(B.li, np);
  Kokkos::deep_copy(B.li, -1);
  B.pr.clear();
  B.sd.clear();
  B.rd.clear();
  B.so.assign(1, 0);
  B.ro.assign(1, 0);
#if MPI_PARALLEL_ENABLED
  const int nr = global_variable::nranks;
  if (nr == 1) {return;}
  auto own = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_own);
  auto lih = Kokkos::create_mirror_view(B.li);
  Kokkos::deep_copy(lih, -1);
  // (by x1 row too: several MeshBlocks along x1, a band cell's owner is the block of the
  // reader's own row)
  const int nb2 = N2/nx2, nb3 = N3/nx3, nb1 = std::max(vgd_nb1, 1);
  std::vector<int> gid(nb1*nb3*nb2, -1);
  for (int g = 0; g < pm->nmb_total; ++g) {
    const auto &q = pm->lloc_eachmb[g];
    gid[(static_cast<int>(q.lx1)*nb3 + q.lx3)*nb2 + q.lx2] = g;
  }
  std::vector<std::vector<int>> cs(nr), ad(nr), dp(nr);   // (own address, the owner's, depth)
  for (int m = 0; m < nmb; ++m) {
    for (int k = wb - wb; k < wb + nx3 + wb; ++k) {
      for (int j = wb - wb; j < wb + nx2 + wb; ++j) {
        if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {continue;}
        if (own(m,k,j,0) >= 0) {continue;}
        // (a layered mesh: the row's own lateral grid, N2/f x N3/f cells, f = LayF)
        const int lx1 = (nb1 > 1) ? static_cast<int>(pm->lloc_eachmb[pmy_pack->gids + m].lx1) : 0;
        const int f = pm->LayF(lx1), N2r = N2/f, N3r = pm->three_d ? N3/f : N3;
        const int J = ((vgd_lg.oh(m,0) + j - wb) % N2r + N2r) % N2r;
        const int K = ((vgd_lg.oh(m,1) + k - wb) % N3r + N3r) % N3r;
        const int g = gid[(lx1*nb3 + K/nx3)*nb2 + J/nx2];
        if (g < 0) {ScFatal("ScBkLists: a band cell without an owner");}
        const int r = pm->rank_eachmb[g];
        const int dep = std::max(std::max(wb - k, k - (wb + nx3 - 1)),
                                 std::max(wb - j, j - (wb + nx2 - 1)));
        dp[r].push_back(dep);
        cs[r].push_back(m*c3*c2 + ix(k, j));
        ad[r].push_back((g - pm->gids_eachrank[r])*c3*c2 +
                        ix(wb + K % nx3, wb + J % nx2));
      }
    }
  }
  // (each partner's cells by their depth in my band, so that a shell sends only what its
  // reads reach: the first sn(p, d) of them)
  std::vector<int> nd(nr*(wb + 1), 0), nvd(nr*(wb + 1), 0);
  for (int r = 0; r < nr; ++r) {
    std::vector<int> ix(cs[r].size());
    for (size_t q = 0; q < ix.size(); ++q) {ix[q] = static_cast<int>(q);}
    std::stable_sort(ix.begin(), ix.end(), [&](int a, int b) {return dp[r][a] < dp[r][b];});
    std::vector<int> c2v, a2v;
    for (int q : ix) {c2v.push_back(cs[r][q]); a2v.push_back(ad[r][q]); ++nd[r*(wb + 1) + dp[r][q]];}
    cs[r] = c2v;
    ad[r] = a2v;
    for (int d = 1; d <= wb; ++d) {nd[r*(wb + 1) + d] += nd[r*(wb + 1) + d - 1];}
  }
  MPI_Alltoall(nd.data(), wb + 1, MPI_INT, nvd.data(), wb + 1, MPI_INT, MPI_COMM_WORLD);
  std::vector<int> ns(nr), nv(nr);
  for (int r = 0; r < nr; ++r) {ns[r] = static_cast<int>(cs[r].size());}
  MPI_Alltoall(ns.data(), 1, MPI_INT, nv.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 0; r < nr; ++r) {
    if (ns[r] == 0 && nv[r] == 0) {continue;}
    B.pr.push_back(r);
    B.so.push_back(B.so.back() + ns[r]);
    B.ro.push_back(B.ro.back() + nv[r]);
    B.sd.insert(B.sd.end(), nd.begin() + r*(wb + 1), nd.begin() + (r + 1)*(wb + 1));
    B.rd.insert(B.rd.end(), nvd.begin() + r*(wb + 1), nvd.begin() + (r + 1)*(wb + 1));
  }
  const int npr = static_cast<int>(B.pr.size());
  RV_REALLOC(B.ls, std::max(B.so.back(), 1));
  RV_REALLOC(B.lr, std::max(B.ro.back(), 1));
  RV_REALLOC(B.sb, std::max(B.so.back(), 1)*BKS_N);
  RV_REALLOC(B.rb, std::max(B.ro.back(), 1)*BKS_N);
  RV_REALLOC(B.sf, std::max(B.ro.back(), 1));
  RV_REALLOC(B.rf, std::max(B.so.back(), 1));
  auto lsh = Kokkos::create_mirror_view(B.ls);
  auto lrh = Kokkos::create_mirror_view(B.lr);
  std::vector<MPI_Request> rq;
  for (int p = 0; p < npr; ++p) {
    const int r = B.pr[p];
    for (int q = 0; q < ns[r]; ++q) {
      lsh(B.so[p] + q) = cs[r][q];
      lih(cs[r][q]) = B.so[p] + q;
    }
    rq.emplace_back();
    MPI_Irecv(lrh.data() + B.ro[p], nv[r], MPI_INT, r, 7131, MPI_COMM_WORLD, &rq.back());
    rq.emplace_back();
    MPI_Isend(ad[r].data(), ns[r], MPI_INT, r, 7131, MPI_COMM_WORLD, &rq.back());
  }
  MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
  Kokkos::deep_copy(B.ls, lsh);
  Kokkos::deep_copy(B.lr, lrh);
  B.rov = DvceArray1D<int>("vet_bk_rov", npr + 1);
  auto rvh = Kokkos::create_mirror_view(B.rov);
  for (int p = 0; p <= npr; ++p) {rvh(p) = B.ro[p];}
  Kokkos::deep_copy(B.rov, rvh);
  Kokkos::deep_copy(B.li, lih);
  // (depth, partner) the end of what comes from it, partner npr: 0 (ScBkFoldEnd)
  RV_REALLOC(B.lmd, (wb + 1)*(npr + 1));
  auto lmh = Kokkos::create_mirror_view(B.lmd);
  for (int dd = 0; dd <= wb; ++dd) {
    for (int p = 0; p < npr; ++p) {lmh(dd*(npr + 1) + p) = B.ro[p] + B.rd[p*(wb + 1) + dd];}
    lmh(dd*(npr + 1) + npr) = 0;
  }
  Kokkos::deep_copy(B.lmd, lmh);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFold
//! \brief the band's books v0 .. v1 - 1 of the shell in slot s to the cells they belong to

void RadiationVet::ScBkFold(const int s, const int v0, const int v1, const int dep) {
  ScBkFoldPost(s, v0, v1, dep);
  ScBkFoldEnd();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFoldPost
//! \brief ScBkFold's kernels: the band's books on this rank, the pack of the others'

void RadiationVet::ScBkFoldPost(const int s, const int v0, const int v1, const int dep) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, o = s*nmb*nc;
  auto b = B.add.b;
  auto li = B.li;
  auto bad = B.bad;
  const int dd0 = (B.pr.empty()) ? wb : std::min(std::max(dep, 0), wb);
  const ScOvBand bd = ScOvReader().bd;
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  Kokkos::parallel_for("vet_bk_fold", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nc;
    int k, j;
    ix.KJ(c % nc, k, j);
    if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {return;}
    const ScOvAt a = bd(m, k, j);
    const int q = o + a.b*nc + ix(a.k, a.j);
    for (int v = v0; v < v1; ++v) {
      if (b(o+c,v) == 0) {continue;}
      if (!a.sent) {
        Kokkos::atomic_add(&b(q,v), b(o+c,v));
      } else if (li(c) < 0 || Kokkos::max(Kokkos::max(wb - k, k - (wb + nx3 - 1)),
                                          Kokkos::max(wb - j, j - (wb + nx2 - 1))) > dd0) {
        Kokkos::atomic_add(&bad(), 1);   // (no list, or deeper than this shell sends)
      }
    }
  });
#if MPI_PARALLEL_ENABLED
  if (B.pr.empty()) {return;}
  const int nv = v1 - v0;
  auto ls = B.ls, lr = B.lr;
  auto sb = B.sb, rb = B.rb;
  Kokkos::parallel_for("vet_bk_pack", ScLight(vgd_cur, 0, B.so.back()*nv),
  KOKKOS_LAMBDA(const int c) {sb(c) = b(o + ls(c/nv),v0 + c % nv);});
  // (the messages after the kernels queued behind the pack: ScBkFoldEnd)
  B.ev.Record(vgd_cur);
  B.fp = true;
  B.fs = s, B.fv0 = v0, B.fv1 = v1, B.fdep = dep;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFoldEnd
//! \brief the messages of the fold posted last (ScBkFoldPost), once its pack is done

void RadiationVet::ScBkFoldEnd() {
#if MPI_PARALLEL_ENABLED
  ScBkSph &B = *vgd_bks;
  if (!B.fp) {return;}
  B.fp = false;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = B.fs*nmb*nc;
  const int v0 = B.fv0, nv = B.fv1 - B.fv0, dep = B.fdep;
  auto b = B.add.b;
  auto lr = B.lr;
  auto sb = B.sb, rb = B.rb;
  B.ev.Wait();
  Kokkos::Timer tm;
  std::vector<MPI_Request> rq;
  for (size_t p = 0; p < B.pr.size(); ++p) {
    const int w = vgd_w + 1, d = std::min(std::max(dep, 0), vgd_w);
    const int ns = B.sd[p*w + d]*nv, nr = B.rd[p*w + d]*nv;
    if (nr > 0) {
      rq.emplace_back();
      MPI_Irecv(rb.data() + B.ro[p]*nv, nr, MPI_INT64_T, B.pr[p], 7132,
                MPI_COMM_WORLD, &rq.back());
    }
    if (ns > 0) {
      rq.emplace_back();
      MPI_Isend(sb.data() + B.so[p]*nv, ns, MPI_INT64_T, B.pr[p], 7132,
                MPI_COMM_WORLD, &rq.back());
    }
  }
  MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
  B.tmpi += tm.seconds();
  // (what did not come is not added: the last values of a deeper shell)
  const int np = static_cast<int>(B.pr.size()), w1 = vgd_w + 1;
  const int dd = std::min(std::max(dep, 0), vgd_w);
  (void) w1;
  auto lm = Kokkos::subview(B.lmd, std::make_pair(dd*(np + 1), (dd + 1)*(np + 1)));
  auto ro0 = B.rov;
  Kokkos::parallel_for("vet_bk_take", ScLight(vgd_cur, 0, B.ro.back()*nv),
  KOKKOS_LAMBDA(const int c) {
    const int q = c/nv;
    int p = 0;
    while (p + 1 < np && ro0(p+1) <= q) {++p;}
    if (q >= lm(p)) {return;}
    if (rb(c) != 0) {Kokkos::atomic_add(&b(o + lr(c/nv),v0 + c % nv), rb(c));}
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkClose
//! \brief the finished books of shell i, added to the cells' J (CLN_JR) and one-sided
//! face fluxes (FiSlot)

void RadiationVet::ScBkClose(const bool inw, const int i, const bool post) {
  ScBkSph &B = *vgd_bks;
  if (!B.add.on) {return;}
  ScBkFoldPost(i % 2, 0, BKS_N, ScBkDepth(i));
  B.cp = true;
  B.cinw = inw, B.ci = i;
  if (!post) {ScBkCloseEnd();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkCloseEnd
//! \brief the rest of the ScBkClose posted last: its messages (while the kernels queued
//! since run), the sums into the cells

void RadiationVet::ScBkCloseEnd() {
  ScBkSph &B = *vgd_bks;
  if (!B.cp) {return;}
  B.cp = false;
  const bool inw = B.cinw;
  const int i = B.ci;
  ScBkFoldEnd();
  if (!B.add.on) {return;}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = (i % 2)*nmb*nc;
  const int ks = indcs.ks, js = indcs.js, f0 = FiSlot(false);
  auto b = B.add.b;
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  auto cs = cln_s;
  auto vf = B.vf;
  auto vk = B.vk;
  const bool own = !B.ve.empty() && B.ve[i] >= 0;   // (by direction: J is whole)
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  const SolveArgs x = MakeArgs();
  auto vol = x.vol, a1 = x.area[0], a2 = x.area[1], a3 = x.area[2];
  const Real un = vgd_lg.dx2*vgd_lg.dx3/B.add.sc;
  par_for("vet_bk_sum", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int kb = k - ks + wb, jb = j - js + wb, c = o + m*nc + ix(kb, jb);
    const Real u2 = un*SQR(x1v(m,i));
    cs(m,CLN_JR,k,j,i) += u2*(x1f(m,i+1) - x1f(m,i))*b(c,BKS_J)/
                          (vol(m,k,j,i)*(own ? 1.0 : vf(vk(i),m,ix(kb, jb))));
    cs(m,f0,k,j,i) -= u2*b(c,BKS_X1)/a1(m,k,j,i);
    cs(m,f0+1,k,j,i) += u2*b(c,BKS_X1+1)/a1(m,k,j,i+1);
    cs(m,f0+2,k,j,i) -= u2*b(c,BKS_X2)/a2(m,k,j,i);
    cs(m,f0+3,k,j,i) += u2*b(c,BKS_X2+1)/a2(m,k,j+1,i);
    cs(m,f0+4,k,j,i) -= u2*b(c,BKS_X3)/a3(m,k,j,i);
    cs(m,f0+5,k,j,i) += u2*b(c,BKS_X3+1)/a3(m,k+1,j,i);
    cs(m,f0+CLN_NFI,k,j,i) += u2*b(c,BKS_S)/vol(m,k,j,i);
  });
  // a bath at a mesh end: its incoming flux over c E_bath in the books' measure, as their
  // outflow through that face (the set's half sum at the centre is not: E = 1 in a
  // uniform bath moved by the radii of centre and face)
  const bool bt = inw && i == indcs.ie && ibc_x1max == VET_IBC_MARSHAK;
  // (several MeshBlocks along x1: the innermost level's own cut)
  const bool c0 = (vgd_nb1 > 1) ? (!vgd_lcl.empty() && vgd_lcl[0] == 0) : (vgd_scut == 0);
  const bool bb = !inw && i == indcs.is && c0 && VetBcEmit() &&
                  ibc_x1min != VET_IBC_REFLECT && VetBathLo() >= 0.0;
  if (bt || bb) {
    auto hin = vgd_hin;
    auto xf = vgd_x1f;
    const int sl = bt ? 4 : 0, xe = bt ? 2 : 1;
    par_for("vet_bk_hin", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if (!(xf(m) & xe)) {return;}   // (the mesh's end only: several MeshBlocks along x1)
      const int c = o + m*nc + ix(k - ks + wb, j - js + wb);
      hin(m,k,j,sl) = un*SQR(x1v(m,i))*b(c,BKS_I)/a1(m,k,j,bt ? i + 1 : i);
    });
  }
}

}  // namespace radvet
