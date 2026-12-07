//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file flux_seam_cc.cpp
//! \brief makes the flux of cell-centered variables through a cubed-sphere PANEL SEAM
//! single-valued, so that the seam is exactly conservative.
//!
//! WHY THIS IS NEEDED. A finite-volume update telescopes -- what leaves one cell enters
//! its neighbour, to round-off -- only because both cells multiply the SAME stored flux
//! by the SAME stored area. Inside a panel that is true by construction, and it is true
//! between MeshBlocks of one panel as well, because their ghost zones are COPIES and so
//! reproduce the neighbour's Riemann solve bit for bit. At a panel seam it is false: the
//! ghosts there are INTERPOLATED (see the along-seam resample in bvals_cc.cpp), so the
//! two panels reconstruct slightly different states either side of the one physical face
//! and their fluxes disagree at the order of the halo's interpolation error. The
//! difference is mass, momentum and energy created out of nothing, and it accumulates
//! secularly. Measured before this exchange existed, it was the dominant term in the
//! global mass and energy drift of the rigid-rotation test, and it was worst at the cube
//! vertices. Note this is exactly the role `SendFlux`/`RecvFlux` already play at a
//! fine/coarse boundary -- but that path runs only when `multilevel`, and a uniform
//! cubed-sphere grid is not multilevel, so nothing reconciled a seam.
//!
//! WHAT IS EXCHANGED. Each panel packs the OUTWARD flux through its copy of the shared
//! face, `sgn*flx`, and each replaces its own with the average of the two outward values,
//!     F_out <- 0.5*(F_out - F_out_neighbour).
//! Both sides evaluate the same expression, so afterwards what leaves one panel is
//! exactly minus what leaves the other and the sum over the sphere telescopes to the
//! physical boundaries alone. No ordering or single-owner rule is needed.
//!
//! THE MOMENTUM COMPONENTS NEED THE BASIS TRANSFORM, the scalars do not. Mass and total
//! energy flux densities are true scalars, and so is the radial momentum flux, since rhat
//! is common to both charts. The two TANGENTIAL momentum fluxes are components on the
//! local gnomonic basis, and the two charts carry different tangent bases at the same
//! physical point, so they go through `cubed_sphere::TransformMomentum` -- the same
//! transform the halo applies to the momentum itself.
//!
//! NO ALONG-SEAM RESAMPLE IS NEEDED, unlike the halo. The halo interpolates because a
//! ghost CELL CENTRE of one panel does not sit at a cell centre of the other. The seam
//! FACES do coincide: both charts parameterise the shared cube edge identically, so the
//! faces pair one-to-one and a signed index map is exact. (Verified geometrically by the
//! `CS SEAM FLUX MISMATCH` gate in `pgen/cs_test.cpp`, which pairs faces by physical
//! position and reports a max area mismatch at round-off.)
//!
//! It is safe to share the `flux` buffers, `comm_flux` and `flux_req` with the
//! fine/coarse path in `flux_correct_cc.cpp`, which CAN now be live at the same time
//! (hydro static refinement is supported on the cubed sphere). The two never touch the
//! same slot: a given (MeshBlock, neighbour) is either a cross-panel SAME-LEVEL seam,
//! handled here, or a level boundary, handled there -- and one that lies on a seam is
//! refused at startup by CheckCubedSphereRefinement. The buffers are sized for the
//! larger of the two, and the requests are indexed by the same (m, n), so the neighbour
//! sets keep the requests disjoint too.

#include <cstdlib>
#include <map>
#include <vector>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "bvals.hpp"

//----------------------------------------------------------------------------------------
//! r1mspeed-1102: the (block, buffer) pairs whose neighbour is on ANOTHER panel, as
//! m*nnghbr + n, once per boundary object (the neighbour table of a cubed sphere is
//! static: no adaptive refinement).  The seam-face kernels below launch one team per
//! (pair, variable) over this list instead of over every (block, buffer, variable),
//! most of which returned at once; each team's work is unchanged (bitwise).

namespace {
DvceArray1D<int> CrossPanelPairs(MeshBlockPack *pp, const void *key) {
  static std::map<const void*, DvceArray1D<int>> cache;
  // the Views must go before Kokkos::finalize, not at static destruction
  static const bool hook_ = [] {
    Kokkos::push_finalize_hook([] {cache.clear();});
    return true;
  }();
  (void) hook_;
  auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  const int nmb = pp->nmb_thispack, nnghbr = pp->pmb->nnghbr;
  auto &nghbr = pp->pmb->nghbr;
  auto &mbpanel = pp->pmb->mb_panel;
  std::vector<int> l;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if (nghbr.h_view(m,n).gid >= 0 && nghbr.h_view(m,n).panel != mbpanel.h_view(m)) {
        l.push_back(m*nnghbr + n);
      }
    }
  }
  const int np = static_cast<int>(l.size());
  DvceArray1D<int> d("cs_xpanel_pairs", (np > 0) ? np : 1);
  auto h = Kokkos::create_mirror_view(d);
  for (int q=0; q<np; ++q) {h(q) = l[q];}
  if (np == 0) {h(0) = -1;}
  Kokkos::deep_copy(d, h);
  cache[key] = d;
  return d;
}

//! layoutaudit-1103: the (block, buffer) pairs of a seam_same_panel exchange -- every
//! same-panel, same-level, non-polar neighbour (the kernels keep only the x2/x3 FACE
//! buffers, SeamFaceGeom).  Cached per boundary object like CrossPanelPairs.
DvceArray1D<int> SamePanelFacePairs(MeshBlockPack *pp, const void *key) {
  static std::map<const void*, DvceArray1D<int>> cache;
  static const bool hook_ = [] {
    Kokkos::push_finalize_hook([] {cache.clear();});
    return true;
  }();
  (void) hook_;
  auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  const int nmb = pp->nmb_thispack, nnghbr = pp->pmb->nnghbr;
  auto &nghbr = pp->pmb->nghbr;
  auto &mbpanel = pp->pmb->mb_panel;
  auto &mblev = pp->pmb->mb_lev;
  std::vector<int> l;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      const auto nb = nghbr.h_view(m,n);
      if (nb.gid >= 0 && nb.panel == mbpanel.h_view(m) && nb.lev == mblev.h_view(m) &&
          nb.polar <= 0) {
        l.push_back(m*nnghbr + n);
      }
    }
  }
  const int np = static_cast<int>(l.size());
  DvceArray1D<int> d("cs_spanel_pairs", (np > 0) ? np : 1);
  auto h = Kokkos::create_mirror_view(d);
  for (int q=0; q<np; ++q) {h(q) = l[q];}
  if (np == 0) {h(0) = -1;}
  Kokkos::deep_copy(d, h);
  cache[key] = d;
  return d;
}

//! host: is (m,n) a neighbour this exchange serves?  Cross-panel seams, or (layoutaudit-
//! 1103 seam_same_panel) same-panel same-level non-polar neighbours.
inline bool SeamPairWantedH(MeshBlockPack *pp, const int m, const int n, const bool ssp) {
  const auto nb = pp->pmb->nghbr.h_view(m,n);
  const int myp = pp->pmb->mb_panel.h_view(m);
  if (!ssp) {return nb.panel != myp;}
  return nb.panel == myp && nb.lev == pp->pmb->mb_lev.h_view(m) && nb.polar <= 0;
}
}  // namespace

namespace {
//! Classify a boundary buffer from its own stored index range, rather than from the
//! buffer NUMBER. The numbering is not what it looks like -- x1 faces are 0-7, x2 faces
//! 8-15, then the x1x2 EDGES are 16-23 and the x3 faces do not start until 24 -- so a
//! plain "n < 24 is a face" test silently drops every x3 seam. The index range says it
//! unambiguously: a face buffer is one cell thick along its own normal and spans the full
//! active range along the other two axes.
//!
//! Returns false unless this is an x2 or x3 FACE. Only those can be a seam: x1 is radial
//! and no seam crosses it, and an edge or corner buffer carries no face flux at all.
//! `x2face` says which of the two it is, and `sgn` is the sign that turns the stored flux
//! (always the flux in the +x2 or +x3 direction) into the OUTWARD flux.
KOKKOS_INLINE_FUNCTION
bool SeamFaceGeom(const MeshBufferIndcs &ix, const int is, const int ie,
                  const int js, const int ks, bool &x2face, Real &sgn) {
  // A face buffer spans the FULL active range in x1. Testing only "thin in j XOR thin in
  // k" is not enough: an x1x2 edge buffer is thin in j and full in k, and so looks
  // exactly like an x2 face. That costs nothing while x1 is a single MeshBlock -- the
  // radial direction is bounded by physical boundaries, so those edge buffers have no
  // neighbour -- but it would hand an edge buffer to the face packer the moment x1 is
  // split, with the wrong extents and the wrong flux array.
  if (ix.bis != is || ix.bie != ie) {return false;}
  const bool jthin = (ix.bjs == ix.bje);
  const bool kthin = (ix.bks == ix.bke);
  if (jthin == kthin) {return false;}     // x1 face, or an x2x3 edge
  x2face = jthin;
  sgn = (x2face ? (ix.bjs == js) : (ix.bks == ks)) ? -1.0 : 1.0;
  return true;
}
} // namespace

//----------------------------------------------------------------------------------------
//! rkghalo-1103: vector length of the seam-flux team kernels (SeamFluxSendLocal/MPI,
//! SeamFluxRecv, SeamFluxRecvUpw).  Their inner loop is ThreadVectorRange over the
//! radial index; with the default vector length 1 every thread walked the whole radial
//! column serially while only nk*nj (= 16) threads of a team had work.  32 lanes run the
//! column in parallel (as bvsplit-1031 did for the CC pack, BvCcVl in bvals_cc.cpp).
//! Every element is still written once by the same expression: bitwise.  CUDA only
//! (env BVALS_SEAM_VL, default 32; 1 = the old launch); 1 on other backends.
static int SeamFluxVl() {
  static int v = -1;
  if (v < 0) {
#if defined(KOKKOS_ENABLE_CUDA)
    const char *e = std::getenv("BVALS_SEAM_VL");
    v = (e != nullptr) ? std::atoi(e) : 32;
    if (v < 1) {v = 1;}
#else
    v = 1;
#endif
  }
  return v;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MeshBoundaryValuesCC::InitFluxSeamRecv
//! \brief Post non-blocking receives for the seam flux exchange.

TaskStatus MeshBoundaryValuesCC::InitFluxSeamRecv(const int nvars) {
  CheckNvar(nvars, "InitFluxSeamRecv");
#if MPI_PARALLEL_ENABLED
  // detfence-1020: the receive buffers are still READ by the previous exchange's unpack
  // kernel (queued on the device stream, not yet run when the host gets here), and a
  // receive posted now lets an early neighbour's NEXT message (GPU-aware MPI writes the
  // device buffer directly) overwrite them first: the ghosts then take some of the next
  // exchange's values.  Back-to-back exchanges of one boundary object with no host sync
  // in between (the implicit Krylov / transverse halos) hit this at >= 12 ranks on
  // several nodes (global He giant, Viper 24 ranks: run-to-run differences from the
  // first ic_rad relax pass).  Wait for the queued kernels before the first receive is
  // posted; no arithmetic changes (bitwise the old binary whenever it was not raced).
  if (global_variable::nranks > 1) {Kokkos::fence();}
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  const int is_ = pmy_pack->pmesh->mb_indcs.is;
  const int ie_ = pmy_pack->pmesh->mb_indcs.ie;
  const int js_ = pmy_pack->pmesh->mb_indcs.js;
  const int ks_ = pmy_pack->pmesh->mb_indcs.ks;

  bool no_errors=true;
  bool x2f; Real sg;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ((nghbr.h_view(m,n).gid >= 0) &&
          SeamFaceGeom(recvbuf[n].iflux_same[0], is_, ie_, js_, ks_, x2f, sg) &&
          SeamPairWantedH(pmy_pack, m, n, seam_same_panel)) {
        int drank = nghbr.h_view(m,n).rank;
        if (drank != global_variable::my_rank) {
          // tag uses the local ID and buffer index of the *receiving* MeshBlock
          int tag = CreateBvals_MPI_Tag(m, n);
          int data_size = nvars*(recvbuf[n].iflxs_ndat);
          auto recv_ptr = Kokkos::subview(recvbuf[n].flux, m, Kokkos::ALL);
          int ierr = MPI_Irecv(recv_ptr.data(), data_size, MPI_ATHENA_REAL, drank, tag,
                               comm_flux, &(recvbuf[n].flux_req[m]));
          if (ierr != MPI_SUCCESS) {no_errors=false;}
        }
      }
    }
  }
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in posting non-blocking receives" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MeshBoundaryValuesCC::PackAndSendFluxSeamCC
//! \brief Pack the OUTWARD flux through each panel-seam face and send it to the panel on
//! the other side.
//!
//! The index map across a seam is the same signed permutation the halo uses -- the
//! along-seam index may reverse, and across a "swap" seam the two tangential axes
//! exchange roles, which is absorbed here by transposing the buffer strides so that the
//! receiver's generic unpack lands the data on its own j,k.

TaskStatus MeshBoundaryValuesCC::PackAndSendFluxSeamCC(DvceFaceFld5D<Real> &flx) {
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;
  int nvar = flx.x1f.extent_int(1);
  CheckNvar(nvar, "PackAndSendFluxSeamCC");

  int my_rank = global_variable::my_rank;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbgid = pmy_pack->pmb->mb_gid;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const bool sraw = seam_raw;   // csedge-1019 (bvals.hpp)
  const int sxs_ = seam_xform_stride, sxb_ = seam_xform_b;   // ucthshare-1102
  const bool sxoff_ = seam_xform_off;
  auto &cs_indcs = pmy_pack->pmesh->mb_indcs;
  auto rbuf = RecvBufDv();
  // r1mspeed-1102: only variable sfv_ (see bvals.hpp); averaging modes only
  const int sfm_ = pmy_pack->pmesh->cs_seam_flux;
  const int sfv_ = (seam_flux_var >= 0 && !sraw && sfm_ != 1 && sfm_ != 2)
                   ? seam_flux_var : -1;

  const bool ssp_ = seam_same_panel;   // layoutaudit-1103
  auto xpp_ = ssp_ ? SamePanelFacePairs(pmy_pack, this)
                   : CrossPanelPairs(pmy_pack, this);   // r1mspeed-1102
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (xpp_.extent_int(0)*nvar), Kokkos::AUTO,
                              SeamFluxVl());   // rkghalo-1103
  BvalsTeamFor("SeamFluxSendLocal", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int mn_ = xpp_(tmember.league_rank()/nvar);   // r1mspeed-1102
    if (mn_ < 0) {return;}
    const int m = mn_/nnghbr;
    const int n = mn_ - m*nnghbr;
    const int v = tmember.league_rank() - (tmember.league_rank()/nvar)*nvar;
    if (sfv_ >= 0 && v != sfv_) {return;}

    if (nghbr.d_view(m,n).gid < 0) {return;}
    bool x2face; Real sgn;
    if (!SeamFaceGeom(rbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                      cs_indcs.js, cs_indcs.ks, x2face, sgn)) {
      return;
    }
    const int my_panel = mbpanel.d_view(m);
    const int dst_panel = nghbr.d_view(m,n).panel;
    if ((dst_panel == my_panel) != ssp_) {return;}   // layoutaudit-1103 seam_same_panel
    if (nghbr.d_view(m,n).rank != my_rank) {return;}   // off-rank: second kernel

    const int il = rbuf[n].iflux_same[0].bis;
    const int iu = rbuf[n].iflux_same[0].bie;
    const int jl = rbuf[n].iflux_same[0].bjs;
    const int ju = rbuf[n].iflux_same[0].bje;
    const int kl = rbuf[n].iflux_same[0].bks;
    const int ku = rbuf[n].iflux_same[0].bke;
    const int ni = iu - il + 1;
    const int nj = ju - jl + 1;
    const int nk = ku - kl + 1;
    const int nkj = nk*nj;

    const int dm = nghbr.d_view(m,n).gid - mbgid.d_view(0);
    const int dn = nghbr.d_view(m,n).dest;

    // the seam index map, exactly as in MeshBoundaryValuesCC::PackAndSendCC
    int aj = 1, bj = 0, ak = 1, bk = 0, sj = 1, sk = nj;
    if (!ssp_) {   // layoutaudit-1103: one chart (seam_same_panel) = the identity map
      const PanelBoundaries pb = GetPanelBoundary(my_panel, dst_panel);
      const int rev_a_preswap = (pb.swap_ax == 1) ? pb.rev_b : pb.rev_a;
      const int rev_b_preswap = (pb.swap_ax == 1) ? pb.rev_a : pb.rev_b;
      if (pb.swap_ax == 1) {sj = nk; sk = 1;}
      if (rev_a_preswap) {aj = -1; bj = jl + ju;}
      if (rev_b_preswap) {ak = -1; bk = kl + ku;}
    }

    // Mass and energy fluxes are true scalars, and so is the RADIAL momentum flux since
    // rhat is common to both charts. Only the two tangential momentum fluxes are
    // components on a basis the seam changes.
    // ucthshare-1102: the vector pairs of this record (bvals.hpp seam_xform_*)
    const int vv = (sxs_ > 0) ? (v % sxs_) : v;
    const int vb = v - vv;
    const bool vpair = (vv == IM2) || (vv == IM3);
    const bool bpair = (sxb_ >= 0) && ((vv == sxb_) || (vv == sxb_ + 1));
    const bool xform = !sxoff_ && !ssp_ && (vpair || bpair);
    const int p0 = vb + (bpair ? sxb_ : IM2);
    const bool first_ = bpair ? (vv == sxb_) : (vv == IM2);

    Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nkj), [&](const int idx) {
      int k = idx / nj;
      int j = (idx - k * nj) + jl;
      k += kl;
      const int jj = aj*j + bj;
      const int kk = ak*k + bk;
      // THE SEAM GEOMETRY IS HOISTED OUT OF THE RADIAL LOOP.  x1 is radial and no seam
      // crosses it, so (xi,eta) and every tangent vector built from it are the same for
      // every cell of the i loop; the transform used to recompute all of it per cell.
      // Only the loads and the O(1) raise/lower are left inside, so the result is
      // bitwise what it was.  MEASURED on a 300-cycle dhj MHD run: SeamFluxSendLocal
      // 444 ms -> 79 ms and SeamFluxSendMPI 502 ms -> 78 ms, 6x each.
      cubed_sphere::SeamXform xf;
      if (xform) {
        // (xi,eta) of the FACE CENTRE: the seam-normal coordinate is a cell EDGE.
        const int js_ = cs_indcs.js, ks_ = cs_indcs.ks;
        const Real x2mn = mbsize.d_view(m).x2min, x2mx = mbsize.d_view(m).x2max;
        const Real x3mn = mbsize.d_view(m).x3min, x3mx = mbsize.d_view(m).x3max;
        const Real xi = 0.25*M_PI*(x2face
            ? LeftEdgeX(jj-js_, cs_indcs.nx2, x2mn, x2mx)
            : CellCenterX(jj-js_, cs_indcs.nx2, x2mn, x2mx));
        const Real eta = 0.25*M_PI*(x2face
            ? CellCenterX(kk-ks_, cs_indcs.nx3, x3mn, x3mx)
            : LeftEdgeX(kk-ks_, cs_indcs.nx3, x3mn, x3mx));
        cubed_sphere::SeamXformAt(my_panel, dst_panel, xi, eta, xf);
      }
      Kokkos::parallel_for(Kokkos::ThreadVectorRange(tmember,il,iu+1), [&](const int i) {
        Real val;
        if (!xform) {
          val = x2face ? flx.x2f(m,v,kk,jj,i) : flx.x3f(m,v,kk,jj,i);
        } else {
          const Real f2 = x2face ? flx.x2f(m,p0,kk,jj,i) : flx.x3f(m,p0,kk,jj,i);
          const Real f3 = x2face ? flx.x2f(m,p0+1,kk,jj,i) : flx.x3f(m,p0+1,kk,jj,i);
          Real f2o, f3o;
          cubed_sphere::ApplyMomentumXform(xf, f2, f3, f2o, f3o);
          val = first_ ? f2o : f3o;
        }
        const int index = i-il + ni*(sj*(j-jl) + sk*(k-kl) + nk*nj*v);
        rbuf[dn].flux(dm, index) = sraw ? val : sgn*val;
      });
    });
  });

#if MPI_PARALLEL_ENABLED
  // The off-rank half, as a SEPARATE kernel, so that neither closure carries both buffer
  // arrays. `sendbuf` and `recvbuf` are MeshBoundaryBuffer[56], and each element holds
  // several Views and six index triples, so each array is tens of kilobytes: capturing
  // BOTH pushed this launch's functor over what it can carry and the run died
  // intermittently (10 of 20) with "Memory access fault by GPU node-2 ... Reason:
  // Unknown", only once a panel was split into several MeshBlocks. Capturing either one
  // alone is clean (0 of 20), including the version that keeps writing across blocks --
  // so it is the captured state, not the cross-block write. Same lesson as the gnomonic
  // trig POD: give a kernel only what it uses.
  auto sbuf = SendBufDv();
  BvalsTeamFor("SeamFluxSendMPI", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int mn_ = xpp_(tmember.league_rank()/nvar);   // r1mspeed-1102
    if (mn_ < 0) {return;}
    const int m = mn_/nnghbr;
    const int n = mn_ - m*nnghbr;
    const int v = tmember.league_rank() - (tmember.league_rank()/nvar)*nvar;
    if (sfv_ >= 0 && v != sfv_) {return;}

    if (nghbr.d_view(m,n).gid < 0) {return;}
    bool x2face; Real sgn;
    if (!SeamFaceGeom(sbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                      cs_indcs.js, cs_indcs.ks, x2face, sgn)) {
      return;
    }
    const int my_panel = mbpanel.d_view(m);
    const int dst_panel = nghbr.d_view(m,n).panel;
    if ((dst_panel == my_panel) != ssp_) {return;}   // layoutaudit-1103 seam_same_panel
    if (nghbr.d_view(m,n).rank == my_rank) {return;}   // on-rank: first kernel

    const int il = sbuf[n].iflux_same[0].bis;
    const int iu = sbuf[n].iflux_same[0].bie;
    const int jl = sbuf[n].iflux_same[0].bjs;
    const int ju = sbuf[n].iflux_same[0].bje;
    const int kl = sbuf[n].iflux_same[0].bks;
    const int ku = sbuf[n].iflux_same[0].bke;
    const int ni = iu - il + 1;
    const int nj = ju - jl + 1;
    const int nk = ku - kl + 1;
    const int nkj = nk*nj;


    // the seam index map, exactly as in MeshBoundaryValuesCC::PackAndSendCC
    int aj = 1, bj = 0, ak = 1, bk = 0, sj = 1, sk = nj;
    if (!ssp_) {   // layoutaudit-1103: one chart (seam_same_panel) = the identity map
      const PanelBoundaries pb = GetPanelBoundary(my_panel, dst_panel);
      const int rev_a_preswap = (pb.swap_ax == 1) ? pb.rev_b : pb.rev_a;
      const int rev_b_preswap = (pb.swap_ax == 1) ? pb.rev_a : pb.rev_b;
      if (pb.swap_ax == 1) {sj = nk; sk = 1;}
      if (rev_a_preswap) {aj = -1; bj = jl + ju;}
      if (rev_b_preswap) {ak = -1; bk = kl + ku;}
    }

    // Mass and energy fluxes are true scalars, and so is the RADIAL momentum flux since
    // rhat is common to both charts. Only the two tangential momentum fluxes are
    // components on a basis the seam changes.
    // ucthshare-1102: the vector pairs of this record (bvals.hpp seam_xform_*)
    const int vv = (sxs_ > 0) ? (v % sxs_) : v;
    const int vb = v - vv;
    const bool vpair = (vv == IM2) || (vv == IM3);
    const bool bpair = (sxb_ >= 0) && ((vv == sxb_) || (vv == sxb_ + 1));
    const bool xform = !sxoff_ && !ssp_ && (vpair || bpair);
    const int p0 = vb + (bpair ? sxb_ : IM2);
    const bool first_ = bpair ? (vv == sxb_) : (vv == IM2);

    Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nkj), [&](const int idx) {
      int k = idx / nj;
      int j = (idx - k * nj) + jl;
      k += kl;
      const int jj = aj*j + bj;
      const int kk = ak*k + bk;
      // THE SEAM GEOMETRY IS HOISTED OUT OF THE RADIAL LOOP.  x1 is radial and no seam
      // crosses it, so (xi,eta) and every tangent vector built from it are the same for
      // every cell of the i loop; the transform used to recompute all of it per cell.
      // Only the loads and the O(1) raise/lower are left inside, so the result is
      // bitwise what it was.  MEASURED on a 300-cycle dhj MHD run: SeamFluxSendLocal
      // 444 ms -> 79 ms and SeamFluxSendMPI 502 ms -> 78 ms, 6x each.
      cubed_sphere::SeamXform xf;
      if (xform) {
        // (xi,eta) of the FACE CENTRE: the seam-normal coordinate is a cell EDGE.
        const int js_ = cs_indcs.js, ks_ = cs_indcs.ks;
        const Real x2mn = mbsize.d_view(m).x2min, x2mx = mbsize.d_view(m).x2max;
        const Real x3mn = mbsize.d_view(m).x3min, x3mx = mbsize.d_view(m).x3max;
        const Real xi = 0.25*M_PI*(x2face
            ? LeftEdgeX(jj-js_, cs_indcs.nx2, x2mn, x2mx)
            : CellCenterX(jj-js_, cs_indcs.nx2, x2mn, x2mx));
        const Real eta = 0.25*M_PI*(x2face
            ? CellCenterX(kk-ks_, cs_indcs.nx3, x3mn, x3mx)
            : LeftEdgeX(kk-ks_, cs_indcs.nx3, x3mn, x3mx));
        cubed_sphere::SeamXformAt(my_panel, dst_panel, xi, eta, xf);
      }
      Kokkos::parallel_for(Kokkos::ThreadVectorRange(tmember,il,iu+1), [&](const int i) {
        Real val;
        if (!xform) {
          val = x2face ? flx.x2f(m,v,kk,jj,i) : flx.x3f(m,v,kk,jj,i);
        } else {
          const Real f2 = x2face ? flx.x2f(m,p0,kk,jj,i) : flx.x3f(m,p0,kk,jj,i);
          const Real f3 = x2face ? flx.x2f(m,p0+1,kk,jj,i) : flx.x3f(m,p0+1,kk,jj,i);
          Real f2o, f3o;
          cubed_sphere::ApplyMomentumXform(xf, f2, f3, f2o, f3o);
          val = first_ ? f2o : f3o;
        }
        const int index = i-il + ni*(sj*(j-jl) + sk*(k-kl) + nk*nj*v);
        sbuf[n].flux(m, index) = sraw ? val : sgn*val;
      });
    });
  });

#endif

#if MPI_PARALLEL_ENABLED
  // fence only before the first MPI_Isend: an exchange with no off-rank neighbour
  // (1 rank) has nothing to wait for -- the unpack kernel is on the same stream.
  bool fenced_ = false;
  bool no_errors=true;
  auto &nghbr_h = pmy_pack->pmb->nghbr;
  auto &mbpanel_h = pmy_pack->pmb->mb_panel;
  const int is_h = pmy_pack->pmesh->mb_indcs.is;
  const int ie_h = pmy_pack->pmesh->mb_indcs.ie;
  const int js_h = pmy_pack->pmesh->mb_indcs.js;
  const int ks_h = pmy_pack->pmesh->mb_indcs.ks;
  bool x2f_h; Real sg_h;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ((nghbr_h.h_view(m,n).gid >= 0) &&
          SeamFaceGeom(sendbuf[n].iflux_same[0], is_h, ie_h, js_h, ks_h, x2f_h, sg_h) &&
          SeamPairWantedH(pmy_pack, m, n, seam_same_panel)) {
        int dn = nghbr_h.h_view(m,n).dest;
        int drank = nghbr_h.h_view(m,n).rank;
        if (drank != my_rank) {
          if (!fenced_) {
            Kokkos::fence();
            fenced_ = true;
          }
          int lid = nghbr_h.h_view(m,n).gid - pmy_pack->pmesh->gids_eachrank[drank];
          int tag = CreateBvals_MPI_Tag(lid, dn);
          int data_size = nvar*(sendbuf[n].iflxs_ndat);
          auto send_ptr = Kokkos::subview(sendbuf[n].flux, m, Kokkos::ALL);
          int ierr = MPI_Isend(send_ptr.data(), data_size, MPI_ATHENA_REAL, drank, tag,
                               comm_flux, &(sendbuf[n].flux_req[m]));
          if (ierr != MPI_SUCCESS) {no_errors=false;}
        }
      }
    }
  }
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in posting sends" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MeshBoundaryValuesCC::RecvAndUnpackFluxSeamCC
//! \brief Replace the flux on each seam face by the average of the two panels' OUTWARD
//! values, so that what leaves one panel is exactly minus what enters the other.
//!
//! Each side computes F_out <- 0.5*(F_out - F_out_neighbour) from its own stored flux and
//! the buffer, so the two results are exact negatives of each other by construction and
//! no side has to own the face.

TaskStatus MeshBoundaryValuesCC::RecvAndUnpackFluxSeamCC(DvceFaceFld5D<Real> &flx) {
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto rbuf = RecvBufDv();
  auto &cs_indcs = pmy_pack->pmesh->mb_indcs;

#if MPI_PARALLEL_ENABLED
  bool bflag = false;
  bool no_errors=true;
  bool x2f_h; Real sg_h;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ((nghbr.h_view(m,n).gid >= 0) &&
          SeamFaceGeom(recvbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                       cs_indcs.js, cs_indcs.ks, x2f_h, sg_h) &&
          SeamPairWantedH(pmy_pack, m, n, seam_same_panel) &&
          (nghbr.h_view(m,n).rank != global_variable::my_rank)) {
        int test;
        int ierr = MPI_Test(&(recvbuf[n].flux_req[m]), &test, MPI_STATUS_IGNORE);
        if (ierr != MPI_SUCCESS) {no_errors=false;}
        if (!(static_cast<bool>(test))) {bflag = true;}
      }
    }
  }
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "MPI error in testing non-blocking receives" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (bflag) {return TaskStatus::incomplete;}
#endif

  int nvar = flx.x1f.extent_int(1);
  CheckNvar(nvar, "RecvAndUnpackFluxSeamCC");
  const int sfmode = seam_raw ? -1 : pmy_pack->pmesh->cs_seam_flux;
  if (sfmode == -1) {
    // csedge-1019 seam_raw: every variable of the face takes the NEIGHBOUR's value (the
    // pack already re-expressed the tangential pair IM2/IM3 on this panel's basis)
    // ucthshare-1102: one team per (MeshBlock, buffer, variable) over the flattened
    // (k, j, i) range -- a pure copy, so the mapping cannot change a value; the old
    // (MeshBlock, buffer) teams looped every variable serially per thread (profiled at
    // 2.9 ms per call with the 54-variable MHD UCT seam record on an H200)
    const bool ssp_ = seam_same_panel;   // layoutaudit-1103
    auto xpp_ = ssp_ ? SamePanelFacePairs(pmy_pack, this)
                     : CrossPanelPairs(pmy_pack, this);   // r1mspeed-1102
    Kokkos::TeamPolicy<> pol_r(DevExeSpace(), (xpp_.extent_int(0)*nvar), Kokkos::AUTO);
    BvalsTeamFor("SeamStateRecvRaw", pol_r, KOKKOS_LAMBDA(TeamMember_t tmember) {
      const int mn_ = xpp_(tmember.league_rank()/nvar);   // r1mspeed-1102
      if (mn_ < 0) {return;}
      const int m = mn_/nnghbr;
      const int n = mn_ - m*nnghbr;
      const int v = tmember.league_rank() - (tmember.league_rank()/nvar)*nvar;
      if (nghbr.d_view(m,n).gid < 0) {return;}
      bool x2face; Real sgn;
      if (!SeamFaceGeom(rbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                        cs_indcs.js, cs_indcs.ks, x2face, sgn)) {
        return;
      }
      if ((nghbr.d_view(m,n).panel == mbpanel.d_view(m)) != ssp_) {return;}
      const int il = rbuf[n].iflux_same[0].bis;
      const int iu = rbuf[n].iflux_same[0].bie;
      const int jl = rbuf[n].iflux_same[0].bjs;
      const int ju = rbuf[n].iflux_same[0].bje;
      const int kl = rbuf[n].iflux_same[0].bks;
      const int ku = rbuf[n].iflux_same[0].bke;
      const int ni = iu - il + 1;
      const int nj = ju - jl + 1;
      const int nk = ku - kl + 1;
      const int nvs = ni*nj*nk;
      Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nvs), [&](const int idx) {
        const int k = idx/(ni*nj);
        const int j = (idx - k*ni*nj)/ni;
        const int i = idx - k*ni*nj - j*ni;
        const Real recv = rbuf[n].flux(m, idx + nvs*v);
        if (x2face) {
          flx.x2f(m,v,k+kl,j+jl,i+il) = recv;
        } else {
          flx.x3f(m,v,k+kl,j+jl,i+il) = recv;
        }
      });
    });
    return TaskStatus::complete;
  }
  if (sfmode == 1 || sfmode == 2) {
    // <mesh>/cs_seam_flux = upwind (1) or positive_donor (2, the 09-26 default; since
    // csedge-1019 the default is average, see mesh.cpp).  One team per
    // (MeshBlock, buffer): the choice is made ONCE per face from the MASS flux of both
    // sides and applied to every variable (deciding per variable would mix fluxes from
    // two different Riemann solves in one face, and would race on IDN).  a = this side's
    // OUTWARD mass flux, b = the neighbour's.  The neighbour decides with (a, b) swapped,
    // which gives it weight 1 - wa on its own flux: both sides write the same value, so
    // the update stays exactly conservative.
    Kokkos::TeamPolicy<> pol_u(DevExeSpace(), (nmb*nnghbr), Kokkos::AUTO,
                               SeamFluxVl());   // rkghalo-1103
    BvalsTeamFor("SeamFluxRecvUpw", pol_u, KOKKOS_LAMBDA(TeamMember_t tmember) {
      const int m = (tmember.league_rank())/nnghbr;
      const int n = (tmember.league_rank() - m*nnghbr);
      if (nghbr.d_view(m,n).gid < 0) {return;}
      bool x2face; Real sgn;
      if (!SeamFaceGeom(rbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                        cs_indcs.js, cs_indcs.ks, x2face, sgn)) {
        return;
      }
      if (nghbr.d_view(m,n).panel == mbpanel.d_view(m)) {return;}
      const int il = rbuf[n].iflux_same[0].bis;
      const int iu = rbuf[n].iflux_same[0].bie;
      const int jl = rbuf[n].iflux_same[0].bjs;
      const int ju = rbuf[n].iflux_same[0].bje;
      const int kl = rbuf[n].iflux_same[0].bks;
      const int ku = rbuf[n].iflux_same[0].bke;
      const int ni = iu - il + 1;
      const int nj = ju - jl + 1;
      const int nk = ku - kl + 1;
      const int nkj = nk*nj;
      Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nkj), [&](const int idx) {
        int k = idx / nj;
        int j = (idx - k * nj) + jl;
        k += kl;
        Kokkos::parallel_for(Kokkos::ThreadVectorRange(tmember,il,iu+1),
                             [&](const int i) {
          const int i0 = i-il + ni*((j-jl) + nj*(k-kl));
          const int nvs = ni*nj*nk;          // buffer stride of one variable
          const Real a = sgn*(x2face ? flx.x2f(m,IDN,k,j,i) : flx.x3f(m,IDN,k,j,i));
          const Real b = rbuf[n].flux(m, i0 + nvs*IDN);
          // weight of THIS side's flux
          Real wa = 0.5;
          if (a > 0.0 && b < 0.0) {
            wa = 1.0;                        // both: mass leaves this side -> donor = us
          } else if (a < 0.0 && b > 0.0) {
            wa = 0.0;                        // both: mass enters -> donor = neighbour
          } else if (sfmode == 2) {
            // positive: the zero-flux edges of the two cases above, and the case the
            // mean gets wrong -- BOTH claim inflow, so the mean drains the side whose
            // own solve says it gains.  The convex weights below make the mass flux
            // exactly zero and keep a convex mix of the momentum (pressure) and energy
            // fluxes.
            if (a > 0.0 && b == 0.0) {
              wa = 1.0;
            } else if (a == 0.0 && b > 0.0) {
              wa = 0.0;
            } else if (a < 0.0 && b < 0.0) {
              wa = b/(a + b);
            }
          }
          for (int v=0; v<nvar; ++v) {
            const Real recv = rbuf[n].flux(m, i0 + nvs*v);
            if (x2face) {
              flx.x2f(m,v,k,j,i) = wa*flx.x2f(m,v,k,j,i) - (1.0 - wa)*sgn*recv;
            } else {
              flx.x3f(m,v,k,j,i) = wa*flx.x3f(m,v,k,j,i) - (1.0 - wa)*sgn*recv;
            }
          }
        });
      });
    });
    return TaskStatus::complete;
  }
  // r1mspeed-1102: only variable sfv_ (see bvals.hpp; this is an averaging mode)
  const int sfv_ = seam_flux_var;
  auto xpp_ = CrossPanelPairs(pmy_pack, this);   // r1mspeed-1102
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (xpp_.extent_int(0)*nvar), Kokkos::AUTO,
                              SeamFluxVl());   // rkghalo-1103
  BvalsTeamFor("SeamFluxRecv", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int mn_ = xpp_(tmember.league_rank()/nvar);   // r1mspeed-1102
    if (mn_ < 0) {return;}
    const int m = mn_/nnghbr;
    const int n = mn_ - m*nnghbr;
    const int v = tmember.league_rank() - (tmember.league_rank()/nvar)*nvar;
    if (sfv_ >= 0 && v != sfv_) {return;}

    if (nghbr.d_view(m,n).gid < 0) {return;}
    bool x2face; Real sgn;
    if (!SeamFaceGeom(rbuf[n].iflux_same[0], cs_indcs.is, cs_indcs.ie,
                      cs_indcs.js, cs_indcs.ks, x2face, sgn)) {
      return;
    }
    if (nghbr.d_view(m,n).panel == mbpanel.d_view(m)) {return;}

    const int il = rbuf[n].iflux_same[0].bis;
    const int iu = rbuf[n].iflux_same[0].bie;
    const int jl = rbuf[n].iflux_same[0].bjs;
    const int ju = rbuf[n].iflux_same[0].bje;
    const int kl = rbuf[n].iflux_same[0].bks;
    const int ku = rbuf[n].iflux_same[0].bke;
    const int ni = iu - il + 1;
    const int nj = ju - jl + 1;
    const int nk = ku - kl + 1;
    const int nkj = nk*nj;

    Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nkj), [&](const int idx) {
      int k = idx / nj;
      int j = (idx - k * nj) + jl;
      k += kl;
      Kokkos::parallel_for(Kokkos::ThreadVectorRange(tmember,il,iu+1), [&](const int i) {
        const int index = i-il + ni*((j-jl) + nj*(k-kl) + nk*nj*v);
        // rbuf holds the neighbour's OUTWARD flux; ours is sgn*flx. Averaging the two
        // outward values and writing back gives 0.5*flx - 0.5*sgn*recv.
        const Real recv = rbuf[n].flux(m, index);
        if (x2face) {
          flx.x2f(m,v,k,j,i) = 0.5*flx.x2f(m,v,k,j,i) - 0.5*sgn*recv;
        } else {
          flx.x3f(m,v,k,j,i) = 0.5*flx.x3f(m,v,k,j,i) - 0.5*sgn*recv;
        }
      });
    });
  });
  return TaskStatus::complete;
}

