//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file flux_correction_fc.cpp
//! \brief functions to pack/send and recv/unpack fluxes (emfs) for face-centered fields
//! (magnetic fields) at fine/coarse boundaries for the flux correction step.

#include <algorithm>
#include <cstdlib>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals.hpp"

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::PackAndSendFluxFC
//! \brief Pack restricted fluxes of face-centered fields at fine/coarse boundaries
//! into boundary buffers and send to neighbors for flux-correction step. These fluxes
//! (e.g. EMFs) live at cell edges.
//!
//! This routine packs ALL the buffers on ALL the faces simultaneously for ALL the
//! MeshBlocks. Buffer data are then sent (via MPI) or copied directly for periodic or
//! block boundaries.

//! On the cubed sphere this exchange also keeps the magnetic field single-valued on a
//! panel seam: the seam face is stored by both panels and never communicated, so the
//! EMFs on the edges bounding it are averaged between the two panels (with the seam index
//! map and sign changes), at every level.

TaskStatus MeshBoundaryValuesFC::PackAndSendFluxFC(DvceEdgeFld4D<Real> &flx) {
  // create local references for variables in kernel
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;

  auto &cis = pmy_pack->pmesh->mb_indcs.cis;
  auto &cjs = pmy_pack->pmesh->mb_indcs.cjs;
  auto &cks = pmy_pack->pmesh->mb_indcs.cks;

  int my_rank = global_variable::my_rank;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbgid = pmy_pack->pmb->mb_gid;
  auto &mblev = pmy_pack->pmb->mb_lev;
  // CT uses dxedge*E: on a curvilinear grid the restricted EMF is the length-weighted sum
  // sum(L_f E_f), divided by the coarse edge length on the receiving side
  const bool curvi_ = (pmy_pack->pmesh->use_cubed_sphere ||
                       pmy_pack->pmesh->use_spherical_polar);
  auto dxe1_ = pmy_pack->pcoord->dxedge.x1e;
  auto dxe2_ = pmy_pack->pcoord->dxedge.x2e;
  auto dxe3_ = pmy_pack->pcoord->dxedge.x3e;
  auto sbuf = SendBufDv();
  auto rbuf = RecvBufDv();
  auto &one_d = pmy_pack->pmesh->one_d;
  auto &two_d = pmy_pack->pmesh->two_d;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;

  // Outer loop over (# of MeshBlocks)*(# of neighbors)*(3 field components)
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (3*nmb*nnghbr), Kokkos::AUTO);
  BvalsTeamFor("RecvBuff", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int m = (tmember.league_rank())/(3*nnghbr);
    const int n = (tmember.league_rank() - m*(3*nnghbr))/3;
    const int v = (tmember.league_rank() - m*(3*nnghbr) - 3*n);

    // only load buffers when neighbor exists and is at same or coarser level
    if ((nghbr.d_view(m,n).gid >= 0) && (nghbr.d_view(m,n).lev <= mblev.d_view(m))) {
      // if neighbor is at coarser level, use cindices to pack buffer
      // Note indices can be different for each component of flux
      int il, iu, jl, ju, kl, ku, ndat;
      if (nghbr.d_view(m,n).lev < mblev.d_view(m)) {
        il = sbuf[n].iflux_coar[v].bis;
        iu = sbuf[n].iflux_coar[v].bie;
        jl = sbuf[n].iflux_coar[v].bjs;
        ju = sbuf[n].iflux_coar[v].bje;
        kl = sbuf[n].iflux_coar[v].bks;
        ku = sbuf[n].iflux_coar[v].bke;
        ndat = sbuf[n].iflxc_ndat;
      // if neighbor is at same level, use sindices to pack buffer
      } else if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
        il = sbuf[n].iflux_same[v].bis;
        iu = sbuf[n].iflux_same[v].bie;
        jl = sbuf[n].iflux_same[v].bjs;
        ju = sbuf[n].iflux_same[v].bje;
        kl = sbuf[n].iflux_same[v].bks;
        ku = sbuf[n].iflux_same[v].bke;
        ndat = sbuf[n].iflxs_ndat;
      }
      const int ni = iu - il + 1;
      const int nj = ju - jl + 1;
      const int nk = ku - kl + 1;
      const int nji  = nj*ni;
      const int nkj  = nk*nj;
      const int nki  = nk*ni;

      // indices of recv'ing (destination) MB and buffer: MB IDs are stored sequentially
      // in MeshBlockPacks, so array index equals (target_id - first_id)
      int dm = nghbr.d_view(m,n).gid - mbgid.d_view(0);
      int dn = nghbr.d_view(m,n).dest;

      // x1faces (only load x2e and x3e)
      if (n<8) {
        // i-index is fixed for flux correction on x1faces
        const int fi = 2*il - cis;
        Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nkj), [&](const int idx) {
          int k = idx / nj;
          int j = (idx - k * nj) + jl;
          k += kl;
          int fj = 2*j - cjs;
          int fk = 2*k - cks;
          if (v==1) {
            Real rflx;
            // if neighbor is at same level, load x2e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x2e(m,k,j,il);
            // if neighbor is at coarser level, restrict x2e
            } else {
              if (one_d) {
                rflx = flx.x2e(m,0,0,fi);
              } else if (two_d) {
                rflx = curvi_
                     ? (flx.x2e(m,0,fj,fi)*dxe2_(m,0,fj,fi)
                      + flx.x2e(m,0,fj+1,fi)*dxe2_(m,0,fj+1,fi))
                     : 0.5*(flx.x2e(m,0,fj,fi) + flx.x2e(m,0,fj+1,fi));
              } else {
                rflx = curvi_
                     ? (flx.x2e(m,fk,fj,fi)*dxe2_(m,fk,fj,fi)
                      + flx.x2e(m,fk,fj+1,fi)*dxe2_(m,fk,fj+1,fi))
                     : 0.5*(flx.x2e(m,fk,fj,fi) + flx.x2e(m,fk,fj+1,fi));
              }
            }
            // copy directly into recv buffer if MeshBlocks on same rank
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*v + (j-jl + nj*(k-kl))) = rflx;
            // else copy into send buffer for MPI communication below
            } else {
              sbuf[n].flux(m, ndat*v + (j-jl + nj*(k-kl))) = rflx;
            }
          } else if (v==2) {
            Real rflx;
            // if neighbor is at same level, load x3e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x3e(m,k,j,il);
            // if neighbor is at coarser level, restrict x3e
            } else {
              if (one_d) {
                rflx = flx.x3e(m,0,0,fi);
              } else if (two_d) {
                rflx = flx.x3e(m,0,fj,fi);
              } else {
                rflx = curvi_
                     ? (flx.x3e(m,fk,fj,fi)*dxe3_(m,fk,fj,fi)
                      + flx.x3e(m,fk+1,fj,fi)*dxe3_(m,fk+1,fj,fi))
                     : 0.5*(flx.x3e(m,fk,fj,fi) + flx.x3e(m,fk+1,fj,fi));
              }
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*v + (j-jl + nj*(k-kl))) = rflx;
            } else {
              sbuf[n].flux(m, ndat*v + (j-jl + nj*(k-kl))) = rflx;
            }
          }
        });

      // x2faces (only load x1e and x3e)
      } else if (n<16) {
        // j-index is fixed for flux correction on x2faces
        const int j = jl;
        const int fj = 2*jl - cjs;
        // CUBED-SPHERE PANEL SEAM; the along-seam index here is k. See the note above
        // the function for why the EMF value itself needs no basis transform.
        int vout = v;
        int ak = 1, bk = 0;
        Real sgn = 1.0;
        if (use_cs && (nghbr.d_view(m,n).lev == mblev.d_view(m)) &&
            (nghbr.d_view(m,n).panel != mbpanel.d_view(m))) {
          PanelBoundaries pb = GetPanelBoundary(mbpanel.d_view(m),
                                                            nghbr.d_view(m,n).panel);
          // pb.rev_a/rev_b are in the DESTINATION's axes; undo the swap to get the
          // reversal that applies to this block's own k.
          const int rev_k = (pb.swap_ax == 1) ? pb.rev_a : pb.rev_b;
          if (rev_k) {ak = -1; bk = kl + ku;}
          if (v==2) {
            // Across a swap seam this x2 face is a x3 face of the neighbour, so its
            // along-seam EMF is stored as x2e (slot 1), not x3e (slot 2).
            vout = (pb.swap_ax == 1) ? 1 : 2;
            if (rev_k) {sgn = -1.0;}
          }
        }
        Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nki), [&](const int idx) {
          int k = idx / ni;
          int i = (idx - k * ni) + il;
          k += kl;
          int fk = 2*k - cks;
          int fi = 2*i - cis;
          const int kk = ak*k + bk;
          if (v==0) {
            Real rflx;
            // if neighbor is at same level, load x1e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x1e(m,kk,j,i);
            // if neighbor is at coarser level, restrict x1e
            } else {
              if (two_d) {
                rflx = curvi_
                     ? (flx.x1e(m,0,fj,fi)*dxe1_(m,0,fj,fi)
                      + flx.x1e(m,0,fj,fi+1)*dxe1_(m,0,fj,fi+1))
                     : 0.5*(flx.x1e(m,0,fj,fi) + flx.x1e(m,0,fj,fi+1));
              } else {
                rflx = curvi_
                     ? (flx.x1e(m,fk,fj,fi)*dxe1_(m,fk,fj,fi)
                      + flx.x1e(m,fk,fj,fi+1)*dxe1_(m,fk,fj,fi+1))
                     : 0.5*(flx.x1e(m,fk,fj,fi) + flx.x1e(m,fk,fj,fi+1));
              }
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + i-il + ni*(k-kl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + i-il + ni*(k-kl)) = rflx;
            }
          } else if (v==2) {
            Real rflx;
            // if neighbor is at same level, load x3e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = sgn*flx.x3e(m,kk,j,i);
            // if neighbor is at coarser level, restrict x3e
            } else {
              if (two_d) {
                rflx = flx.x3e(m,0,fj,fi);
              } else {
                rflx = curvi_
                     ? (flx.x3e(m,fk,fj,fi)*dxe3_(m,fk,fj,fi)
                      + flx.x3e(m,fk+1,fj,fi)*dxe3_(m,fk+1,fj,fi))
                     : 0.5*(flx.x3e(m,fk,fj,fi) + flx.x3e(m,fk+1,fj,fi));
              }
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + i-il + ni*(k-kl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + i-il + ni*(k-kl)) = rflx;
            }
          }
        });

      // x1x2 edges (only load x3e)
      } else if (n<24) {
        // i/j-index is fixed for flux correction on x1x2 edges
        const int i = il;
        const int j = jl;
        const int fi = 2*il - cis;
        const int fj = 2*jl - cjs;
        // cubed-sphere panel seam (edge along x3, k along the seam): reverse the
        // along-edge index and flip the sign of the along-edge EMF with it, as for
        // x1faces
        int vout = v;
        int ak = 1, bk = 0;
        Real sgn = 1.0;
        if (use_cs && (nghbr.d_view(m,n).panel != mbpanel.d_view(m))) {
          PanelBoundaries pb = GetPanelBoundary(mbpanel.d_view(m),
                                                            nghbr.d_view(m,n).panel);
          const int rev_k = (pb.swap_ax == 1) ? pb.rev_a : pb.rev_b;
          if (rev_k) {ak = -1; bk = kl + ku;}
          if (v==2) {
            vout = (pb.swap_ax == 1) ? 1 : 2;
            if (rev_k) {sgn = -1.0;}
          }
        }
        if (v==2) {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nk),[&](const int idx) {
            int k = idx + kl;
            const int kk = ak*k + bk;
            int fk = 2*kk - cks;
            Real rflx;
            // if neighbor is at same level, load x3e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x3e(m,kk,j,i);
            // if neighbor is at coarser level, restrict x3e
            } else {
              if (two_d) {
                rflx = flx.x3e(m,0,fj,fi);
              } else {
                rflx = curvi_
                     ? (flx.x3e(m,fk,fj,fi)*dxe3_(m,fk,fj,fi)
                      + flx.x3e(m,fk+1,fj,fi)*dxe3_(m,fk+1,fj,fi))
                     : 0.5*(flx.x3e(m,fk,fj,fi) + flx.x3e(m,fk+1,fj,fi));
              }
            }
            rflx *= sgn;
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + (k-kl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + (k-kl)) = rflx;
            }
          });
        }

      // x3faces (only load x1e and x2e)
      } else if (n<32) {
        // k-index is fixed for flux correction on x3faces
        const int k = kl;
        const int fk = 2*kl - cks;
        // CUBED-SPHERE PANEL SEAM. The along-seam index here is j.
        int vout = v;
        int aj = 1, bj = 0;
        Real sgn = 1.0;
        if (use_cs && (nghbr.d_view(m,n).lev == mblev.d_view(m)) &&
            (nghbr.d_view(m,n).panel != mbpanel.d_view(m))) {
          PanelBoundaries pb = GetPanelBoundary(mbpanel.d_view(m),
                                                            nghbr.d_view(m,n).panel);
          const int rev_j = (pb.swap_ax == 1) ? pb.rev_b : pb.rev_a;
          if (rev_j) {aj = -1; bj = jl + ju;}
          if (v==1) {
            // Across a swap seam this x3 face is a x2 face of the neighbour, so its
            // along-seam EMF is stored as x3e (slot 2), not x2e (slot 1).
            vout = (pb.swap_ax == 1) ? 2 : 1;
            if (rev_j) {sgn = -1.0;}
          }
        }
        Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nji), [&](const int idx) {
          int j = idx / ni;
          int i = (idx - j * ni) + il;
          j += jl;
          int fi = 2*i - cis;
          int fj = 2*j - cjs;
          const int jj = aj*j + bj;
          if (v==0) {
            Real rflx;
            // if neighbor is at same level, load x1e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x1e(m,k,jj,i);
            // if neighbor is at coarser level, restrict x1e
            } else {
              rflx = curvi_
                   ? (flx.x1e(m,fk,fj,fi)*dxe1_(m,fk,fj,fi)
                    + flx.x1e(m,fk,fj,fi+1)*dxe1_(m,fk,fj,fi+1))
                   : 0.5*(flx.x1e(m,fk,fj,fi) + flx.x1e(m,fk,fj,fi+1));
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + i-il + ni*(j-jl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + i-il + ni*(j-jl)) = rflx;
            }
          } else if (v==1) {
            Real rflx;
            // if neighbor is at same level, load x2e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = sgn*flx.x2e(m,k,jj,i);
            // if neighbor is at coarser level, restrict x2e
            } else {
              rflx = curvi_
                   ? (flx.x2e(m,fk,fj,fi)*dxe2_(m,fk,fj,fi)
                    + flx.x2e(m,fk,fj+1,fi)*dxe2_(m,fk,fj+1,fi))
                   : 0.5*(flx.x2e(m,fk,fj,fi) + flx.x2e(m,fk,fj+1,fi));
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + i-il + ni*(j-jl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + i-il + ni*(j-jl)) = rflx;
            }
          }
        });

      // x3x1 edges (only load x2e)
      } else if (n<40) {
        const int i = il;
        const int k = kl;
        const int fi = 2*il - cis;
        const int fk = 2*kl - cks;
        // CUBED-SPHERE PANEL SEAM. The twin of the x1x2 branch above: this edge runs
        // along x2, so j is the along-seam index and the x3 seam is the one crossed --
        // the same geometry as the x3face branch below. Exists only when x1 is split.
        int vout = v;
        int aj = 1, bj = 0;
        Real sgn = 1.0;
        if (use_cs && (nghbr.d_view(m,n).panel != mbpanel.d_view(m))) {
          PanelBoundaries pb = GetPanelBoundary(mbpanel.d_view(m),
                                                            nghbr.d_view(m,n).panel);
          const int rev_j = (pb.swap_ax == 1) ? pb.rev_b : pb.rev_a;
          if (rev_j) {aj = -1; bj = jl + ju;}
          if (v==1) {
            vout = (pb.swap_ax == 1) ? 2 : 1;
            if (rev_j) {sgn = -1.0;}
          }
        }
        if (v==1) {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nj),[&](const int idx) {
            int j = idx + jl;
            const int jj = aj*j + bj;
            int fj = 2*jj - cjs;
            Real rflx;
            // if neighbor is at same level, load x2e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x2e(m,k,jj,i);
            // if neighbor is at coarser level, restrict x2e
            } else {
              rflx = curvi_
                   ? (flx.x2e(m,fk,fj,fi)*dxe2_(m,fk,fj,fi)
                    + flx.x2e(m,fk,fj+1,fi)*dxe2_(m,fk,fj+1,fi))
                   : 0.5*(flx.x2e(m,fk,fj,fi) + flx.x2e(m,fk,fj+1,fi));
            }
            rflx *= sgn;
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*vout + (j-jl)) = rflx;
            } else {
              sbuf[n].flux(m, ndat*vout + (j-jl)) = rflx;
            }
          });
        }

      // x2x3 edges (only load x1e)
      } else if (n<48) {
        const int j = jl;
        const int k = kl;
        const int fj = 2*jl - cjs;
        const int fk = 2*kl - cks;
        // CUBED-SPHERE CUBE VERTEX: no fourth block exists diagonally across it, and the
        // bogus pairing would land on a legitimate four-block seam edge of the receiver.
        const bool cs_vtx = use_cs &&
            IsCubeVertexCorner(nghbr.d_view, mbpanel.d_view, m, n);
        if (v==0 && !cs_vtx) {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,ni),[&](const int idx) {
            int i = idx + il;
            int fi = 2*i - cis;
            Real rflx;
            // if neighbor is at same level, load x1e directly
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
              rflx = flx.x1e(m,k,j,i);
            // if neighbor is at coarser level, restrict x1e
            } else {
              rflx = curvi_
                   ? (flx.x1e(m,fk,fj,fi)*dxe1_(m,fk,fj,fi)
                    + flx.x1e(m,fk,fj,fi+1)*dxe1_(m,fk,fj,fi+1))
                   : 0.5*(flx.x1e(m,fk,fj,fi) + flx.x1e(m,fk,fj,fi+1));
            }
            if (nghbr.d_view(m,n).rank == my_rank) {
              rbuf[dn].flux(dm, ndat*v + i-il) = rflx;
            } else {
              sbuf[n].flux(m, ndat*v + i-il) = rflx;
            }
          });
        }
      }
    }  // end if-neighbor-exists block
    tmember.team_barrier();
  });  // end par_for_outer

#if MPI_PARALLEL_ENABLED
  // Send boundary buffer to neighboring MeshBlocks using MPI
  // Sends only occur to neighbors on FACES and EDGES at COARSER or SAME level
  // fence only before the first MPI_Isend: an exchange with no off-rank neighbour
  // (1 rank) has nothing to wait for -- the unpack kernel is on the same stream.
  bool fenced_ = false;
  bool no_errors=true;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >=0) &&
           (nghbr.h_view(m,n).lev <= mblev.h_view(m)) &&
           (n<48) &&
           !(use_cs && n>=40 &&
             IsCubeVertexCorner(nghbr.h_view, mbpanel.h_view, m, n)) ) {
        // index and rank of destination Neighbor
        int dn = nghbr.h_view(m,n).dest;
        int drank = nghbr.h_view(m,n).rank;

        if (drank != my_rank) {
          if (!fenced_) {
            Kokkos::fence();
            fenced_ = true;
          }
          // create tag using local ID and buffer index of *receiving* MeshBlock
          int lid = nghbr.h_view(m,n).gid - pmy_pack->pmesh->gids_eachrank[drank];
          int tag = CreateBvals_MPI_Tag(lid, dn);

          // get ptr to send buffer for fluxes
          int data_size = 3;
          if ( nghbr.h_view(m,n).lev < pmy_pack->pmb->mb_lev.h_view(m) ) {
            data_size *= sendbuf[n].iflxc_ndat;
          } else if ( nghbr.h_view(m,n).lev == pmy_pack->pmb->mb_lev.h_view(m) ) {
            data_size *= sendbuf[n].iflxs_ndat;
          }
          auto send_ptr = Kokkos::subview(sendbuf[n].flux, m, Kokkos::ALL);

          int ierr = MPI_Isend(send_ptr.data(), data_size, MPI_ATHENA_REAL, drank, tag,
                               comm_flux, &(sendbuf[n].flux_req[m]));
          if (ierr != MPI_SUCCESS) {no_errors=false;}
        }
      }
    }
  }
  // Quit if MPI error detected
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in posting sends" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void RecvAndUnpackFluxFC
//! \brief Unpack boundary buffers for flux correction of FC variables. This requires
//! averaging together fluxes from MeshBlocks at the same level, or replacing the fluxes
//! with the average from MeshBlocks at finer levels.

TaskStatus MeshBoundaryValuesFC::RecvAndUnpackFluxFC(DvceEdgeFld4D<Real> &flx) {
  // create local references for variables in kernel
  int nmb = pmy_pack->nmb_thispack;
#if MPI_PARALLEL_ENABLED
  int nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto rbuf = RecvBufDv();
  auto &mblev = pmy_pack->pmb->mb_lev;
  //----- STEP 1: check that recv boundary buffer communications have all completed
  // receives only occur for neighbors on faces and edges at FINER or SAME level

  bool bflag = false;
  bool no_errors=true;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >=0) &&
           (nghbr.h_view(m,n).lev >= mblev.h_view(m)) &&
           (n<48) ) {
        if (nghbr.h_view(m,n).rank != global_variable::my_rank) {
          int test;
          int ierr = MPI_Test(&(recvbuf[n].flux_req[m]), &test, MPI_STATUS_IGNORE);
          if (ierr != MPI_SUCCESS) {no_errors=false;}
          if (!(static_cast<bool>(test))) {
            bflag = true;
          }
        }
      }
    }
  }
  // Quit if MPI error detected
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "MPI error in testing non-blocking receives"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // exit if recv boundary buffer communications have not completed
  if (bflag) {return TaskStatus::incomplete;}
#endif

  //----- STEP 2: buffers have all completed, so unpack and perform appropriate averaging

  // 2D array to store number of fluxes summed into corner buffers
  // both work arrays are members, allocated once; cnr_e1 is zeroed here as
  // its allocation did (bitwise the per-call arrays)
  const int nxm_ = std::max(pmy_pack->pmesh->mb_indcs.nx1, std::max(
                   pmy_pack->pmesh->mb_indcs.nx2, pmy_pack->pmesh->mb_indcs.nx3));
  if (nflx_buf.extent_int(0) != nmb) {
    nflx_buf = DvceArray2D<int>("nflx", nmb, 48);
  }
  if (cnr_e1_buf.extent_int(0) != nmb || cnr_e1_buf.extent_int(2) != nxm_) {
    cnr_e1_buf = DvceArray3D<Real>("cnr_e1", nmb, 12, nxm_);
  }
  DvceArray2D<int> nflx = nflx_buf;
  par_for("init_nflx", DevExeSpace(), 0, (nmb-1), 0, 47,
  KOKKOS_LAMBDA(const int m, const int n) {
    nflx(m,n) = 1;
  });

  // Stash the EMFs of the block corners on the seams and on periodic ends before the sums
  // (x1e, x2e, x3e: four corners each); see AveragePanelCornerEMF.
  DvceArray3D<Real> corner_e1 = cnr_e1_buf;
  const auto &bcs = pmy_pack->pmesh->mesh_bcs;
  const bool pairs = pmy_pack->pmesh->use_cubed_sphere || (pmy_pack->pmesh->multi_d &&
      (bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic ||
       bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic ||
       bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic));
  if (pairs) {
    par_for("cnr_e1_zero", DevExeSpace(), 0, (nmb-1), 0, 11, 0, nxm_-1,
    KOKKOS_LAMBDA(const int m, const int c, const int i) {
      corner_e1(m,c,i) = 0.0;
    });
  }
  if (pairs) {
    SavePanelCornerEMF(flx, corner_e1);
  }

  // Unpack and sum fluxes from the same level
  SumBoundaryFluxes(flx, true, nflx);

  // Zero EMFs at boundary that overlap with finer MeshBlocks (only use fine fluxes there)
  // Then unpack and sum fluxes from finer levels
  if (pmy_pack->pmesh->multilevel) {
    ZeroFluxesAtBoundaryWithFiner(flx, nflx);
    SumBoundaryFluxes(flx, false, nflx);
  }

  // perform appropriate averaging depending on how many fluxes contributed to sums
  AverageBoundaryFluxes(flx, nflx);

  // and then redo the edges at the block corners on seams and periodic ends
  if (pairs) {
    AveragePanelCornerEMF(flx, corner_e1);
  }

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn bool AcrossEnd
//! \brief true where the two sides of a block's face f (0-5) may hold EMFs that differ in
//! their last bits: a seam of the cubed sphere (nb the face's neighbour), elsewhere a
//! periodic end of the mesh

template <typename N, typename P, typename B>
KOKKOS_INLINE_FUNCTION
bool AcrossEnd(const bool cs, const N &nghbr, const P &panel, const B &bcs, const int m,
               const int nb, const int f) {
  return cs ? nghbr(m,nb).panel != panel(m) : bcs(m,f) == BoundaryFlag::periodic;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::SavePanelCornerEMF
//! \brief Stash this block's OWN EMF on each edge at a block corner on a panel seam or a
//! periodic end (slots 0-3 x1e, 4-7 x2e, 8-11 x3e), before SumBoundaryFluxes overwrites
//! it with a sum.  See AveragePanelCornerEMF.

void MeshBoundaryValuesFC::SavePanelCornerEMF(DvceEdgeFld4D<Real> &flx,
                                              DvceArray3D<Real> &save) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmy_pack->nmb_thispack;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mbbcs = pmy_pack->pmb->mb_bcs;
  const bool cs = pmy_pack->pmesh->use_cubed_sphere;
  const bool x1 = pmy_pack->pmesh->nmb_rootx1 > 1 || pmy_pack->pmesh->multilevel ||
      pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic;
  auto e1 = flx.x1e;
  auto sv = save;

  if (pmy_pack->pmesh->three_d) {
  par_for("cs_save_cnr_emf", DevExeSpace(), 0,(nmb-1), 0,3, is,ie,
  KOKKOS_LAMBDA(const int m, const int c, const int i) {
    const int sj = (c & 1) ? 1 : -1;
    const int sk = (c & 2) ? 1 : -1;
    const int nj_id = (sj < 0) ? 8 : 12;
    const int nk_id = (sk < 0) ? 24 : 28;
    // on a seam: a flanking face neighbour is a different panel (both: a CUBE VERTEX)
    if (nghbr.d_view(m,nj_id).gid < 0 || nghbr.d_view(m,nk_id).gid < 0) return;
    if (!AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nj_id, 2 + (c & 1))
        && !AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nk_id,
                      4 + (c >> 1))) return;
    const int jc = (sj < 0) ? js : (je+1);
    const int kc = (sk < 0) ? ks : (ke+1);
    sv(m,c,i-is) = e1(m,kc,jc,i);
  });
  }
  // the edges along the seam where two MeshBlocks meet in x1
  if (!x1) return;
  auto e2 = flx.x2e;
  auto e3 = flx.x3e;
  if (pmy_pack->pmesh->three_d) {
  par_for("cs_save_x1_emf2", DevExeSpace(), 0,(nmb-1), 0,3, js,je,
  KOKKOS_LAMBDA(const int m, const int c, const int j) {
    const int nk_id = (c & 2) ? 28 : 24;
    if (nghbr.d_view(m,(c & 1) ? 4 : 0).gid < 0 || nghbr.d_view(m,nk_id).gid < 0) return;
    sv(m,4+c,j-js) = e2(m,(c & 2) ? ke+1 : ks,j,(c & 1) ? ie+1 : is);
  });
  }
  par_for("cs_save_x1_emf3", DevExeSpace(), 0,(nmb-1), 0,3, ks,ke,
  KOKKOS_LAMBDA(const int m, const int c, const int k) {
    const int nj_id = (c & 2) ? 12 : 8;
    if (nghbr.d_view(m,(c & 1) ? 4 : 0).gid < 0 || nghbr.d_view(m,nj_id).gid < 0) return;
    sv(m,8+c,k-ks) = e3(m,k,(c & 2) ? je+1 : js,(c & 1) ? ie+1 : is);
  });
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::AveragePanelCornerEMF
//! \brief Makes the radial EMF on a cube-vertex edge single-valued by a three-way average
//! of the three panels that meet there (the generic edge exchange pairs the corner with
//! only one diagonal neighbour). Where two MeshBlocks of a panel meet on a seam (in the
//! panel: x1e; in x1: x2e on an x3 seam, x3e on an x2 seam), the two
//! panels' values a, b come twice each: they are added in pairs across the seam,
//! (a + b) + (a + b), the bits of (a + b)/2 of a seam edge inside one MeshBlock (the sum
//! in buffer order, ((a + a) + b) + b, rounds elsewhere, and otherwise on each panel).
//! The same on a periodic end of any other mesh, whose two sides may hold values that
//! differ (a spherical wedge periodic in theta: other edge lengths): without it the last
//! bit of B there depended on where the MeshBlocks meet.

void MeshBoundaryValuesFC::AveragePanelCornerEMF(DvceEdgeFld4D<Real> &flx,
                                                 DvceArray3D<Real> &save) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int ni = ie - is + 1;
  const int nmb = pmy_pack->nmb_thispack;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mblev = pmy_pack->pmb->mb_lev;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mbbcs = pmy_pack->pmb->mb_bcs;
  const bool cs = pmy_pack->pmesh->use_cubed_sphere;
  const bool x1 = pmy_pack->pmesh->nmb_rootx1 > 1 || pmy_pack->pmesh->multilevel ||
      pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic;
  auto rbuf = RecvBufDv();
  auto e1 = flx.x1e;
  auto sv = save;

  if (pmy_pack->pmesh->three_d) {
  par_for("cs_cnr_emf", DevExeSpace(), 0,(nmb-1), 0,3, is,ie,
  KOKKOS_LAMBDA(const int m, const int c, const int i) {
    const int sj = (c & 1) ? 1 : -1;
    const int sk = (c & 2) ? 1 : -1;
    const int nj_id = (sj < 0) ? 8 : 12;
    const int nk_id = (sk < 0) ? 24 : 28;
    if (nghbr.d_view(m,nj_id).gid < 0 || nghbr.d_view(m,nk_id).gid < 0) return;
    const bool sj_ = AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nj_id,
                               2 + (c & 1));
    const bool sk_ = AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nk_id,
                               4 + (c >> 1));
    if (!sj_ && !sk_) return;
    if (mbbcs.d_view(m,2 + (c & 1)) == BoundaryFlag::polar) return;
    if (nghbr.d_view(m,nj_id).lev != mblev.d_view(m)) return;
    if (nghbr.d_view(m,nk_id).lev != mblev.d_view(m)) return;
    const int jc = (sj < 0) ? js : (je+1);
    const int kc = (sk < 0) ? ks : (ke+1);
    // x1e on a x2-face buffer is laid out (i-is) + ni*(k-ks); on a x3-face buffer,
    // (i-is) + ni*(j-js). Component 0 sits at the start of the buffer either way.
    const Real bj = rbuf[nj_id].flux(m, (i-is) + ni*(kc-ks));
    const Real bk = rbuf[nk_id].flux(m, (i-is) + ni*(jc-js));
    if (cs && sj_ && sk_) {
      e1(m,kc,jc,i) = (sv(m,c,i-is) + bj + bk)/3.0;
      return;
    }
    const int nd_id = 40 + 2*c;   // (the diagonal neighbour)
    if (nghbr.d_view(m,nd_id).gid < 0 ||
        nghbr.d_view(m,nd_id).lev != mblev.d_view(m)) return;
    const Real bd = rbuf[nd_id].flux(m, i-is);
    e1(m,kc,jc,i) = 0.25*((sv(m,c,i-is) + (sj_ ? bj : bk)) + ((sj_ ? bk : bj) + bd));
  });
  }
  if (!x1) return;
  auto e2 = flx.x2e;
  auto e3 = flx.x3e;
  const int nj = je - js + 1;
  if (pmy_pack->pmesh->three_d) {
  par_for("cs_x1_emf2", DevExeSpace(), 0,(nmb-1), 0,3, js,je,
  KOKKOS_LAMBDA(const int m, const int c, const int j) {
    const int ni_id = (c & 1) ? 4 : 0, nk_id = (c & 2) ? 28 : 24, nd_id = 32 + 2*c;
    const int lv = mblev.d_view(m);
    if (mbbcs.d_view(m,c & 1) == BoundaryFlag::shear_periodic) return;
    if (nghbr.d_view(m,ni_id).gid < 0 || nghbr.d_view(m,ni_id).lev != lv ||
        nghbr.d_view(m,nk_id).gid < 0 || nghbr.d_view(m,nk_id).lev != lv ||
        nghbr.d_view(m,nd_id).gid < 0 || nghbr.d_view(m,nd_id).lev != lv) return;
    const bool sk = AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nk_id,
                              4 + (c >> 1));
    if (!sk && !AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, ni_id,
                          c & 1)) return;
    const int ic = (c & 1) ? ie+1 : is, kc = (c & 2) ? ke+1 : ks;
    // (component 1 of an x1-face, x3-face, x3x1-edge buffer)
    const Real bi = rbuf[ni_id].flux(m, rbuf[ni_id].iflxs_ndat + (j-js) + nj*(kc-ks));
    const Real bk = rbuf[nk_id].flux(m, rbuf[nk_id].iflxs_ndat + (ic-is) + (ni+1)*(j-js));
    const Real bd = rbuf[nd_id].flux(m, rbuf[nd_id].iflxs_ndat + (j-js));
    e2(m,kc,j,ic) = 0.25*((sv(m,4+c,j-js) + (sk ? bk : bi)) + ((sk ? bi : bk) + bd));
  });
  }
  par_for("cs_x1_emf3", DevExeSpace(), 0,(nmb-1), 0,3, ks,ke,
  KOKKOS_LAMBDA(const int m, const int c, const int k) {
    const int ni_id = (c & 1) ? 4 : 0, nj_id = (c & 2) ? 12 : 8, nd_id = 16 + 2*c;
    const int lv = mblev.d_view(m);
    if (mbbcs.d_view(m,c & 1) == BoundaryFlag::shear_periodic) return;
    if (nghbr.d_view(m,ni_id).gid < 0 || nghbr.d_view(m,ni_id).lev != lv ||
        nghbr.d_view(m,nj_id).gid < 0 || nghbr.d_view(m,nj_id).lev != lv ||
        nghbr.d_view(m,nd_id).gid < 0 || nghbr.d_view(m,nd_id).lev != lv) return;
    const bool sj = AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, nj_id,
                              2 + (c >> 1));
    if (!sj && !AcrossEnd(cs, nghbr.d_view, mbpanel.d_view, mbbcs.d_view, m, ni_id,
                          c & 1)) return;
    const int ic = (c & 1) ? ie+1 : is, jc = (c & 2) ? je+1 : js;
    // (component 2 of an x1-face, x2-face, x1x2-edge buffer)
    const Real bi = rbuf[ni_id].flux(m, 2*rbuf[ni_id].iflxs_ndat + (jc-js)
                                        + (nj+1)*(k-ks));
    const Real bj = rbuf[nj_id].flux(m, 2*rbuf[nj_id].iflxs_ndat + (ic-is)
                                        + (ni+1)*(k-ks));
    const Real bd = rbuf[nd_id].flux(m, 2*rbuf[nd_id].iflxs_ndat + (k-ks));
    e3(m,k,jc,ic) = 0.25*((sv(m,8+c,k-ks) + (sj ? bj : bi)) + ((sj ? bi : bj) + bd));
  });
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void BoundaryValuesFC::SumBoundaryFluxes
//! \brief Sums boundary buffer fluxes from neighboring MeshBlocks at the same level into
//! flux (e.g. EMF) array if input argument 'same_level=true', or sums boundary buffer
//! fluxes from neighboring MeshBlocks at a finer level into flux array otherwise.

void MeshBoundaryValuesFC::SumBoundaryFluxes(DvceEdgeFld4D<Real> &flx,
                                          const bool same_level, DvceArray2D<int> &nflx) {
  // create local references for variables in kernel
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto rbuf = RecvBufDv();
  auto &mblev = pmy_pack->pmb->mb_lev;
  auto &mbbcs = pmy_pack->pmb->mb_bcs;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;
  // A buffer from a FINER neighbour carries the length-weighted sum sum(L_f E_f) that
  // PackAndSendFluxFC restricted (see the note there), so turn it back into an EMF with
  // THIS block's own edge length. Same-level buffers carry an EMF already and are left
  // alone. On a Cartesian grid both are the same thing and nothing changes.
  const bool curvi_ = (pmy_pack->pmesh->use_cubed_sphere ||
                       pmy_pack->pmesh->use_spherical_polar);
  const bool rescale_ = curvi_ && !same_level;
  auto dxe1_ = pmy_pack->pcoord->dxedge.x1e;
  auto dxe2_ = pmy_pack->pcoord->dxedge.x2e;
  auto dxe3_ = pmy_pack->pcoord->dxedge.x3e;

  // Sum recieve buffers into EMFs stored on MeshBlocks
  // Outer loop over (# of MeshBlocks)*(3 field components)
  // and radial chunks of FLX_SUM_CHUNK, one team each. The sums onto one
  // edge element stay in one team, in the buffer order n (bitwise): the loops at a fixed
  // radial index il run in the chunk containing il ; the nflx counts run in
  // chunk 0 only.
  constexpr int FLX_SUM_CHUNK = 16;
  const int nic = (pmy_pack->pmesh->mb_indcs.nx1 + 2*pmy_pack->pmesh->mb_indcs.ng + 1
                   + FLX_SUM_CHUNK - 1)/FLX_SUM_CHUNK;
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (3*nmb*nic), Kokkos::AUTO);
  BvalsTeamFor("RecvBuff", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int m = tmember.league_rank()/(3*nic);
    const int v = (tmember.league_rank()/nic)%3;
    const int ich = tmember.league_rank()%nic;
    const int ic0 = ich*FLX_SUM_CHUNK, ic1 = ic0 + FLX_SUM_CHUNK - 1;
    const bool c0_ = (ich == 0);

    // scalar loop over neighbors (except corners) to prevent race condition in sums
    for (int n=0; n<nnghbr; ++n) {
      // only unpack buffers when neighbor exists AND
      // (neighbor at same level when same_level=true on input) OR
      // (neighbor at finer level when same_level=false on input)
      if (    (nghbr.d_view(m,n).gid >= 0) &&
           (( (same_level) && (nghbr.d_view(m,n).lev == mblev.d_view(m))) ||
            (!(same_level) && (nghbr.d_view(m,n).lev >  mblev.d_view(m)))) ) {
        bool inner_bufs=false, outer_bufs=false;
        if ((n==0)||(n==16)||(n==20)||(n==32)||(n==33)||(n==36)||(n==37)) {
          inner_bufs=true;
        }
        if ((n==4)||(n==18)||(n==22)||(n==34)||(n==35)||(n==38)||(n==39)) {
          outer_bufs=true;
        }

      // only unpack buffers when
      // (both innerx1 AND outerx1 BCs are NOT shear_periodic) OR
      // (only innerx1 BC is shear_periodic AND n!=0,16,20,32,33,36,37) OR
      // (only outerx1 BC is shear_periodic AND n!=4,18,22,34,35,38,39) OR
      // (both innerx1 AND outerx1 BC are shear_periodic AND n!=...)
      if ( ((mbbcs.d_view(m,0)!=BoundaryFlag::shear_periodic) &&
            (mbbcs.d_view(m,1)!=BoundaryFlag::shear_periodic)) ||
           ((mbbcs.d_view(m,0)==BoundaryFlag::shear_periodic) && !(inner_bufs) &&
            (mbbcs.d_view(m,1)!=BoundaryFlag::shear_periodic)) ||
           ((mbbcs.d_view(m,0)!=BoundaryFlag::shear_periodic) &&
            (mbbcs.d_view(m,1)==BoundaryFlag::shear_periodic) && !(outer_bufs)) ||
           ((mbbcs.d_view(m,0)==BoundaryFlag::shear_periodic) && !(inner_bufs) &&
            (mbbcs.d_view(m,1)==BoundaryFlag::shear_periodic) && !(outer_bufs)) ) {
        int il, iu, jl, ju, kl, ku, ndat;
        // if neighbor is at same level, use same indices to unpack buffer
        if (same_level) {
          il = rbuf[n].iflux_same[v].bis;
          iu = rbuf[n].iflux_same[v].bie;
          jl = rbuf[n].iflux_same[v].bjs;
          ju = rbuf[n].iflux_same[v].bje;
          kl = rbuf[n].iflux_same[v].bks;
          ku = rbuf[n].iflux_same[v].bke;
          ndat = rbuf[n].iflxs_ndat;
        // else neighbor is at finer level, use flux_coar indices to unpack buffer
        } else {
          il = rbuf[n].iflux_coar[v].bis;
          iu = rbuf[n].iflux_coar[v].bie;
          jl = rbuf[n].iflux_coar[v].bjs;
          ju = rbuf[n].iflux_coar[v].bje;
          kl = rbuf[n].iflux_coar[v].bks;
          ku = rbuf[n].iflux_coar[v].bke;
          ndat = rbuf[n].iflxc_ndat;
        }
        const int ni = iu - il + 1;
        const int nj = ju - jl + 1;
        const int nk = ku - kl + 1;
        // this team's radial slice [cl, cu] of [il, iu]
        const int cl = (il > ic0) ? il : ic0;
        const int cu = (iu < ic1) ? iu : ic1;
        const int nci = (cu >= cl) ? (cu - cl + 1) : 0;
        const int nji  = nj*nci;
        // the loops at the FIXED radial index il (x1-face neighbours, the
        // x1-x2 and x1-x3 edge neighbours) run in the team whose radial chunk contains
        // il, the same team that sums the x2/x3-face neighbours' edges at i = il; running
        // them in chunk 0 raced with that team on GPUs (two teams += the same edge EMF).
        // The nflx counts stay in chunk 0 (one team per block; they are not edge EMFs).
        const bool own_il = (il >= ic0) && (il <= ic1);
        const int nkj  = own_il ? nk*nj : 0;
        const int nki  = nk*nci;

        // x1faces
        if (n<8) {
          // always use v=0 thread index in sums to avoid race condition
          if (v==0) {
            if (n==0) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,16) += 1; nflx(m,20) += 1; nflx(m,32) += 1; nflx(m,36) += 1;
                });
              }
            }
            if (n==4) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,18) += 1; nflx(m,22) += 1; nflx(m,34) += 1; nflx(m,38) += 1;
                });
              }
            }
          } else {
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nkj),
            [&](const int idx){
              int k = idx / nj;
              int j = (idx - k * nj) + jl;
              k += kl;
              if (v==1) {
                { const Real rf_ = rbuf[n].flux(m,ndat*v + (j-jl + nj*(k-kl)));
                  flx.x2e(m,k,j,il) += rescale_ ? rf_/dxe2_(m,k,j,il) : rf_; }
              } else if (v==2) {
                { const Real rf_ = rbuf[n].flux(m,ndat*v + (j-jl + nj*(k-kl)));
                  flx.x3e(m,k,j,il) += rescale_ ? rf_/dxe3_(m,k,j,il) : rf_; }
              }
            });
          }

        // x2faces
        } else if (n<16) {
          // always use v=0 thread index in sums to avoid race condition
          if (v==0) {
            if (n==8) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,16) += 1; nflx(m,18) += 1; nflx(m,40) += 1; nflx(m,44) += 1;
                });
              }
            }
            if (n==12) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,20) += 1; nflx(m,22) += 1; nflx(m,42) += 1; nflx(m,46) += 1;
                });
              }
            }
          }
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nki),
          [&](const int idx){
            int k = idx/nci;
            int i = (idx - k * nci) + cl;
            k += kl;
            if (v==0) {
              { const Real rf_ = rbuf[n].flux(m,ndat*v + i-il + ni*(k-kl));
                flx.x1e(m,k,jl,i) += rescale_ ? rf_/dxe1_(m,k,jl,i) : rf_; }
            } else if (v==2) {
              { const Real rf_ = rbuf[n].flux(m,ndat*v + i-il + ni*(k-kl));
                flx.x3e(m,k,jl,i) += rescale_ ? rf_/dxe3_(m,k,jl,i) : rf_; }
            }
          });

        // x1x2 edges
        } else if (n<24) {
          // always use v=0 thread index in sums to avoid race condition
          if (v==0) {
            if (c0_) {
              Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                nflx(m,n) += 1;
              });
            }
          } else if (v==2) {
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,own_il ? nk : 0),
                                 [&](const int idx){
              int k = idx + kl;
              { const Real rf_ = rbuf[n].flux(m,ndat*v + (k-kl));
                flx.x3e(m,k,jl,il) += rescale_ ? rf_/dxe3_(m,k,jl,il) : rf_; }
            });
          }

        // x3faces
        } else if (n<32)  {
          // always use v=0 thread index in sums to avoid race condition
          if (v==0) {
            if (n==24) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,32) += 1; nflx(m,34) += 1; nflx(m,40) += 1; nflx(m,42) += 1;
                });
              }
            }
            if (n==28) {
              if (c0_) {
                Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                  nflx(m,36) += 1; nflx(m,38) += 1; nflx(m,44) += 1; nflx(m,46) += 1;
                });
              }
            }
          }
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nji),
          [&](const int idx){
            int j = idx / nci;
            int i = (idx - j * nci) + cl;
            j += jl;
            if (v==0) {
              { const Real rf_ = rbuf[n].flux(m,ndat*v + i-il + ni*(j-jl));
                flx.x1e(m,kl,j,i) += rescale_ ? rf_/dxe1_(m,kl,j,i) : rf_; }
            } else if (v==1) {
              { const Real rf_ = rbuf[n].flux(m,ndat*v + i-il + ni*(j-jl));
                flx.x2e(m,kl,j,i) += rescale_ ? rf_/dxe2_(m,kl,j,i) : rf_; }
            }
          });

        // x3x1 edges
        } else if (n<40) {
          // always use v=0 thread index in sums to avoid race condition
          if (v==0) {
            if (c0_) {
              Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                nflx(m,n) += 1;
              });
            }
          } else if (v==1) {
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,own_il ? nj : 0),
                                 [&](const int idx){
              int j = idx + jl;
              { const Real rf_ = rbuf[n].flux(m,ndat*v + (j-jl));
                flx.x2e(m,kl,j,il) += rescale_ ? rf_/dxe2_(m,kl,j,il) : rf_; }
            });
          }

        // x2x3 edges
        } else if (n<48) {
          // CUBED-SPHERE CUBE VERTEX: nothing was sent here, so neither add nor count it
          if (v==0 && !(use_cs &&
                        IsCubeVertexCorner(nghbr.d_view, mbpanel.d_view, m, n))) {
            if (c0_) {
              Kokkos::single(Kokkos::PerTeam(tmember), [&] () {
                nflx(m,n) += 1;
              });
            }
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nci),
                                 [&](const int idx){
              int i = idx + cl;
              { const Real rf_ = rbuf[n].flux(m,ndat*v + i-il);
                flx.x1e(m,kl,jl,i) += rescale_ ? rf_/dxe1_(m,kl,jl,i) : rf_; }
            });
          }
        }
      }  // end if-neighbor-exists block
      }
      tmember.team_barrier();
    }    // end for loop over n
  });    // end par_for_outer

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::ZeroFluxesAtBoundaryWithFiner
//! \brief Zeroes out fluxes of face-centered variables (e.g. EMFs) at boundaries with
//! MeshBlocks at a finer level, so that boundary buffer fluxes from finer level can be
//! summed (averaged) in place.

void MeshBoundaryValuesFC::ZeroFluxesAtBoundaryWithFiner(DvceEdgeFld4D<Real> &flx,
                                                         DvceArray2D<int> &nflx) {
  // create local references for variables in kernel
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto rbuf = RecvBufDv();
  auto &mblev = pmy_pack->pmb->mb_lev;

  // Outer loop over (# of MeshBlocks)*(# of neighbors)*(3 field components)
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (3*nmb*nnghbr), Kokkos::AUTO);
  BvalsTeamFor("RecvBuff", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int m = (tmember.league_rank())/(3*nnghbr);
    const int n = (tmember.league_rank() - m*(3*nnghbr))/3;
    const int v = (tmember.league_rank() - m*(3*nnghbr) - 3*n);

    // only zero EMFs when neighbor exists and is at finer level
    if ((nghbr.d_view(m,n).gid >= 0) && (nghbr.d_view(m,n).lev > mblev.d_view(m))) {
      int il, iu, jl, ju, kl, ku;
      il = rbuf[n].iflux_coar[v].bis;
      iu = rbuf[n].iflux_coar[v].bie;
      jl = rbuf[n].iflux_coar[v].bjs;
      ju = rbuf[n].iflux_coar[v].bje;
      kl = rbuf[n].iflux_coar[v].bks;
      ku = rbuf[n].iflux_coar[v].bke;
      const int ni = iu - il + 1;
      const int nj = ju - jl + 1;
      const int nk = ku - kl + 1;
      const int nji  = nj*ni;
      const int nkj  = nk*nj;
      const int nki  = nk*ni;

      // x1faces
      if (n<8) {
        // use idle thread index to zero number of fluxes at corners of x1faces
        if (v==0) {
          if (n==0) {
            nflx(m,16) = 0; nflx(m,20) = 0; nflx(m,32) = 0; nflx(m,36) = 0;
          }
          if (n==4) {
            nflx(m,18) = 0; nflx(m,22) = 0; nflx(m,34) = 0; nflx(m,38) = 0;
          }
        // else zero fluxes
        } else {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nkj),[&](const int idx){
            int k = idx / nj;
            int j = (idx - k * nj) + jl;
            k += kl;
            if (v==1) {
              flx.x2e(m,k,j,il) = 0.0;
            } else if (v==2) {
              flx.x3e(m,k,j,il) = 0.0;
            }
          });
        }

      // x2faces
      } else if (n<16) {
        // use idle thread index to zero number of fluxes at corners of x2faces
        if (v==1) {
          if (n==8) {
            nflx(m,16) = 0; nflx(m,18) = 0; nflx(m,40) = 0; nflx(m,44) = 0;
          }
          if (n==12) {
            nflx(m,20) = 0; nflx(m,22) = 0; nflx(m,42) = 0; nflx(m,46) = 0;
          }
        // else zero fluxes
        } else {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nki),[&](const int idx){
            int k = idx/ni;
            int i = (idx - k * ni) + il;
            k += kl;
            if (v==0) {
              flx.x1e(m,k,jl,i) = 0.0;
            } else if (v==2) {
              flx.x3e(m,k,jl,i) = 0.0;
            }
          });
        }

      // x1x2 edges
      } else if (n<24) {
        if (v==2) {
          nflx(m,n) = 0;
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nk),[&](const int idx) {
            int k = idx + kl;
            flx.x3e(m,k,jl,il) = 0.0;
          });
        }

      // x3faces
      } else if (n<32)  {
        // use idle thread index to zero number of fluxes at corners of x2faces
        if (v==2) {
          if (n==24) {
            nflx(m,32) = 0; nflx(m,34) = 0; nflx(m,40) = 0; nflx(m,42) = 0;
          }
          if (n==28) {
            nflx(m,36) = 0; nflx(m,38) = 0; nflx(m,44) = 0; nflx(m,46) = 0;
          }
        // else zero fluxes
        } else {
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nji),[&](const int idx){
            int j = idx / ni;
            int i = (idx - j * ni) + il;
            j += jl;
            if (v==0) {
              flx.x1e(m,kl,j,i) = 0.0;
            } else if (v==1) {
              flx.x2e(m,kl,j,i) = 0.0;
            }
          });
        }

      // x3x1 edges
      } else if (n<40) {
        if (v==1) {
          nflx(m,n) = 0;
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nj),[&](const int idx){
            int j = idx + jl;
              flx.x2e(m,kl,j,il) = 0.0;
          });
        }

      // x2x3 edges
      } else if (n<48) {
        if (v==0) {
          nflx(m,n) = 0;
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,ni),[&](const int idx){
            int i = idx + il;
              flx.x1e(m,kl,jl,i) = 0.0;
          });
        }
      }
    }  // end if-neighbor-exists block
    tmember.team_barrier();
  });  // end par_for_outer

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::AverageBoundaryFluxes
//! \brief Applies appropriate average to summed boundary fluxes, depending on number of
//! elements being averaged together.

void MeshBoundaryValuesFC::AverageBoundaryFluxes(DvceEdgeFld4D<Real> &flx,
                                                 DvceArray2D<int> &nflx) {
  // create local references for variables in kernel
  int nmb = pmy_pack->nmb_thispack;
  int nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto rbuf = RecvBufDv();
  auto &mblev = pmy_pack->pmb->mb_lev;
  auto &mbbcs = pmy_pack->pmb->mb_bcs;
  bool &multi_d = pmy_pack->pmesh->multi_d;
  bool &three_d = pmy_pack->pmesh->three_d;

  // Outer loop over (# of MeshBlocks)*(# of neighbors)*(3 field components)
  Kokkos::TeamPolicy<> policy(DevExeSpace(), (3*nmb*nnghbr), Kokkos::AUTO);
  BvalsTeamFor("RecvBuff", policy, KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int m = (tmember.league_rank())/(3*nnghbr);
    const int n = (tmember.league_rank() - m*(3*nnghbr))/3;
    const int v = (tmember.league_rank() - m*(3*nnghbr) - 3*n);
    // only average when
    // (both innerx1 AND outerx1 BCs are NOT shear_periodic) OR
    // (only innerx1 BC is shear_periodic AND n!=0) OR
    // (only outerx1 BC is shear_periodic AND n!=4) OR
    // (both innerx1 AND outerx1 BC are shear_periodic AND n!=0,4)
    if ( ((mbbcs.d_view(m,0)!=BoundaryFlag::shear_periodic) &&
          (mbbcs.d_view(m,1)!=BoundaryFlag::shear_periodic)) ||
         ((mbbcs.d_view(m,0)==BoundaryFlag::shear_periodic) && (n!=0) &&
          (mbbcs.d_view(m,1)!=BoundaryFlag::shear_periodic)) ||
         ((mbbcs.d_view(m,0)!=BoundaryFlag::shear_periodic) &&
          (mbbcs.d_view(m,1)==BoundaryFlag::shear_periodic) && (n!=4)) ||
         ((mbbcs.d_view(m,0)==BoundaryFlag::shear_periodic) && (n!=0) &&
          (mbbcs.d_view(m,1)==BoundaryFlag::shear_periodic) && (n!=4)) ) {
      int il, iu, jl, ju, kl, ku;
      il = rbuf[n].iflux_same[v].bis;
      iu = rbuf[n].iflux_same[v].bie;
      jl = rbuf[n].iflux_same[v].bjs;
      ju = rbuf[n].iflux_same[v].bje;
      kl = rbuf[n].iflux_same[v].bks;
      ku = rbuf[n].iflux_same[v].bke;

      // x1faces
      if (n==0 || n==4) {
        if (v==1) {
          int nj = ju - jl + 1;
          // same level; divide EMFs on face by 2, excluding edges
          if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            if (three_d) {
              kl += 1; ku -= 1;
            }
            int nk = ku - kl + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk*nj),
            [&](const int idx) {
              int k = idx / nj;
              int j = (idx - k * nj) + jl;
              k += kl;
              flx.x2e(m,k,j,il) *= 0.5;
            });
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            if (three_d) {
              int k = kl + (ku - kl + 1)/2;
              Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nj),
              [&](const int idx) {
                int j = idx + jl;
                flx.x2e(m,k,j,il) *= 0.5;
              });
              tmember.team_barrier();
            }
          }
        } else if (v==2) {
          int nk = ku - kl + 1;
          // same level; divide EMFs on face by 2, excluding edges
          if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            if (multi_d) {
              jl += 1; ju -= 1;
            }
            int nj = ju - jl + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk*nj),
            [&](const int idx) {
              int k = idx / nj;
              int j = (idx - k * nj) + jl;
              k += kl;
              flx.x3e(m,k,j,il) *= 0.5;
            });
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            if (multi_d) {
              int j = jl + (ju - jl + 1)/2;
              Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk),
              [&](const int idx) {
              int k = idx + kl;
                  flx.x3e(m,k,j,il) *= 0.5;
              });
            }
          }
        }

      // x2faces
      } else if (multi_d && (n==8 || n==12)) {
        if (v==0) {
          int ni = iu - il + 1;
          // same level; divide EMFs on face by 2, excluding edges
          if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            if (three_d) {
              kl += 1; ku -= 1;
            }
            int nk = ku - kl + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk*ni),
            [&](const int idx) {
              int k = idx/ni;
              int i = (idx - k * ni) + il;
              k += kl;
              flx.x1e(m,k,jl,i) *= 0.5;
            });
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            if (three_d) {
              int k = kl + (ku - kl + 1)/2;
              Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, ni),
              [&](const int idx) {
                int i = idx + il;
                flx.x1e(m,k,jl,i) *= 0.5;
              });
              tmember.team_barrier();
            }
          }
        } else if (v==2) {
          int nk = ku - kl + 1;
          // same level; divide EMFs on face by 2, excluding edges
          if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            il += 1; iu -= 1;
            int ni = iu - il + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk*ni),
            [&](const int idx) {
              int k = idx/ni;
                int i = (idx - k * ni) + il;
              k += kl;
              flx.x3e(m,k,jl,i) *= 0.5;
            });
            tmember.team_barrier();
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            int i = il + (iu - il + 1)/2;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nk),
            [&](const int idx) {
              int k = idx + kl;
              flx.x3e(m,k,jl,i) *= 0.5;
            });
            tmember.team_barrier();
          }
        }

      // x1x2 edges
      } else if (multi_d && (n==16 || n==18 || n==20 || n==22)) {
        if (v==2) {
          int nk = ku - kl + 1;
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nk),[&](const int idx) {
            int k = idx + kl;
            flx.x3e(m,k,jl,il) /= static_cast<Real>(nflx(m,n));
          });
        }

      // x3faces
      } else if (three_d && (n==24 || n==28))  {
        if (v==0) {
          int ni = iu - il + 1;
          // same level; divide EMFs on face by 2, excluding edges
          if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            jl += 1; ju -= 1;
            int nj = ju - jl + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nj*ni),
            [&](const int idx) {
              int j = idx / ni;
              int i = (idx - j * ni) + il;
              j += jl;
              flx.x1e(m,kl,j,i) *= 0.5;
            });
            tmember.team_barrier();
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            int j = jl + (ju - jl + 1)/2;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,ni),[&](const int idx){
              int i = idx + il;
              flx.x1e(m,kl,j,i) *= 0.5;
            });
            tmember.team_barrier();
          }
        } else if (v==1) {
          int nj = ju - jl + 1;
          // same level; divide EMFs on face by 2, excluding edges
            if (nghbr.d_view(m,n).lev == mblev.d_view(m)) {
            il += 1; iu -= 1;
            int ni = iu - il + 1;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember, nj*ni),
              [&](const int idx) {
                int j = idx / ni;
              int i = (idx - j * ni) + il;
              j += jl;
              flx.x2e(m,kl,j,i) *= 0.5;
            });
            tmember.team_barrier();
          // finer level; divide EMFs that overlap at edges of fine faces by 2
          } else if (nghbr.d_view(m,n).lev >= mblev.d_view(m)) {
            int i = il + (iu - il + 1)/2;
            Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nj),[&](const int idx){
              int j = idx + jl;
              flx.x2e(m,kl,j,i) *= 0.5;
            });
            tmember.team_barrier();
          }
        }

      // x3x1 edges
      } else if (three_d && (n==32 || n==34 || n==36 || n==38)) {
        if (v==1) {
          int nj = ju - jl + 1;
          Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,nj),[&](const int idx) {
            int j = idx + jl;
            flx.x2e(m,kl,j,il) /= static_cast<Real>(nflx(m,n));
          });
        }

    // x2x3 edges
    } else if (three_d && (n==40 || n==42 || n==44 || n==46)) {
      if (v==0) {
        int ni = iu - il + 1;
        Kokkos::parallel_for(Kokkos::TeamThreadRange<>(tmember,ni),[&](const int idx) {
          int i = idx + il;
          flx.x1e(m,kl,jl,i) /= static_cast<Real>(nflx(m,n));
        });
      }
    }
    }
    tmember.team_barrier();
  });    // end par_for_outer

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValuesFC::InitRecvFlux
//! \brief Posts non-blocking receives (with MPI) for boundary communication of fluxes of
//! face-centered variables, which are communicated at FACES and EDGES of MeshBlocks at
//! the SAME or FINER levels. This is different than for fluxes of cell-centered vars.

TaskStatus MeshBoundaryValuesFC::InitFluxRecv(const int nvars) {
#if MPI_PARALLEL_ENABLED
  // the receive buffers are still READ by the previous exchange's unpack
  // kernel (queued on the device stream, not yet run when the host gets here), and a
  // receive posted now lets an early neighbour's NEXT message (GPU-aware MPI writes the
  // device buffer directly) overwrite them first: the ghosts then take some of the next
  // exchange's values. Back-to-back exchanges of one boundary object with no host sync
  // in between (the implicit Krylov / transverse halos) hit this at >= 12 ranks on
  // several nodes (global He giant, Viper 24 ranks: run-to-run differences from the
  // first ic_rad relax pass). Wait for the queued kernels before the first receive is
  // posted; no arithmetic changes (bitwise the old binary whenever it was not raced).
  if (global_variable::nranks > 1) {Kokkos::fence();}
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;

  // Initialize communications of fluxes
  bool no_errors=true;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      // only post receives for neighbors on FACES and EDGES at FINER and SAME levels
      // this is the only thing different from BoundaryValuesCC::InitRecvFlux
      if ( (nghbr.h_view(m,n).gid >=0) &&
           (nghbr.h_view(m,n).lev >= pmy_pack->pmb->mb_lev.h_view(m)) &&
           (n<48) &&
           !(pmy_pack->pmesh->use_cubed_sphere && n>=40 &&
             IsCubeVertexCorner(nghbr.h_view, pmy_pack->pmb->mb_panel.h_view, m, n)) ) {
        // rank of destination buffer
        int drank = nghbr.h_view(m,n).rank;

        // post non-blocking receive if neighboring MeshBlock on a different rank
        if (drank != global_variable::my_rank) {
          // create tag using local ID and buffer index of *receiving* MeshBlock
          int tag = CreateBvals_MPI_Tag(m, n);

          // calculate amount of data to be passed, get pointer to variables
          int data_size = nvars;
          if ( nghbr.h_view(m,n).lev > pmy_pack->pmb->mb_lev.h_view(m) ) {
            data_size *= recvbuf[n].iflxc_ndat;
          } else if ( nghbr.h_view(m,n).lev == pmy_pack->pmb->mb_lev.h_view(m) ) {
            data_size *= recvbuf[n].iflxs_ndat;
          }
          auto recv_ptr = Kokkos::subview(recvbuf[n].flux, m, Kokkos::ALL);

          // Post non-blocking receive for this buffer on this MeshBlock
          int ierr = MPI_Irecv(recv_ptr.data(), data_size, MPI_ATHENA_REAL, drank, tag,
                               comm_flux, &(recvbuf[n].flux_req[m]));
          if (ierr != MPI_SUCCESS) {no_errors=false;}
        }
      }
    }
  }
  // Quit if MPI error detected
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in posting non-blocking receives" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}
