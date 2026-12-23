//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file bvals_tasks.cpp
//! \brief functions included in task lists to post/clear non-blocking MPI calls for
//! Mesh variables. These are generic functions that work for both CC and FC variables.
//!
//! Note: InitFluxRecv functions for flux correction step are specific to CC/FC vars,
//! and are implemented in flux_correct_XX.cpp files respectively. The ClearFluxRecv
//! and ClearFluxSend functions are generic and implemented below.
//!
//! Note2: task list functions for particle communication are all implemented in
//! bvals_part.cpp file.

#include <cstdlib>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals.hpp"

//----------------------------------------------------------------------------------------
//! \fn bool MeshBoundaryValues::RankMsgOn / void RankMsgInit / RankMsgCopy /
//! TaskStatus RankMsgRecv / RankMsgSend / RankMsgTake
//! \brief one message per neighbour rank (see bvals.hpp)

bool MeshBoundaryValues::RankMsgOn() const {
  return global_variable::nranks > 1 && !pmy_pack->pmesh->multilevel && !is_z4c_;
}

void MeshBoundaryValues::RankMsgInit(const int nv) {
  bool same = true;
  for (int n=0; n<56; ++n) {
    same = same && rm_ptr_[0][n] == sendbuf[n].vars.data() &&
           rm_ptr_[1][n] == recvbuf[n].vars.data();
  }
  if (!same) {
    rmsg_.clear();
    for (int n=0; n<56; ++n) {
      rm_ptr_[0][n] = sendbuf[n].vars.data();
      rm_ptr_[1][n] = recvbuf[n].vars.data();
    }
  }
  if (rmsg_.count(nv) > 0) return;
  auto &r = rmsg_[nv];
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;
  for (int side=0; side<2; ++side) {
    // (neighbour rank, the receiver's MeshBlock and buffer) -> the buffer here
    std::map<std::array<int, 3>, std::array<int, 2>> l;
    for (int m=0; m<pmy_pack->nmb_thispack; ++m) {
      for (int n=0; n<pmy_pack->pmb->nnghbr; ++n) {
        if (nghbr.h_view(m,n).gid < 0 ||
            nghbr.h_view(m,n).rank == global_variable::my_rank ||
            (use_cs && IsCubeVertexCorner(nghbr.h_view, mbpanel.h_view, m, n)) ||
            (skip_x2x3_diag && IsX2X3DiagSlot(n))) continue;
        const int q = nghbr.h_view(m,n).rank;
        const int lid = nghbr.h_view(m,n).gid - pmy_pack->pmesh->gids_eachrank[q];
        if (side == 0) {
          l[{q, lid, nghbr.h_view(m,n).dest}] = {m, n};
        } else {
          l[{q, m, n}] = {m, n};
        }
      }
    }
    RankMsgSide &t = r[side];
    std::vector<RankMsgChunk> c;
    for (auto &e : l) {
      const int q = e.first[0], m = e.second[0], n = e.second[1];
      if (t.rank.empty() || t.rank.back() != q) {
        t.rank.push_back(q);
        t.off.push_back(64*static_cast<int>(c.size()));
        t.len.push_back(0);
      }
      MeshBoundaryBuffer &b = (side == 0) ? sendbuf[n] : recvbuf[n];
      const int nd = nv*b.isame_ndat;
      Real *p = Kokkos::subview(b.vars, m, Kokkos::ALL).data();
      for (int o=0; o<nd; o+=64) c.push_back({p + o, std::min(64, nd - o)});
      t.len.back() = 64*static_cast<int>(c.size()) - t.off.back();
    }
    t.ntot = 64*static_cast<int>(c.size());
    t.tab = DvceArray1D<RankMsgChunk>("bv_rankmsg", c.size());
    auto h = Kokkos::create_mirror_view(t.tab);
    for (std::size_t i=0; i<c.size(); ++i) h(i) = c[i];
    Kokkos::deep_copy(t.tab, h);
  }
}

void MeshBoundaryValues::RankMsgCopy(const RankMsgSide &r, Real *msg, const bool gather) {
  if (r.ntot == 0) return;
  auto tab = r.tab;
  Kokkos::parallel_for(gather ? "bv_gather" : "bv_spread",
                       Kokkos::RangePolicy<>(DevExeSpace(), 0, r.ntot),
  KOKKOS_LAMBDA(const int i) {
    const RankMsgChunk &c = tab(i/64);
    const int o = i%64;
    if (o >= c.n) return;
    if (gather) {
      msg[i] = c.p[o];
    } else {
      c.p[o] = msg[i];
    }
  });
}

TaskStatus MeshBoundaryValues::RankMsgRecv(const int nv) {
#if MPI_PARALLEL_ENABLED
  RankMsgInit(nv);
  const RankMsgSide &r = rmsg_[nv][1];
  if (rm_rb_.extent_int(0) < 2*r.ntot) {
    Kokkos::fence();
    rm_rb_ = DvceArray1D<Real>("bv_rankmsg_r", 2*r.ntot);
  }
  rm_half_ = 1 - rm_half_;
  rm_nv_ = nv;
  rm_in_ = false;
  rm_rq_.assign(r.rank.size(), MPI_REQUEST_NULL);
  Real *b = rm_rb_.data() + rm_half_*static_cast<size_t>(rm_rb_.extent_int(0)/2);
  for (std::size_t q=0; q<r.rank.size(); ++q) {
    if (MPI_Irecv(b + r.off[q], r.len[q], MPI_ATHENA_REAL, r.rank[q], 1, comm_vars,
                  &rm_rq_[q]) != MPI_SUCCESS) return TaskStatus::fail;
  }
#endif
  return TaskStatus::complete;
}

TaskStatus MeshBoundaryValues::RankMsgSend(const int nv) {
#if MPI_PARALLEL_ENABLED
  if (nv != rm_nv_) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "a boundary exchange sends " << nv << " variables, its "
              << "receives were posted for " << rm_nv_ << std::endl;
    std::exit(EXIT_FAILURE);
  }
  const RankMsgSide &r = rmsg_[nv][0];
  rm_sq_.assign(r.rank.size(), MPI_REQUEST_NULL);
  if (r.ntot == 0) return TaskStatus::complete;
  if (rm_sb_.extent_int(0) < r.ntot) rm_sb_ = DvceArray1D<Real>("bv_rankmsg_s", r.ntot);
  RankMsgCopy(r, rm_sb_.data(), true);
  Kokkos::fence();
  for (std::size_t q=0; q<r.rank.size(); ++q) {
    if (MPI_Isend(rm_sb_.data() + r.off[q], r.len[q], MPI_ATHENA_REAL, r.rank[q], 1,
                  comm_vars, &rm_sq_[q]) != MPI_SUCCESS) return TaskStatus::fail;
  }
#endif
  return TaskStatus::complete;
}

TaskStatus MeshBoundaryValues::RankMsgTake() {
#if MPI_PARALLEL_ENABLED
  if (rm_in_) return TaskStatus::complete;
  int done = 1;
  MPI_Testall(static_cast<int>(rm_rq_.size()), rm_rq_.data(), &done, MPI_STATUSES_IGNORE);
  if (!done) return TaskStatus::incomplete;
  RankMsgCopy(rmsg_[rm_nv_][1], rm_rb_.data() +
              rm_half_*static_cast<size_t>(rm_rb_.extent_int(0)/2), false);
  rm_in_ = true;
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::InitRecv
//! \brief Posts non-blocking receives (with MPI) for boundary communications of vars.

TaskStatus MeshBoundaryValues::InitRecv(const int nvars, const int vmask) {
  CheckNvar((vmask != 0) ? __builtin_popcount(vmask) : nvars, "InitRecv");
#if MPI_PARALLEL_ENABLED
  if (RankMsgOn()) {
    return RankMsgRecv((vmask != 0) ? __builtin_popcount(vmask) : nvars);
  }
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
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mblev = pmy_pack->pmb->mb_lev;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;
  // skip the DIAGONAL transverse buffers entirely (see bvals.hpp)
  const bool skipd_ = skip_x2x3_diag;
  const bool ml_ = pmy_pack->pmesh->multilevel;

  // Initialize communications of variables
  bool no_errors=true;
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      // CUBED-SPHERE CUBE VERTEX: nothing is sent here, so post no receive for it
      if (nghbr.h_view(m,n).gid >= 0 &&
          !(use_cs && IsCubeVertexCorner(nghbr.h_view, mbpanel.h_view, m, n)) &&
          !(skipd_ && IsX2X3DiagSlot(n))) {
        // rank of destination buffer
        int drank = nghbr.h_view(m,n).rank;

        // post non-blocking receive if neighboring MeshBlock on a different rank
        if (drank != global_variable::my_rank) {
          // create tag using local ID and buffer index of *receiving* MeshBlock
          int tag = CreateBvals_MPI_Tag(m, n);

          // calculate amount of data to be passed, get pointer to variables; with a
          // variable list (vmask != 0): only its chunks, compact at the start
          int data_size = (vmask != 0) ? __builtin_popcount(vmask) : nvars;
          int per_var = 0;
          if ( nghbr.h_view(m,n).lev < pmy_pack->pmb->mb_lev.h_view(m) ) {
            per_var = recvbuf[n].icoar_ndat;
          } else if ( nghbr.h_view(m,n).lev == pmy_pack->pmb->mb_lev.h_view(m) ) {
            if (is_z4c_) {
              per_var = recvbuf[n].isame_z4c_ndat;
            } else {
              per_var = recvbuf[n].isame_ndat;
            }
          } else {
            per_var = recvbuf[n].ifine_ndat;
          }
          data_size *= per_var;
          auto recv_ptr = Kokkos::subview(recvbuf[n].vars, m, Kokkos::ALL);

          // Post non-blocking receive for this buffer on this MeshBlock
          int ierr = MPI_Irecv(recv_ptr.data(), data_size, MPI_ATHENA_REAL, drank,
                               tag, comm_vars, &(recvbuf[n].vars_req[m]));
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

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::ClearRecv
//! \brief Waits for all MPI receives associated with communcation of boundary variables
//! to complete before allowing execution to continue

TaskStatus MeshBoundaryValues::ClearRecv() {
#if MPI_PARALLEL_ENABLED
  if (RankMsgOn()) {
    MPI_Waitall(static_cast<int>(rm_rq_.size()), rm_rq_.data(), MPI_STATUSES_IGNORE);
    return TaskStatus::complete;
  }
  bool no_errors=true;
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mblev = pmy_pack->pmb->mb_lev;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;
  // skip the DIAGONAL transverse buffers entirely (see bvals.hpp)
  const bool skipd_ = skip_x2x3_diag;
  const bool ml_ = pmy_pack->pmesh->multilevel;

  // wait for all non-blocking receives for vars to finish before continuing
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >= 0) &&
           (nghbr.h_view(m,n).rank != global_variable::my_rank) &&
           !(use_cs && IsCubeVertexCorner(nghbr.h_view, mbpanel.h_view, m, n)) &&
           !(skipd_ && IsX2X3DiagSlot(n))) {
        int ierr = MPI_Wait(&(recvbuf[n].vars_req[m]), MPI_STATUS_IGNORE);
        if (ierr != MPI_SUCCESS) {no_errors=false;}
      }
    }
  }
  // Quit if MPI error detected
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in clearing receives" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::ClearSend
//! \brief Waits for all MPI sends associated with communcation of boundary variables
//! to complete before allowing execution to continue

TaskStatus MeshBoundaryValues::ClearSend() {
#if MPI_PARALLEL_ENABLED
  if (RankMsgOn()) {
    MPI_Waitall(static_cast<int>(rm_sq_.size()), rm_sq_.data(), MPI_STATUSES_IGNORE);
    return TaskStatus::complete;
  }
  bool no_errors=true;
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;
  auto &mbpanel = pmy_pack->pmb->mb_panel;
  auto &mblev = pmy_pack->pmb->mb_lev;
  const bool use_cs = pmy_pack->pmesh->use_cubed_sphere;
  // skip the DIAGONAL transverse buffers entirely (see bvals.hpp)
  const bool skipd_ = skip_x2x3_diag;
  const bool ml_ = pmy_pack->pmesh->multilevel;

  // wait for all non-blocking sends for vars to finish before continuing
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >= 0) &&
           (nghbr.h_view(m,n).rank != global_variable::my_rank) &&
           !(use_cs && IsCubeVertexCorner(nghbr.h_view, mbpanel.h_view, m, n)) &&
           !(skipd_ && IsX2X3DiagSlot(n))) {
        int ierr = MPI_Wait(&(sendbuf[n].vars_req[m]), MPI_STATUS_IGNORE);
        if (ierr != MPI_SUCCESS) {no_errors=false;}
      }
    }
  }
  // Quit if MPI error detected
  if (!(no_errors)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
       << std::endl << "MPI error in clearing sends" << std::endl;
    std::exit(EXIT_FAILURE);
  }
#endif
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::ClearFluxRecv
//! \brief Waits for all MPI receives associated with communcation of boundary fluxes
//! to complete before allowing execution to continue

TaskStatus MeshBoundaryValues::ClearFluxRecv() {
  bool no_errors=true;
#if MPI_PARALLEL_ENABLED
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;

  // wait for all non-blocking receives for fluxes to finish before continuing
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >= 0) &&
           (nghbr.h_view(m,n).rank != global_variable::my_rank) &&
           (recvbuf[n].flux_req[m] != MPI_REQUEST_NULL) ) {
        int ierr = MPI_Wait(&(recvbuf[n].flux_req[m]), MPI_STATUS_IGNORE);
        if (ierr != MPI_SUCCESS) {no_errors=false;}
      }
    }
  }
#endif
  if (no_errors) return TaskStatus::complete;

  return TaskStatus::fail;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::ClearFluxSend
//! \brief Waits for all MPI sends associated with communcation of boundary fluxes to
//! complete before allowing execution to continue

TaskStatus MeshBoundaryValues::ClearFluxSend() {
  bool no_errors=true;
#if MPI_PARALLEL_ENABLED
  int &nmb = pmy_pack->nmb_thispack;
  int &nnghbr = pmy_pack->pmb->nnghbr;
  auto &nghbr = pmy_pack->pmb->nghbr;

  // wait for all non-blocking sends for fluxes to finish before continuing
  for (int m=0; m<nmb; ++m) {
    for (int n=0; n<nnghbr; ++n) {
      if ( (nghbr.h_view(m,n).gid >= 0) &&
           (nghbr.h_view(m,n).rank != global_variable::my_rank) &&
           (sendbuf[n].flux_req[m] != MPI_REQUEST_NULL) ) {
        int ierr = MPI_Wait(&(sendbuf[n].flux_req[m]), MPI_STATUS_IGNORE);
        if (ierr != MPI_SUCCESS) {no_errors=false;}
      }
    }
  }
#endif
  if (no_errors) return TaskStatus::complete;

  return TaskStatus::fail;
}
