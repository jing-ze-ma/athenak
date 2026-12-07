//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file bvals.cpp
//! \brief constructors and initializers for both particle and Mesh variable boundary
//! classes.

#include <cstdlib>
#include <iostream>
#include <utility>
#include <string>
#include <algorithm> // max

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/nghbr_index.hpp"
#include "mesh/mesh.hpp"
#include "particles/particles.hpp"
#include "bvals.hpp"
#include "utils/recipe.hpp"

//----------------------------------------------------------------------------------------
// MeshBoundaryValues constructor:

MeshBoundaryValues::MeshBoundaryValues(MeshBlockPack *pp, ParameterInput *pin, bool z4c) :
  pmy_pack(pp),
  is_z4c_(z4c),
  u_in("uin",1,1),
  b_in("bin",1,1),
  i_in("iin",1,1) {
  // allocate vector of status flags and MPI requests (if needed)
  int nnghbr = pmy_pack->pmb->nnghbr;

  // sendbuf and recvbuf are fixed-length [56-element] arrays
  // Initialize some of the data in appropriate elements based on dimensionality of
  // problem (indicated by value of nnghbr)
  for (int n=0; n<nnghbr; ++n) {
#if MPI_PARALLEL_ENABLED
    // allocate vector of MPI requests (if needed)
    int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
    sendbuf[n].vars_req = new MPI_Request[nmb];
    sendbuf[n].flux_req = new MPI_Request[nmb];
    recvbuf[n].vars_req = new MPI_Request[nmb];
    recvbuf[n].flux_req = new MPI_Request[nmb];
    for (int m=0; m<nmb; ++m) {
      sendbuf[n].vars_req[m] = MPI_REQUEST_NULL;
      sendbuf[n].flux_req[m] = MPI_REQUEST_NULL;
      recvbuf[n].vars_req[m] = MPI_REQUEST_NULL;
      recvbuf[n].flux_req[m] = MPI_REQUEST_NULL;
    }
#endif
    // initialize data sizes in each send/recv buffer to zero
    sendbuf[n].isame_ndat = 0;
    sendbuf[n].isame_z4c_ndat = 0;
    sendbuf[n].icoar_ndat = 0;
    sendbuf[n].ifine_ndat = 0;
    sendbuf[n].iflxs_ndat = 0;
    sendbuf[n].iflxc_ndat = 0;
    recvbuf[n].isame_ndat = 0;
    recvbuf[n].isame_z4c_ndat = 0;
    recvbuf[n].icoar_ndat = 0;
    recvbuf[n].ifine_ndat = 0;
    recvbuf[n].iflxs_ndat = 0;
    recvbuf[n].iflxc_ndat = 0;
  }

#if MPI_PARALLEL_ENABLED
  // create unique communicators for variables and fluxes in this BoundaryValues object
  MPI_Comm_dup(MPI_COMM_WORLD, &comm_vars);
  MPI_Comm_dup(MPI_COMM_WORLD, &comm_flux);
#endif
}

//----------------------------------------------------------------------------------------
// MeshBoundaryValues destructor

MeshBoundaryValues::~MeshBoundaryValues() {
#if MPI_PARALLEL_ENABLED
  int nnghbr = pmy_pack->pmb->nnghbr;
  for (int n=0; n<nnghbr; ++n) {
    delete [] sendbuf[n].vars_req;
    delete [] sendbuf[n].flux_req;
    delete [] recvbuf[n].vars_req;
    delete [] recvbuf[n].flux_req;
  }
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::InitializeBuffers
//! \brief initialize each element of send/recv MeshBoundaryBuffers fixed-length arrays
//!
//! NOTE: order of vector elements is crucial and cannot be changed.  It must match
//! order of boundaries in nghbr vector
//! NOTE2: work here cannot be done in MeshBoundaryValues constructor since it calls pure
//! virtual functions that only get instantiated when the derived classes are constructed

void MeshBoundaryValues::CheckNvar(const int nvar, const char *fn) const {
  if (nvar <= nvar_cap) return;   // (no silent overrun of the buffers)
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << fn << ": " << nvar << " variables, the buffers hold " << nvar_cap << std::endl;
  std::exit(EXIT_FAILURE);
}

void MeshBoundaryValues::InitializeBuffers(const int nvar) {
  nvar_cap = nvar;
  // allocate memory for inflow BCs (but only if domain not strictly periodic)
  if (!(pmy_pack->pmesh->strictly_periodic)) {
    Kokkos::realloc(u_in, nvar, 6);
    Kokkos::realloc(b_in, 3, 6);   // always 3 components of face-fields
    Kokkos::realloc(i_in, nvar, 6);
  }

  // set number of subblocks in x2- and x3-dirs
  int nfx = 1, nfy = 1, nfz = 1;
  if (pmy_pack->pmesh->multilevel) {
    nfx = 2;
    if (pmy_pack->pmesh->multi_d) nfy = 2;
    if (pmy_pack->pmesh->three_d) nfz = 2;
  }

  // initialize buffers used for uniform grid and SMR/AMR calculations

  // x1 faces; NeighborIndex = [0,...,7]
  int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  for (int n=-1; n<=1; n+=2) {
    for (int fz=0; fz<nfz; fz++) {
      for (int fy = 0; fy<nfy; fy++) {
        int indx = NeighborIndex(n,0,0,fy,fz);
        InitSendIndices(sendbuf[indx],n, 0, 0, fy, fz);
        InitRecvIndices(recvbuf[indx],n, 0, 0, fy, fz);
        sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
        recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
        indx++;
      }
    }
  }

  // add more buffers in 2D
  if (pmy_pack->pmesh->multi_d) {
    // x2 faces; NeighborIndex = [8,...,15]
    for (int m=-1; m<=1; m+=2) {
      for (int fz=0; fz<nfz; fz++) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,m,0,fx,fz);
          InitSendIndices(sendbuf[indx],0, m, 0, fx, fz);
          InitRecvIndices(recvbuf[indx],0, m, 0, fx, fz);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          indx++;
        }
      }
    }

    // x1x2 edges; NeighborIndex = [16,...,23]
    for (int m=-1; m<=1; m+=2) {
      for (int n=-1; n<=1; n+=2) {
        for (int fz=0; fz<nfz; fz++) {
          int indx = NeighborIndex(n,m,0,fz,0);
          InitSendIndices(sendbuf[indx],n, m, 0, fz, 0);
          InitRecvIndices(recvbuf[indx],n, m, 0, fz, 0);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          indx++;
        }
      }
    }
  }

  // add more buffers in 3D
  if (pmy_pack->pmesh->three_d) {
    // x3 faces; NeighborIndex = [24,...,31]
    for (int l=-1; l<=1; l+=2) {
      for (int fy=0; fy<nfy; fy++) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,0,l,fx,fy);
          InitSendIndices(sendbuf[indx],0, 0, l, fx, fy);
          InitRecvIndices(recvbuf[indx],0, 0, l, fx, fy);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          indx++;
        }
      }
    }

    // x3x1 edges; NeighborIndex = [32,...,39]
    for (int l=-1; l<=1; l+=2) {
      for (int n=-1; n<=1; n+=2) {
        for (int fy=0; fy<nfy; fy++) {
          int indx = NeighborIndex(n,0,l,fy,0);
          InitSendIndices(sendbuf[indx],n, 0, l, fy, 0);
          InitRecvIndices(recvbuf[indx],n, 0, l, fy, 0);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          indx++;
        }
      }
    }

    // x2x3 edges; NeighborIndex = [40,...,47]
    for (int l=-1; l<=1; l+=2) {
      for (int m=-1; m<=1; m+=2) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,m,l,fx,0);
          InitSendIndices(sendbuf[indx],0, m, l, fx, 0);
          InitRecvIndices(recvbuf[indx],0, m, l, fx, 0);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          indx++;
        }
      }
    }

    // corners; NeighborIndex = [48,...,55]
    for (int l=-1; l<=1; l+=2) {
      for (int m=-1; m<=1; m+=2) {
        for (int n=-1; n<=1; n+=2) {
          int indx = NeighborIndex(n,m,l,0,0);
          InitSendIndices(sendbuf[indx],n, m, l, 0, 0);
          InitRecvIndices(recvbuf[indx],n, m, l, 0, 0);
          sendbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
          recvbuf[indx].AllocateBuffers(nmb, nvar, is_z4c_);
        }
      }
    }
  }

  SyncBufferDv();
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::SyncBufferDv
//! \brief copy the index ranges, sizes and buffer (pointer, stride) handles of all 56
//! send and recv buffers into the device images the kernels capture (see MeshBufferDv).

void MeshBoundaryValues::SyncBufferDv() {
  if (!sbuf_dv_.is_allocated()) {
    sbuf_dv_ = DvceArray1D<MeshBufferDv>("sbuf_dv", 56);
    rbuf_dv_ = DvceArray1D<MeshBufferDv>("rbuf_dv", 56);
  }
  auto hs = Kokkos::create_mirror_view(sbuf_dv_);
  auto hr = Kokkos::create_mirror_view(rbuf_dv_);
  for (int side=0; side<2; ++side) {
    MeshBoundaryBuffer *b = (side == 0) ? sendbuf : recvbuf;
    auto &h = (side == 0) ? hs : hr;
    for (int n=0; n<56; ++n) {
      MeshBufferDv d;
      for (int c=0; c<3; ++c) {
        d.isame[c] = b[n].isame[c];
        d.icoar[c] = b[n].icoar[c];
        d.ifine[c] = b[n].ifine[c];
        d.iprol[c] = b[n].iprol[c];
        d.iflux_same[c] = b[n].iflux_same[c];
        d.iflux_coar[c] = b[n].iflux_coar[c];
      }
      d.isame_z4c = b[n].isame_z4c;
      d.isame_ndat = b[n].isame_ndat;
      d.isame_z4c_ndat = b[n].isame_z4c_ndat;
      d.icoar_ndat = b[n].icoar_ndat;
      d.ifine_ndat = b[n].ifine_ndat;
      d.iflxs_ndat = b[n].iflxs_ndat;
      d.iflxc_ndat = b[n].iflxc_ndat;
      d.vars.ptr = b[n].vars.data();
      d.vars.s0 = (b[n].vars.is_allocated()) ? b[n].vars.stride(0) : 0;
      d.flux.ptr = b[n].flux.data();
      d.flux.s0 = (b[n].flux.is_allocated()) ? b[n].flux.stride(0) : 0;
      h(n) = d;
      dv_ptr_[2*side][n] = b[n].vars.data();
      dv_ptr_[2*side+1][n] = b[n].flux.data();
    }
  }
  Kokkos::deep_copy(sbuf_dv_, hs);
  Kokkos::deep_copy(rbuf_dv_, hr);
}

//----------------------------------------------------------------------------------------
//! \fn bool MeshBoundaryValues::BufferDvStale
//! \brief true when the device images are missing or any buffer View has been
//! reallocated since they were built (a host-side pointer compare, no device access).

bool MeshBoundaryValues::BufferDvStale() const {
  if (!sbuf_dv_.is_allocated()) {
    return true;
  }
  for (int n=0; n<56; ++n) {
    if (dv_ptr_[0][n] != sendbuf[n].vars.data() || dv_ptr_[1][n] != sendbuf[n].flux.data()
        || dv_ptr_[2][n] != recvbuf[n].vars.data()
        || dv_ptr_[3][n] != recvbuf[n].flux.data()) {
      return true;
    }
  }
  return false;
}

//----------------------------------------------------------------------------------------
// ParticlesBoundaryValues constructor:

particles::ParticlesBoundaryValues::ParticlesBoundaryValues(
  particles::Particles *pp, ParameterInput *pin) :
    sendlist("sendlist",1),
#if MPI_PARALLEL_ENABLED
    prtcl_rsendbuf("rsend",1),
    prtcl_rrecvbuf("rrecv",1),
    prtcl_isendbuf("isend",1),
    prtcl_irecvbuf("irecv",1),
#endif
    pmy_part(pp) {
#if MPI_PARALLEL_ENABLED
  // Guess that no more than 10% of particles will be communicated to set size of buffer
  int npart = pmy_part->nprtcl_thispack;

  //resize vectors over number of ranks
  nsends_eachrank.resize(global_variable::nranks);

  // create unique communicator for particles
  MPI_Comm_dup(MPI_COMM_WORLD, &mpi_comm_part);
#endif
}

//----------------------------------------------------------------------------------------
// destructor

particles::ParticlesBoundaryValues::~ParticlesBoundaryValues() {
}

//----------------------------------------------------------------------------------------
//! \fn bool CsSeamBlockendExtend
//! \brief layoutbug-1103: <mesh>/cs_seam_blockend = clamp (default, the old halo) |
//! extend.  The along-seam resample of the cubed-sphere halo (bvals_cc.cpp, bvals_fc.cpp)
//! clamps its stencil to the SENDING MeshBlock's active range; at an interior block end on
//! a seam -- only with more than one MeshBlock per panel side -- the ghost is then
//! extrapolated from that block where one block per panel interpolates, i.e. the answer
//! depends on the MeshBlock layout at truncation level.  extend repeats the exchange once,
//! after it has completed, with the stencil allowed into the sender's own along-seam
//! ghosts (same-panel copies), clamped to the PANEL: layout independent to round-off.
//! prod1103 default (USER 11-03): extend on a FRESH start (recipe::NewDefaults) whenever
//! a panel side has more than one MeshBlock and the key is not named; the value is
//! recorded (GetOrAdd) so the run's restarts carry it.  A restart whose input lacks the
//! key keeps clamp (bitwise); an explicit key always wins.  One MeshBlock per panel side:
//! no interior block end, extend is a no-op and the key stays clamp unless named.

bool CsSeamBlockendExtend(MeshBlockPack *ppack, ParameterInput *pin) {
  Mesh *pm = ppack->pmesh;
  if (!pm->use_cubed_sphere) return false;
  const bool split = (pm->mesh_indcs.nx2 > pm->mb_indcs.nx2) ||
                     (pm->mesh_indcs.nx3 > pm->mb_indcs.nx3);
  if (split && !pin->DoesParameterExist("mesh", "cs_seam_blockend")) {
    if (recipe::NewDefaults(pin)) {
      pin->GetOrAddString("mesh", "cs_seam_blockend", "extend");
      recipe::Log("<mesh>/cs_seam_blockend = extend (default: more than one MeshBlock "
                  "per panel side)");
    } else {
      recipe::Log("<mesh>/cs_seam_blockend = clamp (" + std::string(
          recipe::GetMode(pin) == recipe::Mode::none ? "recipe none" :
          "restart input has no key") + ": the old default)");
    }
  }
  const std::string v = pin->GetOrAddString("mesh", "cs_seam_blockend", "clamp");
  if (v != "clamp" && v != "extend") {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<mesh>/cs_seam_blockend = '" << v
              << "' must be clamp or extend" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  return (v == "extend") && split;
}
