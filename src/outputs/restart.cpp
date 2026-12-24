//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file restart.cpp
//! \brief writes restart files

#include <sys/stat.h>  // mkdir

#include <algorithm>
#include <array>
#include <chrono>  // NOLINT(build/c++11)
#include <condition_variable>  // NOLINT(build/c++11)
#include <cstdint>
#include <cstdio>      // fwrite(), fclose(), fopen(), fnprintf(), snprintf()
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>  // NOLINT(build/c++11)
#include <sstream>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <type_traits>
#include <utility> // make_pair
#include <vector>

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "geodesic-grid/geodesic_grid.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_am.hpp"
#include "mhd/mhd.hpp"
#include "coordinates/adm.hpp"
#include "z4c/compact_object_tracker.hpp"
#include "z4c/z4c.hpp"
#include "radiation/radiation.hpp"
#include "rad_vet/rad_vet.hpp"
#include "srcterms/turb_driver.hpp"
#include "pgen/pgen.hpp"
#include "utils/two_stream_warm_rst.hpp"
#include "utils/two_stream_ck_rst.hpp"
#include "utils/deep_copy_across.hpp"

using deep_copy_across::DeepCopyAcross;
//#include "outputs.hpp"

namespace {
// rad_vet ray_fvc tile exit planes on host between LoadOutputData and WriteOutputFile
// (file-local, not a BaseTypeOutput member: outputs.hpp reaches every TU via mesh.hpp)
HostArray5D<Real> outarray_fvc;

// the cells of a channel's box (0: hi < lo)
IOWrapperSizeT BoxCells(const radvet::RstBox &b) {
  if (b.hi[0] < b.lo[0]) return 0;
  return static_cast<IOWrapperSizeT>(b.hi[0] - b.lo[0] + 1)*(b.hi[1] - b.lo[1] + 1)*
         (b.hi[2] - b.lo[2] + 1);
}

// the Reals its box takes in the record at nb bytes per value, padded
IOWrapperSizeT BoxReals(const radvet::RstBox &b, const int nb) {
  return (BoxCells(b)*nb + sizeof(Real) - 1)/sizeof(Real);
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<radvet::RstBox> Time2Boxes
//! \brief the boxes of the nt2 sdirk2 slope channels over every MeshBlock (of all ranks:
//! one shared file), from a host scan for the cells other than +0 and for those other
//! than -1; the smaller box wins. a: the buffer of one MeshBlock, holding every channel
//! of the only one, else filled here window by window

std::vector<radvet::RstBox> Time2Boxes(Mesh *pm, const HostArray5D<Real> &a,
                                       const int nt2, const bool all_ranks) {
  constexpr std::uint64_t fill[2] = {0, 0xBFF0000000000000};   // (the bits of +0, -1)
  const int nw = a.extent_int(1), n3 = a.extent_int(2), n2 = a.extent_int(3);
  const int n1 = a.extent_int(4);
  const bool streamed = a.extent_int(0) < pm->nmb_thisrank || nw < nt2;
  std::vector<int> ext(12*nt2);   // (channel, fill): lo, -hi
  for (int q = 0; q < 12*nt2; ++q) ext[q] = (q % 6 < 3) ? (1 << 30) : 1;
  for (int m = 0; m < pm->nmb_thisrank; ++m) {
    for (int w0 = 0; w0 < nt2; w0 += nw) {
      if (streamed) {
        DvceArray5D<Real> t(a.data(), 1, nw, n3, n2, n1);
        Kokkos::deep_copy(DevExeSpace(), t, 0.0);
        pm->pmb_pack->pradvet->Time2RstPack(t, 1, m, w0);
        Kokkos::fence();
      }
      const std::uint64_t *u = reinterpret_cast<const std::uint64_t *>(a.data());
      Kokkos::parallel_for("rst_t2box", Kokkos::MDRangePolicy<
          Kokkos::DefaultHostExecutionSpace, Kokkos::Rank<3>>({0, 0, 0},
          {std::min(nw, nt2 - w0), n3, n2}),
      [&](const int c, const int k, const int j) {
        const std::uint64_t *r = u + ((static_cast<IOWrapperSizeT>(c)*n3 + k)*n2 + j)*n1;
        for (int f = 0; f < 2; ++f) {
          int il = 0, iu = n1 - 1;
          while (il <= iu && r[il] == fill[f]) ++il;
          while (iu >= il && r[iu] == fill[f]) --iu;
          if (il > iu) continue;
          const int e[6] = {k, j, il, -k, -j, -iu};
          for (int q = 0; q < 6; ++q) {
            Kokkos::atomic_min(&ext[12*(w0 + c) + 6*f + q], e[q]);
          }
        }
      });
    }
  }
#if MPI_PARALLEL_ENABLED
  if (all_ranks) {
    MPI_Allreduce(MPI_IN_PLACE, ext.data(), 12*nt2, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  }
#endif
  std::vector<radvet::RstBox> box;
  for (int c = 0; c < nt2; ++c) {
    const int *q = &ext[12*c], *p = q + 6;
    const radvet::RstBox b0{fill[0], {q[0], q[1], q[2]}, {-q[3], -q[4], -q[5]} };
    const radvet::RstBox b1{fill[1], {p[0], p[1], p[2]}, {-p[3], -p[4], -p[5]} };
    box.push_back((BoxCells(b1) < BoxCells(b0)) ? b1 : b0);
  }
  return box;
}
}  // namespace

//----------------------------------------------------------------------------------------
// constructor: also calls BaseTypeOutput base class constructor

RestartOutput::RestartOutput(ParameterInput *pin, Mesh *pm, OutputParameters op) :
  BaseTypeOutput(pin, pm, op) {
  // create directories for outputs. Comments in binary.cpp constructor explain why
  win_mb_ = pin->GetOrAddReal("job", "restart_window_mb", 1024.0);
  warn_s_ = pin->GetOrAddReal("job", "restart_warn_s", 600.0);   // (in every dump)
  mkdir("rst",0775);
  bool single_file_per_rank = op.single_file_per_rank;
  if (single_file_per_rank) {
    char rank_dir[20];
    std::snprintf(rank_dir, sizeof(rank_dir), "rst/rank_%08d/", global_variable::my_rank);
    mkdir(rank_dir, 0775);
  }
}

//----------------------------------------------------------------------------------------
// RestartOutput::LoadOutputData()
// overload of standard load data function specific to restarts.  Loads dependent
// variables, including ghost zones.

void RestartOutput::LoadOutputData(Mesh *pm) {
  // get spatial dimensions of arrays, including ghost zones
  auto &indcs = pm->pmb_pack->pmesh->mb_indcs;
  int nout1 = indcs.nx1 + 2*(indcs.ng);
  int nout2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int nout3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  int nmb = pm->pmb_pack->nmb_thispack;

  // calculate total number of CC variables
  hydro::Hydro* phydro = pm->pmb_pack->phydro;
  mhd::MHD* pmhd = pm->pmb_pack->pmhd;
  adm::ADM* padm = pm->pmb_pack->padm;
  z4c::Z4c* pz4c = pm->pmb_pack->pz4c;
  radiation::Radiation* prad = pm->pmb_pack->prad;
  // <rad_vet>: the four evolved moments (E, F_i), written and read as one more
  // cell-centred block.  Guarded by the pointer everywhere, so a file written by a run
  // WITHOUT <rad_vet> has exactly the layout and the bytes it had before (design sect.6)
  radvet::RadiationVet* pradvet = pm->pmb_pack->pradvet;
  TurbulenceDriver* pturb=pm->pmb_pack->pturb;
  int nhydro=0, nmhd=0, nrad=0, nm1=0, nforce=3, nadm=0, nz4c=0;
  if (pradvet != nullptr) {
    nm1 = radvet::VET_NVAR;
  }
  if (phydro != nullptr) {
    nhydro = phydro->nhydro + phydro->nscalars;
  }
  if (pmhd != nullptr) {
    nmhd = pmhd->nmhd + pmhd->nscalars;
  }
  if (pz4c != nullptr) {
    nz4c = pz4c->nz4c;
  } else if (padm != nullptr) {
    nadm = padm->nadm;
  }
  // if the spacetime is evolved, we do not need to checkpoint/recover the ADM variables
  if (prad != nullptr) {
    nrad = prad->prgeo->nangles;
  }

  // Note for restarts, outarrays are dimensioned (m,n,k,j,i)
  // where the host reads device memory (MI300A, CPU builds) and the dump is written
  // synchronously, a staging array is the contiguous device array (or its device pack)
  // itself instead of a host copy of it: the same bytes, one copy fewer at the dump
  constexpr bool um_ = Kokkos::SpaceAccessibility<HostMemSpace, DevMemSpace>::accessible;
  const bool zc = um_;
  rst_keep_.clear();
  auto stage = [&](auto &out, const auto &sv) {
    using H = std::remove_reference_t<decltype(out)>;
    if (zc && sv.span_is_contiguous()) {
      if constexpr (H::rank == 5) {
        out = H(sv.data(), sv.extent(0), sv.extent(1), sv.extent(2), sv.extent(3),
                sv.extent(4));
      } else {
        out = H(sv.data(), sv.extent(0), sv.extent(1), sv.extent(2), sv.extent(3));
      }
    } else {
      if constexpr (H::rank == 5) {
        Kokkos::realloc(out, sv.extent(0), sv.extent(1), sv.extent(2), sv.extent(3),
                        sv.extent(4));
      } else {
        Kokkos::realloc(out, sv.extent(0), sv.extent(1), sv.extent(2), sv.extent(3));
      }
      Kokkos::deep_copy(out, sv);
    }
  };
  auto hold = [&](HostArray5D<Real> &out, const DvceArray5D<Real> &tmp) {
    if (zc) rst_keep_.push_back(tmp);
    stage(out, tmp);
  };
  // device packs where the host reads device memory: over rad_vet's arena (marena, dead
  // between cycles), else their own allocation
  std::size_t aoff = 0;
  auto dbuf = [&](const char *lbl, const int n0, const int nf) {
    const std::size_t n = static_cast<std::size_t>(n0)*nf*nout3*nout2*nout1;
    Real *p = nullptr;
    if (pradvet != nullptr && aoff + n <= pradvet->marena.extent(0)) {
      p = pradvet->marena.data() + aoff;
      aoff += n;
    }
    if (p == nullptr) {
      return DvceArray5D<Real>(std::string(lbl), n0, nf, nout3, nout2, nout1);
    }
    DvceArray5D<Real> d(p, n0, nf, nout3, nout2, nout1);
    Kokkos::deep_copy(d, 0.0);
    return d;
  };
  // hgmem: a module's pack (fn writes a device-typed (n0, nf, k, j, i) View) where the
  // host does not read device memory: straight into pinned host memory (no device copy
  // at a dump; the same bytes), then staged; elsewhere the device array as before
  auto pack = [&](HostArray5D<Real> &out, const char *lbl, const int n0, const int nf,
                  const auto &fn) {
    if constexpr (!um_) {
      Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> pin(std::string(lbl),
          static_cast<size_t>(n0)*nf*nout3*nout2*nout1);
      DvceArray5D<Real> d(pin.data(), n0, nf, nout3, nout2, nout1);
      fn(d);
      Kokkos::fence();
      stage(out, HostArray5D<Real>(pin.data(), n0, nf, nout3, nout2, nout1));
    } else {
      DvceArray5D<Real> tmp = dbuf(lbl, n0, nf);
      fn(tmp);
      hold(out, tmp);
    }
  };
  if (phydro != nullptr) {
    stage(outarray_hyd, Kokkos::subview(phydro->u0, std::make_pair(0,nmb), Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (pmhd != nullptr) {
    Kokkos::realloc(outarray_mhd, nmb, nmhd, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_mhd, Kokkos::subview(pmhd->u0, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outfield.x1f, nmb, nout3, nout2, nout1+1);
    Kokkos::deep_copy(outfield.x1f, Kokkos::subview(pmhd->b0.x1f, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outfield.x2f, nmb, nout3, nout2+1, nout1);
    Kokkos::deep_copy(outfield.x2f, Kokkos::subview(pmhd->b0.x2f, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outfield.x3f, nmb, nout3+1, nout2, nout1);
    Kokkos::deep_copy(outfield.x3f, Kokkos::subview(pmhd->b0.x3f, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  // the general-EOS temperature cache, see the note on outarray_wth in outputs.hpp
  if (phydro != nullptr && phydro->peos->eos_data.IsGeneral()) {
    stage(outarray_wth, Kokkos::subview(phydro->wtemp, std::make_pair(0,nmb), Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL));
  }
  if (pmhd != nullptr && pmhd->peos->eos_data.IsGeneral()) {
    Kokkos::realloc(outarray_wtm, nmb, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_wtm, Kokkos::subview(pmhd->wtemp,
                      std::make_pair(0,nmb), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  // the general-EOS derived cache p and Gamma_1, see the note on outarray_wdp
  if (phydro != nullptr && phydro->peos->eos_data.IsGeneral()) {
    Kokkos::realloc(outarray_wdp, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_wdp, Kokkos::subview(phydro->wder,
                   std::make_pair(0,nmb), static_cast<int>(IDPR),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outarray_wdg, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_wdg, Kokkos::subview(phydro->wder,
                   std::make_pair(0,nmb), static_cast<int>(IDG1),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  // and the MHD one, which is the same cache of the same two channels: see the note on
  // outarray_wdpm.  The general-EOS MHD runs (the deep hot Jupiter) are chained restarts
  // and every link boundary was a discontinuity without it.
  if (pmhd != nullptr && pmhd->peos->eos_data.IsGeneral()) {
    Kokkos::realloc(outarray_wdpm, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_wdpm, Kokkos::subview(pmhd->wder,
                   std::make_pair(0,nmb), static_cast<int>(IDPR),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outarray_wdgm, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_wdgm, Kokkos::subview(pmhd->wder,
                   std::make_pair(0,nmb), static_cast<int>(IDG1),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  // the internal energy the last inversion produced, see kEintRstMagic in pgen.hpp
  if (phydro != nullptr && phydro->RstEint()) {   // + ideal gas
    stage(outarray_wpv, Kokkos::subview(phydro->w0, std::make_pair(0,nmb), Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    Kokkos::realloc(outarray_weh, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_weh, Kokkos::subview(phydro->w0,
                   std::make_pair(0,nmb), static_cast<int>(IEN),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (pmhd != nullptr && pmhd->RstEint()) {   // + ideal gas
    Kokkos::realloc(outarray_wem, nmb, nout3, nout2, nout1);
    DeepCopyAcross(outarray_wem, Kokkos::subview(pmhd->w0,
                   std::make_pair(0,nmb), static_cast<int>(IEN),
                   Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  // the implicit correlated-k solver's cross-call state (utils/two_stream_ck_rst.hpp)
  ck_rst_hdr_bytes.clear();
  if (two_stream_rt::ck_rst_collect_fn != nullptr) {
    two_stream_rt::CkRstHdr ckh;
    const int nck = (two_stream_rt::ck_rst_collect_fn)(pm, outarray_ck, ckh, nmb, nout3,
                                                       nout2, nout1);
    if (nck > 0) {
      ck_rst_hdr_bytes.resize(sizeof(ckh));
      std::memcpy(ck_rst_hdr_bytes.data(), &ckh, sizeof(ckh));
    }
  }
  // the mode-3 Newton warm-start history, see the note on outarray_wm1
  {
    const int nwm = two_stream_rt::RtWarmLevels();
    if (nwm > 0) {
      Kokkos::realloc(outarray_wm1, nmb, nout3, nout2, nout1);
      Kokkos::deep_copy(outarray_wm1, Kokkos::subview(*two_stream_rt::rt_c3bp_ptr,
                        std::make_pair(0,nmb), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    }
    if (nwm > 1) {
      Kokkos::realloc(outarray_wm2, nmb, nout3, nout2, nout1);
      Kokkos::deep_copy(outarray_wm2, Kokkos::subview(*two_stream_rt::rt_c3bp2_ptr,
                        std::make_pair(0,nmb), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    }
  }
  if (prad != nullptr) {
    Kokkos::realloc(outarray_rad, nmb, nrad, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_rad, Kokkos::subview(prad->i0, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (pradvet != nullptr) {
    stage(outarray_vet, Kokkos::subview(pradvet->u0, std::make_pair(0,nmb), Kokkos::ALL,
                                       Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    // milestone 3a: the persistent x1 face fluxes of the implicit scheme
    {
      stage(outarray_vetf, Kokkos::subview(pradvet->f0x1, std::make_pair(0,nmb),
                                          Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    }
    // milestone 3b phase B: the transverse face fluxes, in the SAME order the reader
    // (src/pgen/pgen.cpp) takes them back: f0x1, then f0x2, then f0x3.
    if (pradvet->trans_on) {
      stage(outarray_vetf2, Kokkos::subview(pradvet->f0x2, std::make_pair(0,nmb),
                                           Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
      if (pradvet->trans_x3) {
        stage(outarray_vetf3, Kokkos::subview(pradvet->f0x3, std::make_pair(0,nmb),
                                             Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
      }
    }
    // implicit_predictor = step: the stored previous-step increment (radvet::ipred)
    if (pradvet->pred_ok) {
      const int npc = static_cast<int>(pradvet->ipred.extent(1));
      Kokkos::realloc(outarray_vetp, nmb, npc, nout3, nout2, nout1);
      Kokkos::deep_copy(outarray_vetp, Kokkos::subview(pradvet->ipred,
                        std::make_pair(0,nmb), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                        Kokkos::ALL));
    }
    // time_scheme = sdirk2: the FSAL slope and what goes with it
    if (pradvet->Time2RstNch() > 0) {
      const int nct = pradvet->Time2RstNch();
      // one MeshBlock at a time (same bytes); the clean rays'
      // intensities (the last nfv channels) are copied to the host directly
      const int nfv = pradvet->cln_cssc ? 0 : pradvet->RstNfv(), nc0 = nct - nfv;
      // (the staging of a MeshBlock in pinned host memory, which the device writes
      // directly: no device copy of its channels at a dump; where the host reads device
      // memory (MI300A, CPU builds) the device array itself, packed in place: no
      // staging, no host copy, no host memset)
      constexpr bool um =
          Kokkos::SpaceAccessibility<HostMemSpace, DevMemSpace>::accessible;
      // (independent I/O, synchronous: one MeshBlock's buffer the device writes (the
      // device array where the host reads device memory, else pinned host memory),
      // packed and written MeshBlock by MeshBlock in WriteOutputFile, the rays' channels
      // too (Time2RstPack): no host copy of the record)
      const bool st = !IOWrapper::collective;
      const int nst = st ? 1 : nmb;
      // (and, without ray intensities in the record or with hrflux_rays_td's only, in
      // windows of at most <job>/restart_window_mb and half of rad_vet's arena, dbuf)
      const double ns = static_cast<double>(nout1)*nout2*nout3;
      double nw = win_mb_*1048576.0/(sizeof(Real)*ns);
      const double na = 0.5*pradvet->marena.extent(0)/ns;
      if (na >= 1.0) nw = std::min(nw, na);
      const int nwin = (st && (pradvet->RstNfv() == 0 || pradvet->HrTdRstWin())) ?
          std::max(1, static_cast<int>(std::min(static_cast<double>(nct), nw))) : nct;
      if (um) {
        outarray_vett_d = dbuf("rst-vett-d", nst, nwin);
        outarray_vett = HostArray5D<Real>(outarray_vett_d.data(), nst, nwin, nout3,
                                          nout2,
                                         nout1);
      } else if (st) {
        vett_pin_ = Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace>("rst-vett-mb",
            static_cast<size_t>(nwin)*nout3*nout2*nout1);
        outarray_vett = HostArray5D<Real>(vett_pin_.data(), 1, nwin, nout3, nout2, nout1);
        vett_pin2_ = decltype(vett_pin_)("rst-vett-mb2", vett_pin_.size());
      } else {
        Kokkos::realloc(outarray_vett, nmb, nct, nout3, nout2, nout1);
      }
      Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> pin("rst-vett-mb",
          (um || st) ? 0 : static_cast<size_t>(nc0)*nout3*nout2*nout1);
      auto AL = Kokkos::ALL;
      for (int m = 0; m < ((nst < nmb || nwin < nct) ? 0 : nmb); ++m) {
        if (st) {   // (one buffer holds the whole record: packed here, every channel)
          DvceArray5D<Real> t(outarray_vett.data(), 1, nct, nout3, nout2, nout1);
          pradvet->Time2RstPack(t, 1, m);
          continue;
        }
        DvceArray5D<Real> tmp(um ? outarray_vett_d.data() + outarray_vett_d.stride(0)*m
                              :
                              pin.data(), 1, nc0, nout3, nout2, nout1);
        pradvet->Time2RstPack(tmp, 1, m);
        if (!um) {
          Kokkos::deep_copy(Kokkos::subview(outarray_vett, m, std::make_pair(0, nc0),
                                            AL,
                                            AL, AL),
                            Kokkos::subview(tmp, 0, AL, AL, AL, AL));
        }
        auto fv = Kokkos::subview(outarray_vett, m, std::make_pair(nc0, nct), AL, AL,
                                  AL);
        if (nfv > 0 && pradvet->HrTdRstTo(Kokkos::subview(fv, AL, AL, AL, AL), m)) {
        } else if (nfv > 0 && pradvet->RstFvHost()) {
          if (pradvet->vgd_tdrh.extent_int(0) > m) {
            deep_copy_across::DeepCopyAcross(fv, Kokkos::subview(pradvet->vgd_tdrh, m,
                                                                 AL, AL, AL, AL));
          } else {
            Kokkos::deep_copy(fv, 0.0);
          }
        } else if (nfv > 0 && pradvet->RstFv().extent_int(0) > m) {
          Kokkos::deep_copy(fv, Kokkos::subview(pradvet->RstFv(), m, AL, AL, AL,
                                                AL));
        } else if (nfv > 0) {
          Kokkos::deep_copy(fv, 0.0);
        }
      }
      Kokkos::fence();   // (the packs run on the device stream)
    }
    // <hydro|mhd>/rad_signal_speed: the signal-speed inputs of the last VET step
    if ((phydro != nullptr && phydro->rad_signal_speed) ||
        (pmhd != nullptr && pmhd->rad_signal_speed)) {
      const int rmode = pradvet->RssRstMode();
      const int nrs = pradvet->RssRstNch(rmode);
      // (zero-copy, independent I/O: one MeshBlock's pack, filled MeshBlock by MeshBlock
      // by the writer)
      const bool one = zc && nmb > 1 && !IOWrapper::collective;
      pack(outarray_vets, "rst-vets", one ? 1 : nmb, nrs, [&](DvceArray5D<Real> &t) {
        if (!one) pradvet->RssRstPack(t, nmb, rmode);
      });
    }
  }
  // <hydro|mhd>/am_vector: the spin reservoir (+ the radiation's sdirk2
  // spin slope amk1), kAmSpinRstMagic, the last slabs of each record
  {
    hydro::AmModule *pam = hydro::AmModuleOf(pm->pmb_pack);
    const bool k1 = (pam != nullptr) && pam->am_vector && (pradvet != nullptr) &&
                    (pradvet->amk1.extent_int(0) > 0);
    const int nams = ((pam != nullptr) && pam->am_vector) ? (k1 ? 2 : 1) : 0;
    if (nams > 0) {
      auto mb = std::make_pair(0, nmb);
      auto AL = Kokkos::ALL;
      DvceArray5D<Real> tmp("rst-ams", nmb, nams, nout3, nout2, nout1);
      Kokkos::deep_copy(Kokkos::subview(tmp, AL, 0, AL, AL, AL),
                        Kokkos::subview(pam->am_spin, mb, AL, AL, AL));
      if (k1) {
        Kokkos::deep_copy(Kokkos::subview(tmp, AL, 1, AL, AL, AL),
                          Kokkos::subview(pradvet->amk1, mb, AL, AL, AL));
      }
      hold(outarray_ams, tmp);
    }
  }
  // the per-cell pgen slabs (kPgenSlabRstMagic), behind the spin ones
  {
    DvceArray5D<Real> *ps = (pm->pgen != nullptr) ? pm->pgen->pgen_rst_slabs : nullptr;
    const int nps = (ps != nullptr) ? ps->extent_int(1) : 0;
    if (nps > 0) {
      DvceArray5D<Real> tmp("rst-pgs", nmb, nps, nout3, nout2, nout1);
      Kokkos::deep_copy(tmp, Kokkos::subview(*ps, std::make_pair(0, nmb), Kokkos::ALL,
                                             Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
      hold(outarray_pgs, tmp);
    }
  }
  // implicit_hr_cmem_rst: the applied face fluxes (kVetFaxRstMagic)
  if (pradvet != nullptr && pradvet->FaxRstNslab() > 0) {
    const int nf = pradvet->FaxRstNslab();
    pack(outarray_fax, "rst-fax", nmb, nf, [&](DvceArray5D<Real> &t) {
      pradvet->FaxRstPack(t, nmb);
    });
  }
  // vet_x1_periodic: the warm-start exit plane (kVetX1eRstMagic)
  if (pradvet != nullptr && pradvet->X1eRstNslab(nout1) > 0) {
    pack(outarray_x1e, "rst-x1e", nmb, pradvet->X1eRstNslab(nout1),
         [&](DvceArray5D<Real> &t) {pradvet->X1eRstPack(t, nmb);});
  }
  // ray_fvc: the tile exit planes (kVetFvcRstMagic)
  if (pradvet != nullptr && pradvet->FvcRstNslab(nout1*nout2*nout3) > 0) {
    pack(outarray_fvc, "rst-fvc", nmb, pradvet->FvcRstNslab(nout1*nout2*nout3),
         [&](DvceArray5D<Real> &t) {pradvet->FvcRstPack(t, nmb);});
  }
  if (pturb != nullptr) {
    Kokkos::realloc(outarray_force, nmb, nforce, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_force, Kokkos::subview(pturb->force, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (pz4c != nullptr) {
    Kokkos::realloc(outarray_z4c, nmb, nz4c, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_z4c, Kokkos::subview(pz4c->u0, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  } else if (padm != nullptr) {
    Kokkos::realloc(outarray_adm, nmb, nadm, nout3, nout2, nout1);
    Kokkos::deep_copy(outarray_adm, Kokkos::subview(padm->u_adm, std::make_pair(0,nmb),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }

  // calculate max/min number of MeshBlocks across all ranks
  noutmbs_max = pm->nmb_eachrank[0];
  noutmbs_min = pm->nmb_eachrank[0];
  for (int i=0; i<(global_variable::nranks); ++i) {
    noutmbs_max = std::max(noutmbs_max,pm->nmb_eachrank[i]);
    noutmbs_min = std::min(noutmbs_min,pm->nmb_eachrank[i]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RestartOutput:::WriteOutputFile(Mesh *pm)
//  \brief Cycles over all MeshBlocks and writes everything to a single restart file

void RestartOutput::WriteOutputFile(Mesh *pm, ParameterInput *pin) {
  // get spatial dimensions of arrays, including ghost zones
  auto &indcs = pm->pmb_pack->pmesh->mb_indcs;
  int nout1 = indcs.nx1 + 2*(indcs.ng);
  int nout2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int nout3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  hydro::Hydro* phydro = pm->pmb_pack->phydro;
  mhd::MHD* pmhd = pm->pmb_pack->pmhd;
  radiation::Radiation* prad = pm->pmb_pack->prad;
  radvet::RadiationVet* pradvet = pm->pmb_pack->pradvet;
  TurbulenceDriver* pturb=pm->pmb_pack->pturb;
  z4c::Z4c* pz4c = pm->pmb_pack->pz4c;
  adm::ADM* padm = pm->pmb_pack->padm;
  // the OPTIONAL, MARKED pgen state block (see ProblemGenerator::pgen_rst_write_func).
  // Empty -- every problem generator that leaves pgen_rst_write_func null -- and not
  // one byte is written, so the file layout is exactly what it always was.
  std::vector<char> pgen_state;
  if (pm->pgen != nullptr && pm->pgen->pgen_rst_write_func != nullptr) {
    pgen_state = (pm->pgen->pgen_rst_write_func)();
  }
  // the mode-3 Newton warm-start history: how many levels this run keeps (0 when the
  // warm start is off, or on but not yet allocated), and the little marked header that
  // says so -- int32 nlev, int32 pad, then the previous call's bdt, which is the
  // denominator of the rt_impl_warm = 2 extrapolation ratio and is state as much as the
  // levels are.  See utils/two_stream_warm_rst.hpp.
  const int nwarm = two_stream_rt::RtWarmLevels();
  char warm_hdr[2*sizeof(std::int32_t) + sizeof(Real)];
  {
    const std::int32_t hdr[2] = {static_cast<std::int32_t>(nwarm), 0};
    const Real bdtp = two_stream_rt::rt_c3_bdt_prev;
    std::memcpy(&(warm_hdr[0]), &(hdr[0]), sizeof(hdr));
    std::memcpy(&(warm_hdr[0]) + sizeof(hdr), &bdtp, sizeof(bdtp));
  }
  // <rad_vet> implicit_predictor = step: the number of ipred channels written (0 when no
  // increment is stored, and then not one byte), and its marked header -- int32 have,
  // int32 ncomp, Real pred_dt.  See radvet::kVetPredRstMagic.
  const int npred = (pradvet != nullptr && pradvet->pred_ok) ?
                    static_cast<int>(pradvet->ipred.extent(1)) : 0;
  char pred_hdr[2*sizeof(std::int32_t) + sizeof(Real)];
  {
    const std::int32_t hdr[2] = {(npred > 0) ? 1 : 0, static_cast<std::int32_t>(npred)};
    const Real pdt = (pradvet != nullptr) ? pradvet->pred_dt : 0.0;
    std::memcpy(&(pred_hdr[0]), &(hdr[0]), sizeof(hdr));
    std::memcpy(&(pred_hdr[0]) + sizeof(hdr), &pdt, sizeof(pdt));
  }
  // <rad_vet> time_scheme = sdirk2: the slope block, behind the predictor one --
  // int32 have, int32 nch, Real pred2_dt, Real dt_prev, Real vprev
  const int nt2 = (pradvet != nullptr) ? pradvet->Time2RstNch() : 0;
  // with independent I/O its channels' boxes alone (Time2Boxes); t2o: a channel's offset
  // in the record (Reals), nt2s: the whole slabs the boxes fill
  const IOWrapperSizeT ncell = static_cast<IOWrapperSizeT>(nout1)*nout2*nout3;
  std::vector<radvet::RstBox> t2bx;
  std::vector<IOWrapperSizeT> t2o;
  // the channel's bytes per value (Time2RstBytes); in the file 0: Real, 1: float, 5
  std::vector<std::int32_t> t2b, t2f;
  int t2bit = 0;
  int nt2s = nt2;
  if (nt2 > 0 && !IOWrapper::collective) {
    t2bx = Time2Boxes(pm, outarray_vett, nt2, !out_params.single_file_per_rank);
    IOWrapperSizeT nc = 0;
    for (int c = 0; c < nt2; ++c) {
      t2b.push_back(pradvet->Time2RstBytes(c));
      const bool whole = (t2b[c] == static_cast<int>(sizeof(Real)));
      t2f.push_back(whole ? 0 : (t2b[c] == 4) ? 1 : t2b[c]);
      if (!whole) t2bit |= radvet::kRstFltBit;
      if (t2f[c] == 5) t2bit |= radvet::kRst40Bit;
      t2o.push_back(nc);
      nc += BoxReals(t2bx[c], t2b[c]);
    }
    if (t2bit == 0) t2f.clear();
    nt2s = std::max(static_cast<int>((nc + ncell - 1)/ncell), 1);
  }
  // the time2_auto_be back-off state, only while a skip run is active
  const bool wabe = (pradvet != nullptr) && (pradvet->t2_abe > 0) &&
                    (pradvet->t2_abe_len > 0 || pradvet->t2_abe_left > 0);
  std::int32_t abe_hdr[2] = {0, 0};
  if (wabe) {
    abe_hdr[0] = static_cast<std::int32_t>(pradvet->t2_abe_len);
    abe_hdr[1] = static_cast<std::int32_t>(pradvet->t2_abe_left);
  }
  char t2_hdr[2*sizeof(std::int32_t) + 3*sizeof(Real)];
  {
    // (the layout version radvet::kVetRstVersion; hv[2] also holds t2_ok and
    // cln_k1ok, as bits 2 and 4)
    const bool cl = (pradvet != nullptr);
    const std::int32_t hdr[2] = {(nt2 > 0) ? (cl ? radvet::kVetRstVersion : 1) +
                                 t2bit +
                                 (out_params.compress ? radvet::kRstPackBit : 0) : 0,
                                 static_cast<std::int32_t>(nt2s)};
    Real hv[3] = {0.0, 0.0, 0.0};
    if (pradvet != nullptr) {
      hv[0] = pradvet->pred2_ok ? pradvet->pred2_dt : 0.0;
      hv[1] = pradvet->t2_dtprev;
      // (bits 8 and 16: the rays' frame tag, 8 = tagged, 16 = local-frame directions,
      // ray_jiang_lean or ray_local; read back at ScInit, a mismatch fatal; 32: a Cartesian
      // mesh whose bit 16 tells their set of 126 from its other sets)
      const bool slb = (pradvet->vgd_slab == 1);
      const bool loc = (pradvet->vgd_jlx && pradvet->vray_ready) || pradvet->vgd_loc ||
                       (slb && pradvet->vgd_locset);
      hv[2] = (pradvet->t2_vprev ? 1.0 : 0.0) + (cl && pradvet->t2_ok ? 2.0 : 0.0) +
              (cl && pradvet->cln_k1ok ? 4.0 : 0.0) + 8.0 + (loc ? 16.0 : 0.0) +
              (slb ? 32.0 : 0.0);
    }
    std::memcpy(&(t2_hdr[0]), &(hdr[0]), sizeof(hdr));
    std::memcpy(&(t2_hdr[0]) + sizeof(hdr), &(hv[0]), sizeof(hv));
  }
  // the general-EOS internal energy slabs (kEintRstMagic): one per general-EOS module
  // and every ideal-gas module (RstEint, <hydro|mhd>/rst_eint)
  const bool we_hyd = (phydro != nullptr) && phydro->RstEint();
  const bool we_mhd = (pmhd != nullptr) && pmhd->RstEint();
  const int neint = (we_hyd ? 1 : 0) + (we_mhd ? 1 : 0);
  // the implicit-ck state block (utils/two_stream_ck_rst.hpp), behind even that one
  const int nck = ck_rst_hdr_bytes.empty() ? 0
                  : static_cast<int>(outarray_ck.extent(0));
  // <hydro|mhd>/rad_signal_speed: nrss slabs behind even those (radvet::kVetRssRstMagic)
  const bool wrss = (pradvet != nullptr) &&
                    ((phydro != nullptr && phydro->rad_signal_speed) ||
                     (pmhd != nullptr && pmhd->rad_signal_speed));
  const int rss_mode = wrss ? pradvet->RssRstMode() : 0;
  const int nrss = wrss ? pradvet->RssRstNch(rss_mode) : 0;
  char rss_hdr[4*sizeof(std::int32_t)];
  {
    const std::int32_t hdr[4] = {(nrss > 0) ? 1 : 0, static_cast<std::int32_t>(nrss),
                                 static_cast<std::int32_t>(rss_mode), 0};
    std::memcpy(&(rss_hdr[0]), &(hdr[0]), sizeof(hdr));
  }
  // (the vet_rotate_avg history of older files, kVetRaRstMagic, is no longer written)
  // am_vector spin slabs (hydro::kAmSpinRstMagic), behind even the csk ones
  int nams = 0;
  {
    hydro::AmModule *pam = hydro::AmModuleOf(pm->pmb_pack);
    if ((pam != nullptr) && pam->am_vector) {
      nams = ((pradvet != nullptr) && (pradvet->amk1.extent_int(0) > 0)) ? 2 : 1;
    }
  }
  char ams_hdr[4*sizeof(std::int32_t)];
  {
    const std::int32_t hdr[4] = {1, static_cast<std::int32_t>(nams), 0, 0};
    std::memcpy(&(ams_hdr[0]), &(hdr[0]), sizeof(hdr));
  }
  // the per-cell pgen slabs, behind even the spin ones
  const int npgs = (pm->pgen != nullptr && pm->pgen->pgen_rst_slabs != nullptr) ?
                   pm->pgen->pgen_rst_slabs->extent_int(1) : 0;
  char pgs_hdr[4*sizeof(std::int32_t)];
  {
    const std::int32_t hdr[4] = {1, static_cast<std::int32_t>(npgs), 0, 0};
    std::memcpy(&(pgs_hdr[0]), &(hdr[0]), sizeof(hdr));
  }
  // the rad_vet applied face fluxes, behind even the pgen slabs
  const int nfax = (pradvet != nullptr) ? pradvet->FaxRstNslab() : 0;
  char fax_hdr[4*sizeof(std::int32_t)];
  {
    const std::int32_t hdr[4] = {1, static_cast<std::int32_t>(nfax), 0, 0};
    std::memcpy(&(fax_hdr[0]), &(hdr[0]), sizeof(hdr));
  }
  // the vet_x1_periodic warm-start plane, behind the fax slabs
  const int nx1e = (pradvet != nullptr) ? pradvet->X1eRstNslab(nout1) : 0;
  const std::int32_t x1e_hdr[4] = {1, static_cast<std::int32_t>(nx1e), 0, 0};
  // the ray_fvc planes, behind the vet_x1 slabs
  const int nfvc = (pradvet != nullptr) ? pradvet->FvcRstNslab(nout1*nout2*nout3) : 0;
  std::int32_t fvc_hdr[4] = {1, static_cast<std::int32_t>(nfvc), 0, 0};
  if (nfvc > 0) pradvet->FvcRstHdr(&(fvc_hdr[0]));
  char eint_hdr[2*sizeof(std::int32_t)];
  {
    // (hdr[1]: the hydro w0 density and velocity slabs behind the hydro w0(IEN))
    const std::int32_t hdr[2] = {static_cast<std::int32_t>(neint), we_hyd ? 4 : 0};
    std::memcpy(&(eint_hdr[0]), &(hdr[0]), sizeof(hdr));
  }
  int nhydro=0, nmhd=0, nrad=0, nm1=0, nforce=3, nz4c=0, nadm=0, nco=0;
  if (pradvet != nullptr) {
    nm1 = radvet::VET_NVAR;
  }
  if (phydro != nullptr) {
    nhydro = phydro->nhydro + phydro->nscalars;
  }
  if (pmhd != nullptr) {
    nmhd = pmhd->nmhd + pmhd->nscalars;
  }
  if (prad != nullptr) {
    nrad = prad->prgeo->nangles;
  }
  if (pz4c != nullptr) {
    nz4c = pz4c->nz4c;
    nco = pz4c->ptracker.size();
  } else if (padm != nullptr) {
    nadm = padm->nadm;
  }
  bool single_file_per_rank = out_params.single_file_per_rank;
  std::string fname;
  if (single_file_per_rank) {
    // Generate a directory and filename for each rank
    // create filename: "rst/rank_YYYYYYY/file_basename" + "." + XXXXX + ".rst"
    // where YYYYYYY = 8-digit rank number
    // where XXXXX = 5-digit file_number
    char rank_dir[20];
    char number[7];
    std::snprintf(number, sizeof(number), ".%05d", out_params.file_number);
    std::snprintf(rank_dir, sizeof(rank_dir), "rank_%08d/", global_variable::my_rank);
    fname = std::string("rst/") + std::string(rank_dir) + out_params.file_basename
      + number + ".rst";

    // Debugging output to check directory and filename
    // std::cout << "Rank " << global_variable::my_rank << " generated filename: "
    //           << fname << std::endl;
  } else {
    // Existing behavior: single restart file
    // create filename: "rst/file_basename" + "." + XXXXX + ".rst"
    // where XXXXX = 5-digit file_number
    char number[7];
    std::snprintf(number, sizeof(number), ".%05d", out_params.file_number);
    fname = std::string("rst/") + out_params.file_basename + number + ".rst";
  }
  // increment counters now so values for *next* dump are stored in restart file
  out_params.file_number++;
  // Driver::Finalize's restart file before tlim keeps the schedule
  // (the next link writes its next restart file when the continuous run would)
  if (global_variable::final_outputs && out_params.last_time >= 0.0) {
    // last_time unchanged
  } else if (out_params.last_time < 0.0) {
    out_params.last_time = pm->time;
  } else {
    out_params.last_time += out_params.dt;
  }
  pin->SetInteger(out_params.block_name, "file_number", out_params.file_number);
  pin->SetReal(out_params.block_name, "last_time", out_params.last_time);

  // create string holding input parameters (copy of input file)
  std::stringstream ost;
  pin->ParameterDump(ost);
  std::string sbuf = ost.str();

  //--- STEP 1.  Root process writes header data (input file, critical variables)
  // Input file data is read by ParameterInput on restart, and the remaining header
  // variables are read in Mesh::BuildTreeFromRestart()

  // open file and  write the header; this part is serial
  IOWrapper resfile;
  resfile.Open(fname.c_str(), IOWrapper::FileMode::write, single_file_per_rank);
  // rank 0's progress through the dump, and its watchdog: every <job>/restart_warn_s
  // seconds (default 600; 0 off) without a progress line it warns, naming the last one,
  // so a stalled file system is never silent
  const auto t0w = std::chrono::steady_clock::now();
  auto sec = [&t0w]() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0w).count();
  };
  const double warn_s = warn_s_;
  std::mutex wmx;
  std::condition_variable wcv;
  bool wdone = false;
  double tlast = 0.0;
  std::string wlast = "the open";
  std::thread wd;
  if (global_variable::my_rank == 0 && warn_s > 0.0) {
    wd = std::thread([&]() {
      std::unique_lock<std::mutex> lk(wmx);
      while (!wdone) {
        if (wcv.wait_for(lk, std::chrono::duration<double>(warn_s)) ==
            std::cv_status::timeout && !wdone && sec() - tlast >= warn_s) {
          std::cout << "CLEAN WARNING restart dump " << fname << ": no progress for "
                    << static_cast<int>(sec() - tlast) << " s after " << wlast
                    << std::endl;
        }
      }
    });
  }
  auto prog = [&](const char *what) {
    if (global_variable::my_rank != 0) return;
    std::lock_guard<std::mutex> lk(wmx);
    tlast = sec();
    wlast = what;
    std::cout << "<restart> " << fname << ": " << what << " written at " << std::fixed
              << std::setprecision(1) << tlast << " s" << std::endl;
    std::cout.unsetf(std::ios_base::floatfield);
  };
  if (global_variable::my_rank == 0 || single_file_per_rank) {
    // output the input parameters (input file)
    resfile.Write_any_type(sbuf.c_str(), sbuf.size(), "byte", single_file_per_rank);

    // output Mesh information
    resfile.Write_any_type(&(pm->nmb_total), (sizeof(int)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->root_level), (sizeof(int)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->mesh_size), (sizeof(RegionSize)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->mesh_indcs), (sizeof(RegionIndcs)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->mb_indcs), (sizeof(RegionIndcs)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->time), (sizeof(Real)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->dt), (sizeof(Real)), "byte",
                            single_file_per_rank);
    resfile.Write_any_type(&(pm->ncycle), (sizeof(int)), "byte",
                            single_file_per_rank);
  }
  //--- STEP 2.  Root process writes list of logical locations and cost of MeshBlocks
  // This data read in Mesh::BuildTreeFromRestart()

  if (global_variable::my_rank == 0 || single_file_per_rank) {
    resfile.Write_any_type(&(pm->lloc_eachmb[0]),(pm->nmb_total)*sizeof(LogicalLocation),
                           "byte", single_file_per_rank);
    resfile.Write_any_type(&(pm->cost_eachmb[0]), (pm->nmb_total)*sizeof(float),
                           "byte", single_file_per_rank);
  }

  //--- STEP 3.  Root process writes internal state of objects that require it
  if (global_variable::my_rank == 0 || single_file_per_rank) {
    // store z4c information
    if (pz4c != nullptr) {
      resfile.Write_any_type(&(pz4c->last_output_time), sizeof(Real), "byte",
                             single_file_per_rank);
    }
    // output puncture tracker data
    if (nco > 0) {
      for (auto & pt : pz4c->ptracker) {
        resfile.Write_any_type(pt->GetPos(), 3*sizeof(Real), "byte",
                               single_file_per_rank);
      }
    }
    // turbulence driver internal RNG
    if (pturb != nullptr) {
      resfile.Write_any_type(&(pturb->rstate), sizeof(RNG_State), "byte",
                             single_file_per_rank);
    }
    // the pgen's own relaxed state, marker then length then payload
    if (!pgen_state.empty()) {
      IOWrapperSizeT nb = pgen_state.size();
      resfile.Write_any_type(&(kPgenRstMagic[0]), sizeof(kPgenRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(pgen_state.data(), nb, "byte", single_file_per_rank);
    }
    // the mode-3 warm-start header, marker then length then payload, read by the same
    // eight-byte peek the pgen state block uses (utils/two_stream_warm_rst.hpp)
    if (nwarm > 0) {
      IOWrapperSizeT nb = sizeof(warm_hdr);
      resfile.Write_any_type(&(two_stream_rt::kRtWarmRstMagic[0]),
                             sizeof(two_stream_rt::kRtWarmRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(warm_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the implicit_predictor header, same marked form, behind the warm-start one
    if (npred > 0) {
      IOWrapperSizeT nb = sizeof(pred_hdr);
      resfile.Write_any_type(&(radvet::kVetPredRstMagic[0]),
                             sizeof(radvet::kVetPredRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(pred_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the sdirk2 slope header, same marked form, behind the predictor one
    if (nt2 > 0) {
      const IOWrapperSizeT nbf = t2f.size()*sizeof(std::int32_t);
      IOWrapperSizeT nb = sizeof(t2_hdr) + t2bx.size()*sizeof(radvet::RstBox) + nbf;
      resfile.Write_any_type(&(radvet::kVetTime2RstMagic[0]),
                             sizeof(radvet::kVetTime2RstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(t2_hdr[0]), sizeof(t2_hdr), "byte", single_file_per_rank);
      if (!t2bx.empty()) {
        resfile.Write_any_type(t2bx.data(), nb - sizeof(t2_hdr) - nbf, "byte",
                               single_file_per_rank);
        if (nbf > 0) {
          resfile.Write_any_type(t2f.data(), nbf, "byte", single_file_per_rank);
        }
      }
    }
    if (wabe) {
      IOWrapperSizeT nb = sizeof(abe_hdr);
      resfile.Write_any_type(&(radvet::kVetAutoBeRstMagic[0]),
                             sizeof(radvet::kVetAutoBeRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(abe_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the internal energy header, same marked form, behind all the others
    if (neint > 0) {
      IOWrapperSizeT nb = sizeof(eint_hdr);
      resfile.Write_any_type(&(kEintRstMagic[0]), sizeof(kEintRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(eint_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the implicit-ck state header, same marked form, behind all the others
    if (nck > 0) {
      IOWrapperSizeT nb = ck_rst_hdr_bytes.size();
      resfile.Write_any_type(&(two_stream_rt::kCkRstMagic[0]),
                             sizeof(two_stream_rt::kCkRstMagic), "byte",
                             single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(ck_rst_hdr_bytes.data(), nb, "byte", single_file_per_rank);
    }
    // the signal-speed header, same marked form, behind the implicit-ck one
    if (nrss > 0) {
      IOWrapperSizeT nb = sizeof(rss_hdr);
      resfile.Write_any_type(&(radvet::kVetRssRstMagic[0]),
                             sizeof(radvet::kVetRssRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(rss_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the am_vector spin header, same marked form, behind the csk one
    if (nams > 0) {
      IOWrapperSizeT nb = sizeof(ams_hdr);
      resfile.Write_any_type(&(hydro::kAmSpinRstMagic[0]), sizeof(hydro::kAmSpinRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(ams_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the per-cell pgen slab header, same marked form, behind the spin one
    if (npgs > 0) {
      IOWrapperSizeT nb = sizeof(pgs_hdr);
      resfile.Write_any_type(&(kPgenSlabRstMagic[0]), sizeof(kPgenSlabRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(pgs_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the rad_vet applied face flux header, same marked form, behind the pgen slab one
    if (nfax > 0) {
      IOWrapperSizeT nb = sizeof(fax_hdr);
      resfile.Write_any_type(&(radvet::kVetFaxRstMagic[0]),
                             sizeof(radvet::kVetFaxRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(fax_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the vet_x1_periodic warm-start header, behind the fax one
    if (nx1e > 0) {
      IOWrapperSizeT nb = sizeof(x1e_hdr);
      resfile.Write_any_type(&(radvet::kVetX1eRstMagic[0]),
                             sizeof(radvet::kVetX1eRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(x1e_hdr[0]), nb, "byte", single_file_per_rank);
    }
    // the ray_fvc planes' header, behind the vet_x1 one
    if (nfvc > 0) {
      IOWrapperSizeT nb = sizeof(fvc_hdr);
      resfile.Write_any_type(&(radvet::kVetFvcRstMagic[0]),
                             sizeof(radvet::kVetFvcRstMagic),
                             "byte", single_file_per_rank);
      resfile.Write_any_type(&nb, sizeof(IOWrapperSizeT), "byte", single_file_per_rank);
      resfile.Write_any_type(&(fvc_hdr[0]), nb, "byte", single_file_per_rank);
    }
  }

  //--- STEP 4.  All ranks write data over all MeshBlocks (5D arrays) in parallel
  // This data read in ProblemGenerator constructor for restarts

  // total size of all cell-centered variables and face-centered fields to be written by
  // this rank
  // the general-EOS temperature cache is appended at the END of each MeshBlock record,
  // so that a file written without it (any run with an ideal gas, and every file written
  // before this was added) differs only in its tail and is still readable -- see the
  // size check in pgen.cpp's restart constructor.
  bool wt_hyd = (phydro != nullptr) && phydro->peos->eos_data.IsGeneral();
  bool wt_mhd = (pmhd != nullptr) && pmhd->peos->eos_data.IsGeneral();
  IOWrapperSizeT data_size = 0;
  // bytes of one cell-centred variable over one MeshBlock
  const IOWrapperSizeT cell_bytes =
      static_cast<IOWrapperSizeT>(nout1)*nout2*nout3*sizeof(Real);
  if (phydro != nullptr) {
    data_size += nout1*nout2*nout3*nhydro*sizeof(Real); // hydro u0
  }
  if (pmhd != nullptr) {
    data_size += nout1*nout2*nout3*nmhd*sizeof(Real);   // mhd u0
    data_size += (nout1+1)*nout2*nout3*sizeof(Real);    // mhd b0.x1f
    data_size += nout1*(nout2+1)*nout3*sizeof(Real);    // mhd b0.x2f
    data_size += nout1*nout2*(nout3+1)*sizeof(Real);    // mhd b0.x3f
  }
  if (prad != nullptr) {
    data_size += nout1*nout2*nout3*nrad*sizeof(Real);   // radiation i0
  }
  if (pradvet != nullptr) {
    data_size += nout1*nout2*nout3*nm1*sizeof(Real);    // rad_vet u0
    {
      data_size += (nout1+1)*nout2*nout3*sizeof(Real);  // rad_vet f0x1 (milestone 3a)
    }
    if (pradvet->trans_on) {
      data_size += nout1*(nout2+1)*nout3*sizeof(Real);  // rad_vet f0x2 (3b phase B)
      if (pradvet->trans_x3) {
        data_size += nout1*nout2*(nout3+1)*sizeof(Real);  // rad_vet f0x3
      }
    }
  }
  if (pturb != nullptr) {
    data_size += nout1*nout2*nout3*nforce*sizeof(Real); // forcing
  }
  if (pz4c != nullptr) {
    data_size += nout1*nout2*nout3*nz4c*sizeof(Real);   // z4c u0
  } else if (padm != nullptr) {
    data_size += nout1*nout2*nout3*nadm*sizeof(Real);   // adm u_adm
  }
  if (wt_hyd) {
    data_size += nout1*nout2*nout3*sizeof(Real);        // hydro wtemp
  }
  if (wt_mhd) {
    data_size += nout1*nout2*nout3*sizeof(Real);        // mhd wtemp
  }
  if (wt_hyd) {
    data_size += 2*nout1*nout2*nout3*sizeof(Real);      // hydro wder (IDPR, IDG1)
  }
  if (wt_mhd) {
    data_size += 2*nout1*nout2*nout3*sizeof(Real);      // mhd wder (IDPR, IDG1)
  }
  if (nwarm > 0) {
    data_size += nwarm*cell_bytes;   // rt_c3bp (+ rt_c3bp2)
  }
  if (npred > 0) {
    data_size += npred*cell_bytes;   // rad_vet ipred
  }
  if (nt2 > 0) {
    data_size += nt2s*cell_bytes;   // rad_vet sdirk2 slope
  }
  // hydro / mhd w0(IEN), + the hydro w0 density and velocities
  data_size += (neint + (we_hyd ? 4 : 0))*cell_bytes;
  data_size += nck*cell_bytes;   // implicit-ck state
  data_size += nrss*cell_bytes;   // rad_signal_speed inputs
  data_size += nams*cell_bytes;   // am_vector spin (+ amk1)
  data_size += npgs*cell_bytes;   // per-cell pgen slabs
  data_size += nfax*cell_bytes;   // fax*
  data_size += nx1e*cell_bytes;   // vet_x1_periodic warm start
  data_size += nfvc*cell_bytes;   // ray_fvc planes
  if (global_variable::my_rank == 0 || single_file_per_rank) {
    resfile.Write_any_type(&(data_size), sizeof(IOWrapperSizeT), "byte",
                            single_file_per_rank);
  }

  // calculate size of data written in Steps 1-2 above
  IOWrapperSizeT step1size = sbuf.size()*sizeof(char) + 3*sizeof(int) + 2*sizeof(Real) +
                             sizeof(RegionSize) + 2*sizeof(RegionIndcs);
  IOWrapperSizeT step2size = (pm->nmb_total)*(sizeof(LogicalLocation) + sizeof(float));

  IOWrapperSizeT step3size = 3*nco*sizeof(Real);
  if (pz4c != nullptr) step3size += sizeof(Real);
  if (pturb != nullptr) step3size += sizeof(RNG_State);
  if (!pgen_state.empty()) {
    step3size += sizeof(kPgenRstMagic) + sizeof(IOWrapperSizeT) + pgen_state.size();
  }
  if (nwarm > 0) {
    step3size += sizeof(two_stream_rt::kRtWarmRstMagic) + sizeof(IOWrapperSizeT)
                 + sizeof(warm_hdr);
  }
  if (npred > 0) {
    step3size += sizeof(radvet::kVetPredRstMagic) + sizeof(IOWrapperSizeT)
                 + sizeof(pred_hdr);
  }
  if (nt2 > 0) {
    step3size += sizeof(radvet::kVetTime2RstMagic) + sizeof(IOWrapperSizeT)
                 + sizeof(t2_hdr) + t2bx.size()*sizeof(radvet::RstBox)
                 + t2f.size()*sizeof(std::int32_t);
  }
  if (wabe) {
    step3size += sizeof(radvet::kVetAutoBeRstMagic) + sizeof(IOWrapperSizeT)
                 + sizeof(abe_hdr);
  }
  if (neint > 0) {
    step3size += sizeof(kEintRstMagic) + sizeof(IOWrapperSizeT) + sizeof(eint_hdr);
  }
  if (nck > 0) {
    step3size += sizeof(two_stream_rt::kCkRstMagic) + sizeof(IOWrapperSizeT)
                 + ck_rst_hdr_bytes.size();
  }
  if (nrss > 0) {
    step3size += sizeof(radvet::kVetRssRstMagic) + sizeof(IOWrapperSizeT) +
        sizeof(rss_hdr);
  }
  if (nams > 0) {
    step3size += sizeof(hydro::kAmSpinRstMagic) + sizeof(IOWrapperSizeT) +
                 sizeof(ams_hdr);
  }
  if (npgs > 0) {
    step3size += sizeof(kPgenSlabRstMagic) + sizeof(IOWrapperSizeT) + sizeof(pgs_hdr);
  }
  if (nfax > 0) {
    step3size += sizeof(radvet::kVetFaxRstMagic) + sizeof(IOWrapperSizeT) +
        sizeof(fax_hdr);
  }
  if (nx1e > 0) {
    step3size += sizeof(radvet::kVetX1eRstMagic) + sizeof(IOWrapperSizeT) +
        sizeof(x1e_hdr);
  }
  if (nfvc > 0) {
    step3size += sizeof(radvet::kVetFvcRstMagic) + sizeof(IOWrapperSizeT) +
        sizeof(fvc_hdr);
  }

  // write cell-centered variables in parallel
  IOWrapperSizeT offset_myrank = (step1size + step2size + step3size
                                  + sizeof(IOWrapperSizeT));
  const IOWrapperSizeT trk_at = offset_myrank + data_size*(single_file_per_rank ?
                                pm->nmb_thisrank : pm->nmb_total);
  // <output>/compress: the writes below are noted, packed and written by PackFlush (same
  // offsets; io_wrapper.hpp)
  if (out_params.compress) resfile.PackBegin(offset_myrank, single_file_per_rank);
  resfile.PackShape(nout1, nout2, nout3);

  if (!single_file_per_rank) {
    offset_myrank += data_size*(pm->gids_eachrank[global_variable::my_rank]);
  }

  IOWrapperSizeT myoffset = offset_myrank;

  // write cell-centered variables, one MeshBlock at a time (but parallelized over all
  // ranks). MeshBlocks are written seperately to reduce number of data elements per write
  // call, to avoid exceeding 2^31 limit for very large grids per MPI rank.
  if (phydro != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_hyd, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered hydro data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_hyd, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered hydro data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nhydro*sizeof(Real); // hydro u0
    myoffset = offset_myrank;
  }
  if (pmhd != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_mhd, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered mhd data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_mhd, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered mhd data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nmhd*sizeof(Real);   // mhd u0
    myoffset = offset_myrank;

    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to x1-face field
        auto x1fptr = Kokkos::subview(outfield.x1f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        int fldcnt = x1fptr.size();
        if (resfile.Write_any_type_at_all(x1fptr.data(),fldcnt,myoffset,"Real",
                                          single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x1f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x2-face field
        auto x2fptr = Kokkos::subview(outfield.x2f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        fldcnt = x2fptr.size();
        if (resfile.Write_any_type_at_all(x2fptr.data(),fldcnt,myoffset,"Real",
                                          single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x2f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x3-face field
        auto x3fptr = Kokkos::subview(outfield.x3f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        fldcnt = x3fptr.size();
        if (resfile.Write_any_type_at_all(x3fptr.data(),fldcnt,myoffset,"Real",
                                          single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x3f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        myoffset += data_size-(x1fptr.size()+x2fptr.size()+x3fptr.size())*sizeof(Real);

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to x1-face field
        auto x1fptr = Kokkos::subview(outfield.x1f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        int fldcnt = x1fptr.size();
        if (resfile.Write_any_type_at(x1fptr.data(),fldcnt,myoffset,"Real",
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x1f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x2-face field
        auto x2fptr = Kokkos::subview(outfield.x2f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        fldcnt = x2fptr.size();
        if (resfile.Write_any_type_at(x2fptr.data(),fldcnt,myoffset,"Real",
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x2f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x3-face field
        auto x3fptr = Kokkos::subview(outfield.x3f,m,Kokkos::ALL,Kokkos::ALL,Kokkos::ALL);
        fldcnt = x3fptr.size();
        if (resfile.Write_any_type_at(x3fptr.data(),fldcnt,myoffset,"Real",
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "b0.x3f data not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        myoffset += data_size-(x1fptr.size()+x2fptr.size()+x3fptr.size())*sizeof(Real);
      }
    }
    offset_myrank += (nout1+1)*nout2*nout3*sizeof(Real);    // mhd b0.x1f
    offset_myrank += nout1*(nout2+1)*nout3*sizeof(Real);    // mhd b0.x2f
    offset_myrank += nout1*nout2*(nout3+1)*sizeof(Real);    // mhd b0.x3f
    myoffset = offset_myrank;
  }

  if (prad != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_rad, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered rad data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_rad, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(),mbcnt,myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered rad data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nrad*sizeof(Real);   // radiation i0
    myoffset = offset_myrank;
  }

  if (pradvet != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        auto mbptr = Kokkos::subview(outarray_vet, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered rad_vet data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        auto mbptr = Kokkos::subview(outarray_vet, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(),mbcnt,myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered rad_vet data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nm1*sizeof(Real);    // rad_vet u0
    myoffset = offset_myrank;

    // milestone 3a / 3b phase B: the persistent face fluxes, same loop, same order.
    // ONE writer for the three face arrays, so that the order here cannot drift from the
    // order of the reader in src/pgen/pgen.cpp.
    auto wrface = [&](HostArray4D<Real> &arr) {
      for (int m=0;  m<noutmbs_max; ++m) {
        if (m < noutmbs_min) {
          auto mbptr = Kokkos::subview(arr, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                            single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "rad_vet face data not written correctly to rst file, "
            << "restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        } else if (m < pm->nmb_thisrank) {
          auto mbptr = Kokkos::subview(arr, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Write_any_type_at(mbptr.data(),mbcnt,myoffset,"Real",
                                        single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << "rad_vet face data not written correctly"
                      << " to rst file, restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        }
      }
    };
    resfile.PackShape(nout1+1, nout2, nout3);
    wrface(outarray_vetf);
    offset_myrank += (nout1+1)*nout2*nout3*sizeof(Real);   // rad_vet f0x1
    myoffset = offset_myrank;
    if (pradvet->trans_on) {
      resfile.PackShape(nout1, nout2+1, nout3);
      wrface(outarray_vetf2);
      offset_myrank += nout1*(nout2+1)*nout3*sizeof(Real);   // rad_vet f0x2
      myoffset = offset_myrank;
      if (pradvet->trans_x3) {
        resfile.PackShape(nout1, nout2, nout3+1);
        wrface(outarray_vetf3);
        offset_myrank += nout1*nout2*(nout3+1)*sizeof(Real);   // rad_vet f0x3
        myoffset = offset_myrank;
      }
    }
    resfile.PackShape(nout1, nout2, nout3);
  }

  if (pturb != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_force, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "cell-centered turb data not written correctly to rst file, "
          << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_force, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered turb data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nforce*sizeof(Real); // forcing
    myoffset = offset_myrank;
  }

  if (pz4c != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_z4c, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered z4c data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_z4c, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered z4c data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nz4c*sizeof(Real); // z4c u0
    myoffset = offset_myrank;
  } else if (padm != nullptr) {
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(outarray_adm, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered adm data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(outarray_adm, m, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "cell-centered adm data not written correctly"
                    << " to rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*nadm*sizeof(Real); // adm u_adm
    myoffset = offset_myrank;
  }

  // write the general-EOS temperature cache last, one MeshBlock at a time, exactly as
  // the arrays above.  Same loop for hydro and MHD, so it is written once here.
  auto write_wtemp = [&](const auto &a, const char *what) {
    for (int m=0;  m<noutmbs_max; ++m) {
      if (m < noutmbs_min) {
        auto mbptr = Kokkos::subview(a, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at_all(mbptr.data(),mbcnt,myoffset,"Real",
                                          single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << what << " cache not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      } else if (m < pm->nmb_thisrank) {
        auto mbptr = Kokkos::subview(a, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Write_any_type_at(mbptr.data(), mbcnt, myoffset,"Real",
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << what << " cache not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    offset_myrank += nout1*nout2*nout3*sizeof(Real);
    myoffset = offset_myrank;
  };
  // a group of n slabs (a(m, n, k, j, i)): with independent I/O a MeshBlock's slabs are
  // contiguous in memory and in its record, so they go out in one write per MeshBlock (in
  // pieces of at most 1 GiB: ROMIO fails a single request of 2^31 bytes); same bytes as
  // the slab by slab loop
  using PackFn = std::function<void(DvceArray5D<Real> &, int, int)>;
  // (bx: the time2 record's boxes alone, t2bx at offsets t2o, gathered on the host)
  std::vector<Real> gb;
  auto write_group = [&](const auto &a, const int n, const char *what,
                         const PackFn &pk = PackFn(), const bool bx = false) {
    if (n <= 0) return;
    if (IOWrapper::collective) {
      for (int c=0; c<n; ++c) {
        write_wtemp(Kokkos::subview(a, Kokkos::ALL, c, Kokkos::ALL, Kokkos::ALL,
                                    Kokkos::ALL), what);
      }
      resfile.PackFlush();
      prog(what);
      return;
    }
    // (streamed, the time2 record: packed MeshBlock by MeshBlock in windows of nw slabs;
    // with a twin buffer the next window is packed, on the device stream, while this one
    // is written; same bytes)
    const bool st = pk && (a.extent_int(0) < pm->nmb_thisrank || a.extent_int(1) < n);
    const int nw = st ? a.extent_int(1) : n;
    Real *bf[2] = {const_cast<Real *>(a.data()), vett_pin2_.data()};
    const int nbf = (st && vett_pin2_.size() == a.size()) ? 2 : 1;
    std::vector<std::array<int, 2>> wq;
    for (int m=0; m<pm->nmb_thisrank; ++m) {
      for (int w0=0; w0<n; w0+=nw) {wq.push_back({m, w0});}
    }
    auto pack = [&](const int q) {
      DvceArray5D<Real> t(bf[q % nbf], 1, nw, nout3, nout2, nout1);
      Kokkos::deep_copy(DevExeSpace(), t, 0.0);
      pk(t, wq[q][0], wq[q][1]);
    };
    if (st && !wq.empty()) {pack(0);}
    int nflush = static_cast<int>(wq.size());   // (a packed file: each on every rank)
#if MPI_PARALLEL_ENABLED
    if (resfile.Packed() && !single_file_per_rank) {
      MPI_Allreduce(MPI_IN_PLACE, &nflush, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    for (int iq=0; iq<static_cast<int>(wq.size()); ++iq) {
      const int m = wq[iq][0], w0 = wq[iq][1];
      if (st) {
        // (one buffer: packed just before its write)
        if (nbf == 1 && iq > 0) {pack(iq);}
        Kokkos::fence();
        if (nbf == 2 && iq + 1 < static_cast<int>(wq.size())) {pack(iq + 1);}
      }
      const Real *p = st ? bf[iq % nbf]
                      : Kokkos::subview(a, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                        Kokkos::ALL).data();
      IOWrapperSizeT cw = std::min(nw, n - w0)*ncell, o = w0*ncell;
      if (bx) {
        const int c1 = std::min(w0 + nw, n);
        o = t2o[w0];
        cw = t2o[c1-1] + BoxReals(t2bx[c1-1], t2b[c1-1]) - o;
        gb.resize(std::max<IOWrapperSizeT>(cw, 1));
        bool exact = true;
        for (int c = w0; c < c1; ++c) {
          const auto &b = t2bx[c];
          const int n1 = b.hi[2] - b.lo[2] + 1;
          Real *g = gb.data() + (t2o[c] - o);
          float *gf = reinterpret_cast<float *>(g);
          unsigned char *g5 = reinterpret_cast<unsigned char *>(g);
          const int nb = t2b[c];
          if (BoxCells(b) > 0) g[BoxReals(b, nb) - 1] = 0.0;   // (the pad)
          for (int k = b.lo[0]; k <= b.hi[0]; ++k) {
            for (int j = b.lo[1]; j <= b.hi[1]; ++j) {
              const Real *r = p + ((static_cast<IOWrapperSizeT>(c - w0)*nout3 + k)*
                                   nout2 + j)*nout1 + b.lo[2];
              if (nb == 5) {
                int bad = 0;
                for (int i = 0; i < n1; ++i, g5 += 5) {
                  radvet::Rst40::Put(r[i], g5);
                  const double v = radvet::Rst40::Get(g5), w = r[i];
                  bad += (std::memcmp(&v, &w, 8) != 0);
                }
                exact = exact && (bad == 0);
              } else if (nb != static_cast<int>(sizeof(Real))) {
                int bad = 0;
                for (int i = 0; i < n1; ++i) {
                  gf[i] = static_cast<float>(r[i]);
                  bad += (static_cast<Real>(gf[i]) != r[i]) && (r[i] == r[i]);
                }
                exact = exact && (bad == 0);
                gf += n1;
              } else {
                std::copy(r, r + n1, g);
                g += n1;
              }
            }
          }
        }
        if (!exact) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "a restart channel does not hold the values of its "
                    << "type (Time2RstBytes)" << std::endl;
          exit(EXIT_FAILURE);
        }
        p = gb.data();
        for (int c = w0; c < c1 && resfile.Packed(); ++c) {
          const auto &b = t2bx[c];
          if (BoxCells(b) == 0) continue;
          resfile.PackAdd(p + (t2o[c] - o), t2b[c], b.hi[2] - b.lo[2] + 1,
                          b.hi[1] - b.lo[1] + 1, b.hi[0] - b.lo[0] + 1,
                          offset_myrank + m*data_size + t2o[c]*sizeof(Real));
        }
      }
      if (resfile.Packed()) {
        if (!bx) {
          resfile.Write_any_type_at(p, cw, offset_myrank + m*data_size + o*sizeof(Real),
                                    "Real", single_file_per_rank);
        }
        resfile.PackFlush();
        continue;
      }
      for (IOWrapperSizeT q=0; q<cw; q+=(IOWrapperSizeT{1} << 27)) {
        const IOWrapperSizeT c = std::min(cw - q, IOWrapperSizeT{1} << 27);
        if (resfile.Write_any_type_at(p + q, c, offset_myrank + m*data_size +
                                      (o + q)*sizeof(Real), "Real",
                                      single_file_per_rank) != c) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << what << " not written correctly to rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
      }
    }
    for (int iq=static_cast<int>(wq.size()); iq<nflush && resfile.Packed(); ++iq) {
      resfile.PackFlush();
    }
    offset_myrank += (bx ? nt2s : n)*ncell*sizeof(Real);
    myoffset = offset_myrank;
    prog(what);
  };
  resfile.PackFlush();
  prog("the cell and face variables");
  if (wt_hyd) { write_wtemp(outarray_wth, "hydro"); }
  if (wt_mhd) { write_wtemp(outarray_wtm, "mhd"); }
  // the derived cache follows it, same layout, same loop (see outarray_wdp)
  if (wt_hyd) {
    write_wtemp(outarray_wdp, "hydro pressure");
    write_wtemp(outarray_wdg, "hydro Gamma_1");
  }
  if (wt_mhd) {
    write_wtemp(outarray_wdpm, "mhd pressure");
    write_wtemp(outarray_wdgm, "mhd Gamma_1");
  }
  // and the warm-start history behind that, same layout, same loop
  if (nwarm > 0) { write_wtemp(outarray_wm1, "rt warm start"); }
  if (nwarm > 1) { write_wtemp(outarray_wm2, "rt warm start 2"); }
  // and the implicit_predictor increment behind that, one slab per channel
  write_group(outarray_vetp, npred, "rad_vet predictor");
  // and the sdirk2 slope behind that
  write_group(outarray_vett, nt2, "rad_vet sdirk2 slope",
              [&](DvceArray5D<Real> &t, int m, int w0) {
                pradvet->Time2RstPack(t, 1, m, w0);}, !t2bx.empty());
  // and the internal energy last of all (kEintRstMagic)
  if (we_hyd) { write_wtemp(outarray_weh, "hydro internal energy"); }
  // (w0's IDN, IVX, IVY, IVZ are its first 4 channels: contiguous per MeshBlock)
  write_group(outarray_wpv, we_hyd ? 4 : 0, "hydro w0 density and velocities");
  if (we_mhd) { write_wtemp(outarray_wem, "mhd internal energy"); }
  // and the implicit-ck state behind it (utils/two_stream_ck_rst.hpp)
  for (int n=0; n<nck; ++n) {
    write_wtemp(Kokkos::subview(outarray_ck, n, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                Kokkos::ALL), "ck restart state");
  }
  // and the thin_relax closure memory last of all (kVetCtrRstMagic)
  // and the rad_signal_speed inputs behind it (kVetRssRstMagic)
  write_group(outarray_vets, nrss, "rad_signal_speed inputs",
              [&](DvceArray5D<Real> &t, int m, int) {
                pradvet->RssRstPack(t, 1, pradvet->RssRstMode(), m);});
  // and the vet_gd_async pending source behind it (kVetVgdRstMagic)
  // and the am_vector spin (+ amk1) behind it (hydro::kAmSpinRstMagic)
  write_group(outarray_ams, nams, "am_vector spin");
  // and the per-cell pgen slabs behind it (kPgenSlabRstMagic)
  write_group(outarray_pgs, npgs, "pgen slab");
  // and the rad_vet applied face fluxes last of all (kVetFaxRstMagic)
  write_group(outarray_fax, nfax, "rad_vet applied face flux");
  // and the vet_x1_periodic warm-start plane behind them (kVetX1eRstMagic)
  write_group(outarray_x1e, nx1e, "rad_vet vet_x1 warm start");
  // and the ray_fvc planes last (kVetFvcRstMagic)
  write_group(outarray_fvc, nfvc, "rad_vet ray_fvc planes");
  // behind all records: the lag of the light on its lines (ray_trk)
  if (pradvet != nullptr) {
    pradvet->TrkLagWrite(resfile, trk_at, single_file_per_rank);
    prog("the light's lag");
  }

  // close file, clean up
  resfile.Close(single_file_per_rank);
  prog("all (file closed)");
  if (wd.joinable()) {
    { std::lock_guard<std::mutex> lk(wmx); wdone = true; }
    wcv.notify_all();
    wd.join();
  }
  // drop the host staging copies (filled again by the next LoadOutputData,
  // whose Kokkos::realloc allocates anew anyway): on a unified-memory APU (MI300A) they
  // held a full second copy of the restart data in HBM for the rest of the run
  outarray = HostArray5D<Real>();
  outarray_hyd = outarray_mhd = outarray_rad = outarray_vet = outarray_force =
      outarray_z4c = outarray_adm = outarray_ck = outarray_vetp = outarray_vett =
      outarray_vets =
      outarray_ams = outarray_pgs = outarray_fax = outarray_x1e = outarray_wpv =
      HostArray5D<Real>();
  outarray_fvc = HostArray5D<Real>();
  outarray_vett_d = DvceArray5D<Real>();
  vett_pin_ = decltype(vett_pin_)();
  vett_pin2_ = decltype(vett_pin_)();
  // HrTdRstTo's chunk, kept through the dump (with I^n made, vgd_tdr is scratch only;
  // before, it may hold a restart's pending I^n)
  if (pradvet != nullptr && pradvet->vgd_tds.is_allocated()) {
    pradvet->vgd_tdr = DvceArray5D<Real>();
  }
  rst_keep_.clear();
  outarray_vetf = outarray_vetf2 = outarray_vetf3 = outarray_wth = outarray_wtm =
      outarray_wdp = outarray_wdg = outarray_wdpm = outarray_wdgm = outarray_weh =
      outarray_wem = outarray_wm1 = outarray_wm2 = HostArray4D<Real>();
  outfield.x1f = outfield.x2f = outfield.x3f = HostArray4D<Real>();


  return;
}
