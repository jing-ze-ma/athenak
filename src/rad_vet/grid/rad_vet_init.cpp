//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_init.cpp
//! \brief arrays of the solve, and SolveArgs, what the kernels read.
//!
//!  called from: rad_vet_update.cpp (DevArgs), rad_vet_advect.cpp, rad_vet_rhs.cpp
//!  (DevArgs), rad_vet_facecoef.cpp (DevArgs) and others
//!  calls into: rad_vet_geometry.cpp, rays/ray_source.cpp, rays/ray_setup_cart.cpp
//!  (RaySlabSelect), rad_vet_reference.cpp (FrefSlots) and others

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <type_traits>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/dt_retry.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/p_ledger.hpp"
#include "utils/scratch_view.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::InitArrays
//! \brief allocates the arrays of the solve and checks that the setup is supported

void RadiationVet::InitArrays() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int n1 = indcs.nx1 + 2*indcs.ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  int nmb = pmy_pack->nmb_thispack;
  if (!cln_cip) {
    RV_REALLOC(cln_s, nmb, NumClosureSlots(pmy_pack->pmesh->use_cubed_sphere, true) +
               (cln_bth ? CLN_NBT : 0) + CLN_NSF,
               n3, n2, n1);
  }
  if (cln_phion && cln_phic.extent_int(0) != nmb) {
    RV_REALLOC(cln_phic, nmb, 3, n3, n2, n1);
  }
  RV_REALLOC(cln_v, nmb, 3, n3, n2, n1);
  cln_w.s = DvceArray5D<Real>();
  RV_REALLOC(cln_w.s, nmb, CLW_NS, n3, n2, n1);
  // mem_arena: cln_w.o is made at the first solve, over the intensities (BindWorkVecs)
  cln_wo_nc = (pmy_pack->pmesh->use_cubed_sphere ? CLW_NX : CLW_NXF) - CLW_NS;
  cln_w.o = DvceArray5D<Real>();
  if (!marena_on) RV_REALLOC(cln_w.o, nmb, cln_wo_nc, n3, n2, n1);
  cln_w.ns = CLW_NS;
  // opacities at the iterate's T where they depend on it (tables, powerlaw T exponent)
  cln_opt = !opac_zero && (opacity_type == VET_OPAC_TABLE ||
            (opacity_type != VET_OPAC_CONST && opac_b != 0.0));
  cln_xqs = CLF_NF;   // clean_stag_xdonor's q
  const int nfx = CLF_NO;
  Kokkos::deep_copy(cln_w.s, 0.0);
  Kokkos::deep_copy(cln_w.o, 0.0);
  for (FaceVars *f : {&cln_fc1, &cln_fc2, &cln_fc3}) {
    RV_REALLOC(f->s, nmb, CLF_NS, n3, n2, n1);
    Kokkos::deep_copy(f->s, 0.0);
    // (mem_arena: a shape only; BindWorkVecs puts it over the intensities, MemArenaOwn)
    if (marena_on) {
      f->o = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, nfx - CLF_NS, n3, n2,
                               n1);
      continue;
    }
    RV_REALLOC(f->o, nmb, nfx - CLF_NS, n3, n2, n1);
    Kokkos::deep_copy(f->o, 0.0);
  }
  for (int d = 0; d < 3 && cln_rstd.extent_int(0) == nmb; ++d) {
    auto fc = (d == 0) ? cln_fc1 : ((d == 1) ? cln_fc2 : cln_fc3);   // from a restart
    auto AL = Kokkos::ALL;
    Kokkos::deep_copy(Kokkos::subview(fc.s, AL, CLF_N + 3, AL, AL, AL),
                      Kokkos::subview(cln_rstd, AL, d, AL, AL, AL));
    Kokkos::deep_copy(Kokkos::subview(fc.s, AL, CLF_KD, AL, AL, AL),
                      Kokkos::subview(cln_rstd, AL, 3 + d, AL, AL, AL));
  }
  if ((force_ref == VET_FREF_CLEAN || fref_lvl) &&
      cln_fref.extent_int(0) != nmb) {   // unless a restart has read it
    RV_REALLOC(cln_fref, nmb, FrefSlots(), n3, n2, n1);
  }
  if (marena_on) {
    // (as cln_fc*.o; FaceDonor leaves 7-point rows, PreconditionerSetup.  Cubed sphere:
    // the lateral stress comes through its sums)
    cln_st = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb,
                               pmy_pack->pmesh->multi_d ? 7 : CLN_ST, indcs.nx3,
                               indcs.nx2, indcs.nx1);
  } else {
    RV_REALLOC(cln_st, nmb, CLN_ST, indcs.nx3, indcs.nx2, indcs.nx1);
  }
  if (cln_ysum) RV_REALLOC(cln_yl, nmb, LatSlots(pmy_pack->pmesh), n3, n2, n1);
  if (marena_on && pmy_pack->pmesh->multi_d) {   // (as cln_fc*.o, and made with them)
    cln_ps = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, 6, n3, n2, n1);
  }
  // multigrid levels of the preconditioner: halve x2 and x3 while the tile's are even,
  // down to one line a tile; solver_mg_levels coarse levels at most (x1 is never halved)
  std::array<int, 3> nc = {indcs.nx1, indcs.nx2, indcs.nx3};
  if (cln_mgt[0] == 0) cln_mgt = nc;   // layout_tile: the tiles' cells
  std::array<int, 3> tc = cln_mgt;
  while (static_cast<int>(cln_mgn.size()) < cln_mgnl) {
    bool coarser = false;
    for (int d = 1; d < 3; ++d) {
      if (tc[d] % 2 == 0) {
        nc[d] /= 2;
        tc[d] /= 2;
        coarser = true;
      }
    }
    if (!coarser) break;
    cln_mgn.push_back(nc);
    // (a ghost line all round: MgEdges)
    cln_mg.emplace_back("cln_mg", nmb, CLS_N, nc[2] + ((indcs.nx3 > 1) ? 2 : 0),
                        nc[1] + ((indcs.nx2 > 1) ? 2 : 0), nc[0]);
  }
  // a restart may have read t^n and the end of the last step
  const int ns = cln_s.extent_int(1), c3 = indcs.nx3, c2 = indcs.nx2, c1 = indcs.nx1;
  if (cln_mn.extent_int(0) != nmb) RV_REALLOC(cln_mn, nmb, ns, c3, c2, c1);
  if (cln_mc.extent_int(0) != nmb) RV_REALLOC(cln_mc, nmb, ns, c3, c2, c1);
  if (cln_mo.extent_int(0) != nmb) RV_REALLOC(cln_mo, nmb, ns, c3, c2, c1);
  // (1: the whole line, until three sets are there)
  if (cln_lc.extent_int(0) != nmb) {
    cln_lc = DvceArray4D<float>("cln_lc", nmb, c3, c2, c1);
    Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);
  }
  if (cln_ln.extent_int(0) != nmb) {
    cln_ln = DvceArray4D<float>("cln_ln", nmb, c3, c2, c1);
    Kokkos::deep_copy(DevExeSpace(), cln_ln, 1.0f);
  }
  if (cln_lg.extent_int(0) != nmb) {
    cln_lg = DvceArray5D<Real>("cln_lg", nmb, 3, n3, n2, n1);
  }
  if (cln_loc) LocalArrays();
  Mesh *pm = pmy_pack->pmesh;
  // boundaries: open (bath, beam; outflow without a bath), reflect, periodic and an
  // imposed x1 flux, the face's whole energy flux with no E weights (FaceWeights,
  // FaceSource); the inner half cell absorbs its momentum (FaceMomentumChange)
  const int bc[6] = {ibc_x1min, ibc_x1max, ibc_x2min, ibc_x2max, ibc_x3min, ibc_x3max};
  for (int s = 0; s < 6; ++s) {
    const bool flux = bc[s] == VET_IBC_FLUX || (bc[s] == VET_IBC_X2FLUX && ifx2_on);
    if (!(bc[s] == VET_IBC_MARSHAK || bc[s] == VET_IBC_OUTFLOW ||
          bc[s] == VET_IBC_REFLECT || bc[s] == VET_IBC_PERIODIC || (flux && s < 2))) {
      RadVetFatal("<rad_vet>/implicit_bc_* with scheme = clean: auto | marshak | outflow "
                  "| " "reflect | periodic, flux (x1); not efix");
    }
  }
  if (iebath_hi_col_on) {
    RadVetFatal("scheme = clean has no per-column outer bath");
  }
  if (force_ref == VET_FREF_WB_ARAD && !fref_wsplit) {
    RadVetFatal("<rad_vet>/force_reference = wb_arad with scheme = clean needs the "
                "reference work given by the problem generator (force_reference_work = "
                "split)");
  }
  if (pm->use_cubed_sphere) {
    // an even panel resolution keeps cell centres off the z axis (CsFrame)
    bool odd = false;   // (every x1 row's panel resolution)
    for (int r = 0; r < std::max(pm->lay_nrow, 1); ++r) {
      odd = odd || (pm->mesh_indcs.nx2/pm->LayF(r)) % 2 != 0;
    }
    if (!(vgd_on || cln_loc) || odd) {
      RadVetFatal("<rad_vet>/scheme = clean on the cubed sphere needs the rays "
                  "(closure = sc) and an even <mesh>/nx2");
    }
    CsGeometry();
    cln_init = true;
    return;
  }
  if (pm->use_spherical_polar) {
    if (!vgd_on && !cln_loc) {
      RadVetFatal("<rad_vet>/scheme = clean on spherical polar needs the rays "
                  "(closure = sc)");
    }
    // (implicit_flux_beam = halfrange has no effect)
    impl_beam_hr = false;
    cln_init = true;
    return;
  }
  if (!vet_cart && !cln_loc) {
    RadVetFatal("<rad_vet>/scheme = clean on a Cartesian mesh needs the rays "
                "(closure = sc)");
  }
  // the formal solution provides the half-range sums (not C1: vet_thsw writes -1)
  impl_beam_hr = true;
  cln_init = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SolveBegin
//! \brief once per solve, before the closure: arrays, the direction sets and half ranges
//! a restart needs, the first cycle's face fluxes

void RadiationVet::SolveBegin() {
  if (!cln_init) InitArrays();
  // the direction set first (a restart's first solve reads it before any build; Cartesian
  // sc rays, as TraceRays: a moving gas's beta needs their exchange)
  if ((vgd_on || vet_cart) && !vray_ready) {
    if (!vgd_on && vgd_slab < 0) RaySlabSelect();
    VetRayInit();
  }
  FluidRef fl = FluidRef::Get(pmy_pack);
  cln_feedback = gas_feedback && fl.on;
  // (a moving gas: the rays' and ThinG's beta, of this solve's start gas; VetRayBeta)
  if (cln_feedback && vray_ready && pmy_pack->pmesh->time != vray_bft) {
    VetRayBeta();
    vray_bft = pmy_pack->pmesh->time;
  }

  // 1. starting face fluxes on the first cycle (restarts carry them)
  if (!cln_faces_set) {
    cln_faces_set = true;
    if (pmy_pack->pmesh->ncycle == 0) {
      InitFaceFluxes();
      // (the cell means move sum V F/c^2 at O(dx^2) unless symmetric: a rebase)
      p_ledger::Rebase(pmy_pack->pmesh);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn SolveArgs RadiationVet::MakeArgs
//! \brief collects the arrays and constants the device functions need

SolveArgs RadiationVet::MakeArgs() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  SolveArgs x;
  x.cs = cln_s;
  x.w = cln_w;
  x.fc[0] = cln_fc1;
  x.fc[1] = cln_fc2;
  x.fc[2] = cln_fc3;
  x.beam = ibm_f;
  x.bstress = ibm_s;
  x.h = dt_sub;
  x.c = c_light;
  for (int d = 0; d < 3; ++d) x.idx[d] = 1.0/MeshBlock0Dx(d);
  x.lay = pmy_pack->pmesh->layered;
  if (x.lay && cln_lidx.extent_int(0) != pmy_pack->nmb_thispack) {
    RV_REALLOC(cln_lidx, pmy_pack->nmb_thispack, 3);   // (once: static mesh)
    auto h = Kokkos::create_mirror_view(cln_lidx);
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      const int r = pmy_pack->pmesh->lloc_eachmb[pmy_pack->gids + m].lx1;
      for (int d = 0; d < 3; ++d) h(m,d) = 1.0/MeshBlock0Dx(d, r);
    }
    Kokkos::deep_copy(cln_lidx, h);
  }
  x.lidx = cln_lidx;
  if (cln_ccnt.extent_int(0) != VET_CC_N) RV_REALLOC(cln_ccnt, VET_CC_N);
  x.ccnt = otab.cnt = cln_ccnt;
  const int bc[6] = {ibc_x1min, ibc_x1max, ibc_x2min, ibc_x2max, ibc_x3min, ibc_x3max};
  // an outflow face is the open one without an entering bath
  for (int s = 0; s < 6; ++s) {
    x.bc[s] = (bc[s] == VET_IBC_X2FLUX) ? VET_IBC_FLUX :
              ((bc[s] == VET_IBC_OUTFLOW) ? VET_IBC_MARSHAK : bc[s]);
  }
  x.rfl = false;
  for (int s = 0; s < 6; ++s) x.rfl = x.rfl || x.bc[s] == VET_IBC_REFLECT;
  x.iflux[0] = iflux_x1min;
  x.iflux[1] = iflux_x1max;
  x.ifx2[0] = ifx2_lo;
  x.ifx2[1] = ifx2_hi;
  x.mbc = pmy_pack->pmb->mb_bcs.d_view;
  for (int n = 0; n < 6; ++n) x.ebath[n] = 0.0;
  x.ebath[0] = iebath_x1min;
  x.ebath[1] = iebath_x1max;
  for (int s = 0; s < 2; ++s) x.ebath[s] *= (bc[s] != VET_IBC_OUTFLOW);
  x.hin = vgd_hin;
  x.use_beam = (ibm_n > 0);
  x.feedback = cln_feedback;
  x.slp = cln_slip.size() > 0;
  x.slip = cln_slip;
  x.mg = MlatSolve();
  if (x.mg) x.mf = pmy_pack->phydro->pmlat->fi;
  x.vzero = cln_vzero;
  x.hi = false;
  x.fa = false;
  x.fwc = false;
  x.xop = cln_xop;
  x.fcell = cln_fcell;
  x.fray = cln_fray;
  x.fs = false;
  x.xq = cln_xd_on ? cln_xqs : -1;
  x.op = opac;
  x.nf = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  x.is = indcs.is;
  x.ie = indcs.ie;
  x.js = indcs.js;
  x.je = indcs.je;
  x.ks = indcs.ks;
  x.ke = indcs.ke;
  x.multi_d = pmy_pack->pmesh->multi_d;
  x.three_d = pmy_pack->pmesh->three_d;
  x.sph = pmy_pack->pmesh->use_spherical_polar;
  // (no ray cut: the cut in force, also on a restart before its first RayCut)
  x.icd = (x.sph || pmy_pack->pmesh->use_cubed_sphere) && !(cln_rcut_on && cln_rcut > 0);
  auto &ms = pmy_pack->pmesh->mesh_size;
  x.cseam = (pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic)
            ? 0.5/tan(ms.x2min) + 0.5/tan(ms.x2max) : 0.0;   // (read on that wrap only)
  x.cub = pmy_pack->pmesh->use_cubed_sphere;
  x.str1 = pmy_pack->pmesh->cart_str1;
  x.geo = x.sph || x.cub || x.str1;
  x.edep = cln_edep;
  x.sfo = cln_sfo;
  x.sfs = cln_s.extent_int(1) - CLN_NSF;
  x.kd = cln_kd;
  x.bsl = cln_bth ? cln_s.extent_int(1) - CLN_NSF - CLN_NBT : -1;
  // (the rays book the r faces' exact sums, so a thin cell's radial F is their area mean,
  // not c E times the cell's own flux factor F_w/J_w, which carries the rays' cell J
  // through E's denominator)
  x.bkff = (x.sph || x.cub) && !cln_loc;   // (m1: the cell's own row, M1Rates)
  x.x1w = pmy_pack->pmesh->X1Uneven();
  x.x2w = pmy_pack->pmesh->use_grid_stretch_theta;
  x.ys = !x.cub && cln_ysum;
  x.yl = cln_yl;
  if (x.sph || x.str1) {
    auto *pc = pmy_pack->pcoord;
    x.vol = pc->volume;
    x.area[0] = pc->area.x1f;
    x.area[1] = pc->area.x2f;
    x.area[2] = pc->area.x3f;
    x.dxf[0] = pc->dxface.x1f;
    x.dxf[1] = pc->dxface.x2f;
    x.dxf[2] = pc->dxface.x3f;
    x.x1v = pc->x1v;
    x.x1f = pc->xx1f;
  }
  if (x.sph) {
    auto *pc = pmy_pack->pcoord;
    x.x2v = pc->x2v;
    x.x2f = pc->xx2f;
    const int nmb = pmy_pack->nmb_thispack, n2 = pc->x2v.extent_int(1);
    if (x.sph && (cln_tg.extent_int(0) != nmb || cln_tg.extent_int(2) != n2 + 1)) {
      RV_REALLOC(cln_tg, nmb, 4, n2 + 1);   // (once: the trig of theta, per j)
      auto tg = cln_tg;
      auto x2v = pc->x2v, x2f = pc->xx2f;
      par_for("cln_tg", DevExeSpace(), 0, nmb - 1, 0, n2,
      KOKKOS_LAMBDA(const int m, const int j) {
        if (j < n2) {
          tg(m,0,j) = tan(x2v(m,j));
          tg(m,2,j) = sin(x2v(m,j));
        }
        tg(m,1,j) = tan(x2f(m,j));
        tg(m,3,j) = sin(x2f(m,j));
      });
    }
    x.tg = cln_tg;
    if (vgd_wsg) {   // (the seam's mirrored ghost geometry, any ray frame)
      if (cln_sgv.extent_int(0) != nmb) {SeamImage();}
      x.vol = cln_sgv;
      x.area[0] = cln_sga0;
      x.area[1] = cln_sga1;
      x.dxf[1] = cln_sgd1;
      x.dxf[2] = cln_sgd2;
      x.x2v = cln_sgx;
      x.tg = cln_sgtg;
    }
  }
  if (x.cub) {
    x.vol = pmy_pack->pcoord->volume;
    x.ae0 = pmy_pack->pcoord->area.x1f;
    x.cfa = vgd_cfa;
    for (int d = 0; d < 3; ++d) {
      x.area[d] = cln_ga[d];
      x.dxf[d] = cln_gd[d];
    }
    x.g = cln_gn;
    x.x1v = pmy_pack->pcoord->x1v;
    x.x1f = pmy_pack->pcoord->xx1f;
  }
  FluidRef fl = FluidRef::Get(pmy_pack);
  x.etg = fl.on && fl.use_etotgrav;
  x.mhd = fl.on && fl_mhd;
  x.phi = fl.phicc0;
  x.loc = cln_loc;
  if (cln_loc == CLN_M1) x.sl = loc_p;
  x.emag = emag0;
  return x;
}

//----------------------------------------------------------------------------------------
//! \fn const void *RadiationVet::DevCopy
//! \brief device copy (slot s < 8, n <= 8 KB) of an argument struct for non-inlined
//! device calls: read in place, not copied to every thread's stack as a capture is

const void *RadiationVet::DevCopy(const void *p, const size_t n, const int s) {
  // (host builds too: the copy outlives the struct)
  constexpr size_t slot = 8192;
  if (n > slot || s < 0 || s >= 8) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "DevCopy: " << n << " bytes in slot " << s
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (cln_xdev.extent(0) == 0) RV_REALLOC(cln_xdev, 8*slot);
  // the slot holds these bytes already (only DevCopy writes it): no copy
  std::string &last = cln_xdev_h[s];
  if (last.size() == n && std::memcmp(last.data(), p, n) == 0) {
    return cln_xdev.data() + s*slot;
  }
  last.assign(static_cast<const char *>(p), n);
  Kokkos::View<const char *, HostMemSpace, Kokkos::MemoryUnmanaged>
      h(static_cast<const char *>(p), n);
  auto d = Kokkos::subview(cln_xdev, std::make_pair(s*slot, s*slot + n));
#if defined(KOKKOS_ENABLE_CUDA)
  // (CUDA: in stream order, no fence; a small pageable copy is staged at the call)
  Kokkos::deep_copy(DevExeSpace(), d, h);
#else
  Kokkos::deep_copy(d, h);
#endif
  return cln_xdev.data() + s*slot;
}

const SolveArgs *RadiationVet::DevArgs(const SolveArgs &x, const int s) {
  return SolveDev(x, s);
}

}  // namespace radvet
