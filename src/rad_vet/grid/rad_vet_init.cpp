//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_init.cpp
//! \brief arrays of the solve, the device memory arena shared with the rays, and
//! SolveArgs, what the kernels read.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "hydro/hydro.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/p_ledger.hpp"
#include "utils/scratch_view.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

namespace {
// ScratchView keys carved over the intensities (ScratchCarve): each use writes what it
// reads within one call, with no closure build inside it: the write-back's layer and L_z
// sums (LayerShare, WriteBack); the layer interface's matched fluxes (LayerOperatorMatch,
// LayerSlopeRHS); the ring channels of the cell F rows (HrCellFlux); pdv_implicit's p v
// faces (PdvHydro, PdvStage); the write-back's (WriteBack); the cell F, L_z and flux cap
// rows (HrCellFlux, FluxConeState, FloorGasCap); the thin h (FaceCoefficients).  A
// build's scratch above the intensities shares their memory (MemArenaBind)
const char *const kCarve[] = {"cln_lsh", "cln_lzw", "cln_lzq", "cln_lay", "cln_lays",
                              "cln_hrrg", "cln_pdvq", "cln_pdvf", "cln_ekdp", "cln_fcx",
                              "cln_thinh", "cln_lxx", "fcap_lxi", "fcap_lxx", "cln_hnd"};
}  // namespace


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
    Kokkos::realloc(cln_s, nmb, NumClosureSlots(pmy_pack->pmesh->use_cubed_sphere, true),
                    n3, n2, n1);
  }
  if (cln_phic.extent_int(0) != nmb) {
    Kokkos::realloc(cln_phic, nmb, 3, n3, n2, n1);
  }
  Kokkos::realloc(cln_v, nmb, 3, n3, n2, n1);
  // cubed sphere: the shared faces' slots of the face tie (CsFaceTie)
  if (pmy_pack->pmesh->use_cubed_sphere) Kokkos::realloc(cln_vf, nmb, 18, n3, n2, n1);
  // mem_arena: the shared slots follow cln_w.o (BindWorkVecs), unless the closure is
  // built inside the solve (closure_form = extrap1)
  cln_w.s = DvceArray5D<Real>();
  if (!marena_on || cln_extrap) {
    Kokkos::realloc(cln_w.s, nmb, CLW_NS, n3, n2, n1);
  }
  // mem_arena: cln_w.o is made at the first solve, over the intensities (BindWorkVecs)
  cln_wo_nc = CLW_NX - CLW_NS;
  cln_w.o = DvceArray5D<Real>();
  if (!marena_on) Kokkos::realloc(cln_w.o, nmb, cln_wo_nc, n3, n2, n1);
  cln_w.ns = CLW_NS;
  // opacities at the iterate's T where they depend on it (tables, powerlaw T exponent)
  cln_opt = !opac_zero && (opacity_type == VET_OPAC_TABLE ||
            (opacity_type != VET_OPAC_CONST && opac_b != 0.0));
  cln_xqs = CLF_NF;   // clean_stag_xdonor's q
  const int nfx = CLF_NF + 3;
  Kokkos::deep_copy(cln_w.s, 0.0);
  Kokkos::deep_copy(cln_w.o, 0.0);
  for (FaceVars *f : {&cln_fc1, &cln_fc2, &cln_fc3}) {
    // no face drag slots (CLF_DB, CLF_DQ)
    Kokkos::realloc(f->s, nmb, CLF_DB, n3, n2, n1);
    Kokkos::deep_copy(f->s, 0.0);
    // (mem_arena: a shape only; BindWorkVecs puts it over the intensities, MemArenaOwn)
    if (marena_on) {
      f->o = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, nfx - CLF_NS, n3, n2,
                               n1);
      continue;
    }
    Kokkos::realloc(f->o, nmb, nfx - CLF_NS, n3, n2, n1);
    Kokkos::deep_copy(f->o, 0.0);
  }
  for (int d = 0; d < 3 && cln_nda; ++d) {   // (face_closure = nda: zero, no cone)
    Kokkos::realloc(cln_nda3[d], nmb, NDA_N + cln_wcone, n3, n2, n1);
    Kokkos::deep_copy(cln_nda3[d], 0.0);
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
    Kokkos::realloc(cln_fref, nmb, (force_ref != VET_FREF_CLEAN) ? 9 : 3, n3, n2, n1);
  }
  if (marena_on && (!pmy_pack->pmesh->use_cubed_sphere || cln_ring == 1)) {
    cln_st = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, CLN_ST, indcs.nx3,
                               indcs.nx2, indcs.nx1);   // (as cln_fc*.o)
  } else {
    Kokkos::realloc(cln_st, nmb, CLN_ST, indcs.nx3, indcs.nx2, indcs.nx1);
  }
  if (cln_ysum) Kokkos::realloc(cln_yl, nmb, 9, n3, n2, n1);
  // multigrid levels of the preconditioner: halve x2 and x3 where the tile's are even
  // (>= 4), solver_mg_levels coarse levels at most (x1 is never halved)
  std::array<int, 3> nc = {indcs.nx1, indcs.nx2, indcs.nx3};
  if (cln_mgt[0] == 0) cln_mgt = nc;   // layout_tile: the tiles' cells
  std::array<int, 3> tc = cln_mgt;
  while (static_cast<int>(cln_mgn.size()) < cln_mgnl) {
    bool coarser = false;
    for (int d = 1; d < 3; ++d) {
      if (tc[d] >= 4 && tc[d] % 2 == 0) {
        nc[d] /= 2;
        tc[d] /= 2;
        coarser = true;
      }
    }
    if (!coarser) break;
    cln_mgn.push_back(nc);
    cln_mg.emplace_back("cln_mg", nmb, CLS_N, nc[2], nc[1], nc[0]);
  }
  if (cln_extrap) {
    // a restart may have read t^n and the end of the last step
    const int ns = cln_s.extent_int(1), c3 = indcs.nx3, c2 = indcs.nx2, c1 = indcs.nx1;
    if (cln_mn.extent_int(0) != nmb) Kokkos::realloc(cln_mn, nmb, ns, c3, c2, c1);
    if (cln_mc.extent_int(0) != nmb) Kokkos::realloc(cln_mc, nmb, ns, c3, c2, c1);
    if (cln_mo.extent_int(0) != nmb) Kokkos::realloc(cln_mo, nmb, ns, c3, c2, c1);
    if (RingHb() && cln_hbx.extent_int(1) != nmb) {
      Kokkos::realloc(cln_hbx, 4, nmb, c3, c2, 8);
    }
  }
  Mesh *pm = pmy_pack->pmesh;
  if (pm->multilevel) {
    RadVetFatal("<rad_vet>/scheme = clean currently needs a uniform mesh");
  }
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
  // a rotating set (RotAvgParse): on a 2-D axisymmetric mesh it turns about z
  if (vgd_on && ScRotOn() && vgd_rot3 && !pm->three_d) {
    RadVetFatal("<rad_vet>/vet_gd_rotate_dt: a rotating set on a 2-D axisymmetric mesh "
                "turns about the z axis");
  }
  if (pm->use_cubed_sphere) {
    // rays: vet_gd's (clean_rays = sc: its band, ScCsSweep); an even panel resolution
    // keeps cell centres off the z axis (CsFrame)
    bool odd = false;   // (every x1 row's panel resolution)
    for (int r = 0; r < std::max(pm->lay_nrow, 1); ++r) {
      odd = odd || (pm->mesh_indcs.nx2/pm->LayF(r)) % 2 != 0;
    }
    if (!vgd_on || odd) {
      RadVetFatal("<rad_vet>/scheme = clean on the cubed sphere needs the rays "
                  "(closure = sc) and an even <mesh>/nx2");
    }
    CsGeometry();
    cln_init = true;
    return;
  }
  if (pm->use_spherical_polar) {
    // rays: vet_gd's fixed direction set swept from the first shell
    if (!vgd_on) {
      RadVetFatal("<rad_vet>/scheme = clean on spherical polar needs the rays "
                  "(closure = sc)");
    }
    // theta walls: vet_gd_theta_wall or the mesh's (rad_vet.cpp); the sweep starts at the
    // first shell or the ray cut (vray_icut); no solve reads the half-range ratios vgd_hr
    // (implicit_flux_beam = halfrange has no effect)
    impl_beam_hr = false;
    cln_init = true;
    return;
  }
  if (!vet_sc || !vet_full) {
    RadVetFatal("<rad_vet>/scheme = clean on a Cartesian mesh needs "
                "vet_tensor = full");
  }
  // the formal solution provides the half-range sums (not C1: vet_thsw writes -1)
  impl_beam_hr = true;
  cln_init = true;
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
    Kokkos::realloc(cln_lidx, pmy_pack->nmb_thispack, 3);   // (once: static mesh)
    auto h = Kokkos::create_mirror_view(cln_lidx);
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      const int r = pmy_pack->pmesh->lloc_eachmb[pmy_pack->gids + m].lx1;
      for (int d = 0; d < 3; ++d) h(m,d) = 1.0/MeshBlock0Dx(d, r);
    }
    Kokkos::deep_copy(cln_lidx, h);
  }
  x.lidx = cln_lidx;
  if (cln_ccnt.extent_int(0) != VET_CC_N) Kokkos::realloc(cln_ccnt, VET_CC_N);
  x.ccnt = otab.cnt = cln_ccnt;
  const int bc[6] = {ibc_x1min, ibc_x1max, ibc_x2min, ibc_x2max, ibc_x3min, ibc_x3max};
  // an outflow face is the open one without an entering bath
  for (int s = 0; s < 6; ++s) {
    x.bc[s] = (bc[s] == VET_IBC_X2FLUX) ? VET_IBC_FLUX :
              ((bc[s] == VET_IBC_OUTFLOW) ? VET_IBC_MARSHAK : bc[s]);
  }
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
  x.vzero = cln_vzero;
  x.hi = false;
  x.mcl = false;
  x.fa = false;
  x.fwc = false;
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
  x.pld = cln_pld || !(x.sph || x.cub);   // (face_average)
  x.rld = cln_rld;
  x.fsf = cln_fsf;
  x.fdb = cln_fdb;
  x.nda = cln_nda;
  x.wcone = cln_wcone;
  for (int d = 0; d < 3; ++d) x.nb[d] = cln_nda3[d];
  x.x1w = pmy_pack->pmesh->X1Uneven();
  x.x2w = pmy_pack->pmesh->use_grid_stretch_theta;
  x.ys = !x.cub && cln_ysum;
  x.lwb = x.cub && cln_latwb;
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
      Kokkos::realloc(cln_tg, nmb, 4, n2 + 1);   // (once: the trig of theta, per j)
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
    if (vgd_wst) {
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
  if (cln_xdev.extent(0) == 0) Kokkos::realloc(cln_xdev, 8*slot);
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

//========================================================================================
// device memory arena (vet_gd intensities, clean work vectors over them)

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaInit
//! \brief enables the arena with vet_gd; allocates iw (not in the arena: some of its
//! channels live across a ScBuild)

void RadiationVet::MemArenaInit(ParameterInput *pin, const int nmb, const int niw,
                                const int n3, const int n2, const int n1) {
  // (the gd rays are built as the extrap1 closure, once per step, read only by its
  // moments)
  marena_on = vgd_on;
  Kokkos::realloc(iw, nmb, niw, n3, n2, n1);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::MemArenaRays
//! \brief binds a.d (n Reals) into the arena after the previous intensity array;
//! false: not bound, the caller allocates a.d

bool RadiationVet::MemArenaRays(ScRag &a, const int64_t n) {
  if (!marena_on || marena_sealed) return false;
  const int64_t off = marena_sw;
  const int64_t need = off + n;
  MemArenaGrow(need, false);   // (the earlier array holds zeros, as a new arena)
  a.d = DvceArray1D<Real>(marena.data() + off, n);
  marena_sw = need + ((64 - (need % 64)) % 64);   // 64-Real alignment
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaGrow
//! \brief grows the arena to need Reals and rebinds the views in it (same offsets);
//! keep: copy the old contents, else free the old allocation first, nothing copied

void RadiationVet::MemArenaGrow(const int64_t need, const bool keep) {
  const int64_t have = static_cast<int64_t>(marena.extent(0));
  if (need <= have) return;
  if (marena_k2live && !keep) RadVetFatal("<rad_vet> mem_arena: a regrow drops K2");
  Kokkos::fence();
  const Real *o0 = marena.data(), *o1 = marena.data() + have;
  if (!keep) marena = DvceArray1D<Real>();
  DvceArray1D<Real> nb("vet_arena", need);
  if (have > 0 && keep) {
    Kokkos::deep_copy(Kokkos::subview(nb, std::make_pair(int64_t(0), have)), marena);
  }
  ScRag *bound[2] = {&vgd_i, &vgd_i_xb};
  for (ScRag *b : bound) {
    if (have > 0 && b->d.data() != nullptr && b->d.data() >= o0 && b->d.data() < o1) {
      b->d = DvceArray1D<Real>(nb.data() + (b->d.data() - o0), b->d.extent(0));
    }
  }
  for (DvceArray5D<Real> *w : {&cln_w.o, &cln_w.s}) {   // bound by BindWorkVecs
    if (have > 0 && w->data() != nullptr && w->data() >= o0 && w->data() < o1) {
      *w = DvceArray5D<Real>(nb.data() + (w->data() - o0), w->extent(0), w->extent(1),
                             w->extent(2), w->extent(3), w->extent(4));
    }
  }
  marena = nb;
  for (const char *k : kCarve) {   // (carves)
    ScratchMap<DvceArray5D<Real>>().erase(k);
    ScratchMap<DvceArray4D<Real>>().erase(k);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaSeal
//! \brief called by every DtRetry::Save before it copies; the first call after the
//! intensities exist moves cln_w.o into the arena (copied, rebound), then seals it

void RadiationVet::MemArenaSeal() {
  // each checkpoint takes the handles anew, so a retry after the move restores them
  if (marena_sealed || !marena_on || marena.data() == nullptr) return;
  marena_sealed = true;
  DvceArray5D<Real> *cand[] = {&cln_w.o, &ost};
  const char *nm[] = {"cln_wo", "ost"};
  // grow to hold cln_w.o where it outgrows the intensities
  MemArenaGrow(static_cast<int64_t>(cln_w.o.span()));
  const int64_t have = static_cast<int64_t>(marena.extent(0));
  int64_t off = 0;
  std::string moved;
  Kokkos::fence();
  for (int q = 0; q < static_cast<int>(sizeof(cand)/sizeof(cand[0])); ++q) {
    DvceArray5D<Real> &a = *cand[q];
    const int64_t n = static_cast<int64_t>(a.span());
    // only cln_w.o (q = 0) moves
    if (q > 0 || a.data() == nullptr || n == 0 ||
        !a.span_is_contiguous() || off + n > have || a.data() == marena.data()) {
      // already in the arena (BindWorkVecs)
      if (a.data() == marena.data() && n > 0) off += n + ((64 - (n % 64)) % 64);
      continue;
    }
    DvceArray5D<Real> b(marena.data() + off, a.extent(0), a.extent(1), a.extent(2),
                        a.extent(3), a.extent(4));
    Kokkos::deep_copy(b, a);
    a = b;
    off += n + ((64 - (n % 64)) % 64);
    moved += std::string(" ") + nm[q];
  }
  MemArenaBind(true);
  Kokkos::fence();
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> mem_arena: intensities " << marena_sw*sizeof(Real)/1.0e9
              << " GB in one allocation; solve scratch moved over them (" << off*
              sizeof(Real)/1.0e9 << " GB on rank 0):" << moved << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaBind
//! \brief once cln_w.o lies in the arena: moves the scratch dead across a closure build
//! over the intensities too: after cln_w the solver's (matrix rows, lateral sums, mg
//! levels, write-back scratch); from the start the hydro's flux-stage arrays (x2, x3
//! fluxes, FOFC trial state, well-balanced cache, flux records; uflx.x1f kept for the
//! history); behind both DualEnergy's pre-conversion state and K2 (t2k2, t2pf2)

void RadiationVet::MemArenaBind(const bool keep) {
  if (marena_bound || marena.data() == nullptr || cln_w.o.data() != marena.data()) {
    MemArenaOwn();
    return;
  }
  marena_bound = true;
  Kokkos::fence();
  auto align = [](const int64_t n) {return n + ((64 - (n % 64)) % 64);};
  hydro::Hydro *ph = pmy_pack->phydro;
  if (ph != nullptr && ph->use_dfl) ph->DfloorFluxInit();
  // a dry pass sizes the arena so every array below fits (grown; keep: the contents
  // copied, else dead as at BindWorkVecs), then the binds
  int64_t off = 0, top = 0, moved = 0;
  std::string skip;   // (printed: no silent fallback)
  for (const bool dry : {true, false}) {
    const Real *a0 = marena.data();
    // room for the build scratch above the intensities and the carves above the binds,
    // one region: a build's scratch and the carves are never live together
    const int64_t room = std::max(top, marena_sw) + MemArenaBuildNeed();
    if (!dry && room > static_cast<int64_t>(marena.extent(0))) {
      MemArenaGrow(room, keep);
      a0 = marena.data();
    }
    const int64_t have = static_cast<int64_t>(marena.extent(0));
    off = 0;
    for (auto *w : {&cln_w.o, &cln_w.s}) {
      const int64_t o = w->data() - a0;
      if (w->data() != nullptr && o >= 0 && o < have) {
        off = std::max(off, align(o + static_cast<int64_t>(w->span())));
      }
    }
    auto bind = [&](DvceArray5D<Real> &a, const std::string &nm) {
      const int64_t n = static_cast<int64_t>(a.span());
      if (n <= 1) return;   // (a shape only, InitArrays, binds too)
      if (dry) {
        off = align(off + n);
        top = std::max(top, off);
        return;
      }
      if (off + n > have) {
        skip += " " + nm + " " + std::to_string(n*sizeof(Real)/1.0e9) + " GB";
        return;
      }
      a = DvceArray5D<Real>(marena.data() + off, a.extent(0), a.extent(1), a.extent(2),
                            a.extent(3), a.extent(4));
      off = align(off + n);
      moved += n;
    };
    // (cubed sphere without the live ring: cln_st holds the build's face-layer chunks,
    // RayFaceSums)
    if (!pmy_pack->pmesh->use_cubed_sphere || cln_ring == 1) bind(cln_st, "cln_st");
    bind(cln_yl, "cln_yl");
    bind(cln_vf, "cln_vf");
    for (auto &a : cln_mg) bind(a, "cln_mg");
    // (the closure built once per stage: no pass keeps the faces' coefficients over one)
    for (FaceVars *f : {&cln_fc1, &cln_fc2, &cln_fc3}) bind(f->o, "cln_fc.o");
    // (the write-back's: their first use makes them, here already over the arena)
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int n1 = id.nx1 + 2*id.ng, n2 = (id.nx2 > 1) ? id.nx2 + 2*id.ng : 1;
    const int n3 = (id.nx3 > 1) ? id.nx3 + 2*id.ng : 1, nmb = pmy_pack->nmb_thispack;
    for (const auto &s : {std::make_pair("cln_wbfp", 4), std::make_pair("cln_xf", 3)}) {
      const int64_t n = static_cast<int64_t>(nmb)*s.second*n3*n2*n1;
      if (dry || off + n > have) {
        off = dry ? align(off + n) : off;
        top = std::max(top, off);
        if (dry) continue;
        skip += " " + std::string(s.first) + " " +
                std::to_string(n*sizeof(Real)/1.0e9) + " GB";
        continue;
      }
      ScratchBind(s.first, DvceArray5D<Real>(marena.data() + off, nmb, s.second, n3, n2,
                                             n1));
      off = align(off + n);
      moved += n;
    }
    if (ph != nullptr) {
      const int64_t os = off;
      off = 0;
      // (advect leaves IEN's fluxes zero)
      if (ph->rsolver_method != Hydro_RSolver::advect) {
        bind(ph->uflx.x2f, "uflx.x2f");
        bind(ph->uflx.x3f, "uflx.x3f");
      }
      if (!dry) marena_hyd = off;
      bind(ph->wbq0, "wbq0");
      bind(ph->utest, "utest");
      bind(ph->rhof, "rhof");
      auto record = [&](DvceFaceFld5D<Real> *r) {
        if (r == nullptr) return;
        bind(r->x2f, "flux record x2f");
        bind(r->x3f, "flux record x3f");
      };
      record(ph->pseamfs);
      if (ph->pmlfs != ph->pseamfs) record(ph->pmlfs);
      record(ph->pdfl_fs);
      // (behind both: the conserved state before each conversion to primitives)
      off = std::max(off, os);
      bind(ph->dual.pre, "dual.pre");
    }
    // K2 and its face fluxes: from the write-back of stage 1 to the end of the step; with
    // extrap1 no closure is built between them (sdirk2: the stage-2 solve writes K1)
    if (cln_extrap) {
      bind(t2k2, "t2k2");
      bind(t2pf2, "t2pf2");
      marena_k2 = !dry;
    }
  }
  // (the FluxSolve line temporaries, dead across a closure build, above the binds)
  marena_cv = top;
  ScratchHook() = [this](const std::string &k, std::size_t b) {
    return ScratchCarve(k, b);
  };
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> mem_arena: " << moved*sizeof(Real)/1.0e9
              << " GB of solver and hydro scratch over the intensities" << std::endl;
    if (!skip.empty()) {
      std::cout << "### NOTE: mem_arena: no room over the intensities (own allocations):"
                << skip << std::endl;
    }
  }
  MemArenaOwn();
}

//----------------------------------------------------------------------------------------
//! \fn int64_t RadiationVet::MemArenaBuildNeed
//! \brief the most build scratch RayFaceSums asks MemArenaBuild for: the gl rays' direction
//! chunks (cln_gd_ch) or the r face fluxes (cln_gd_rf)

int64_t RadiationVet::MemArenaBuildNeed() const {
  const Mesh *pm = pmy_pack->pmesh;
  const auto &id = pm->mb_indcs;
  const int64_t nmb = pmy_pack->nmb_thispack;
  const bool six = pm->use_cubed_sphere && vgd_nb1 == 1 && !cln_scmem;
  const bool gl = (pm->use_spherical_polar && pm->three_d && !cln_scmem) || six;
  const int64_t nc = std::min(vgd_n, six ? std::max(cln_hmax/4, 1) : cln_hmax);
  const int64_t ch = gl ? nmb*nc*cln_s.extent_int(2)*cln_s.extent_int(3)*
                          cln_s.extent_int(4) : 0;
  const bool rf = pm->use_spherical_polar || vgd_slab == 1 || pm->use_cubed_sphere;
  return std::max(ch, rf ? nmb*4*id.nx3*id.nx2*(id.nx1 + 1) : 0);
}

//----------------------------------------------------------------------------------------
//! \fn void *RadiationVet::ScratchCarve
//! \brief ScratchView memory of the kCarve keys in the arena above MemArenaBind's arrays,
//! zeroed as a new View; nullptr (an own View, NOTE) where it does not fit

void *RadiationVet::ScratchCarve(const std::string &k, const std::size_t b) {
  const auto *e = std::end(kCarve);
  if (std::find(std::begin(kCarve), e, k) == e) return nullptr;
  const int64_t n = static_cast<int64_t>((b + sizeof(Real) - 1)/sizeof(Real));
  if (!marena_bound || marena_cv + n > static_cast<int64_t>(marena.extent(0))) {
    if (marena_bound) {
      std::cout << "### NOTE: mem_arena: no room for " << k << " " << b/1.0e9
                << " GB over the intensities (own allocation)" << std::endl;
    }
    return nullptr;
  }
  auto v = Kokkos::subview(marena, std::make_pair(marena_cv, marena_cv + n));
  Kokkos::deep_copy(v, 0.0);
  marena_cv += n + ((64 - (n % 64)) % 64);
  return v.data();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaOwn
//! \brief own (zeroed) allocations for the arrays InitArrays left as shapes only that
//! did not go over the intensities

void RadiationVet::MemArenaOwn() {
  for (DvceArray5D<Real> *a : {&cln_fc1.o, &cln_fc2.o, &cln_fc3.o, &cln_st}) {
    // (a new View: Kokkos::realloc to the shape's own extents keeps the null pointer)
    if (a->data() == nullptr && a->span() > 0) {
      *a = DvceArray5D<Real>("vet_arena_own", a->extent(0), a->extent(1), a->extent(2),
                             a->extent(3), a->extent(4));
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MemArenaHydro
//! \brief the hydro's fluxes over the intensities, zero at each flux stage as their own
//! allocations are where nothing writes them (FOFC's trial reads faces beyond the
//! sweeps), and the well-balanced cache's outer radial ghosts

void RadiationVet::MemArenaHydro() {
  if (marena_hyd == 0) return;
  auto h = Kokkos::subview(marena, std::make_pair(int64_t(0), marena_hyd));
  Kokkos::deep_copy(DevExeSpace(), h, 0.0);
  // (the x1 sweep under use_fofc reads the well-balanced cache one cell beyond the cells
  // BuildWBCache fills, is-1..ie+1: a zero background there, plain PLM)
  auto c = pmy_pack->phydro->wbq0;
  if (c.data() == nullptr || c.extent(1) < 15 || c.data() < marena.data() ||
      c.data() >= marena.data() + marena.extent(0)) return;
  const int is = pmy_pack->pmesh->mb_indcs.is, ie = pmy_pack->pmesh->mb_indcs.ie;
  const int nx = is - 1;   // (cells per side)
  par_for("vet_arena_wbq0", DevExeSpace(), 0, c.extent_int(0)-1, 0, 14, 0,
          c.extent_int(2)-1, 0, c.extent_int(3)-1, 0, 2*nx-1,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int q) {
    c(m,n,k,j,(q < nx) ? q : ie + 2 + q - nx) = 0.0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BindWorkVecs
//! \brief allocates cln_w.o at the first solve: over the intensities in the arena when
//! it exists (dead outside a build), else its own allocation.  cln_w.s, if InitArrays
//! left it unmade, follows cln_w.o (after it in the arena, or its own allocation)

void RadiationVet::BindWorkVecs() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = id.nx1 + 2*id.ng, n2 = (id.nx2 > 1) ? id.nx2 + 2*id.ng : 1;
  const int n3 = (id.nx3 > 1) ? id.nx3 + 2*id.ng : 1, nmb = pmy_pack->nmb_thispack;
  if (cln_w.o.data() == nullptr) {
    if (marena.data() == nullptr) {
      Kokkos::realloc(cln_w.o, nmb, cln_wo_nc, n3, n2, n1);
    } else {
      MemArenaGrow(static_cast<int64_t>(nmb)*cln_wo_nc*n3*n2*n1, false);
      cln_w.o = DvceArray5D<Real>(marena.data(), nmb, cln_wo_nc, n3, n2, n1);
    }
  }
  if (cln_w.s.data() != nullptr) {
    MemArenaBind();
    return;
  }
  if (cln_w.o.data() != marena.data()) {
    Kokkos::realloc(cln_w.s, nmb, CLW_NS, n3, n2, n1);
    MemArenaOwn();
    return;
  }
  const int64_t no = static_cast<int64_t>(cln_w.o.span());
  const int64_t off = no + ((64 - (no % 64)) % 64);   // 64-Real alignment
  MemArenaGrow(off + static_cast<int64_t>(nmb)*CLW_NS*n3*n2*n1, false);
  cln_w.s = DvceArray5D<Real>(marena.data() + off, nmb, CLW_NS, n3, n2, n1);
  MemArenaBind();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SolveBegin
//! \brief once per solve, before the closure: arrays, the direction sets and half ranges
//! a restart needs, the first cycle's face fluxes

void RadiationVet::SolveBegin() {
  if (!cln_init) InitArrays();
  // the direction set first (a restart's first solve reads it before any build; Cartesian
  // sc rays, as TraceRays: a moving gas's beta needs their exchange)
  if ((vgd_on || vet_sc) && !vray_ready) {
    if (!vgd_on && vgd_slab < 0) ScSlabSelect();
    VetRayInit();
  }
  // sc rays' ring on the cubed sphere: the union's directions and weights too
  if (vgd_on && cln_cssc && cln_ring && cln_fvn == 0) {
    RingSets(pmy_pack->pmesh->time, pmy_pack->pmesh->ncycle - 1);
    // sc ring: its two sets' intensities from the restart file (zero from a file of
    // another ray method, until the first build)
    if (cln_cssc) RingUnion();
  }
  if (cln_cssc && !cln_ring) {   // sc rays: the sweep's set, its cln_fvi
    cln_fvd = vgd_dir;
    cln_fvn = vgd_n;
  }
  // restart from a file with the intensities (version 5): their face half ranges, per set
  if (cln_cssc && cln_fh.extent_int(0) == 0 && cln_fvi.extent_int(0) > 0) {
    for (int q = 0; q < cln_fvi.extent_int(1)/vgd_n; ++q) {
      FaceHalf(cln_fvd, q*vgd_n, q == 0, q*vgd_n);
    }
    cln_fvi = DvceArray5D<Real>();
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

}  // namespace radvet
