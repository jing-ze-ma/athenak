//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_trace.cpp
//! \brief one build of the rays for the closure: the source's state, the light at the
//! ends, the rays' moments in the cells, and the test for bad ones.
//!
//!  called from: rad_vet_closure.cpp, rays/ray_build.cpp (RaysBad),
//!  rad_vet_closure_td.cpp (RayBuild)
//!  calls into: rad_vet_closure_td.cpp, rays/ray_build.cpp (RayCompute),
//!  rad_vet_closure.cpp, rays/lc_closure.cpp (LcClosure) and others

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/repro_sum.hpp"

using deep_copy_across::DeepCopyAcross;

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TraceRays
//! \brief formal solution of the state in iw (chi from opac) and its closure; the
//! state's own source (no dt-dependent relaxation)

void RadiationVet::TraceRays() {
  const radvet::PhaseMark ph_mark("ph:ray");
  vet_ncall += 1.0;   // (the steady start's count of formal solutions)
  if (!vgd_on && vgd_slab < 0) RaySlabSelect();
  if (!vray_ready) VetRayInit();
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  auto iw_ = iw;
  auto opac_ = opac;
  par_for("cln_gd_chi", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, indcs.is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    iw_(m,VET_IW_KT,k,j,i) = opac_(m,VET_OP_T,k,j,i);
  });
  HrTdStart();
  if (cln_bth && !vgd_tdnm) {RaysNoBath();}
  RayCompute();
  HrTdKeep();
  if (vgd_tdnl) {   // (that was the static sweep, now I^n: the step's own)
    vgd_tdnl = false;
    vgd_tdq = vgd_tdnq;
    vgd_tds1 = vgd_tdn1;
    RayCompute();
    HrTdKeep();
  }
  if (vgd_tdq < 0.0) vgd_tdq = 0.0;
  if (!vgd_tdnm) {   // an sdirk2 accept needs no moments
    LcClosure();
    if (cln_bth) {BathRows();}
    // (the lines book every face themselves: each cell its low faces, a MeshBlock's high
    // faces in the ghost slots, on the cubed sphere in CLN_FH)
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaysNoBath
//! \brief light falls on an x1 end: the steady light of the same state without it, for
//! the outflow per J of the end cells that the cells alone send, h_c = H_c/J_c, and J_c
//! (cln_bcf).  Summed as such, not as a difference: under a strong bath the cells' light
//! is a small rest.  The build leaves nothing else: the closure is put back (the source
//! of the step's own build, which follows, reads D), old light is neither read nor kept

void RadiationVet::RaysNoBath() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, nmb = pmy_pack->nmb_thispack;
  const Real e0 = iebath_x1min, e1 = iebath_x1max, q = vgd_tdq, rm = cln_raymin;
  const bool s1 = vgd_tds1, tf = vgd_tdf, had = vgd_tds.is_allocated();
  const int nb = ibm_nr;
  auto scs = Kokkos::create_mirror(HostMemSpace(), cln_s);
  Kokkos::deep_copy(scs, cln_s);
  MakeArgs();   // (makes the clamp counts)
  auto cc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_ccnt);
  cln_nbon = true;
  cln_nbe[0] = e0;
  cln_nbe[1] = e1;
  iebath_x1min = iebath_x1max = vgd_tdq = 0.0;
  cln_raymin = 0.0;   // (any light of the cells, however small beside the bath's)
  vgd_tds1 = vgd_tdf = false;
  ibm_nr = 0;
  RayCompute();
  LcClosure();
  if (cln_bcf.extent_int(0) != nmb) {
    RV_REALLOC(cln_bcf, nmb, indcs.nx3 + 2*indcs.ng, indcs.nx2 + 2*indcs.ng, 4);
  }
  auto bc = cln_bcf;
  SolveArgs x = MakeArgs();
  par_for("cln_nobath_h", DevExeSpace(), 0, nmb - 1, indcs.ks, indcs.ke, indcs.js,
          indcs.je, 0, 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int s) {
    const int i = s ? ie : is;
    const bool on = IsBoundaryFace(x, 0, m, k, j, i + s) && IsOpenFace(x, m, s) &&
                    x.cs(m,CLN_J,k,j,i) > 0.0;
    bc(m,k,j,s) = on ? EndOut(x, 0, m, k, j, i + s, s) : 0.0;
    bc(m,k,j,2+s) = on ? x.cs(m,CLN_J,k,j,i) : 0.0;
  });
  Kokkos::deep_copy(cln_s, scs);
  Kokkos::deep_copy(cln_ccnt, cc);
  cln_raymin = rm;
  iebath_x1min = e0;
  iebath_x1max = e1;
  vgd_tdq = q;
  vgd_tds1 = s1;
  if (had) {vgd_tdf = tf;}   // (else the sweep has just made the old light: its own)
  ibm_nr = nb;
  cln_nbon = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BathRows
//! \brief light falls on an x1 end: the light out of an open x1 face, H, in two parts,
//!   H = H_b + h_c (E - J_b),   h_c = (H - H_b)/(J - J_b),
//! H_b, J_b the incident light that goes straight through (it does not follow the cells'
//! E), J the end cell's.  As one ratio, H/J E, the share of incident light in H and J
//! differs, the ratio carried on in time answers a change of E with the wrong sign, and
//! on steps many times a light-crossing it grows (thin cells, bath >> flux).  Without a
//! bath this is H/J E.  Only the share a = J_c/J of the light at the end, what the cells
//! alone send (RaysNoBath), answers E so; the rest leaves with E as it goes, at r = H/J:
//! the outflow per E is h = r + a (h_c - r).  (h_c alone, in a beam through clear gas,
//! J_c/J .004: h_c < r/2, every step overshot, E/J .56 1.44 .73 1.24.)  Stored: h and r -
//! h, the closure's moments in time and in the restart files; H the row's own at E = J.
//! The rays may hold light at the far end before the cells do (static rays: at once): of
//! the part that does not follow E no more leaves than has arrived, the share E/J.  Or
//! the cells hold light that the lines do not (a start's E): what is above J leaves with
//! the cell's E at the lines' mean ratio H/J (EndOwn).  So at the row's own E the outflow
//! is H/J E on both sides of E = J, linear in E as the light is, what does not follow E
//! is at most the lines' own light and E stays > 0. (A share held at 1 above J left E > J
//! by another law than E < J: E 11 % low beside the open face, order_time_cells.)  Both
//! in one number carried on in time as the moments are: E/J up to 1, 2 - J/E above (0 ..
//! 2)

void RadiationVet::BathRows() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  auto bc = cln_bcf;
  auto cs = cln_s;
  auto iw_ = iw;
  SolveArgs x = MakeArgs();
  const int b0 = x.bsl;
  par_for(
      "cln_bathrows", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
      indcs.js, indcs.je, KOKKOS_LAMBDA(const int m, const int k, const int j) {
        for (int s = 0; s < 2; ++s) {
          const int i = s ? ie : is;
          const Real jr = x.cs(m,CLN_J,k,j,i);
          const bool on = (bc(m,k,j,s) != 0.0 && jr > 0.0);   // (else the one ratio)
          const Real r = on ? EndOut(x, 0, m, k, j, i + s, s) : 0.0;
          const Real h =
              on ? r + fmin(bc(m,k,j,2+s)/jr, 1.0)*(bc(m,k,j,s) - r) : 0.0;
          cs(m,b0,k,j,i) = on ? h : 0.0;
          cs(m,b0+1,k,j,i) = r - h;
          const Real e = fmax(iw_(m,VET_IW_EN,k,j,i), 0.0);
          cs(m,b0+2,k,j,i) = !on ? 0.0 : (e > jr) ? 2.0 - jr/e : e/jr;
        }
      });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayBuild
//! \brief a formal solution of the current state; the I^{n+1} build (q > 0) traces the
//! Newton iterate (IterateState), not u0, whose residual write-back would enter I^n

void RadiationVet::RayBuild() {
  const bool it = vgd_tdq > 0.0;
  if (it) {IterateState();} else {PredictState();}
  TraceRays();
  if (!it && cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayMoments
//! \brief ray moments J, K, H+-, <|I - S|> and face fluxes (CLN_*, not normalised) into
//! dst: of a new formal solution, or (solve = false) of the closure in place

void RadiationVet::RayMoments(HistArr5D dst, const bool solve) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;

  if (solve) RayBuild();

  auto cs = cln_s;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  SolveFor("cln_raymom", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real jr = cs(m,CLN_J,k,j,i);
    for (int n = 0; n < cs.extent_int(1); ++n) {
      dst(m,n,k-ks,j-js,i-is) = ((CellMoment(n, kb) && n != CLN_J) ? jr : 1.0)*
                                cs(m,n,k,j,i);
    }
  });
  EdgeMoments(dst);
  cln_havec = false;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::EdgeFaces
//! \brief whether this rank has a MeshBlock with a coarser layer above it (cln_edg's notes);
//! the first call counts them and makes the arrays

bool RadiationVet::EdgeFaces() {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return false;
  if (cln_edn < 0) {
    auto &id = pm->mb_indcs;
    const int nmb = pmy_pack->nmb_thispack;
    auto ro = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pm->play->Roles());
    cln_edi = DvceArray1D<int>("cln_edi", nmb);
    auto h = Kokkos::create_mirror_view(cln_edi);
    cln_edn = 0;
    for (int m = 0; m < nmb; ++m) h(m) = (ro(2*m + 1,0) == 1) ? cln_edn++ : -1;
    Kokkos::deep_copy(cln_edi, h);
    if (cln_edn > 0) {
      cln_edg = DvceArray4D<Real>("cln_edg", cln_edn, 4, id.nx3, id.nx2);
      cln_edf = HistArr5D("cln_edf", 4, cln_edn, 4, id.nx3, id.nx2);
    }
  }
  return cln_edn > 0;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::EdgeSet
//! \brief the place of moment set a in cln_edf, by its buffer (the sets' handles change
//! places, and dt_retry puts handles back); make: a new one takes a place that no set
//! holds.  -1: none (a restart file without them)

int RadiationVet::EdgeSet(const HistArr5D &a, const bool make) {
  int z = -1;
  for (int s = 0; s < 4; ++s) {
    if (cln_edk[s] == a.data()) return s;
    bool held = false;
    for (const HistArr5D *q : {&cln_mn, &cln_mc, &cln_mo, &cln_redo_c}) {
      held = held || (cln_edk[s] != nullptr && q->data() == cln_edk[s]);
    }
    if (!held) z = s;
  }
  if (!make) return -1;
  if (z < 0) RadVetFatal("EdgeSet: more than four moment sets");
  cln_edk[z] = a.data();
  return z;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::EdgeKeep
//! \brief the rays' sums through the finer cells' top faces, as LcFaces made them

void RadiationVet::EdgeKeep() {
  if (!EdgeFaces()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int i = id.ie + 1, js = id.js, ks = id.ks;
  auto cs = cln_s;
  auto g = cln_edg;
  auto ed = cln_edi;
  par_for("cln_edge_keep", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 3, 0,
          id.nx3 - 1, 0, id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int j) {
    if (ed(m) >= 0) g(ed(m),c,k,j) = cs(m,CLN_FX+c,ks+k,js+j,i);
  });
  cln_eds = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureGhosts
//! \brief the closure's ghosts; the finer cells' top faces under a coarser layer keep their
//! own rays' sums (a fill puts the coarser cell's one mean, or its slope, on all of
//! them: E of the finer cells below then answered a flux that their light does not have)

void RadiationVet::ClosureGhosts() {
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  if (!EdgeFaces() || !cln_eds) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int i = id.ie + 1, js = id.js, ks = id.ks;
  auto cs = cln_s;
  auto g = cln_edg;
  auto ed = cln_edi;
  par_for("cln_edge_put", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 3, 0,
          id.nx3 - 1, 0, id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int j) {
    if (ed(m) >= 0) cs(m,CLN_FX+c,ks+k,js+j,i) = g(ed(m),c,k,j);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::EdgeMoments
//! \brief moment set dst's share of cln_edf: the closure's in place (RayMoments)

void RadiationVet::EdgeMoments(const HistArr5D &dst) {
  if (!EdgeFaces() || !cln_eds) return;
  const int s = EdgeSet(dst, true), n4 = cln_edg.extent_int(3), n3 = cln_edg.extent_int(2);
  auto g = cln_edg;
  auto f = cln_edf;
  par_for("cln_edge_mom", DevExeSpace(), 0, cln_edn - 1, 0, 3, 0, n3 - 1, 0, n4 - 1,
  KOKKOS_LAMBDA(const int e, const int c, const int k, const int j) {
    f(s,e,c,k,j) = g(e,c,k,j);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::EdgeRedo
//! \brief ClosureRedo's next closure (cln_redo_c) at these faces, mixed as its cells

void RadiationVet::EdgeRedo(const Real th) {
  if (!EdgeFaces()) return;
  const int sa = EdgeSet(cln_mc, false), sb = EdgeSet(cln_redo_c, false);
  if (sa < 0 || sb < 0) return;
  const int n4 = cln_edg.extent_int(3), n3 = cln_edg.extent_int(2);
  if (cln_edr.size() == 0) cln_edr = HistArr5D("cln_edr", 2, cln_edn, 4, n3, n4);
  auto f = cln_edf, r = cln_edr;
  par_for("cln_edge_redo", DevExeSpace(), 0, cln_edn - 1, 0, 3, 0, n3 - 1, 0, n4 - 1,
  KOKKOS_LAMBDA(const int e, const int n, const int k, const int j) {
    const Real g = f(sa,e,n,k,j), c = f(sb,e,n,k,j), d = g - c;
    Real x = g;
    if (th > 0.0) x += th*(Real(r(0,e,n,k,j)) + Real(r(1,e,n,k,j)) - x);
    r(0,e,n,k,j) = c;
    r(1,e,n,k,j) = d;
    f(sb,e,n,k,j) = x;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::EdgeLine
//! \brief ClosureExtrap at the finer cells' top faces under a coarser layer: the line of the
//! sets a, b (c: the latest) as MomentLine takes a face's sums, at the weight w and the
//! smaller share of its two cells

void RadiationVet::EdgeLine(const HistArr5D &a, const HistArr5D &b, const HistArr5D &c,
                            const bool line, const Real w, const DvceArray3D<int> &rep) {
  const int sa = EdgeSet(a, false), sb = EdgeSet(b, false), sc = EdgeSet(c, false);
  cln_eds = sb >= 0 && sc >= 0 && (!line || sa >= 0);
  if (!cln_eds) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks, ie = id.ie;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  auto f = cln_edf;
  auto g = cln_edg;
  auto ed = cln_edi;
  auto lg = cln_lg;
  par_for("cln_edge_line", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int e = ed(m);
    if (e < 0) return;
    if (!line || rep(m,k,j) != 0) {
      for (int n = 0; n < 4; ++n) g(e,n,k,j) = f(line ? sc : sb,e,n,k,j);
      return;
    }
    auto p = [&](const int s) {   // (the face's light: MomentLine::Sizes)
      return sqrt(SQR(Real(f(s,e,1,k,j))) + SQR(Real(f(s,e,2,k,j))) +
                  SQR(Real(f(s,e,3,k,j))));
    };
    const Real pa = p(sa), pb = p(sb), zr = (pa > 0.0 && pb > 0.0) ? pb/pa : 1.0;
    const Real zf = (zr < 1.0) ? pow(zr, w) : 1.0 + w*(1.0 - 1.0/zr);
    const Real s = LineShare(lg, cub, m, ks + k, js + j, ie + 1).l[0];
    for (int n = 0; n < 4; ++n) {
      const Real va = f(sa,e,n,k,j), vb = f(sb,e,n,k,j);
      g(e,n,k,j) = zf*(vb + w*s*(vb - zr*va));
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaysBad
//! \brief a ray build with values that are not finite, or gas too fast for it: its solve
//! fails (SolveEnd: dt_retry, or the run stops); c: 1 + such a cell of this rank, 0 none

void RadiationVet::RaysBad(const int c, const char *what) {
  cln_raybad = true;
  if (c <= 0) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int q = c - 1, nji = id.nx2*id.nx1, nkji = id.nx3*nji;
  std::printf("CLEAN WARNING cycle %d t2s %d: rays: %s not finite, gid %d k %d j %d i "
              "%d\n", pmy_pack->pmesh->ncycle, t2_solve, what,
              pmy_pack->pmb->mb_gid.h_view(q/nkji), id.ks + (q%nkji)/nji,
              id.js + (q%nji)/id.nx1, id.is + q%id.nx1);
}

}  // namespace radvet
