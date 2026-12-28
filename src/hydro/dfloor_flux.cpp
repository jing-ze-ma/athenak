//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file dfloor_flux.cpp
//! \brief <hydro|mhd>/dfloor_flux_limit: the outflow limiter that keeps rho >= dfloor by
//! construction, and its momentum (DflMomentum), templated over the fluid (Hydro, MHD).
//! Under <mhd> the field's share of a flux (Maxwell stress, Poynting flux: FieldFlux) is
//! not mass-carried: it stays whole, as the EMFs do (|B|^2/2 then changes by the energy
//! that the fluxes bring), and the gas's share is the hydro's; the kinetic energy
//! DflMomentum takes becomes heat at fixed E (|B|^2/2 untouched).

#include <cfloat>
#include <cstdio>
#include <iostream>
#include <type_traits>
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "driver/driver.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/gnomonic_kernels.hpp"
#include "coordinates/gnomonic_raisevel.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "bvals/bvals.hpp"
#include "utils/p_ledger.hpp"
#include "utils/scratch_view.hpp"
#include "utils/eint_from_cons.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/rad_vet.hpp"

namespace hydro {

namespace {
int NFluid(const Hydro &h) {return h.nhydro;}
int NFluid(const mhd::MHD &h) {return h.nmhd;}

//! the field's share of a face's fluxes: none (Hydro)
struct NoFieldFlux {
  static constexpr bool on = false;
  NoFieldFlux(const Hydro &, MeshBlockPack *) {}
  KOKKOS_INLINE_FUNCTION
  void Cell(const int, const int, const int, const int, Real *) const {}
  KOKKOS_INLINE_FUNCTION
  void Face(const int, const int, const int, const int, const int, const Real,
            const Real *, const Real *, const Real *, Real *) const {}
  KOKKOS_INLINE_FUNCTION
  void Emf(const int, const int, const int, const int, const int, Real *) const {}
};
//! the sense of the tangent that lies in an x2 / x3 face against e_r x (outward normal)
//! of the block's side sd: the two panels of a seam give their EMFs along the latter
KOKKOS_INLINE_FUNCTION
Real EmfSense(const int dr, const int sd) {return ((dr == 2) == (sd == 1)) ? 1.0 : -1.0;}

//! the field's share of a face's fluxes (IM1, IM2, IM3, IEN): the Maxwell stress and
//! the Poynting flux of the face's own normal field and EMFs and of the mean tangential
//! field of its two cells; the same on both sides of the face (a panel seam's EMFs: the
//! mean of the two panels', as its flux is; CT averages them later, at the edges)
struct FieldFlux {
  static constexpr bool on = true;
  DvceFaceFld4D<Real> b;
  DvceArray5D<Real> bcv;
  DvceArray4D<Real> e21, e31, e12, e32, e13, e23;
  bool cs;
  DvceArray3D<Real> cc;
  FieldFlux(const mhd::MHD &h, MeshBlockPack *pp)
      : b(h.b0), bcv(h.bcv), e21(h.e2x1), e31(h.e3x1), e12(h.e1x2), e32(h.e3x2),
        e13(h.e1x3), e23(h.e2x3), cs(pp->pmesh->use_cubed_sphere),
        cc(pp->pcoord->cos_cell) {}
  //! (B.e_r, B.e_2, B.e_3) of a cell on its unit tangents (MHD::TangentField)
  KOKKOS_INLINE_FUNCTION
  void Cell(const int m, const int k, const int j, const int i, Real *q) const {
    for (int n=0; n<3; ++n) q[n] = bcv(m,n,k,j,i);
  }
  //! the EMFs of an x2 / x3 face along e_r and along the tangent that lies in it
  KOKKOS_INLINE_FUNCTION
  void Emf(const int dr, const int m, const int k, const int j, const int i,
           Real *e) const {
    e[0] = (dr == 2) ? e12(m,k,j,i) : e13(m,k,j,i);
    e[1] = (dr == 2) ? e32(m,k,j,i) : e23(m,k,j,i);
  }
  //! lo, up: Cell of the two sides; cf: the cos between the tangents at an x2 / x3 face,
  //! e: its Emf
  KOKKOS_INLINE_FUNCTION
  void Face(const int dr, const int m, const int k, const int j, const int i,
            const Real cf, const Real *lo, const Real *up, const Real *e,
            Real *f) const {
    const Real b1 = 0.5*(lo[0] + up[0]), b2 = 0.5*(lo[1] + up[1]);
    const Real b3 = 0.5*(lo[2] + up[2]);
    if (dr == 1) {
      const Real c = cs ? cc(m,k,j) : 0.0, s = sqrt(1.0 - c*c), bn = b.x1f(m,k,j,i);
      const Real b3o = (b3 - c*b2)/s, e2 = e21(m,k,j,i);   // (orthonormal)
      f[0] = 0.5*(b2*b2 + b3o*b3o - bn*bn);
      f[1] = -bn*b2;
      f[2] = -bn*b3;
      f[3] = e2*b3o - (e31(m,k,j,i) - c*e2)/s*b2;
      return;
    }
    const Real bn = (dr == 2) ? b.x2f(m,k,j,i) : b.x3f(m,k,j,i);
    const Real bt = (dr == 2) ? b3 : b2;   // (along the tangent that lies in the face)
    f[0] = -bn*b1;
    f[(dr == 2) ? 2 : 1] = -bn*bt;
    f[dr-1] = 0.5*sqrt(1.0 - cf*cf)*(b1*b1 + bt*bt - bn*bn) - cf*bn*bt;
    f[3] = (dr == 2) ? e[1]*b1 - e[0]*bt : e[0]*bt - e[1]*b1;
  }
};
NoFieldFlux FieldOf(const Hydro &h, MeshBlockPack *pp) {return NoFieldFlux(h, pp);}
FieldFlux FieldOf(const mhd::MHD &h, MeshBlockPack *pp) {return FieldFlux(h, pp);}

//! the outflow limiter's correction of the gas's share of a face flux whose donor has the
//! factor t < 1: every flux but the normal momentum (dr: IM1/2/3 of an x1/2/3 face) is
//! mass-carried and scaled by t, and the normal momentum loses (1 - t) F_rho u_f, u_f =
//! F_rho/rho_d the face's normal speed (vn; cubed sphere: s u_f + c IM_t/F_rho): its
//! pressure at t = 0, a closed face, continuous in t (well-balanced).  Both sides of the
//! face hold the same t: exact.
KOKKOS_INLINE_FUNCTION
void DflFace(const DvceArray5D<Real> &f, const int m, const int k, const int j,
             const int i, const Real t, const Real vn, const int nvar, const int dr) {
  const Real df = (1.0 - t)*f(m,IDN,k,j,i);
  for (int n = 0; n < nvar; ++n) {
    if (n != dr) f(m,n,k,j,i) *= t;
  }
  f(m,dr,k,j,i) -= df*vn;
}
//! <hydro>/dfloor_flux_wall: the pressure with which the cell (k,j,i) meets a wall at its
//! upper (s = 1) or lower (s = 0) face along dr: the first-order flux (FOFC's LLF) of the
//! cell's face state against its mirror image, p + rho u^2 + rho u (|u| + c), u the speed
//! towards the face (cc: the face's cos on the cubed sphere), not below 0.  Along x1 the
//! face state is the one that the well-balanced gravity holds in balance: the cell's
//! hydrostatic walk, and where that is not used (wb_rmax, wb_phimax, a walk that wb_guard
//! flattened) p -+ rho dPhi at the cell's rho.  So a cell in balance under a closed face
//! stays at rest, whatever lies beyond the face.
struct DflWall {
  bool on = false, gen = false, wb = false, win = false;
  Real gam = 0.0, rmax = 0.0, phimax = 0.0;
  int is = 0, ie = 0;
  DvceArray5D<Real> u, w, wd, q;
  DvceArray4D<Real> pc, pf;
  DvceArray2D<Real> x1v;
  DualArray2D<BoundaryFlag> bcs;
  KOKKOS_INLINE_FUNCTION
  Real P(const int dr, const int s, const int m, const int k, const int j, const int i,
         const Real cc) const {
    Real d = w(m,IDN,k,j,i), p = gen ? wd(m,IDPR,k,j,i) : (gam - 1.0)*w(m,IEN,k,j,i);
    const Real g1 = gen ? wd(m,IDG1,k,j,i) : gam, c = sqrt(g1*fmax(p, 0.0)/d);
    const Real un = (u(m,dr,k,j,i) - cc*u(m,(dr == 2) ? 3 : 2,k,j,i))/
                    (sqrt(1.0 - cc*cc)*u(m,IDN,k,j,i))*(s ? 1.0 : -1.0);
    bool edge = false;   // (the ghost beyond a physical x1 face: no column)
    if (i < is || i > ie) {
      const BoundaryFlag b = bcs.d_view(m, (i < is) ? BoundaryFace::inner_x1
                                                    : BoundaryFace::outer_x1);
      edge = (b != BoundaryFlag::block && b != BoundaryFlag::periodic);
    }
    if (dr == 1 && wb && !edge) {
      const int b = 5*WBVar::wb_pres;
      if ((win && ((rmax > 0.0 && x1v(m,i) > rmax) || pc(m,k,j,i) > phimax)) ||
          WBFlat(q(m,b,k,j,i), q(m,b+1,k,j,i), q(m,b+2,k,j,i), q(m,b+3,k,j,i),
                 q(m,b+4,k,j,i))) {
        p -= d*(pf(m,k,j,i+s) - pc(m,k,j,i));
      } else {
        p = q(m,b + 1 + 2*s,k,j,i);
        d = q(m,5*WBVar::wb_dens + 1 + 2*s,k,j,i);
      }
    }
    return fmax(p + d*un*(un + fabs(un) + c), 0.0);
  }
};

template <class F>
DflWall WallCtx(const F &h, MeshBlockPack *pp) {
  DflWall c;
  auto *pm = pp->pmesh;
  c.on = h.dfl_wall;
  c.gen = h.peos->eos_data.IsGeneral();
  c.wb = h.use_wellbalance_dynamic && h.use_wb_x1;
  c.win = pm->use_spherical_polar || pm->use_cubed_sphere || pm->cart_str1;
  c.gam = h.peos->eos_data.gamma;
  c.rmax = h.wb_rmax;
  c.phimax = h.wb_phimax;
  c.is = pm->mb_indcs.is;
  c.ie = pm->mb_indcs.ie;
  c.u = h.u0;
  c.w = h.w0;
  c.wd = h.wder;
  c.q = h.wbq0;
  c.pc = h.phicc_wb;
  c.pf = h.phi_wb_x1f;
  c.x1v = pp->pcoord->x1v;
  c.bcs = pp->pmb->mb_bcs;
  return c;
}

//! the donor's values: 0 th, 1-3 m/rho, 4 rho
KOKKOS_INLINE_FUNCTION
Real DflSpec(const int q, const DvceArray5D<Real> &u, const DvceArray5D<Real> &th,
             const int m, const int k, const int j, const int i) {
  if (q == 0) return th(m,0,k,j,i);
  const Real d = u(m,IDN,k,j,i);
  return (q < 4) ? u(m,q,k,j,i)/d : d;
}

//----------------------------------------------------------------------------------------
//! \fn void Hydro::DfloorFluxInit
//! \brief the limiter's arrays and exchanges (first use)

template <class F>
void DflInit(F &flu, MeshBlockPack *pp) {
  auto *pm = pp->pmesh;
  auto &indcs = pm->mb_indcs;
  const int ng = indcs.ng, nmb = pp->nmb_thispack;
  const bool md = pm->multi_d, td = pm->three_d, cs = pm->use_cubed_sphere;
  const int n1 = indcs.nx1 + 2*ng, n2 = md ? indcs.nx2 + 2*ng : 1;
  const int n3 = td ? indcs.nx3 + 2*ng : 1;
  if (flu.dfl_th.extent_int(0) == nmb) return;
  // (a closed face (th = 0) zeroes its whole energy / tangential flux: no diffusive part)
  if (pm->multilevel || NFluid(flu) != 5 || flu.pcond != nullptr ||
      flu.pvisc != nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << "<hydro>/"
              << "dfloor_flux_limit: uniform mesh, adiabatic hydro without conduction "
              << "or viscosity only" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  Kokkos::realloc(flu.dfl_th, nmb, 1, n3, n2, n1);
  Kokkos::realloc(flu.dfl_thc, nmb, 1, 1, 1, 1);
  flu.pdfl_f0 = new DvceFaceFld4D<Real>("dfl_f0", 1, 1, 1, 1);   // (uflx's shape)
  for (int d = 0; d < 3; ++d) {
    auto &f0 = *flu.pdfl_f0;
    auto &q = (d == 0) ? f0.x1f : ((d == 1) ? f0.x2f : f0.x3f);
    const auto &f = (d == 0) ? flu.uflx.x1f : ((d == 1) ? flu.uflx.x2f : flu.uflx.x3f);
    Kokkos::realloc(q, nmb, f.extent_int(2), f.extent_int(3), f.extent_int(4));
  }
  if (pm->play != nullptr) {   // (0: the coarse side's outflow, by face)
    Kokkos::realloc(flu.dfl_lay, nmb, 4, n3, n2, n1 + 1);
  }
  flu.pbval_dfl->InitializeBuffers(1);
  if (cs) {   // the panel-seam faces (bits: x2 lo / hi, x3 lo / hi)
    // (0 - 4: DflSpec, 5: DflWall's pressure, 6 - 8: FieldFlux::Cell, its pair 7, 8,
    // 9, 10: the face's EMFs, EmfSense)
    const bool fld = !std::is_same<F, Hydro>::value;
    const int nr = fld ? 11 : (flu.dfl_wall ? 6 : 5);
    if (fld) flu.pbval_dfs->seam_xform_b = 7;
    flu.pbval_dfs->InitializeBuffers(nr);
    flu.pdfl_fs = new DvceFaceFld5D<Real>("dfl_fs", nmb, nr, n3, n2, n1);
    Kokkos::realloc(flu.pdfl_fs->x1f, nmb, nr, 1, 1, 1);
    Kokkos::realloc(flu.dfl_sm, nmb);
    auto hm = Kokkos::create_mirror_view(flu.dfl_sm);
    const int nb_[4] = {8, 12, 24, 28};
    for (int m = 0; m < nmb; ++m) {
      hm(m) = 0;
      for (int q = 0; q < 4; ++q) {
        const auto nb = pp->pmb->nghbr.h_view(m, nb_[q]);
        if (nb.gid >= 0 && nb.panel != pp->pmb->mb_panel.h_view(m)) {
          hm(m) |= (1 << q);
        }
      }
    }
    Kokkos::deep_copy(flu.dfl_sm, hm);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void Hydro::DfloorFluxLimit
//! \brief <hydro>/dfloor_flux_limit: the stage's outflows of every cell are scaled so
//! that the RK update cannot take rho below dfloor (inflows ignored, so the bound holds
//! for any inflow; convex RK combinations keep it).  Per cell,
//! th = min(1, (gam0 rho0 + gam1 rho1 - dfloor)/(beta dt sum_out A F/V)); the factors
//! go to the ghosts by one exchange, and every face takes its donor cell's factor and
//! specific values, so the two blocks of a block face hold the same flux and mass,
//! momentum and energy stay exact (no mass is created; the normal momentum of the share
//! not given: DflFace, or with dfloor_flux_wall the receiver's wall pressure, DflWall).
//! On the cubed sphere the donor
//! across a panel seam (resampled ghosts) comes from the seam record pdfl_fs (seam_raw,
//! the m/rho pair re-expressed on the receiver's basis).  Called by RKUpdate, on the
//! final fluxes (the seam fluxes already averaged).  Layered mesh: a coarse cell's
//! outflow through an interface is its fine sub-faces' (any sign), the fine side's ghost
//! takes the coarse factor (constant), and the coarse faces then take the limited fine
//! sub-faces' sum (LayerBV::FixFlux): the bound and M, E, P exact as on one level.

template <class F>
void DflLimit(F &flu, MeshBlockPack *pp, Driver *pdrive, int stage) {
  auto *pm = pp->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pp->nmb_thispack;
  const bool md = pm->multi_d, td = pm->three_d, cs = pm->use_cubed_sphere;
  DflInit(flu, pp);
  const Real g0 = pdrive->gam0[stage-1], g1 = pdrive->gam1[stage-1];
  const Real bdt = pdrive->beta[stage-1]*pm->dt;
  const Real dfl = flu.peos->eos_data.dfloor;
  const bool curv = cs || pm->use_spherical_polar || pm->cart_str1;   // (A_f/V)
  auto &vol = pp->pcoord->volume;
  auto &a1 = pp->pcoord->area.x1f;
  auto &a2 = pp->pcoord->area.x2f;
  auto &a3 = pp->pcoord->area.x3f;
  auto &size = pp->pmb->mb_size;
  auto f1 = flu.uflx.x1f, f2 = flu.uflx.x2f, f3 = flu.uflx.x3f;
  auto u0_ = flu.u0, u1_ = flu.u1, th = flu.dfl_th;
  Kokkos::deep_copy(th, 1.0);
  // (the x1 mass fluxes before the limiter: the outflows here)
  const int idn = IDN;
  auto all = Kokkos::ALL;
  auto &f0 = *flu.pdfl_f0;
  Kokkos::deep_copy(DevExeSpace(), f0.x1f, Kokkos::subview(f1, all, idn, all, all,
                                                                 all));
  // layered: a coarse interface face's outflow is that of its fine sub-faces out of the
  // coarse cell (their signs may differ), summed as FixFlux sums the fluxes
  LayerBV *lay = pm->play;
  auto q1 = f0.x1f;
  if (lay != nullptr) {
    auto rl = lay->Roles();
    auto o = flu.dfl_lay;
    par_for("dfl_lay_o", DevExeSpace(), 0, 2*nmb - 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int ms, const int k, const int j) {
      const int m = ms/2, s = ms - 2*m, i = s ? ie + 1 : is;
      if (rl(ms, 0) == 1) {
        o(m,0,k,j,i) = s ? fmin(q1(m,k,j,i), 0.0) : fmax(q1(m,k,j,i), 0.0);
      }
    });
    lay->FixFlux(o, 0, 1);
    par_for("dfl_lay_c", DevExeSpace(), 0, 2*nmb - 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int ms, const int k, const int j) {
      const int m = ms/2, i = (ms - 2*m) ? ie + 1 : is;
      if (rl(ms, 0) == 2) q1(m,k,j,i) = o(m,0,k,j,i);
    });
  }
  Real nlim = 0.0;
  // (a flat range: an MDRangePolicy's tiles took ~10 x longer on a GPU)
  const int nx1 = ie - is + 1, nji = (je - js + 1)*nx1, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("dfl_th", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &sn) {
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/nx1;
    const int i = is + idx%nx1;
    const auto &sz = size.d_view(m);
    const Real w1 = curv ? 1.0 : 1.0/sz.dx1, w2 = curv ? 1.0 : 1.0/sz.dx2;
    const Real w3 = curv ? 1.0 : 1.0/sz.dx3;
    Real q = (fmax(q1(m,k,j,i+1), 0.0)*(curv ? a1(m,k,j,i+1) : w1) +
              fmax(-q1(m,k,j,i), 0.0)*(curv ? a1(m,k,j,i) : w1));
    if (md) q += (fmax(f2(m,IDN,k,j+1,i), 0.0)*(curv ? a2(m,k,j+1,i) : w2) +
                  fmax(-f2(m,IDN,k,j,i), 0.0)*(curv ? a2(m,k,j,i) : w2));
    if (td) q += (fmax(f3(m,IDN,k+1,j,i), 0.0)*(curv ? a3(m,k+1,j,i) : w3) +
                  fmax(-f3(m,IDN,k,j,i), 0.0)*(curv ? a3(m,k,j,i) : w3));
    q *= bdt/(curv ? vol(m,k,j,i) : 1.0);
    // (less the round-off of the update itself, so the stored rho is >= dfloor)
    const Real tot = g0*u0_(m,IDN,k,j,i) + g1*u1_(m,IDN,k,j,i);
    const Real room = tot - dfl - 8.0*DBL_EPSILON*(tot + q);
    if (q > room && q > 0.0) {   // (a cell without outflow keeps th = 1)
      th(m,0,k,j,i) = (room > 0.0) ? room/q : 0.0;
      sn += 1.0;
    }
  }, Kokkos::Sum<Real>(nlim));
  flu.dfl_n += nlim;
  flu.pbval_dfl->ExchangeNow(th, flu.dfl_thc, 1);
  if (lay != nullptr) lay->FillCC(th, nullptr, -1, nullptr, 0, 1, false);   // (constant)
  const int nvar = NFluid(flu) + flu.nscalars;
  const DflWall wl = WallCtx(flu, pp);
  const auto fld = FieldOf(flu, pp);
  using Fld = decltype(FieldOf(flu, pp));
  auto cxi = cs ? pp->pcoord->cos_face_xi : DvceArray3D<Real>("dfl_c", 1, 1, 1);
  auto cet = cs ? pp->pcoord->cos_face_eta : cxi;
  DvceArray5D<Real> r2 = f2, r3 = f3;   // (the seam record's faces on the cubed sphere)
  DvceArray1D<int> sm;
  if (cs) {
    r2 = flu.pdfl_fs->x2f;
    r3 = flu.pdfl_fs->x3f;
    sm = flu.dfl_sm;
    par_for("dfl_rec2", DevExeSpace(), 0, nmb - 1, ks, ke, 0, 1, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int sd, const int i) {
      const int jf = sd ? je + 1 : js, jc = sd ? je : js;
      for (int q = 0; q < 5; ++q) {
        r2(m,q,k,jf,i) = DflSpec(q, u0_, th, m, k, jc, i);
      }
      if (wl.on) r2(m,5,k,jf,i) = wl.P(2, sd, m, k, jc, i, cxi(m,k,jf));
      if (Fld::on) {
        Real b[5];
        fld.Cell(m, k, jc, i, b);
        fld.Emf(2, m, k, jf, i, b + 3);
        b[4] *= EmfSense(2, sd);
        for (int q = 0; q < 5; ++q) r2(m,6+q,k,jf,i) = b[q];
      }
    });
    par_for("dfl_rec3", DevExeSpace(), 0, nmb - 1, 0, 1, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int sd, const int j, const int i) {
      const int kf = sd ? ke + 1 : ks, kc = sd ? ke : ks;
      for (int q = 0; q < 5; ++q) {
        r3(m,q,kf,j,i) = DflSpec(q, u0_, th, m, kc, j, i);
      }
      if (wl.on) r3(m,5,kf,j,i) = wl.P(3, sd, m, kc, j, i, cet(m,kf,j));
      if (Fld::on) {
        Real b[5];
        fld.Cell(m, kc, j, i, b);
        fld.Emf(3, m, kf, j, i, b + 3);
        b[4] *= EmfSense(3, sd);
        for (int q = 0; q < 5; ++q) r3(m,6+q,kf,j,i) = b[q];
      }
    });
    flu.pbval_dfs->InitFluxSeamRecv(flu.pdfl_fs->x2f.extent_int(1));
    flu.pbval_dfs->PackAndSendFluxSeamCC(*flu.pdfl_fs);
    auto &fs = *flu.pdfl_fs;
    while (flu.pbval_dfs->RecvAndUnpackFluxSeamCC(fs) != TaskStatus::complete) {}
    flu.pbval_dfs->ClearFluxSend();
    flu.pbval_dfs->ClearFluxRecv();
  }
  // dr = 1, 2, 3: the face's direction; the donor is (kd, jd, id); a seam face's outer
  // donor (the ghost side) comes from the record
  auto face = [=] KOKKOS_FUNCTION (const DvceArray5D<Real> &f, const DvceArray5D<Real> &r,
                                   const int dr, const int m, const int k, const int j,
                                   const int i, const Real cc) {
    const bool up = (f(m,IDN,k,j,i) > 0.0);   // the donor is the lower cell
    const int kd = (dr == 3 && up) ? k - 1 : k, jd = (dr == 2 && up) ? j - 1 : j;
    const int id = (dr == 1 && up) ? i - 1 : i;
    const int bit = (dr == 2) ? ((j == js) ? 1 : ((j == je + 1) ? 2 : 0))
                              : ((dr == 3) ? ((k == ks) ? 4 : ((k == ke + 1) ? 8 : 0))
                                 : 0);
    const bool srec = cs && bit != 0 && (sm(m) & bit) &&
                      (((bit & 5) && up) || ((bit & 10) && !up));
    Real v[5];
    for (int q = 0; q < 5; ++q) {
      v[q] = srec ? r(m,q,k,j,i) : DflSpec(q, u0_, th, m, kd, jd, id);
    }
    if (!(v[0] < 1.0)) return;
    // the mass taken leaves at the face's own normal speed F_rho/rho_d, not the donor's
    // cell velocity: a closed face keeps its pressure, not F_rho (u_f - v_d), which drove
    // a floor cell's velocity extremum (BSG C v_phi collapse).  The velocity along the
    // face's tangent e_t is kept, so both panels of a seam take the same vector: with the
    // normal (e_n - cc e_t)/s the covariant v_n is s F_rho/rho_d + cc v_t
    const int tp = (dr == 2) ? 3 : 2;
    const Real rd = v[4];
    v[dr] += sqrt(1.0 - cc*cc)*f(m,IDN,k,j,i)/rd - (v[dr] - cc*v[tp]);
    // the field's share stays whole: out of the flux here, back below
    Real ff[4] = {0.0, 0.0, 0.0, 0.0};
    if (Fld::on) {
      const bool seam = cs && bit != 0 && (sm(m) & bit);
      Real lo[3], up[3], e[2] = {0.0, 0.0};
      fld.Cell(m, k - (dr == 3), j - (dr == 2), i - (dr == 1), lo);
      fld.Cell(m, k, j, i, up);
      if (dr > 1) fld.Emf(dr, m, k, j, i, e);
      if (seam) {   // (e_r x the other panel's outward normal: this one's reversed)
        for (int q = 0; q < 3; ++q) ((bit & 5) ? lo : up)[q] = r(m,6+q,k,j,i);
        e[0] = 0.5*(e[0] + r(m,9,k,j,i));
        e[1] = 0.5*(e[1] - EmfSense(dr, (bit & 10) != 0)*r(m,10,k,j,i));
      }
      fld.Face(dr, m, k, j, i, cc, lo, up, e, ff);
      for (int q = 0; q < 4; ++q) f(m,IM1+q,k,j,i) -= ff[q];
    }
    // on the cubed sphere (or a seam record's): F_rho = rho_d s u^n (the sweep's
    // orthonormal normal), the covariant IM_t = F_rho b and IM_n = s (F_rho a + p) + c
    // IM_t: the mass leaves with the face's normal specific s F_rho/rho_d + c IM_t/F_rho
    const Real fd = f(m,IDN,k,j,i);
    if ((cc != 0.0 || srec) && fd != 0.0) {
      v[dr] = sqrt(1.0 - cc*cc)*fd/rd + cc*f(m,tp,k,j,i)/fd;
    }
    const Real fn = f(m,dr,k,j,i);
    DflFace(f, m, k, j, i, v[0], v[dr], nvar, dr);
    if (wl.on) {
      // (dfloor_flux_wall: in the share 1 - th that the donor cannot give, the face is a
      // wall for the cell on its other side, the receiver.  F_rho of FOFC's LLF is
      // dissipation, rho_d c and more, not a flow: F_rho u_f is no momentum it carried)
      const bool rrec = cs && bit != 0 && (sm(m) & bit) &&
                        (((bit & 5) && !up) || ((bit & 10) && up));
      const int kr = (dr == 3 && !up) ? k - 1 : k, jr = (dr == 2 && !up) ? j - 1 : j;
      const int ir = (dr == 1 && !up) ? i - 1 : i;
      const Real pw = rrec ? r(m,5,k,j,i) : wl.P(dr, !up, m, kr, jr, ir, cc);
      f(m,dr,k,j,i) = v[0]*fn + (1.0 - v[0])*sqrt(1.0 - cc*cc)*pw;
    }
    for (int q = 0; Fld::on && q < 4; ++q) f(m,IM1+q,k,j,i) += ff[q];
  };
  par_for("dfl_f1", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie + 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    face(f1, f1, 1, m, k, j, i, 0.0);
  });
  if (md) {
    par_for("dfl_f2", DevExeSpace(), 0, nmb - 1, ks, ke, js, je + 1, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      face(f2, r2, 2, m, k, j, i, cs ? cxi(m,k,j) : 0.0);
    });
  }
  if (td) {
    par_for("dfl_f3", DevExeSpace(), 0, nmb - 1, ks, ke + 1, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      face(f3, r3, 3, m, k, j, i, cs ? cet(m,k,j) : 0.0);
    });
  }
  // layered: the coarse interface faces take the limited fine sub-faces' sum again
  if (lay != nullptr) lay->FixFlux(f1, 0, -1, IM1);
}

//----------------------------------------------------------------------------------------
//! \fn void Hydro::DflMomentum
//! \brief <hydro>/dfloor_flux_limit, the momentum: gas that the density floor holds moves
//! no faster than the mass it can give.  The cell's momentum would carry out
//! q = dt sum_n |m_n| A_n/V; it has rho - dfloor: the momentum but its L_z part
//! pf phi_hat (EkinScale's, floor_from_ekin) is scaled by t = min(1, (rho - dfloor)/q)
//! (uniform flow: the limiter's th), E fixed (the kinetic energy taken becomes heat).
//! Otherwise gravity and pressure keep accelerating held gas whose work (the potential
//! and the enthalpy its mass flux carries, etotgrav) never arrives: KE > E, floors,
//! infall to the velocity ceiling.  The momentum taken is booked (p_ledger flr, dfl_dp),
//! not handed on: the held gas is the floor's, not the star's, and its weight can be far
//! above the pressure of the gas below (handed from cell to cell it also moved by one
//! cell per stage, a push per step and not per time: no convergence in dt).  t is
//! continuous in rho and m: no round-off decides.  After every momentum source of the
//! stage.

template <class F>
void DflMomentumT(F &flu, MeshBlockPack *pp, const Real bdt) {
  auto *pm = pp->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, nx1 = indcs.nx1;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pp->nmb_thispack;
  const bool cs = pm->use_cubed_sphere, sp = pm->use_spherical_polar;
  const bool mt = cs || sp || pm->cart_str1;   // (the metric A_f, V)
  const int nd = pm->three_d ? 3 : (pm->multi_d ? 2 : 1);
  auto &vol = pp->pcoord->volume;
  auto a1 = pp->pcoord->area.x1f, a2 = pp->pcoord->area.x2f;
  auto a3 = pp->pcoord->area.x3f;
  auto cosc = cs ? pp->pcoord->cos_cell : DvceArray3D<Real>("dfl_c", 1, 1, 1);
  auto &size = pp->pmb->mb_size;
  auto pnl = pp->pmb->mb_panel.d_view;
  auto u0_ = flu.u0;
  const Real dfl = flu.peos->eos_data.dfloor;
  // the area (Cartesian: per volume) of the face of cell (k,j,i) along d (0..2), side s
  auto af = [=] KOKKOS_FUNCTION (const int m, const int d, const int s, const int k,
                                 const int j, const int i) {
    const auto &sz = size.d_view(m);
    if (!mt) return 1.0/((d == 0) ? sz.dx1 : ((d == 1) ? sz.dx2 : sz.dx3));
    return (d == 0) ? a1(m,k,j,i+s) : ((d == 1) ? a2(m,k,j+s,i) : a3(m,k+s,j,i));
  };
  Real dp = 0.0, dk = 0.0;
  Kokkos::parallel_reduce("dfl_mom", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int n, Real &sdp, Real &sk) {
    const int m = n/(nx3*nx2*nx1), k = (n/(nx2*nx1))%nx3 + ks;
    const int j = (n/nx1)%nx2 + js, i = n%nx1 + is;
    const auto &sz = size.d_view(m);
    const Real c = cs ? cosc(m,k,j) : 0.0, det = 1.0 - c*c, v = mt ? vol(m,k,j,i) : 1.0;
    const Real mo[3] = {u0_(m,IM1,k,j,i), u0_(m,IM2,k,j,i), u0_(m,IM3,k,j,i)};
    // (the face-normal momenta; the cubed sphere's m is covariant)
    const Real mn[3] = {mo[0], (mo[1] - c*mo[2])/sqrt(det), (mo[2] - c*mo[1])/sqrt(det)};
    Real q = 0.0;
    for (int d = 0; d < nd; ++d) q += fabs(mn[d])*af(m, d, mn[d] > 0.0, k, j, i);
    q *= bdt/v;
    const Real room = fmax(u0_(m,IDN,k,j,i) - dfl, 0.0);
    if (!(q > room)) return;
    const Real t = room/q;
    // phi_hat: spherical polar e3, the cubed sphere its covariant (0, f2, f3),
    // Cartesian (-y, x)/R of the cell
    const Real x2 = CellCenterX(j - js, nx2, sz.x2min, sz.x2max);
    const Real x3 = CellCenterX(k - ks, nx3, sz.x3min, sz.x3max);
    Real f[3] = {0.0, 0.0, sp ? 1.0 : 0.0};
    if (cs) {
      GnomonicPhiHat(pnl(m), 0.25*M_PI*x2, 0.25*M_PI*x3, f[1], f[2]);
    } else if (!sp) {
      const Real x1 = CellCenterX(i - is, nx1, sz.x1min, sz.x1max);
      const Real r = sqrt(x1*x1 + x2*x2);
      if (r > 0.0) {f[0] = -x2/r; f[1] = x1/r;}
    }
    const Real msq = cs ? mo[0]*mo[0] + mo[1]*(mo[1] - c*mo[2])/det +
                          mo[2]*(mo[2] - c*mo[1])/det
                        : mo[0]*mo[0] + mo[1]*mo[1] + mo[2]*mo[2];
    const Real pf = cs ? (mo[1]*(f[1] - c*f[2]) + mo[2]*(f[2] - c*f[1]))/det
                       : mo[0]*f[0] + mo[1]*f[1] + mo[2]*f[2];
    const Real w = mt ? v : sz.dx1*sz.dx2*sz.dx3;
    sk += 0.5*(1.0 - t*t)*fmax(msq - pf*pf, 0.0)/u0_(m,IDN,k,j,i)*w;
    for (int d = 0; d < 3; ++d) {
      if (!(cs || sp) && d >= nd) continue;
      const Real pd = (1.0 - t)*(mo[d] - pf*f[d]);
      u0_(m,IM1+d,k,j,i) = mo[d] - pd;
      if (d == 0) sdp += pd*w;
    }
  }, Kokkos::Sum<Real>(dp), Kokkos::Sum<Real>(dk));
  flu.dfl_dp[0] += dp;
  flu.dfl_dp[1] += dk;
}

}  // namespace

void Hydro::DfloorFluxInit() {DflInit(*this, pmy_pack);}
void Hydro::DfloorFluxLimit(Driver *d, int stage) {
  DflLimit(*this, pmy_pack, d, stage);
}
void Hydro::DflMomentum(const Real bdt) {DflMomentumT(*this, pmy_pack, bdt);}

//----------------------------------------------------------------------------------------
//! \fn void Hydro::VphiCap
//! \brief the v_phi cap (vceil_phi; on under floor_from_ekin on a 3-D spherical-polar
//! mesh with vceil and <rad_vet>): the inversion's ceiling keeps v_phi (EkinScaleTo, L_z
//! exact), so floor gas could spin up without bound.  Here the m_phi above the cap
//! rho vceil is taken in the share s = dfloor/rho of the floor in the cell (pure floor
//! gas: all of it; dense gas: s -> 0 continuously, no density switch), E fixed (the
//! kinetic energy taken is heat), and the L_z X the capped cells lose is
//! booked in rad_vet's L_z ledger (exact sums, GlobalSums), times w, the stage's share of
//! the step: no other gas takes any (local momentum).  Nothing changes where
//! no cell is above the cap.

void Hydro::VphiCap(const Real w) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack;
  auto u0_ = u0;
  auto vol = pmy_pack->pcoord->volume;
  auto x1v = pmy_pack->pcoord->x1v, x2v = pmy_pack->pcoord->x2v;
  const Real vc = peos->eos_data.vceil, df = peos->eos_data.dfloor;
  auto a = ScratchView<DvceArray4D<Real>>("vcap_a", nmb, n3, n2, n1);
  Real sm[2] = {0.0, 0.0};   // (capped cells, their kinetic energy x vol)
  Kokkos::parallel_reduce("vcap", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*n3*n2*n1),
  KOKKOS_LAMBDA(const int t, Real &sn, Real &se) {
    const int i = t % n1, j = (t/n1) % n2, k = (t/(n1*n2)) % n3, m = t/(n1*n2*n3);
    const Real d = u0_(m,IDN,k+ks,j+js,i+is), m3 = u0_(m,IM3,k+ks,j+js,i+is);
    const Real r = x1v(m,i+is)*sin(x2v(m,j+js)), v = vol(m,k+ks,j+js,i+is);
    const Real dd = fmax(d, df), mc = copysign(dd*vc, m3);
    const bool cap = fabs(m3) > fabs(mc);
    const Real mn = cap ? m3 - (df/dd)*(m3 - mc) : m3;
    a(m,k,j,i) = (m3 - mn)*r*v;
    if (!cap) return;
    u0_(m,IM3,k+ks,j+js,i+is) = mn;
    sn += 1.0;
    se += 0.5*(m3*m3 - mn*mn)/dd*v;
  }, Kokkos::Sum<Real>(sm[0]), Kokkos::Sum<Real>(sm[1]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, sm, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (!(sm[0] > 0.0)) return;
  const Real xi = radvet::GlobalSums(pmy_pack, "vcap_xi", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
    s0 += a(m,k-ks,j-js,i-is);
  })[0];
  auto *pr = pmy_pack->pradvet;
  if (pr == nullptr || !pr->cln_lzbook) {
    std::cout << "### FATAL ERROR: the v_phi cap (vceil_phi) books the capped L_z in "
              << "rad_vet's L_z ledger (3-D spherical polar or cubed sphere)"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  pr->LzBookFluid(w*xi);
  if (global_variable::my_rank == 0) {
    std::printf("<hydro> vceil_phi cycle %d: capped cells %.0f, their L_z %.6e (x %.3g "
                "to the L_z ledger), kinetic energy x vol made heat %.6e\n",
                pmy_pack->pmesh->ncycle, sm[0], xi, w, sm[1]);
  }
}

}  // namespace hydro

namespace mhd {
void MHD::DfloorFluxInit() {hydro::DflInit(*this, pmy_pack);}
void MHD::DfloorFluxLimit(Driver *d, int stage) {
  hydro::DflLimit(*this, pmy_pack, d, stage);
}
void MHD::DflMomentum(const Real bdt) {
  hydro::DflMomentumT(*this, pmy_pack, bdt);
}
}  // namespace mhd
