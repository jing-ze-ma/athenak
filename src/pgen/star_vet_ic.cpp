//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_ic.cpp
//! \brief star_vet (piece): the initial-state passes -- the seed field, StarIcPost
//! (the thin atmosphere), StarIcEquil (the discrete equilibrium) and the N^2 band of the
//! seed.

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"
#include "hydro/hydro_wball.hpp"   // (WbRadRef: the wb_level rr potentials)

namespace star {
void StarGasFile(const std::string &fn, Mesh *pm);

//----------------------------------------------------------------------------------------
//! \fn void StarSeedField()
//! \brief <mhd>, fresh start: the weak seed field B = curl A,
//! A = a r sqrt(2 P(r)) (-y, x, 0)/2 (Cartesian, unit radius: the axial field's
//! potential, A_phi = a r sin(theta) sqrt(2 P)/2), P of the initial column at the edge
//! radius: about an axial field of a plasma beta that falls with the column's pressure.
//! The faces are the circulation of A around their edges (dxedge, area: the CT of
//! MHD::CT; spherical polar the x3 edges only, the cubed sphere both tangential edges,
//! A on each edge's unit tangent), so div B = 0 to round-off; the amplitude a is set so
//! that the SMALLEST beta of the active cells (all ranks) is 1e5.  |B|^2/2 is added to
//! the total energy of every cell.

void StarSeedField(ParameterInput *pin, Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  mhd::MHD *pmh = pmbp->pmhd;
  const Real beta = 1.0e5;   // the smallest beta of the active cells
  auto &indcs = pm->mb_indcs;
  const int n1 = indcs.nx1 + 2*indcs.ng;
  const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const bool cs = pm->use_cubed_sphere;
  auto crho = star_rho_, ceint = star_eint_;
  const Real rlo = star_rlo_, dr = star_dr_;
  const int nf = star_nf_;
  auto eos = pmh->peos->eos_data;
  auto &x1f = pmbp->pcoord->xx1f;
  auto &x2f = pmbp->pcoord->xx2f;
  auto &x1v = pmbp->pcoord->x1v;
  auto &x2v = pmbp->pcoord->x2v;
  auto &x3v = pmbp->pcoord->x3v;
  auto &x3f = pmbp->pcoord->xx3f;
  auto cc = pmbp->pcoord->cos_cell, sn = pmbp->pcoord->sin_cell;
  auto a1 = pmbp->pcoord->area.x1f, a2 = pmbp->pcoord->area.x2f;
  auto a3 = pmbp->pcoord->area.x3f;
  auto dxe2 = pmbp->pcoord->dxedge.x2e, dxe3 = pmbp->pcoord->dxedge.x3e;
  auto &size = pmbp->pmb->mb_size;
  auto pnl = pmbp->pmb->mb_panel.d_view;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  auto b1 = pmh->b0.x1f, b2 = pmh->b0.x2f, b3 = pmh->b0.x3f;
  auto u0 = pmh->u0;
  auto phi = pmh->phicc0;
  const bool etg = pmh->use_etotgrav;
  DvceArray1D<Real> bt("star_beta", (nmb1 + 1)*nx3*nx2*nx1);
  // the field of amplitude 1/sqrt(beta), then scaled by sqrt(beta_min/beta) (beta goes
  // as 1/B^2): the smallest beta of the active cells is beta.  beta of a cell: the gas
  // energy without |B|^2/2 (added below)
  const Real a = 1.0/sqrt(beta);
  // dxedge x A on the x2 (along = 2) or x3 (along = 3) edge at x1 face i, x2 index j,
  // x3 index k (the face of the other tangential direction, the centre of its own)
  auto aedge = KOKKOS_LAMBDA(const int along, const int m, const int k, const int j,
                             const int i) {
    const Real r = x1f(m,i);
    const Real p = eos.Pressure(StarLogInterp(crho, rlo, dr, nf, r),
                                StarLogInterp(ceint, rlo, dr, nf, r));
    const Real w = 0.5*a*r*sqrt(2.0*p);
    if (!cs) {   // A_phi on the x3 edges at theta = x2f
      return (along == 3) ? dxe3(m,k,j,i)*w*sin(x2f(m,j)) : 0.0;
    }
    const auto &sz = size.d_view(m);
    const bool a2e = (along == 2);
    const Real xi = 0.25*M_PI*(a2e ? CellCenterX(j - js, nx2, sz.x2min, sz.x2max)
                                   : LeftEdgeX(j - js, nx2, sz.x2min, sz.x2max));
    const Real et = 0.25*M_PI*(a2e ? LeftEdgeX(k - ks, nx3, sz.x3min, sz.x3max)
                                   : CellCenterX(k - ks, nx3, sz.x3min, sz.x3max));
    Real q[3], e1[3], e2[3];
    cubed_sphere::PanelToCart(pnl(m), xi, et, q);
    cubed_sphere::PanelTangents(pnl(m), xi, et, e1, e2);
    const Real *t = (along == 2) ? e1 : e2;
    const Real tn = sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]);
    return ((along == 2) ? dxe2(m,k,j,i) : dxe3(m,k,j,i))*w*(t[1]*q[0] - t[0]*q[1])/tn;
  };
  par_for("star_bfaces", DevExeSpace(), 0, nmb1, 0, n3, 0, n2, 0, n1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (k < n3 && j < n2) {
      b1(m,k,j,i) = (aedge(3, m, k, j+1, i) - aedge(3, m, k, j, i) -
                     aedge(2, m, k+1, j, i) + aedge(2, m, k, j, i))/a1(m,k,j,i);
    }
    if (k < n3 && i < n1) {
      const Real ar = a2(m,k,j,i);
      b2(m,k,j,i) = (ar > 0.0) ? -(aedge(3, m, k, j, i+1) - aedge(3, m, k, j, i))/ar
                               : 0.0;
    }
    if (j < n2 && i < n1) {
      b3(m,k,j,i) = (aedge(2, m, k, j, i+1) - aedge(2, m, k, j, i))/a3(m,k,j,i);
    }
  });
  Real bmin = 1.0e300;
  for (int pass = 0; pass < 2; ++pass) {
    bmin = 1.0e300;
    Kokkos::parallel_reduce("star_beta", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                            DevExeSpace(), {0, 0, 0, 0}, {nmb1 + 1, nx3, nx2, nx1}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &mn) {
      const int kk = k + ks, jj = j + js, ii = i + is;
      const Real em = StarEmagCell(b1, b2, b3, cs, cc, sn, x1v, x1f, x2v, x2f, x3v, x3f,
                                   m, kk, jj, ii);
      const Real d = u0(m,IDN,kk,jj,ii);
      const Real ke = cs ? StarKeCs(u0(m,IM1,kk,jj,ii), u0(m,IM2,kk,jj,ii),
                                    u0(m,IM3,kk,jj,ii), d, cc(m,kk,jj))
                         : 0.5*(SQR(u0(m,IM1,kk,jj,ii)) + SQR(u0(m,IM2,kk,jj,ii)) +
                                SQR(u0(m,IM3,kk,jj,ii)))/d;
      const Real e = u0(m,IEN,kk,jj,ii) - ke - (etg ? d*phi(m,kk,jj,ii) : 0.0);
      const Real b = (em > 0.0) ? eos.Pressure(d, e)/em : 1.0e300;
      bt(((m*nx3 + k)*nx2 + j)*nx1 + i) = b;
      mn = fmin(mn, b);
    }, Kokkos::Min<Real>(bmin));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &bmin, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
    if (pass == 1 || !(bmin < 1.0e300)) break;
    const Real sc = sqrt(bmin/beta);
    par_for("star_bsc", DevExeSpace(), 0, nmb1, 0, n3, 0, n2, 0, n1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (k < n3 && j < n2) b1(m,k,j,i) *= sc;
      if (k < n3 && i < n1) b2(m,k,j,i) *= sc;
      if (j < n2 && i < n1) b3(m,k,j,i) *= sc;
    });
  }
  par_for("star_bemag", DevExeSpace(), 0, nmb1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    u0(m,IEN,k,j,i) += StarEmagCell(b1, b2, b3, cs, cc, sn, x1v, x1f, x2v, x2f, x3v, x3f,
                                    m, k, j, i);
  });
  auto hb = Kokkos::create_mirror_view_and_copy(HostMemSpace(), bt);
  std::vector<Real> v(hb.data(), hb.data() + hb.extent(0));
  std::sort(v.begin(), v.end());
  if (global_variable::my_rank == 0 && !v.empty()) {
    std::cout << "star_vet: <mhd> seed field, smallest beta " << beta << ": beta of the "
              << "active cells min " << bmin << ", median (rank 0) " << v[v.size()/2]
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn StarEmagH StarEmagHost()
//! \brief |B|^2/2 of every cell of the current field b0 (StarEmagCell), on the host

StarEmagH StarEmagHost(MeshBlockPack *pmbp) {
  StarEmagH r;
  mhd::MHD *pmh = pmbp->pmhd;
  if (pmh == nullptr) return r;
  auto &c = pmbp->pcoord;
  const bool cs = pmbp->pmesh->use_cubed_sphere;
  auto b1 = pmh->b0.x1f, b2 = pmh->b0.x2f, b3 = pmh->b0.x3f;
  auto cc = c->cos_cell, sn = c->sin_cell;
  auto x1v = c->x1v, x1f = c->xx1f, x2v = c->x2v, x2f = c->xx2f, x3v = c->x3v;
  auto x3f = c->xx3f;
  const auto &u0 = pmh->u0;
  DvceArray4D<Real> em("star_emag", u0.extent_int(0), u0.extent_int(2), u0.extent_int(3),
                       u0.extent_int(4));
  par_for("star_emagh", DevExeSpace(), 0, u0.extent_int(0) - 1, 0, u0.extent_int(2) - 1,
          0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    em(m,k,j,i) = StarEmagCell(b1, b2, b3, cs, cc, sn, x1v, x1f, x2v, x2f, x3v, x3f, m,
                               k, j, i);
  });
  r.on = true;
  r.h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), em);
  return r;
}

//----------------------------------------------------------------------------------------
//! \fn void StarAtmPhiEff
//! \brief the x1 WB pair's Phi_eff rebuilt above the face x1f(ia) from the
//! per-cell reference accelerations a[i - ia] (cells ia..ie), each segment taking the
//! true potential's own difference minus a dr; the ghosts above ie are shifted with the
//! face x1f(ie+1).  Radial vectors (block 0): pc0/pf0 the pgen's Phi_eff at the cells /
//! x1 faces, p0c/p0f the true potential, x1v/x1f the grid; out pc (n1), pf (n1 + 1),
//! equal to pc0/pf0 at and below the face x1f(ia).

void StarAtmPhiEff(const int ia, const int ie, const std::vector<Real> &a,
                   const std::vector<Real> &pc0, const std::vector<Real> &pf0,
                   const std::vector<Real> &p0c, const std::vector<Real> &p0f,
                   const std::vector<Real> &x1v, const std::vector<Real> &x1f,
                   std::vector<Real> &pc, std::vector<Real> &pf) {
  const int n1 = static_cast<int>(pc0.size());
  pc = pc0;
  pf = pf0;
  for (int i=ia; i<=ie; ++i) {
    const Real ai = a[i - ia];
    pf[i+1] = pf[i] + (p0f[i+1] - p0f[i]) - ai*(x1f[i+1] - x1f[i]);
    pc[i] = pf[i] + (p0c[i] - p0f[i]) - ai*(x1v[i] - x1f[i]);
  }
  const Real dsh = pf[ie+1] - pf0[ie+1];
  for (int i=ie+1; i<n1; ++i) {
    pc[i] = pc0[i] + dsh;
    pf[i+1] = pf0[i+1] + dsh;
  }
}

//! \fn void StarAtmRadial
//! \brief the radial (k = ks, j = js; the global column, x1rows::Column) profiles
//! StarAtmPhiEff reads (device)
void StarAtmRadial(MeshBlockPack *pmbp, std::vector<Real> &pc0, std::vector<Real> &pf0,
                   std::vector<Real> &p0c, std::vector<Real> &p0f, std::vector<Real> &x1v,
                   std::vector<Real> &x1f, std::vector<Real> &ar0) {
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto &indcs = pmbp->pmesh->mb_indcs;
  const int ks = indcs.ks, js = indcs.js;
  const int n1 = indcs.nx1 + 2*indcs.ng;
  auto hpc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc_wb);
  auto hpf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phi_wb_x1f);
  auto hp0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc0);
  auto hq0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phi0->x1f);
  auto har = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pradvet->arad_ref);
  pc0 = x1rows::Column(pmbp, n1, [&](const int m, const int i) {return hpc(m,ks,js,i);});
  p0c = x1rows::Column(pmbp, n1, [&](const int m, const int i) {return hp0(m,ks,js,i);});
  ar0 = x1rows::Column(pmbp, n1, [&](const int m, const int i) {return har(m,ks,js,i);});
  pf0 = x1rows::Column(pmbp, n1 + 1, [&](const int m, const int i) {
    return hpf(m,ks,js,i);});
  p0f = x1rows::Column(pmbp, n1 + 1, [&](const int m, const int i) {
    return hq0(m,ks,js,i);});
  x1rows::Grid(pmbp, &x1f, &x1v);
}

//! \fn void StarAtmWrite
//! \brief Phi_eff (cells >= ia, x1 faces >= ia + 1, ghosts included) and a_ref (cells
//! ia..ie) of every block from the radial vectors (the global column: ia, ie and the
//! vectors' index i + nx1 lx1)
void StarAtmWrite(MeshBlockPack *pmbp, const int ia, const std::vector<Real> &a,
                  const std::vector<Real> &pc, const std::vector<Real> &pf) {
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  Mesh *pm = pmbp->pmesh;
  auto &indcs = pm->mb_indcs;
  const int n1 = indcs.nx1 + 2*indcs.ng;
  const int ie = static_cast<int>(pc.size()) - 1 - indcs.ng;
  auto hpc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc_wb);
  auto hpf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phi_wb_x1f);
  auto har = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pradvet->arad_ref);
  for (int m=0; m<hpc.extent_int(0); ++m) {
    const int o = indcs.nx1*pm->lloc_eachmb[pmbp->gids + m].lx1;
    for (int k=0; k<hpc.extent_int(1); ++k) {
      for (int j=0; j<hpc.extent_int(2); ++j) {
        for (int i=std::max(ia - o, 0); i<n1; ++i) hpc(m,k,j,i) = pc[i + o];
        for (int i=std::max(ia + 1 - o, 0); i<=n1; ++i) hpf(m,k,j,i) = pf[i + o];
        for (int i=std::max(ia - o, 0); i<=std::min(ie - o, n1 - 1); ++i) {
          har(m,k,j,i) = a[i + o - ia];
        }
      }
    }
  }
  Kokkos::deep_copy(fl.phicc_wb, hpc);
  Kokkos::deep_copy(fl.phi_wb_x1f, hpf);
  Kokkos::deep_copy(pmbp->pradvet->arad_ref, har);
}

//! \fn std::vector<Real> StarPhiMatch
//! \brief Phi_eff of the x1 WB pair from a_ref, cell by cell, ghosts included: over cell i
//! the true potential's own difference minus a_ref,i dr, zero shift at the first face at
//! or above rin.  The hydro then gives a cell rho a_ref,i, which is what the radiation
//! solves take off: whatever a_ref is, it drops out.  (The integral of the column's
//! kt F/c, resolved inside the cell, is another acceleration than a_ref = kt(x1v) F/c
//! where the opacity varies within a cell, and the difference pushed the gas for the
//! whole run.)  Returns a_ref of the global column

std::vector<Real> StarPhiMatch(MeshBlockPack *pmbp, const Real rin) {
  std::vector<Real> pc, pf, p0c, p0f, x1v, x1f, a;
  StarAtmRadial(pmbp, pc, pf, p0c, p0f, x1v, x1f, a);
  const int n1 = static_cast<int>(pc.size());
  int i0 = pmbp->pmesh->mb_indcs.is;
  while (i0 < n1 - 1 && x1f[i0] < rin*(1.0 - 1.0e-12)) {++i0;}
  pf[i0] = p0f[i0];
  for (int i=i0; i<n1; ++i) {
    pf[i+1] = pf[i] + (p0f[i+1] - p0f[i]) - a[i]*(x1f[i+1] - x1f[i]);
  }
  for (int i=i0-1; i>=0; --i) {
    pf[i] = pf[i+1] - (p0f[i+1] - p0f[i]) + a[i]*(x1f[i+1] - x1f[i]);
  }
  for (int i=0; i<n1; ++i) {
    pc[i] = pf[i] + (p0c[i] - p0f[i]) - a[i]*(x1v[i] - x1f[i]);
  }
  std::vector<Real> aw(a);   // (StarAtmWrite from ia = -1: the face 0 too)
  aw.insert(aw.begin(), 0.0);
  StarAtmWrite(pmbp, -1, aw, pc, pf);
  return a;
}

//! \fn void StarPhiReport
//! \brief the start's line: the largest |a_hydro - a_ref|/g over the active cells, a_hydro
//! the acceleration that Phi_eff gives the gas for the reference (round-off).  cum not
//! empty: a restart file from before StarPhiMatch, whose run took Phi_eff from cum, the
//! integral of the column's kt F/c: also what its gas felt in the cells that still hold
//! the pgen's own a_ref (aref0)

void StarPhiReport(MeshBlockPack *pmbp, const std::vector<Real> &aref0,
                   const std::vector<Real> &cum) {
  std::vector<Real> pc, pf, p0c, p0f, x1v, x1f, a;
  StarAtmRadial(pmbp, pc, pf, p0c, p0f, x1v, x1f, a);
  const int is = pmbp->pmesh->mb_indcs.is, ng = pmbp->pmesh->mb_indcs.ng;
  const int ie = static_cast<int>(pc.size()) - 1 - ng;
  auto old = [&](const Real r) {
    int i;
    Real w;
    StarProfIdx(r, star_rlo_, star_dr_, star_nf_, i, w);
    return (1.0 - w)*cum[i] + w*cum[i+1];
  };
  Real dn = 0.0, dm = 0.0, rn = x1v[is], rm = x1v[is];
  for (int i=is; i<=ie; ++i) {
    const Real dg = p0f[i+1] - p0f[i], ad = a[i]*(x1f[i+1] - x1f[i]);
    const Real d = (dg - (pf[i+1] - pf[i]) - ad)/dg;
    if (fabs(d) > fabs(dn)) {dn = d; rn = x1v[i];}
    if (cum.empty() || a[i] != aref0[i]) {continue;}
    const Real o = (old(x1f[i+1]) - old(x1f[i]) - ad)/dg;
    if (fabs(o) > fabs(dm)) {dm = o; rm = x1v[i];}
  }
  if (global_variable::my_rank != 0) {return;}
  std::cout << "star_vet: Phi_eff against a_ref: max |a_hydro - a_ref| " << fabs(dn)
            << " g at r " << rn << std::endl;
  if (dm != 0.0) {
    std::cout << "### NOTE star_vet: this restart file is from a code whose Phi_eff did "
              << "not match a_ref cell by cell: its gas felt a false force of up to "
              << fabs(dm) << " g " << (dm > 0.0 ? "outward" : "inward") << " (at r " << rm
              << "). It ends at this restart: the force there changes at once by that "
              << "amount" << std::endl;
  }
}

//! the WB stencil's pressures at the x1 faces i and i + 1 of the column's cell i at the
//! trial rho di (its own T; the neighbours' bd, be, tc; Phi_eff pc, pf): the hydrostatic
//! walk of star_ic_balance, StarIcPost and StarIcEquil
void StarWalkFaceP(const EOS_Data &eos, const WBOption wbo, const std::vector<Real> &bd,
                   const std::vector<Real> &be, const std::vector<Real> &tc,
                   const std::vector<Real> &pc, const std::vector<Real> &pf, const int i,
                   const Real di, Real &pimh, Real &piph) {
  Real ei, p, cr, ct, cv;
  eos.ThermoAt(di, tc[i], ei, p, cr, ct, cv);
  WBState s0, s1, s2, s3, s4;
  WBBackgroundStencil(eos, wbo, bd[i-1], di, bd[i+1], be[i-1], ei, be[i+1],
                      pc[i-1], pf[i], pc[i], pf[i+1], pc[i+1], s0, s1, s2, s3, s4,
                      tc[i-1], tc[i], tc[i+1]);
  pimh = s1.p;
  piph = s3.p;
}

//! the host cell (m, k, j, i) of u0 at rho d and T t, v kept (ph = Phi_0, em = |B|^2/2)
template <class H>
void StarSetCell(const EOS_Data &eos, const H &hu, const int m, const int k, const int j,
                 const int i, const Real d, const Real t, const Real ph, const Real em) {
  const Real dold = hu(m,IDN,k,j,i);
  const Real v1 = hu(m,IM1,k,j,i)/dold, v2 = hu(m,IM2,k,j,i)/dold;
  const Real v3 = hu(m,IM3,k,j,i)/dold;
  Real e, p, cr, ct, cv;
  eos.ThermoAt(d, t, e, p, cr, ct, cv);
  hu(m,IDN,k,j,i) = d;
  hu(m,IM1,k,j,i) = d*v1;
  hu(m,IM2,k,j,i) = d*v2;
  hu(m,IM3,k,j,i) = d*v3;
  hu(m,IEN,k,j,i) = e + 0.5*d*(v1*v1 + v2*v2 + v3*v3) + d*ph + em;
}

//----------------------------------------------------------------------------------------
//! \fn void StarIcPost
//! \brief problem/star_ic_rad_atm_post: the thin atmosphere's discrete
//! hydrostatic re-balance at the gas T left by <rad_vet>/ic_rad, with a_ref = the
//! module's own face-mean force at that state (see the enrolment in UserProblem).
//! Called once, on a fresh start, by Driver::Initialize after IcRadRun.

void StarIcPost(Mesh *pm) {
  if (!star_atp_) return;
  MeshBlockPack *pmbp = pm->pmb_pack;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *pvet = pmbp->pradvet;
  auto eos = fl.eos;
  const WBOption wbo = fl.wb_option;
  auto &indcs = pm->mb_indcs;
  // (the global column: ia, ie and the radial vectors; block cell i is g = i + o)
  const int ieb = indcs.ie, ie = x1rows::Ie(pm);
  const int is = indcs.is, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmbp->nmb_thispack;
  const int n1 = x1rows::Nc(pm);
  auto row0 = [&](const int m) {return indcs.nx1*pm->lloc_eachmb[pmbp->gids + m].lx1;};
  const int ia = star_atp_ia_;
  const Real dfl = star_atp_dfl_, cl = pvet->c_light;
  if (ia < is + 2 || ia > ie) {
    StarFatal("star_ic_rad_atm_post: the first atmosphere cell is not inside the mesh",
              __FILE__, __LINE__);
  }
  std::vector<Real> pc0, pf0, p0c, p0f, x1v, x1f, ar0;
  StarAtmRadial(pmbp, pc0, pf0, p0c, p0f, x1v, x1f, ar0);
  auto hu = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.u0);
  auto hp0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc0);
  const StarEmagH emh = StarEmagHost(pmbp);   // (<mhd>: |B|^2/2, the field kept)
  auto hf0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->f0x1);
  // the cell T (host, the code's EOS) of every cell i >= ia - 2, its shell sums
  const int i0 = ia - 2;
  const int nr = ie - i0 + 1;
  const int nk = ke - ks + 1, nj = je - js + 1;
  std::vector<Real> tcell(static_cast<std::size_t>(nmb)*nk*nj*nr);
  // per radial index: sum T, sum rho, count, sum F0 (x1 face i); min T, max T
  std::vector<Real> sh(4*nr, 0.0), tmn(nr, 1.0e300), tmx(nr, -1.0e300);
  auto cid = [&](const int m, const int k, const int j, const int i) {
    return ((static_cast<std::size_t>(m)*nk + (k - ks))*nj + (j - js))*nr + (i - i0);
  };
  Real ff = 0.0;   // F0 of the top face x1f(ie+1), summed
  // <mesh>/layout_invariant: the shell sums order-independent (ReproSum)
  const bool lay = pm->layout_invariant;
  repro::ReproVec rv(lay ? 4*nr + 1 : 0);
  for (int m=0; m<nmb; ++m) {
    const int o = row0(m);
    for (int k=ks; k<=ke; ++k) {
      for (int j=js; j<=je; ++j) {
        for (int g=std::max(i0, is + o); g<=std::min(ie, ieb + o); ++g) {
          const int i = g - o;
          const Real d = hu(m,IDN,k,j,i);
          const Real ek = 0.5*(SQR(hu(m,IM1,k,j,i)) + SQR(hu(m,IM2,k,j,i)) +
                               SQR(hu(m,IM3,k,j,i)))/d;
          const Real e = hu(m,IEN,k,j,i) - ek - d*hp0(m,k,j,i) - emh(m,k,j,i);
          const Real t = eos.Temperature(d, e);
          tcell[cid(m,k,j,g)] = t;
          if (lay) {
            rv.Add(4*(g - i0), t);
            rv.Add(4*(g - i0) + 1, d);
            rv.Add(4*(g - i0) + 2, 1.0);
            rv.Add(4*(g - i0) + 3, hf0(m,k,j,i));
          } else {
            sh[4*(g - i0)] += t;
            sh[4*(g - i0) + 1] += d;
            sh[4*(g - i0) + 2] += 1.0;
            sh[4*(g - i0) + 3] += hf0(m,k,j,i);
          }
          tmn[g - i0] = std::min(tmn[g - i0], t);
          tmx[g - i0] = std::max(tmx[g - i0], t);
        }
        if (ieb + o != ie) continue;   // (the top face: the outermost row)
        if (lay) {
          rv.Add(4*nr, hf0(m,k,j,ieb+1));
        } else {
          ff += hf0(m,k,j,ieb+1);
        }
      }
    }
  }
  if (lay) {
    rv.Merge();
    for (int q=0; q<4*nr; ++q) {sh[q] = rv.Value(q);}
    ff = rv.Value(4*nr);
  }
#if MPI_PARALLEL_ENABLED
  if (!lay) {
    MPI_Allreduce(MPI_IN_PLACE, sh.data(), 4*nr, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &ff, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  }
  MPI_Allreduce(MPI_IN_PLACE, tmn.data(), nr, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, tmx.data(), nr, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  // the 1-D column on x1 indices (shell means): T, rho, the face flux F0
  std::vector<Real> bd(n1, 0.0), be(n1, 0.0), tc(n1, 0.0), d0(n1, 0.0), f0(n1 + 1, 0.0);
  for (int i=i0; i<=ie; ++i) {
    const Real cnt = sh[4*(i - i0) + 2];
    tc[i] = sh[4*(i - i0)]/cnt;
    bd[i] = sh[4*(i - i0) + 1]/cnt;
    f0[i] = sh[4*(i - i0) + 3]/cnt;
    d0[i] = bd[i];
  }
  f0[ie+1] = ff/sh[4*(ie - i0) + 2];
  tc[ie+1] = tc[ie];   // the outflow ghost: the edge cell's T and rho
  bd[ie+1] = bd[ie];
  d0[ie+1] = bd[ie+1];
  for (int i=i0; i<=ie+1; ++i) {
    Real p, cr, ct, cv;
    eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
  }
  std::vector<Real> pc, pf;
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, pc, pf, i, di, pimh, piph);
  };
  // a_ref of the cells ia..ie: start from the pgen's
  std::vector<Real> a(ie - ia + 1), an(ie - ia + 1);
  for (int i=ia; i<=ie; ++i) a[i - ia] = ar0[i];
  int ilast = ia - 1, npass = 0, iprev = -1;
  Real rmx = 0.0, chg = 0.0;
  for (int pass=0; pass<60; ++pass) {
    ++npass;
    iprev = ilast;
    StarAtmPhiEff(ia, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
    // outward: PL_i(d_i) = PR_{i-1}(d_{i-1}), from ia; stop where rho reaches the floor
    for (int i=ia; i<=ie+1; ++i) {
      bd[i] = d0[i];
      Real p, cr, ct, cv;
      eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
    }
    ilast = ia - 1;
    rmx = 0.0;
    for (int i=ia; i<=ie; ++i) {
      Real pl, pr;
      walk(i-1, bd[i-1], pl, pr);
      const Real target = pr;
      auto res = [&](const Real lx) {
        Real q1, q2;
        walk(i, exp(lx), q1, q2);
        return q1/target - 1.0;
      };
      const auto r = StarSecant(log(bd[i]), res);
      if (!std::isfinite(r.first) || !(exp(r.first) > dfl*(1.0 + 1.0e-6)) ||
          fabs(r.second) > 1.0e-10) {
        break;
      }
      rmx = std::max(rmx, fabs(r.second));
      bd[i] = exp(r.first);
      Real p, cr, ct, cv;
      eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
      ilast = i;
    }
    if (ilast < ia) break;
    // the module's face-mean force at this state (cells ia..ilast; the floor above keeps
    // the pgen's a_ref)
    std::vector<Real> kd, kt, kk;
    for (int i=ia-1; i<=ie+1; ++i) {
      kd.push_back(bd[i]);
      kt.push_back(tc[i]);
    }
    StarKtEval(pvet->otab, kd, kt, kk);
    // (TEST TRK_KD: the faces' depth factors, as StarBalance; fk[q] = cell q's low face)
    std::vector<Real> fk(kd.size() + 1, 1.0);
    if (pvet->cln_kdon) {
      std::vector<Real> g;
      StarKapSlope(pvet, eos, kd, kt, g);
      for (int i=ia; i<=ie; ++i) {
        const int q = i - (ia - 1);
        fk[q] = StarKirch(kd[q-1], kt[q-1], kk[q-1], g[q-1], x1f[i] - x1v[i-1],
                          kd[q], kt[q], kk[q], g[q], x1v[i] - x1f[i]);
      }
    }
    chg = 0.0;
    for (int i=ia; i<=ie; ++i) {
      if (i > ilast) {
        an[i - ia] = ar0[i];
        continue;
      }
      const int q = i - (ia - 1);
      const Real dl = x1f[i] - x1f[i-1], dc = x1f[i+1] - x1f[i];
      const Real du = x1f[i+2] - x1f[i+1];
      const Real rkc = bd[i]*kk[q];
      const Real rkl = (dc*bd[i-1]*kk[q-1] + dl*rkc)/(dl + dc);
      const Real rkr = (i == ie) ? rkc : (du*rkc + dc*bd[i+1]*kk[q+1])/(dc + du);
      // (star_ic_aref_share: the write-back's cell-row force, as StarBalance)
      const Real vs = (x1f[i+1]*x1f[i+1]*x1f[i+1] - x1f[i]*x1f[i]*x1f[i])/3.0;
      an[i - ia] = star_ash_ ?
          kk[q]*(x1f[i+1]*x1f[i+1]*(x1f[i+1] - x1v[i])*f0[i+1] +
                 x1f[i]*x1f[i]*(x1v[i] - x1f[i])*f0[i])/(cl*vs)*0.5*(fk[q] + fk[q+1]) :
          0.5*(rkl*fk[q]*f0[i] + rkr*fk[q+1]*f0[i+1])/(cl*bd[i]);
      chg = std::max(chg, fabs(an[i - ia]/a[i - ia] - 1.0));
    }
    if (chg < 1.0e-12 && ilast == iprev) break;
    a = an;
  }
  // the cells above ilast keep the pgen's a_ref (what a restart rebuilds; a no-op after
  // a converged pass) and Phi_eff follows a
  for (int i=ilast+1; i<=ie; ++i) a[i - ia] = ar0[i];
  StarAtmPhiEff(ia, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
  // write back: rho of the column, e from (rho, the cell's own T), v kept; a_ref and
  // Phi_eff of the pass that produced this rho
  Real dmx = 0.0, rdm = 0.0, tsp = 0.0, amx = 0.0, ram = 0.0;
  for (int i=ia; i<=ilast; ++i) {
    if (fabs(bd[i]/d0[i] - 1.0) > dmx) {
      dmx = fabs(bd[i]/d0[i] - 1.0);
      rdm = x1v[i];
    }
    if (fabs(a[i - ia] - ar0[i])/(star_gm_/SQR(x1v[i])) > amx) {
      amx = fabs(a[i - ia] - ar0[i])/(star_gm_/SQR(x1v[i]));
      ram = x1v[i];
    }
    tsp = std::max(tsp, tmx[i - i0]/tmn[i - i0] - 1.0);
  }
  for (int m=0; m<nmb; ++m) {
    const int o = row0(m);
    for (int k=ks; k<=ke; ++k) {
      for (int j=js; j<=je; ++j) {
        for (int g=std::max(ia, is + o); g<=std::min(ilast, ieb + o); ++g) {
          const int i = g - o;
          StarSetCell(eos, hu, m, k, j, i, bd[g], tcell[cid(m,k,j,g)], hp0(m,k,j,i),
                      emh(m,k,j,i));
        }
      }
    }
  }
  Kokkos::deep_copy(fl.u0, hu);
  StarAtmWrite(pmbp, ia, a, pc, pf);
  // recorded in the input (and so in every restart file): a restart rebuilds the pgen's
  // a_ref and Phi_eff and then applies these (UserProblem), bit for bit.  One short key
  // per re-balanced cell (a long value would pad every line of the restart file's
  // parameter dump past its 40 KB header limit); the cells above keep the pgen's a_ref
  {
    const int na = std::max(ilast - ia + 1, 0);
    star_pin_->SetString("problem", "star_ic_rad_atm_ia", std::to_string(ia));
    star_pin_->SetString("problem", "star_ic_rad_atm_na", std::to_string(na));
    char key[40], buf[40];
    for (int n=0; n<na; ++n) {
      snprintf(key, sizeof(key), "star_ic_rad_atm_a%03d", n);
      snprintf(buf, sizeof(buf), "%.17g", a[n]);
      star_pin_->SetString("problem", key, buf);
    }
  }
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: star_ic_rad_atm_post: cells " << ia << " .. " << ilast
              << " (r " << x1v[ia] << " .. " << x1v[std::max(ilast, ia)] << ") "
              << "re-balanced at the ic_rad gas T, " << npass << " passes (last max "
              << "|da/a| " << chg << ", face residual " << rmx << "): max |rho/rho_ic - "
              << "1| " << dmx << " at r = " << rdm << ", max |a_ref - a_ref,pgen|/g "
              << amx << " at r = " << ram << ", lateral T spread " << tsp << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarIcEquil
//! \brief problem/star_ic_equil: one round of the discrete equilibrium of the initial
//! state on the code's own operators.  Driver::Initialize calls it after every
//! <rad_vet>/ic_rad run of a fresh start and repeats both while user_icpost_again.  Each
//! round:
//! (1) ic_rad relaxes E, F and the gas T at fixed rho (the relax steps of
//!     star_ic_equil_dtfac x dt: the steady state of the transport, the frozen MLT
//!     scaffold (w = 1) and the gas-radiation exchange, i.e. L_rad + L_MLT = L_in at
//!     every face), then ONE pass with the radiative force on (rad_vet icr_fmeas) gives
//!     the module's own net momentum deposit dm - dt rho a_ref of every cell;
//! (2) the force per volume f = dm/dt + rho a_ref (radiation pressure gradient form,
//!     independent of rho at fixed E) gives a_ref = f/rho; Phi_eff is rebuilt above the
//!     face x1f(is) from these a_ref (StarAtmPhiEff) and rho is re-marched at the
//!     relaxed T in the discrete balance of the x1 WB pair (the star_ic_balance face
//!     condition) OUTWARD from the wall cell (its rho kept) to the floor, a_i =
//!     f_i/rho_i solved with rho_i in each face solve; e from (rho, T).
//! It stops (no update) when both residuals -- the measured module deposit and the WB
//! face condition, as accelerations / g -- are below star_ic_equil_tol, or after
//! star_ic_equil_maxit rounds.  The star_seed factor is applied after it (deferred).
//! a_ref travels in the restart files (kStarDicTag).  The x1 structure is taken from the
//! shell means (the initial state is l = 0); each cell keeps its own T and rho/<rho>.

void StarIcEquil(Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *pvet = pmbp->pradvet;
  auto eos = fl.eos;
  const WBOption wbo = fl.wb_option;
  auto &indcs = pm->mb_indcs;
  // (the global column: ie, n1 and the radial vectors; block cell i is g = i + o)
  const int ieb = indcs.ie, ie = x1rows::Ie(pm);
  const int is = indcs.is, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmbp->nmb_thispack;
  const int n1 = x1rows::Nc(pm);
  auto row0 = [&](const int m) {return indcs.nx1*pm->lloc_eachmb[pmbp->gids + m].lx1;};
  const Real dfl = star_eq_dfl_;
  ++star_eq_it_;
  std::vector<Real> pc0, pf0, p0c, p0f, x1v, x1f, ar0;
  StarAtmRadial(pmbp, pc0, pf0, p0c, p0f, x1v, x1f, ar0);
  auto hu = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.u0);
  auto hp0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc0);
  const StarEmagH emh = StarEmagHost(pmbp);   // (<mhd>: |B|^2/2, the field kept)
  auto hf0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->f0x1);
  auto har = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->area.x1f);
  const bool hdm = (pvet->icr_dm.extent_int(0) == nmb);
  if (!hdm || !(pvet->icr_dm_dt > 0.0)) {
    StarFatal("star_ic_equil: no force pass from <rad_vet>/ic_rad", __FILE__, __LINE__);
  }
  auto hdmv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->icr_dm);
  const Real dtm = pvet->icr_dm_dt;
  // shell sums per x1 index: rho, T, the net deposit dm, count; per x1 face: F0 area
  std::vector<Real> sh(4*n1, 0.0), lf(n1 + 1, 0.0), af(n1 + 1, 0.0);
  // <mesh>/layout_invariant: the shell sums order-independent (ReproSum);
  // slots [0, 4 n1) sh, [4 n1, 5 n1 + 1) lf, [5 n1 + 1, 6 n1 + 2) af
  const bool lay = pm->layout_invariant;
  repro::ReproVec rv(lay ? 6*n1 + 2 : 0);
  const int olf = 4*n1, oaf = 5*n1 + 1;
  for (int m=0; m<nmb; ++m) {
    const int o = row0(m);
    for (int k=ks; k<=ke; ++k) {
      for (int j=js; j<=je; ++j) {
        for (int i=is; i<=ieb; ++i) {
          const int g = i + o;
          const Real d = hu(m,IDN,k,j,i);
          const Real ek = 0.5*(SQR(hu(m,IM1,k,j,i)) + SQR(hu(m,IM2,k,j,i)) +
                               SQR(hu(m,IM3,k,j,i)))/d;
          const Real e = hu(m,IEN,k,j,i) - ek - d*hp0(m,k,j,i) - emh(m,k,j,i);
          if (lay) {
            rv.Add(4*g, d);
            rv.Add(4*g + 1, eos.Temperature(d, e));
            rv.Add(4*g + 2, hdmv(m,k,j,i));
            rv.Add(4*g + 3, 1.0);
          } else {
            sh[4*g] += d;
            sh[4*g + 1] += eos.Temperature(d, e);
            sh[4*g + 2] += hdmv(m,k,j,i);
            sh[4*g + 3] += 1.0;
          }
        }
        // (each x1 face once: the top face only in the outermost row)
        const int iu = (ieb + o == ie) ? ieb + 1 : ieb;
        for (int i=is; i<=iu; ++i) {
          const int g = i + o;
          if (lay) {
            rv.Add(olf + g, hf0(m,k,j,i)*har(m,k,j,i));
            rv.Add(oaf + g, har(m,k,j,i));
          } else {
            lf[g] += hf0(m,k,j,i)*har(m,k,j,i);
            af[g] += har(m,k,j,i);
          }
        }
      }
    }
  }
  if (lay) {
    rv.Merge();
    for (int q=0; q<4*n1; ++q) {sh[q] = rv.Value(q);}
    for (int i=0; i<=n1; ++i) {
      lf[i] = rv.Value(olf + i);
      af[i] = rv.Value(oaf + i);
    }
  }
#if MPI_PARALLEL_ENABLED
  if (!lay) {
    MPI_Allreduce(MPI_IN_PLACE, sh.data(), 4*n1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, lf.data(), n1 + 1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, af.data(), n1 + 1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  // the 1-D column on x1 indices: rho, T, e, the force per volume f = dm/dt + rho a_ref
  std::vector<Real> bd(n1, 0.0), be(n1, 0.0), tc(n1, 0.0), d0(n1, 0.0), fv(n1, 0.0);
  std::vector<Real> resm(n1, 0.0), resh(n1, 0.0);
  for (int i=is; i<=ie; ++i) {
    const Real cnt = sh[4*i + 3];
    bd[i] = sh[4*i]/cnt;
    tc[i] = sh[4*i + 1]/cnt;
    d0[i] = bd[i];
    const Real dmi = sh[4*i + 2]/cnt;
    fv[i] = dmi/dtm + bd[i]*ar0[i];
    resm[i] = std::fabs(dmi/dtm)/(bd[i]*star_gm_/SQR(x1v[i]));
  }
  // ghosts as StarBC makes them: inner = the balanced profile scaled to the edge cell,
  // outer = the edge cell (the floor; the march stops below it)
  std::vector<Real> gbd(n1), gbe(n1);
  {
    auto h1 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_bd_);
    auto h2 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_be_);
    for (int i=0; i<n1; ++i) {
      gbd[i] = h1(i);
      gbe[i] = h2(i);
    }
  }
  auto setcell = [&](const int i) {
    Real p, cr, ct, cv;
    eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
  };
  for (int i=is; i<=ie; ++i) setcell(i);
  auto ghosts = [&]() {
    for (int g=0; g<is; ++g) {
      bd[g] = gbd[g]*bd[is]/gbd[is];
      be[g] = gbe[g]*be[is]/gbe[is];
      tc[g] = eos.Temperature(bd[g], be[g]);
    }
    for (int g=ie+1; g<n1; ++g) {
      bd[g] = bd[ie];
      be[g] = be[ie];
      tc[g] = tc[ie];
    }
  };
  ghosts();
  std::vector<Real> pc, pf;
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, pc, pf, i, di, pimh, piph);
  };
  // the floor: the cells at the column's floor density are not hydrostatic (sponge)
  auto above = [&](const int i) { return bd[i] > dfl*(1.0 + 1.0e-6); };
  // residual 2: the WB face condition at the current state with the current Phi_eff,
  // as an acceleration (Delta p / (rho_face dr)) / g, interior faces below the floor
  pc = pc0;
  pf = pf0;
  Real rmm = 0.0, rmh = 0.0, rrm = 0.0, rrh = 0.0;
  for (int i=is; i<ie; ++i) {
    if (!above(i) || !above(i+1)) continue;
    Real pl0, pr0, pl1, pr1;
    walk(i, bd[i], pl0, pr0);
    walk(i+1, bd[i+1], pl1, pr1);
    const Real g = star_gm_/SQR(x1f[i+1]);
    resh[i] = std::fabs(pr0 - pl1)/(0.5*(bd[i] + bd[i+1])*(x1v[i+1] - x1v[i])*g);
    if (resh[i] > rmh) {
      rmh = resh[i];
      rrh = x1f[i+1];
    }
  }
  for (int i=is; i<=ie; ++i) {
    if (!above(i)) continue;
    if (resm[i] > rmm) {
      rmm = resm[i];
      rrm = x1v[i];
    }
  }
  // L_rad + L_MLT (w = 1) through every x1 face against L_in (the wall face)
  std::vector<Real> lm(n1 + 1, 0.0);
  if (star_mlt_ && star_fm_.extent_int(0) >= n1 + 1) {
    auto hfm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fm_);
    for (int i=is; i<=ie+1; ++i) lm[i] = hfm(i)*af[i];
  }
  const Real lin = lf[is] + lm[is];
  Real ldv = 0.0, rld = 0.0;
  for (int i=is; i<=ie+1; ++i) {
    const Real dv = std::fabs((lf[i] + lm[i])/lin - 1.0);
    if (dv > ldv) {
      ldv = dv;
      rld = x1f[i];
    }
  }
  const bool conv = (std::max(rmm, rmh) < star_eq_tol_);
  const bool lastm = !conv && star_eq_last_ && (star_eq_it_ >= star_eq_maxit_);
  const bool done = conv || (star_eq_it_ >= star_eq_maxit_);
  if (global_variable::my_rank == 0) {
    std::printf("star_vet: star_ic_equil round %d: module residual max |a_net|/g = %.3e "
                "(r %.5e), WB face residual %.3e (r %.5e), max |L(face)/L_in - 1| = "
                "%.3e (r %.5e), L_in %.10e, L_top %.10e%s\n", star_eq_it_, rmm, rrm, rmh,
                rrh, ldv, rld, lin, lf[ie+1] + lm[ie+1],
                done ? ((std::max(rmm, rmh) < star_eq_tol_) ? " CONVERGED" :
                        (lastm ? " (star_ic_equil_maxit: last round, march then STOP)" :
                         " (star_ic_equil_maxit: STOP, not converged)")) : "");
    // the profile of this round (appended): i r rho T a_ref f/rho resm resh L/L_in
    FILE *fp = std::fopen("star_ic_equil.txt", "a");
    if (fp != nullptr) {
      for (int i=is; i<=ie; ++i) {
        std::fprintf(fp, "%d %d %.12e %.12e %.12e %.12e %.12e %.6e %.6e %.12e\n",
                     star_eq_it_, i - is, x1v[i], bd[i], tc[i], ar0[i], fv[i]/bd[i],
                     resm[i], resh[i], (lf[i] + lm[i])/lin);
      }
      std::fclose(fp);
    }
  }
  // the end of the equilibrium: the deferred seed, a_ref kept for the restarts (af0 = the
  // a_ref of the cells is..ie now in place), no further ic_rad
  auto finish = [&](const std::vector<Real> &af0) {
    // the deferred star_seed: eint (and with star_seed_rad E) of every cell times its
    // factor
    if (star_eq_seed_) {
      auto hsf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_sfac_);
      auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->u0);
      for (int m=0; m<nmb; ++m) {
        for (int k=ks; k<=ke; ++k) {
          for (int j=js; j<=je; ++j) {
            for (int i=is; i<=ieb; ++i) {
              const Real fac = hsf(m,k,j,i);
              if (fac == 1.0) continue;
              const Real d = hu(m,IDN,k,j,i);
              const Real ek = 0.5*(SQR(hu(m,IM1,k,j,i)) + SQR(hu(m,IM2,k,j,i)) +
                                   SQR(hu(m,IM3,k,j,i)))/d;
              const Real e = hu(m,IEN,k,j,i) - ek - d*hp0(m,k,j,i) - emh(m,k,j,i);
              hu(m,IEN,k,j,i) = e*fac + ek + d*hp0(m,k,j,i) + emh(m,k,j,i);
              if (star_eq_srad_) hr(m,radvet::VET_E,k,j,i) *= SQR(SQR(fac));
            }
          }
        }
      }
      Kokkos::deep_copy(fl.u0, hu);
      Kokkos::deep_copy(pvet->u0, hr);
    }
    star_eq_a_.assign(af0.begin(), af0.end());
    pvet->icr_fmeas = false;
    pm->pgen->user_icpost_again = false;
    if (global_variable::my_rank == 0) {
      std::printf("star_vet: star_ic_equil: done after %d rounds%s\n", star_eq_it_,
                  star_eq_seed_ ? " (deferred star_seed applied)" : "");
    }
  };
  // not converged in star_ic_equil_maxit rounds is fatal, unless the last round marches
  // (star_ic_equil_last_march); then that march must converge (below)
  if (done && !conv && !lastm) {
    StarFatal("problem/star_ic_equil: not converged in star_ic_equil_maxit rounds",
              __FILE__, __LINE__);
  }
  if (done && !lastm) {
    finish(std::vector<Real>(ar0.begin() + is, ar0.begin() + ie + 1));
    return;
  }
  // the convective hold (mlt_flux_frozen): the scaffold is the complement of the code's radiative flux
  // at the held T, F_MLT = (L_in - L_rad)/area where L_rad < L_in, 0 elsewhere
  if (star_eq_hold_) {
    auto hfm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fm_);
    const int nff = hfm.extent_int(0);
    Real dmx = 0.0, rdx = 0.0, lmo = 0.0, rmo = 0.0;
    int nsc = 0, ibd = -1, icl = -1;
    for (int i=is; i<=ie+1 && i<nff; ++i) {
      if (!(af[i] > 0.0)) continue;
      const Real fn = std::max((lin - lf[i])/af[i], static_cast<Real>(0.0));
      const Real dl = std::fabs(fn - hfm(i))*af[i]/lin;
      if (dl > dmx) {
        dmx = dl;
        rdx = x1f[i];
      }
      // (faces where the column had no F_MLT but the code's radiation needs one)
      if (fn > 0.0 && !(i < static_cast<int>(star_fmf_.size()) && star_fmf_[i] > 0.0)) {
        ++nsc;
        if (fn*af[i]/lin > lmo) {
          lmo = fn*af[i]/lin;
          rmo = x1f[i];
        }
      }
      if (fn > 0.0) {
        ibd = i;
      } else if (icl < 0) {
        icl = i;
      }
      hfm(i) = fn;
    }
    Kokkos::deep_copy(star_fm_, hfm);
    if (star_ad_) Kokkos::deep_copy(star_fsub_, star_fm_);
    StarApplyMltW(pm, star_mw_, 0.0);
    // the cells without the scaffold on either x1 face are released to radiative
    // equilibrium (never held again): the atmosphere, where the radiation carries L
    int nrl = 0;
    if (pvet->icr_hold.extent_int(0) == nmb) {
      auto hh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->icr_hold);
      for (int m=0; m<nmb; ++m) {
        const int o = row0(m);
        for (int k=ks; k<=ke; ++k) {
          for (int j=js; j<=je; ++j) {
            for (int i=is; i<=ieb; ++i) {
              const int g = i + o;
              if (hh(m,k,j,i) > 0.0 && g + 1 < nff && !(hfm(g) > 0.0) &&
                  !(hfm(g+1) > 0.0)) {
                hh(m,k,j,i) = 0.0;
                if (m == 0 && k == ks && j == js) ++nrl;
              }
            }
          }
        }
      }
      Kokkos::deep_copy(pvet->icr_hold, hh);
    }
    star_lmx_ = 0.0;
    for (int i=0; i<nff && i<static_cast<int>(star_r2o_.size()); ++i) {
      star_lmx_ = std::max(star_lmx_, hfm(i)*star_r2o_[i]);
    }
    if (global_variable::my_rank == 0) {
      std::printf("star_vet: star_ic_equil round %d hold: scaffold = L_in - L_rad, "
                  "max |dL_MLT|/L_in %.3e (r %.5e); first face without it %d (r %.5e), "
                  "outermost with it %d (r %.5e); %d faces outside the IC's convection "
                  "zone carry it, max L_MLT/L_in %.3e (r %.5e); %d cells of block 0's "
                  "first row released\n", star_eq_it_, dmx, rdx,
                  icl - is, icl >= 0 ? x1f[icl] : 0.0, ibd - is,
                  ibd >= 0 ? x1f[ibd] : 0.0, nsc, lmo, rmo, nrl);
    }
  }
  // ---- the update: a = f/rho, Phi_eff from a above x1f(is), rho re-marched
  // star_ic_equil_accel: f/rho itself is held (kappa F/c: at the steady state F is L's,
  // whatever rho), not f, whose a = f/rho grows as rho falls in the optically thin cells
  auto arad = [&](const int i, const Real d) {
    return fv[i]/(star_eq_acc_ ? d0[i] : d);
  };
  std::vector<Real> a(ie - is + 1), an(ie - is + 1);
  // (star_ic_balance_t = diffusion: the cells up to its anchor keep the march's rho
  // and a_ref; the rounds re-march only the thin layer above it)
  const int ian = std::max(is, star_bal_anc_);
  for (int i=is; i<=ie; ++i) a[i - is] = (above(i) && i > ian) ? fv[i]/bd[i] : ar0[i];
  std::vector<Real> ap(a);   // a of the previous pass (convergence of the passes)
  int ilast = ie, npass = 0, nstop = 0, istop = -1;   // (nstop: passes stopped early)
  Real chg = 0.0, rmx = 0.0, rstop = 0.0;
  // Phi_eff of cell i for a trial a_i = f_i/d_i, the face x1f(i) kept: pc[i], pf[i+1],
  // and pc[i+1] shifted with pf[i+1] (only differences enter the walk; the final
  // StarAtmPhiEff rebuilds them).  a_i is solved WITH d_i: lagged by a pass it amplifies
  // a global rho error by ~ sum Gamma dr/H_p > 1
  auto setphi = [&](const int i, const Real ai) {
    const Real sh0 = pf[i+1];
    pc[i] = pf[i] + (p0c[i] - p0f[i]) - ai*(x1v[i] - x1f[i]);
    pf[i+1] = pf[i] + (p0f[i+1] - p0f[i]) - ai*(x1f[i+1] - x1f[i]);
    pc[i+1] += pf[i+1] - sh0;
  };
  auto solve = [&](const int i, const Real target) {   // PL_i(d_i) = target
    auto res = [&](const Real lx) {
      Real q1, q2;
      const Real d = exp(lx);
      setphi(i, arad(i, d));
      walk(i, d, q1, q2);
      return q1/target - 1.0;
    };
    const auto r = StarSecant(log(bd[i]), res);
    setphi(i, arad(i, exp(r.first)));   // the Phi_eff of the solution
    a[i - is] = arad(i, exp(r.first));
    return r;
  };
  for (int pass=0; pass<200; ++pass) {
    ++npass;
    StarAtmPhiEff(is, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
    rmx = 0.0;
    ghosts();
    // from the wall cell (its rho kept) to the floor: at fixed f the march is stable only
    // outward, a rho error grows inward like (rho_in/rho_out)^(Gamma/(1 - Gamma))
    ilast = ian;
    bool flo = false;   // the march fell to the floor: the cells above it take the floor
    // where the solved rho reaches the floor the march ends, whatever the last round's
    // column had there (a row held at that column's floor stayed on it although the new
    // column lies above: too large a pressure step, an outward push of 0.1 g).  No row
    // flips between the rounds: its rho is max(solved, floor), continuous
    for (int i=ian+1; i<=ie; ++i) {
      Real pl, pr;
      walk(i-1, bd[i-1], pl, pr);
      const Real asv = a[i - is];
      const auto r = solve(i, pr);
      if (!std::isfinite(r.first) || !(exp(r.first) > dfl*(1.0 + 1.0e-6)) ||
          fabs(r.second) > 1.0e-10) {
        a[i - is] = asv;
        if (!std::isfinite(r.first) || fabs(r.second) > 1.0e-10) {   // (not the floor)
          ++nstop;
          istop = i;
          rstop = r.second;
        } else {
          flo = true;
        }
        break;
      }
      rmx = std::max(rmx, fabs(r.second));
      bd[i] = exp(r.first);
      setcell(i);
      ilast = i;
    }
    for (int i=ilast+1; i<=ie; ++i) {
      bd[i] = (flo && d0[i] > dfl*(1.0 + 1.0e-6)) ? dfl : d0[i];
      setcell(i);
    }
    ghosts();
    chg = 0.0;
    for (int i=is; i<=ie; ++i) {
      an[i - is] = (i <= ian) ? ar0[i] :
                   ((i <= ilast) ? arad(i, bd[i]) : ar0[i]);
      chg = std::max(chg, fabs(an[i - is]/ap[i - is] - 1.0));
    }
    a = an;
    ap = an;
    if (chg < 1.0e-14) break;
  }
  StarAtmPhiEff(is, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
  // write back: rho of every cell times its shell's ratio, e from (rho, the cell's own
  // T), v kept; a_ref and Phi_eff of the last pass
  Real dmx = 0.0, rdm = 0.0;
  for (int i=is; i<=ie; ++i) {
    if (fabs(bd[i]/d0[i] - 1.0) > dmx) {
      dmx = fabs(bd[i]/d0[i] - 1.0);
      rdm = x1v[i];
    }
  }
  for (int m=0; m<nmb; ++m) {
    const int o = row0(m);
    for (int k=ks; k<=ke; ++k) {
      for (int j=js; j<=je; ++j) {
        for (int i=is; i<=ieb; ++i) {
          const Real q = bd[i + o]/d0[i + o];
          if (q == 1.0) continue;
          const Real dold = hu(m,IDN,k,j,i);
          const Real v1 = hu(m,IM1,k,j,i)/dold, v2 = hu(m,IM2,k,j,i)/dold;
          const Real v3 = hu(m,IM3,k,j,i)/dold;
          const Real eo = hu(m,IEN,k,j,i) - 0.5*dold*(v1*v1 + v2*v2 + v3*v3)
                          - dold*hp0(m,k,j,i) - emh(m,k,j,i);
          StarSetCell(eos, hu, m, k, j, i, dold*q, eos.Temperature(dold, eo),
                      hp0(m,k,j,i), emh(m,k,j,i));
        }
      }
    }
  }
  Kokkos::deep_copy(fl.u0, hu);
  StarAtmWrite(pmbp, is, a, pc, pf);
  pm->pgen->user_icpost_again = true;
  if (lastm) finish(a);
  // divergence watch: two rounds in a row whose residual (module force, WB faces: what
  // the rounds are to bring down) is above the first round's stop the equilibrium (loud).
  // The rounds' changes of rho and T above the march's anchor are reported only: they
  // pass through 0 where a converging round overshoots, and grow after it
  Real dta = 0.0, dra = 0.0;
  for (int i=ian+1; i<=ie; ++i) {
    // (the hold: the floor cells' T, released and without heat capacity to speak of,
    // relaxes over many rounds at the capped pseudo step; not a divergence)
    if (star_eq_hold_ && !above(i)) continue;
    dra = std::max(dra, fabs(bd[i]/d0[i] - 1.0));
    if (star_eq_tprev_.size() == static_cast<std::size_t>(n1)) {
      dta = std::max(dta, fabs(tc[i]/star_eq_tprev_[i] - 1.0));
    }
  }
  star_eq_tprev_.assign(tc.begin(), tc.end());
  const Real cnow = std::max(rmm, rmh);
  if (star_eq_it_ == 1) star_eq_cfirst_ = cnow;
  star_eq_nbad_ = (cnow > star_eq_cfirst_) ? star_eq_nbad_ + 1 : 0;
  if (global_variable::my_rank == 0) {
    std::printf("star_vet: star_ic_equil round %d above cell %d: max |drho/rho| %.3e, "
                "max |dT/T| %.3e%s\n", star_eq_it_, ian - is, dra, dta,
                star_eq_nbad_ > 0 ? " (residual above round 1's)" : "");
  }
  // (the last round, star_ic_equil_last_march: the march is final and finish() has run,
  // no further round can diverge; the surface layer, where the march breaks down, may
  // grow there: reported above, not fatal)
  if (star_eq_nbad_ >= 2 && !lastm) {
    StarFatal("problem/star_ic_equil: the rounds diverge (two in a row with a residual "
              "above the first round's)", __FILE__, __LINE__);
  }
  if (global_variable::my_rank == 0) {
    std::printf("star_vet: star_ic_equil round %d update: anchor cell %d (r %.5e), "
                "cells %d .. %d re-marched, %d passes (last max |da/a| %.3e, face "
                "residual %.3e), max |drho/rho| %.3e at r %.5e\n", star_eq_it_, 0,
                x1v[is], 0, ilast - is, npass, chg, rmx, dmx, rdm);
  }
  // (a march stopped below the floor: its cells above keep the column's rho and a_ref)
  if (nstop > 0 && global_variable::my_rank == 0) {
    std::printf("star_vet: WARNING star_ic_equil round %d: the march stopped at cell %d "
                "(r %.5e) in %d of %d passes, no face solve (last residual %.3e); the "
                "cells above keep the column\n", star_eq_it_, istop - is, x1v[istop],
                nstop, npass, rstop);
  }
  if (lastm && !(chg < 1.0e-12)) {
    StarFatal("problem/star_ic_equil: the last round's march did not converge",
              __FILE__, __LINE__);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarN2Compute
//! \brief the IC column's convective growth rate on the radial cells of the
//! (single, full-length) x1 MeshBlock column, from the initial column as the IC kernel
//! lays it down (the cells star_bd_, star_be_ of star_ic_balance or of a seeded
//! star_ic_profile, else the fine column), once (star_n2_):
//!   T from the code EOS; P = p_gas + a T^4/3; Gamma_1 of gas + radiation from the first
//!   law, chi_rho = p_g chi_rho,g/P, chi_T = (p_g chi_T,g + 4 p_r)/P, rho T c_v = rho T
//!   c_v,g + 4 a T^4, Gamma_1 = chi_rho + P chi_T^2/(rho T c_v);  g = G m(r)/r^2 (the
//!   star_gm_column mass, else star_gm);  N^2 = g (dlnP/dr/Gamma_1 - dln rho/dr) by
//!   centred differences;  growth rate sigma = sqrt(max(-N^2, 0)), H_p = P/(rho g).
//! Domain: active cells with r <= r_int (tau = star_tau_int, the code's photosphere).
void StarN2Compute(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar) {
  StarN2Col &c2 = star_n2_;
  if (c2.done) return;
  Mesh *pm = pmbp->pmesh;
  auto &indcs = pm->mb_indcs;
  // (the global column, x1rows::Grid)
  const int is = indcs.is, ie = x1rows::Ie(pm);
  std::vector<Real> gf, gv;
  x1rows::Grid(pmbp, &gf, &gv);
  auto hrho = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_rho_);
  auto hein = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_eint_);
  const int nf = star_nf_;
  auto lint = [&](const decltype(hrho) &a, const Real r, const bool lg) {
    int i; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, i, w);
    return lg ? exp((1.0 - w)*log(a(i)) + w*log(a(i+1))) : (1.0 - w)*a(i) + w*a(i+1);
  };
  decltype(hrho) hbd, hbe, hgm;
  const bool cel = star_bd_.extent_int(0) > 0;
  if (cel) {
    hbd = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_bd_);
    hbe = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_be_);
  }
  if (star_gmc_) hgm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_gmr_);
  const int n1 = ie + 2;
  std::vector<Real> &r = c2.r, &g1 = c2.g1, &gg = c2.gg, &pt = c2.pt, &dd = c2.dd,
                    &tt = c2.tt, &sg = c2.sg, &dm = c2.dm;
  r.assign(n1, 0.0); g1.assign(n1, 0.0); gg.assign(n1, 0.0); pt.assign(n1, 0.0);
  dd.assign(n1, 0.0); tt.assign(n1, 0.0); sg.assign(n1, 0.0); dm.assign(n1, 0.0);
  std::vector<Real> lp(n1), ld(n1);
  for (int i = is - 1; i <= ie + 1; ++i) {
    r[i] = gv[i];
    const Real d = cel ? hbd(i) : lint(hrho, r[i], true);
    const Real e = cel ? hbe(i) : lint(hein, r[i], true);
    const Real t = eos.Temperature(d, e);
    Real eg, pg, crg, ctg, cvg;
    eos.ThermoAt(d, t, eg, pg, crg, ctg, cvg);
    const Real pr = ar*SQR(SQR(t))/3.0, p = pg + pr;
    const Real chr = pg*crg/p, cht = (pg*ctg + 4.0*pr)/p;
    g1[i] = chr + p*cht*cht/(d*t*cvg + 12.0*pr);
    gg[i] = (star_gmc_ ? lint(hgm, r[i], false) : star_gm_)/SQR(r[i]);
    lp[i] = log(p);
    ld[i] = log(d);
    pt[i] = p;
    dd[i] = d;
    tt[i] = t;
    dm[i] = d*SQR(r[i])*(gf[i+1] - gf[i]);
  }
  c2.is = is;
  c2.iex = is - 1;   // last active cell inside r_int
  c2.smax = 0.0;
  c2.nu = 0;
  for (int i = is; i <= ie; ++i) {
    if (r[i] > star_rint_) break;
    c2.iex = i;
    const Real h = r[i+1] - r[i-1];
    const Real n2 = gg[i]*((lp[i+1] - lp[i-1])/h/g1[i] - (ld[i+1] - ld[i-1])/h);
    sg[i] = (n2 < 0.0) ? sqrt(-n2) : 0.0;
    if (sg[i] > c2.smax) {
      c2.smax = sg[i];
      c2.ipk = i;
    }
    if (sg[i] > 0.0) {
      if (c2.nu == 0) c2.iu0 = i;
      c2.iu1 = i;
      ++c2.nu;
    }
  }
  c2.done = true;
}

//----------------------------------------------------------------------------------------
//! \fn Real StarN2Median
//! \brief the mass-weighted (rho r^2 dr) median of 1/sigma over the cells
//! below r_int with N^2 < 0 (star_n2_), for mlt_ramp_time = auto.
Real StarN2Median(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar) {
  StarN2Compute(pmbp, eos, ar);
  StarN2Col &c2 = star_n2_;
  std::vector<std::pair<Real, Real>> q;
  Real mt = 0.0;
  for (int i = c2.is; i <= c2.iex; ++i) {
    if (c2.sg[i] > 0.0) {
      q.emplace_back(1.0/c2.sg[i], c2.dm[i]);
      mt += c2.dm[i];
    }
  }
  if (q.empty()) return 0.0;
  std::sort(q.begin(), q.end());
  Real acc = 0.0;
  c2.med = q.back().first;
  for (auto &p : q) {
    acc += p.second;
    if (acc >= 0.5*mt) {
      c2.med = p.first;
      break;
    }
  }
  return c2.med;
}

//----------------------------------------------------------------------------------------
//! \fn bool StarN2Band
//! \brief the radial band and Y_lm l range of the star_seed_band = n2 seed,
//! from the growth rates of StarN2Compute.
//! Band rule: cells with sigma >= frac sigma_max; gaps of <= ngap cells between such
//! cells are closed; connected runs shorter than nmin cells (isolated IC-column ripples)
//! are discarded; the band is the surviving run with the largest sigma (ties: the outer
//! one).  rlo/rhi = the centres of the cells just outside the run (the sin envelope then
//! vanishes there).  l: l_Hp = pi r/H_p at the run's peak cell; the grid limit
//! l_grid = (cells around a great circle)/ppw (cubed sphere 4 nx2; spherical polar 2 pi
//! over the smaller of the theta, phi spacings); lmax = min(l_Hp, l_grid, lcap) (>= 2),
//! lmin = max(1, lmax/2).  Every rank computes the same band (no communication).
//! Returns false (no seed) when no cell is unstable.
bool StarN2Band(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar, const Real tk,
                const bool hcs, const Real frac, const int nmin, const int ngap,
                const Real ppw, const int lcap, Real &rlo, Real &rhi, int &lmin,
                int &lmax) {
  StarN2Compute(pmbp, eos, ar);
  Mesh *pm = pmbp->pmesh;
  const int is = pm->mb_indcs.is;
  const StarN2Col &c2 = star_n2_;
  const std::vector<Real> &r = c2.r, &g1 = c2.g1, &gg = c2.gg, &pt = c2.pt, &dd = c2.dd,
                            &tt = c2.tt, &sg = c2.sg;
  const int n1 = static_cast<int>(c2.r.size()), iex = c2.iex;
  const Real smax = c2.smax;
  const bool root = (global_variable::my_rank == 0);
  if (!(smax > 0.0)) {
    if (root) {
      std::cout << "star_vet: star_seed_band = n2: N^2 >= 0 in every cell below r_int "
                << "= " << star_rint_ << ": NO SEED" << std::endl;
    }
    return false;
  }
  std::vector<int> c(n1, 0);
  for (int i = is; i <= iex; ++i) c[i] = (sg[i] >= frac*smax) ? 1 : 0;
  // close gaps of <= ngap cells between candidate cells
  for (int i = is; i <= iex; ++i) {
    if (c[i] != 1) continue;
    int j = i + 1;
    while (j <= iex && c[j] == 0) ++j;
    if (j <= iex && j - i - 1 <= ngap) {
      for (int q = i + 1; q < j; ++q) c[q] = 2;
    }
  }
  // connected runs: keep those of >= nmin cells; the band = the one with the largest peak
  int bs = -1, be = -1, bp = -1;
  Real bpk = -1.0;
  if (root) {
    std::cout << "star_vet: star_seed_band = n2: sigma_max (all cells below r_int) = "
              << smax << " /s (1/sigma " << 1.0/smax/86400.0 << " d); runs with sigma >= "
              << frac << " sigma_max (gaps <= " << ngap << " closed):" << std::endl;
  }
  for (int i = is; i <= iex; ++i) {
    if (c[i] == 0 || (i > is && c[i-1] != 0)) continue;
    int j = i;
    while (j + 1 <= iex && c[j+1] != 0) ++j;
    int ip = i;
    for (int q = i; q <= j; ++q) {
      if (sg[q] > sg[ip]) ip = q;
    }
    const bool keep = (j - i + 1 >= nmin);
    if (root) {
      std::cout << "  run r/r_int " << r[i]/star_rint_ << " - " << r[j]/star_rint_ << " ("
                << j - i + 1 << " cells), peak 1/sigma " << 1.0/sg[ip]/86400.0
                << " d at r/r_int " << r[ip]/star_rint_
                << (keep ? "" : "  [< star_seed_n2_nmin cells: discarded]") << std::endl;
    }
    if (keep && sg[ip] >= bpk) {
      bs = i;
      be = j;
      bp = ip;
      bpk = sg[ip];
    }
  }
  if (bs < 0) {
    if (root) {
      std::cout << "star_vet: star_seed_band = n2: no run of >= " << nmin
                << " cells: NO SEED" << std::endl;
    }
    return false;
  }
  rlo = r[bs-1];   // envelope zero in the cells just outside the band
  rhi = r[be+1];
  const Real hp = pt[bp]/(dd[bp]*gg[bp]);
  const Real lhp = M_PI*r[bp]/hp;
  // l window: l_hi = min(pi r/H_p, l_8), l_8 = 2 pi r/(ppw dx_lat) (ppw = 8:
  // pi r/(4 dx_lat)), dx_lat = r dangle with dangle the SMALLEST angular distance between
  // neighbouring cell centres (cubed sphere: over a whole equiangular panel; spherical
  // polar: min(dtheta, sin(theta) dphi) over the theta centres); l_lo = max(1, round(l_hi
  // /4)) (two octaves); l_hi above lcap is clipped to lcap with a warning.
  Real dang = 1.0e30;
  if (hcs) {
    const int nn = pm->mesh_indcs.nx2;
    const Real dxi = 0.5*M_PI/nn;
    auto uv = [&](const int a, const int b, Real *u) {
      const Real x = tan(-0.25*M_PI + (a + 0.5)*dxi), y = tan(-0.25*M_PI + (b + 0.5)*dxi);
      const Real n = sqrt(1.0 + x*x + y*y);
      u[0] = 1.0/n; u[1] = x/n; u[2] = y/n;
    };
    for (int a = 0; a < nn; ++a) {
      for (int b = 0; b + 1 < nn; ++b) {
        Real u[3], v[3], w[3];
        uv(a, b, u);
        uv(a, b + 1, v);
        uv(b, a, w);
        const Real c1 = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
        dang = std::min(dang, acos(fmin(c1, 1.0)));
        uv(b + 1, a, v);
        const Real c2 = w[0]*v[0] + w[1]*v[1] + w[2]*v[2];
        dang = std::min(dang, acos(fmin(c2, 1.0)));
      }
    }
  } else {
    const int n2 = pm->mesh_indcs.nx2;
    const Real dth = (pm->mesh_size.x2max - pm->mesh_size.x2min)/n2;
    const Real dph = (pm->mesh_size.x3max - pm->mesh_size.x3min)/pm->mesh_indcs.nx3;
    dang = dth;
    for (int j = 0; j < n2; ++j) {
      const Real th = pm->mesh_size.x2min + (j + 0.5)*dth;
      dang = std::min(dang, sin(th)*dph);
    }
  }
  const Real l8 = 2.0*M_PI/(ppw*dang);
  Real lhi = std::floor(std::min(lhp, l8));
  bool clip = false;
  if (lhi > lcap) {
    lhi = lcap;
    clip = true;
  }
  lmax = std::max(static_cast<int>(lhi), 1);
  lmin = std::max(1, static_cast<int>(std::lround(lmax/4.0)));
  if (root) {
    std::cout << "star_vet: star_seed_band = n2 BAND r " << rlo << " .. " << rhi
              << " (r/r_int " << rlo/star_rint_ << " - " << rhi/star_rint_ << ", r_int "
              << star_rint_ << "), " << be - bs + 1 << " cells " << bs - is << ".."
              << be - is
              << "; peak at r/r_int " << r[bp]/star_rint_ << ": sigma " << bpk
              << " /s, 1/sigma " << 1.0/bpk/86400.0 << " d, T " << tt[bp]*tk
              << " K, Gamma1 " << g1[bp] << ", H_p/r " << hp/r[bp]
              << "; pi r/H_p " << lhp << ", l_8 " << l8 << " (" << ppw
              << " cells per wavelength, min dx_lat/r " << dang << ") -> l_lo " << lmin
              << ", l_hi " << lmax << std::endl;
    if (clip) {
      std::cout << "### WARNING star_vet: star_seed_band = n2: l_hi clipped to the cap "
                << lcap << std::endl;
    }
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void StarProfileState()
//! \brief problem/star_ic_profile = true.  The initial state of the BSG reference
//! Athena++ pgen bsg_star.cpp (ProblemGenerator), in cgs (star_ic_profile_file = its
//! MESA_profile_combined profile: r T rho M kappa F_r per line, cgs, ascending r; that
//! code reads the same table in code units, a pure rescaling):
//!  * r <= rmax (the file's last r): rho, T, F_r LINEAR in r between the bracketing rows
//!    (its lleft/lright search and formula, verbatim);
//!  * r > rmax: T = T(rmax), rho = max(rho_rmax exp(-g (r - rmax)/(P/rho)), dfloor),
//!    F_r = 0, with g = G M_rmax/rmax^2 (r/rmax)^2 EXACTLY as that code (the factor
//!    grows outward; the paper's "local gravity" would be (rmax/r)^2: reproduced, not
//!    fixed), P/rho = this EOS's code temperature T/T_unit (gas pressure only);
//!  * gas energy from the UNPERTURBED rho and T (its IEN = rho T/(gamma - 1)), E = a
//! T^4, F1 = F_r (its two-zone intensities have exactly these moments), F2 = F3 = 0, v =
//! 0; * the perturbation rho *= 1 + amp (U - 0.5) where the unperturbed rho > rho_thr,
//!    U uniform per cell from StarCellUniform(global cell index) (there: srand(gid),
//!    rand()): isobaric (P, E unchanged).  The potential energy of etotgrav uses the
//! perturbed rho. * the comoving x1 face fluxes f0x1 = the profile's F_r at the faces.
//! Fresh starts only (UserProblem returns before on a restart).  The ghost cells are
//! filled the same way and then overwritten by the (unchanged) boundary conditions.

void StarProfileState(ParameterInput *pin, Mesh *pm, const StarProfile &prof,
                      const bool srad, const bool sdef, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  const Real efl = pvet->e_floor;
  const bool hcs = pm->use_cubed_sphere;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto &indcs = pm->mb_indcs;
  const int ng = indcs.ng;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto x1r = star_x1r_;
  auto &x1v = pmbp->pcoord->x1v;
  const Real gm = star_gm_, rin = star_rin_;
  const Real rlo = star_rlo_, dr = star_dr_;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  auto uh = ph->u0;
  auto ur = pvet->u0;
  auto ff0 = pvet->f0x1;
  const bool gmc = star_gmc_, bal = star_bal_;
  auto pgc = star_phig_;
  auto cbd = star_bd_, cbe = star_be_;
  auto sfc = star_sfac_;
  const bool spr = sdef && !star_eq_;
  if (hcs) {
    StarFatal("problem/star_ic_profile needs the spherical-polar wedge",
              __FILE__, __LINE__);
  }
  if (pmbp->punit != nullptr && (std::fabs(pmbp->punit->length_cgs() - 1.0) > 1.0e-12
      || std::fabs(pmbp->punit->density_cgs() - 1.0) > 1.0e-12)) {
    StarFatal("problem/star_ic_profile needs <units> length_cgs = mass_cgs = 1 (cgs r, "
              "rho)", __FILE__, __LINE__);
  }
  const Real lamp = pin->GetOrAddReal("problem",StarIcKey(pin,"star_ic_profile_amp"),
                                      0.05);
  // the reference threshold rho > 0.01 in ITS code units: rho_thr [cgs] = 0.01
  // rho_unit (of its input file, not supplied).  No default: the run states its
  // assumption.
  const Real lthr = pin->GetReal("problem",StarIcKey(pin,"star_ic_profile_rho_thr"));
  const int lrng = pin->GetOrAddInteger("problem",StarIcKey(pin,"star_ic_profile_rng"),
                                       0);
  const int np = static_cast<int>(prof.pr.size());
  const int nm = nmb1 + 1, nc1 = n1m1 + 1;
  DualArray2D<Real> lD("star_lin_d", nm, nc1), lE("star_lin_eg", nm, nc1);
  DualArray2D<Real> lR("star_lin_er", nm, nc1), lF("star_lin_f", nm, nc1);
  DualArray2D<Real> lFf("star_lin_ff", nm, nc1 + 1);
  DualArray2D<std::int64_t> lof("star_lin_off", nm, 3);
  auto hx1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->x1v);
  auto hx1f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->xx1f);
  const Real tk = star_tk;
  for (int m=0; m<nm; ++m) {
    const LogicalLocation &ll = pm->lloc_eachmb[pmbp->gids + m];
    lof.h_view(m,0) = static_cast<std::int64_t>(ll.lx1)*indcs.nx1;
    lof.h_view(m,1) = static_cast<std::int64_t>(ll.lx2)*indcs.nx2;
    lof.h_view(m,2) = static_cast<std::int64_t>(ll.lx3)*indcs.nx3;
    for (int i=0; i<nc1; ++i) {
      const Real x1 = hx1v(m,i);
      Real rho, tem, flx;
      prof.At(x1, eos, star_tk, rho, tem, flx);
      Real ee, pp, cr, ct, cv;
      eos.ThermoAt(rho, tem/tk, ee, pp, cr, ct, cv);
      const Real tc = tem/tk;
      lD.h_view(m,i) = rho;
      lE.h_view(m,i) = ee;
      lR.h_view(m,i) = ar*tc*tc*tc*tc;
      lF.h_view(m,i) = flx;
    }
    for (int i=0; i<=nc1; ++i) {
      const Real x1 = hx1f(m,i);
      Real rho, tem, flx;
      prof.At(x1, eos, star_tk, rho, tem, flx);
      lFf.h_view(m,i) = flx;
    }
  }
  for (auto *a : {&lD, &lE, &lR, &lF, &lFf}) {a->modify_host(); a->sync_device();}
  lof.modify_host(); lof.sync_device();
  auto ld = lD.d_view, le = lE.d_view, lr = lR.d_view, lf = lF.d_view;
  auto lff = lFf.d_view;
  auto lo = lof.d_view;
  const int lis = indcs.is, ljs = indcs.js, lks = indcs.ks;
  const std::int64_t gn1 = pm->mesh_indcs.nx1 + 2*ng;
  const std::int64_t gn2 = pm->mesh_indcs.nx2 + 2*ng;
  const std::uint64_t useed = static_cast<std::uint64_t>(lrng);
  const bool m3 = (indcs.nx3 > 1), m2 = (indcs.nx2 > 1);
  // problem/star_ic_profile_seed_group = true: one deviate per hydro merge_lat group,
  // so a merged 128^2 shell has the seed of the real coarse cells (same amp and rms)
  // instead of the average of 4 fine deviates.
  DualArray2D<int> lfg("star_lin_fg", nm, nc1);
  {
    std::vector<Real> mrc;
    std::vector<int> mfs;
    const std::string ksg = StarIcKey(pin,"star_ic_profile_seed_group");
    if (pin->DoesParameterExist("problem",ksg) && pin->GetBoolean("problem",ksg)) {
      if (!pin->DoesParameterExist("hydro","merge_lat_rc")) {
        StarFatal("problem/star_ic_profile_seed_group needs hydro/merge_lat_rc",
                  __FILE__, __LINE__);
      }
      std::istringstream sr(pin->GetString("hydro","merge_lat_rc"));
      std::istringstream sf(pin->GetString("hydro","merge_lat_f"));
      std::string tk1;
      while (std::getline(sr, tk1, ',')) mrc.push_back(std::stod(tk1));
      while (std::getline(sf, tk1, ',')) mfs.push_back(std::stoi(tk1));
      if (mrc.size() != mfs.size()) {
        StarFatal("merge_lat_rc and merge_lat_f sizes differ", __FILE__, __LINE__);
      }
    }
    for (int m=0; m<nm; ++m) {
      for (int i=0; i<nc1; ++i) {
        int fg = 1;
        for (std::size_t n=0; n<mrc.size(); ++n) {
          if (hx1v(m,i) < mrc[n]) {fg = mfs[n]; break;}
        }
        lfg.h_view(m,i) = fg;
      }
    }
    lfg.modify_host(); lfg.sync_device();
  }
  auto lfgd = lfg.d_view;
  par_for("star_ic_profile", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const int g = i + nx1b*x1r(m);
    const Real fs = spr ? sfc(m,k,j,i) : 1.0;   // (star_seed)
    const Real d0 = bal ? cbd(g) : ld(m,i), eg = fs*(bal ? cbe(g) : le(m,i));
    Real d = d0;
    if (d0 > lthr) {
      const std::int64_t gi = lo(m,0) + (i - lis) + ng;
      const int fg = lfgd(m,i);
      const std::int64_t gj = m2 ? (lo(m,1) + ((j - ljs)/fg)*fg + ng) : 0;
      const std::int64_t gk = m3 ? (lo(m,2) + ((k - lks)/fg)*fg + ng) : 0;
      const std::uint64_t idx = static_cast<std::uint64_t>((gk*gn2 + gj)*gn1 + gi);
      d = d0*(1.0 + lamp*(StarCellUniform(idx, useed) - 0.5));
    }
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = 0.0;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    if (gmc) {
      uh(m,IEN,k,j,i) = eg + d*StarLinInterp(pgc, rlo, dr, nf, r);
    } else {
      uh(m,IEN,k,j,i) = eg + d*gm*(1.0/rin - 1.0/r);
    }
    ur(m,radvet::VET_E,k,j,i) = fmax(srad ? lr(m,i)*SQR(SQR(fs)) : lr(m,i), efl);
    ur(m,radvet::VET_F1,k,j,i) = lf(m,i);
    ur(m,radvet::VET_F2,k,j,i) = 0.0;
    ur(m,radvet::VET_F3,k,j,i) = 0.0;
  });
  if (ff0.extent_int(0) >= nmb1 + 1) {
    const int e3 = ff0.extent_int(1) - 1, e2 = ff0.extent_int(2) - 1;
    const int e1 = std::min(ff0.extent_int(3) - 1, nc1);
    par_for("star_icf_profile", DevExeSpace(), 0, nmb1, 0, e3, 0, e2, 0, e1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      ff0(m,k,j,i) = lff(m,i);
    });
  }
  if (global_variable::my_rank == 0) {
    int nthr = 0;
    for (int n=0; n<np; ++n) {
      if (prof.pd[n] > lthr) nthr = n;
    }
    std::cout << "star_vet: star_ic_profile: " << prof.lfn << " (" << np << " rows, r "
              << prof.pr[0] << " .. rmax " << prof.lrmax << "), T(rmax) " << prof.ltmax
              << " K, rho(rmax) "
              << prof.ldmax << ", g(rmax) " << prof.lgmax
              << (prof.gxi ? " (gext invsq: hydrostatic in GM/r^2 above, GM = star_gm)"
                      : " (x (r/rmax)^2 above, as bsg_star.cpp)")
              << "; perturbation amp " << lamp << " where rho > " << lthr
              << " (last profile row above: r " << prof.pr[nthr] << "), rng " << lrng
              << "; star_seed " << (sdef ? "on" : "off") << std::endl;
  }
  if (spr) star_sfac_ = DvceArray4D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void StarInitialState()
//! \brief the initial gas and radiation of every cell, ghosts included, with the seed

void StarInitialState(ParameterInput *pin, Mesh *pm, const bool hlin,
                      const StarProfile &prof, const DvceArray1D<Real> &cE,
                      const DvceArray1D<Real> &cF, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  const Real efl = pvet->e_floor;
  const bool hcs = pm->use_cubed_sphere;
  const bool smhd = (pmbp->pmhd != nullptr);
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto &indcs = pm->mb_indcs;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto x1r = star_x1r_;
  auto &x1v = pmbp->pcoord->x1v;
  auto &x1f = pmbp->pcoord->xx1f;
  const Real gm = star_gm_, rin = star_rin_;
  const Real rlo = star_rlo_, dr = star_dr_;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  // problem/star_seed_band = n2 (default) | old.
  // old = the seed exactly as the keys below name it (star_seed default 0 = no seed).  n2
  // = the radial band, the Y_lm l range and (star_seed default 1e-3) the amplitude come
  // from the convective growth rate of the initial column (StarN2Band);
  // star_seed_rlo/rhi are then ignored, a named _lmin/_lmax overrides, star_seed_rad/_rng
  // are used as named.  Fresh starts only (UserProblem returns before on restarts).
  const std::string sband = pin->GetOrAddString("problem","star_seed_band","n2");
  if (sband != "n2" && sband != "old") {
    StarFatal("star_seed_band must be n2 or old", __FILE__, __LINE__);
  }
  const bool sn2 = (sband == "n2");
  Real seed = pin->GetOrAddReal("problem","star_seed",sn2 ? 1.0e-3 : 0.0);
  if (hlin && seed != 0.0 &&
      pin->GetOrAddReal("problem",StarIcKey(pin,"star_ic_profile_amp"),0.05) != 0.0) {
    StarFatal("problem/star_ic_profile = true has its own perturbation: set star_seed or "
              "star_ic_profile_amp = 0", __FILE__, __LINE__);
  }
  Real srlo = pin->GetOrAddReal("problem","star_seed_rlo",star_rin_);
  Real srhi = pin->GetOrAddReal("problem","star_seed_rhi",star_rint_);
  int n2lmin = 1, n2lmax = 1;
  if (sn2 && seed != 0.0) {
    const Real n2fr = pin->GetOrAddReal("problem","star_seed_n2_frac",0.3);
    const int n2nm = pin->GetOrAddInteger("problem","star_seed_n2_nmin",4);
    const int n2gp = pin->GetOrAddInteger("problem","star_seed_n2_gap",2);
    const Real n2pw = pin->GetOrAddReal("problem","star_seed_n2_ppw",8.0);
    if (!(n2fr > 0.0 && n2fr < 1.0) || n2nm < 1 || n2gp < 0 || !(n2pw >= 2.0)) {
      StarFatal("star_seed_n2_frac in (0,1), _nmin >= 1, _gap >= 0, _ppw >= 2",
                __FILE__, __LINE__);
    }
    if (hlin && !star_bal_) {   // the band of the profile's own cells
      std::vector<Real> gf, gv;
      x1rows::Grid(pmbp, &gf, &gv);
      std::vector<Real> bd(gv.size()), be(gv.size());
      for (std::size_t i = 0; i < gv.size(); ++i) {
        Real tem, flx, p, cr, ct, cv;
        prof.At(gv[i], eos, star_tk, bd[i], tem, flx);
        eos.ThermoAt(bd[i], tem/star_tk, be[i], p, cr, ct, cv);
      }
      StarSetColumn(bd, be);
      star_n2_ = StarN2Col();
    }
    if (!StarN2Band(pmbp, eos, ar, star_tk, hcs, n2fr, n2nm, n2gp, n2pw, 64, srlo, srhi,
                    n2lmin, n2lmax)) {
      seed = 0.0;   // no unstable band: no seed (said in the log)
    }
  }
  // multi-mode seed (star_seed_nk > 0; band old: needed for a seed != 0): nk random
  // lateral modes sin(2 pi (k2 (theta - theta_a)/L_theta + k3 (phi - phi_a)/L_phi) + ph),
  // integer k2, k3 drawn uniformly in [star_seed_kmin, star_seed_kmax] (periodic in the
  // wedge), amplitudes normalised to sum a_n^2 = 1 (field rms 1/sqrt 2), under the radial
  // envelope sin(pi (r - rlo)/(rhi - rlo)); box_convection's vpert_var = eint recipe.
  // star_seed_rad = true scales E by (1 + d)^4 with eint by (1 + d): a TEMPERATURE seed
  // at fixed rho, gas and radiation in equilibrium (a gas-only eint seed in a radiation-
  // dominated layer is removed by the stiff exchange in the first step).
  const int snk = pin->GetOrAddInteger("problem","star_seed_nk",0);
  const bool srad = pin->GetOrAddBoolean("problem","star_seed_rad",false);
  // star_seed_rho (TEST, read only when named, false; band old): a DENSITY structure at
  // fixed gas T and E: rho and eint times exp(star_seed x envelope x modes), so the
  // opacity varies sideways by order unity (dense / thin edges at the photosphere)
  const bool srho = pin->DoesParameterExist("problem","star_seed_rho") &&
                    pin->GetBoolean("problem","star_seed_rho");
  const int skmin = pin->GetOrAddInteger("problem","star_seed_kmin",1);
  const int skmax = pin->GetOrAddInteger("problem","star_seed_kmax",2);
  const int srng = pin->GetOrAddInteger("problem","star_seed_rng",1234);
  // star_seed_signs = positive (default: k2, k3 >= 0, so every
  // wavefront tilts the same diagonal way) | random (an independent random sign for k2
  // and for k3 of each mode); k2, k3 independently uniform in [kmin, kmax].  The sign
  // draws come after the per-mode draws, on the same RNG stream.
  const std::string ssign = pin->GetOrAddString("problem","star_seed_signs","positive");
  if (ssign != "positive" && ssign != "random") {
    StarFatal("star_seed_signs must be positive or random", __FILE__, __LINE__);
  }
  const bool srsign = (ssign == "random");
  if (snk > 0 && (skmin < 0 || skmax < skmin || !(srhi > srlo))) {
    StarFatal("need 0 <= star_seed_kmin <= star_seed_kmax and star_seed_rhi > "
              "star_seed_rlo", __FILE__, __LINE__);
  }
  if (!sn2 && seed != 0.0 && snk <= 0) {
    StarFatal("star_seed_band = old with star_seed != 0 needs star_seed_nk > 0 (the "
              "single-mode seed was removed)", __FILE__, __LINE__);
  }
  DualArray2D<Real> smd("star_seed_modes", std::max(snk, 1), 4);   // k2, k3, amp, phase
  {
    std::mt19937 rng(srng);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const Real nkr = static_cast<Real>(skmax - skmin + 1);
    Real norm = 0.0;
    for (int n=0; n<snk; ++n) {
      smd.h_view(n,0) = skmin + std::floor(nkr*u01(rng));
      smd.h_view(n,1) = skmin + std::floor(nkr*u01(rng));
      smd.h_view(n,2) = u01(rng) + 0.25;
      smd.h_view(n,3) = 2.0*M_PI*u01(rng);
      norm += SQR(smd.h_view(n,2));
    }
    norm = (norm > 0.0) ? 1.0/std::sqrt(norm) : 1.0;
    for (int n=0; n<snk; ++n) smd.h_view(n,2) *= norm;
    if (srsign) {
      for (int n=0; n<snk; ++n) {
        if (u01(rng) < 0.5) smd.h_view(n,0) = -smd.h_view(n,0);
        if (u01(rng) < 0.5) smd.h_view(n,1) = -smd.h_view(n,1);
      }
    }
    if (snk > 0 && global_variable::my_rank == 0) {
      std::cout << "star_vet: seed " << snk << " modes, amplitude " << seed
                << (srad ? " (temperature: eint and E)" : " (eint)") << ", k in ["
                << skmin << "," << skmax << "], signs " << ssign << ", kdist box, r "
                << srlo << " .. " << srhi << std::endl;
      for (int n=0; n<snk; ++n) {
        std::cout << "  seed mode " << n << ": k2 " << smd.h_view(n,0) << " k3 "
                  << smd.h_view(n,1) << " a " << smd.h_view(n,2) << std::endl;
      }
    }
  }
  smd.modify_host();
  smd.sync_device();
  auto smd_d = smd.d_view;
  // star_seed_band = n2: the lateral field is a random combination of
  // REAL spherical harmonics Y_lm(theta, phi) in the GLOBAL polar angles of the cell
  // centre (cubed sphere and spherical polar alike), l in [star_seed_lmin,
  // star_seed_lmax], every m = -l..l, each coefficient Gaussian (own mt19937 stream
  // seeded by star_seed_rng), normalised so the lateral field has rms 1/sqrt 2 over the
  // full sphere (the multi-mode convention), under the same radial envelope.  Smooth at
  // the poles (no taper) and with no preferred azimuthal period: the 90-degree wedge
  // periods of the modes above are exactly 4-fold symmetric in phi, which is the cubed
  // sphere's own panel symmetry (the l range: StarN2Band)
  const bool sylm = sn2;
  // (n2: an explicit star_seed_lmin / star_seed_lmax in the deck overrides the l window)
  const int slmin = sylm ? pin->GetOrAddInteger("problem","star_seed_lmin",
                                                sn2 ? n2lmin : 1) : 0;
  const int slmax = sylm ? pin->GetOrAddInteger("problem","star_seed_lmax",
                                                sn2 ? n2lmax : 8) : 0;
  if (sylm && (slmin < 1 || slmax < slmin || slmax > 64 || !(srhi > srlo))) {
    StarFatal("star_seed_band = n2 needs 1 <= star_seed_lmin <= star_seed_lmax <= 64 and "
              "star_seed_rhi > star_seed_rlo", __FILE__, __LINE__);
  }
  const int nylm = sylm ? (slmax + 1)*(slmax + 1) : 1;
  DualArray1D<Real> sylc("star_seed_ylm", nylm);   // index l*l + l + m: c_lm N_lm
  for (int q = 0; q < nylm; ++q) {sylc.h_view(q) = 0.0;}
  if (sylm) {
    std::mt19937 rngy(static_cast<unsigned>(srng) + 0x9e37u);
    std::normal_distribution<double> g01(0.0, 1.0);
    double ss = 0.0;
    for (int l = slmin; l <= slmax; ++l) {
      for (int mm = -l; mm <= l; ++mm) {
        const double a = g01(rngy);
        sylc.h_view(l*l + l + mm) = a;
        ss += a*a;
      }
    }
    // orthonormal real Y (int Y^2 dOmega = 1): <field^2> = sum c^2/(4 pi) = 1/2
    const double cn = std::sqrt(2.0*M_PI/ss);
    for (int l = slmin; l <= slmax; ++l) {
      for (int mm = -l; mm <= l; ++mm) {
        const int am = std::abs(mm);
        const double lnf = std::lgamma(l - am + 1.0) - std::lgamma(l + am + 1.0);
        double nlm = std::sqrt((2.0*l + 1.0)/(4.0*M_PI)*std::exp(lnf));
        if (mm != 0) {nlm *= std::sqrt(2.0);}
        sylc.h_view(l*l + l + mm) *= cn*nlm;
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: seed = real spherical harmonics l " << slmin << ".."
          << slmax
                << " (" << (slmax + 1)*(slmax + 1) - slmin*slmin << " terms, all m), "
                << "amplitude " << seed
                << (srad ? " (temperature: eint and E)" : " (eint)")
                << ", r " << srlo << " .. " << srhi << ", rng " << srng << std::endl;
    }
  }
  sylc.modify_host();
  sylc.sync_device();
  auto sylc_d = sylc.d_view;
  // on the cubed sphere the modes are laid down in the GLOBAL polar angles of
  // the cell centre, with the 90 x 90 degree wedge's periods (theta_a = pi/4, L_theta =
  // L_phi = pi/2: the same k2, k3 give the same wavelengths as on the production wedge;
  // phi-periodic over 2 pi since 4 k3 is an integer), tapered by sin(theta) so the seed
  // is continuous at the poles (two panel centres)
  const Real x2a = hcs ? (0.25*M_PI) : pm->mesh_size.x2min;
  const Real x3a = hcs ? 0.0 : pm->mesh_size.x3min;
  const Real lth = hcs ? (0.5*M_PI) : (pm->mesh_size.x2max - x2a);
  const Real lph = hcs ? (0.5*M_PI) : (pm->mesh_size.x3max - x3a);
  auto mbpan = pmbp->pmb->mb_panel;
  auto &msz = pmbp->pmb->mb_size;
  const int hjs = indcs.js, hks = indcs.ks, hnx2 = indcs.nx2, hnx3 = indcs.nx3;
  auto uh = ph->u0;
  auto ur = pvet->u0;
  auto x2v = pmbp->pcoord->x2v;
  auto x3v = pmbp->pcoord->x3v;
  auto crho = star_rho_, ceint = star_eint_;
  const bool gmc = star_gmc_;
  auto pgc = star_phig_;
  const bool bal = star_bal_;
  auto cbd = star_bd_, cbe = star_be_;
  // (star_ic_equil, star_ic_profile): the seed factor is stored and applied after the
  // equilibrium, or to the profile's gas
  const bool sdef = (star_eq_ || hlin) && (seed != 0.0);
  if (srho && (sn2 || srad || sdef || snk <= 0)) {
    StarFatal("star_seed_rho needs star_seed_band = old, star_seed_nk > 0, no "
              "star_seed_rad, star_ic_equil or star_ic_profile", __FILE__, __LINE__);
  }
  star_eq_seed_ = sdef;
  star_eq_srad_ = srad;
  if (sdef) {
    Kokkos::realloc(star_sfac_, nmb1 + 1, n3m1 + 1, n2m1 + 1, n1m1 + 1);
    Kokkos::deep_copy(star_sfac_, 1.0);
  }
  auto sfc = star_sfac_;
  par_for("star_ic", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const int g = i + nx1b*x1r(m);
    Real d = bal ? cbd(g) : StarLogInterp(crho, rlo, dr, nf, r);
    Real e = bal ? cbe(g) : StarLogInterp(ceint, rlo, dr, nf, r);
    Real er = StarLogInterp(cE, rlo, dr, nf, r);
    if (seed != 0.0 && r >= srlo && r <= srhi) {
      Real fac;
      Real th2 = x2v(m,j), ph3 = x3v(m,k), tap = 1.0;
      if (hcs) {
        const Real xi = 0.25*M_PI*CellCenterX(j - hjs, hnx2, msz.d_view(m).x2min,
                                               msz.d_view(m).x2max);
        const Real eta = 0.25*M_PI*CellCenterX(k - hks, hnx3, msz.d_view(m).x3min,
                                                msz.d_view(m).x3max);
        Real q[3];
        cubed_sphere::PanelToCart(mbpan.d_view(m), xi, eta, q);
        th2 = acos(fmin(fmax(q[2], -1.0), 1.0));
        ph3 = atan2(q[1], q[0]);
        tap = sin(th2);
      }
      if (sylm) {
        // sum over m of P_l^m(cos theta) [c_lm cos(m phi) + c_l,-m sin(m phi)], the
        // associated Legendre functions by the stable upward recurrence in l (no
        // Condon-Shortley phase: the coefficients are random)
        const Real x = cos(th2), sth = sin(th2);
        Real amp = 0.0, pmm = 1.0;
        for (int mm = 0; mm <= slmax; ++mm) {
          if (mm > 0) {pmm *= (2.0*mm - 1.0)*sth;}
          const Real cm = cos(mm*ph3), sm = sin(mm*ph3);
          Real pl2 = 0.0, pl1 = pmm;   // P_{l-2}, P_{l-1}; start at l = mm
          for (int l = mm; l <= slmax; ++l) {
            Real pl;
            if (l == mm) {
              pl = pmm;
            } else if (l == mm + 1) {
              pl = x*(2.0*mm + 1.0)*pmm;
            } else {
              pl = (x*(2.0*l - 1.0)*pl1 - (l + mm - 1.0)*pl2)/(l - mm);
            }
            if (l > mm) {pl2 = pl1; pl1 = pl;}
            if (l >= slmin) {
              const Real cp = sylc_d(l*l + l + mm);
              amp += (mm == 0) ? cp*pl : pl*(cp*cm + sylc_d(l*l + l - mm)*sm);
            }
          }
        }
        fac = 1.0 + seed*sin(M_PI*(r - srlo)/(srhi - srlo))*amp;
      } else {
        Real amp = 0.0;
        for (int n=0; n<snk; ++n) {
          amp += smd_d(n,2)*sin(2.0*M_PI*(smd_d(n,0)*(th2 - x2a)/lth
                                          + smd_d(n,1)*(ph3 - x3a)/lph)
                                + smd_d(n,3));
        }
        if (hcs) {amp *= tap;}
        fac = 1.0 + seed*sin(M_PI*(r - srlo)/(srhi - srlo))*amp;
      }
      if (sdef) {
        sfc(m,k,j,i) = fac;
      } else if (srho) {   // (gamma-law gas: eint ~ rho at fixed T)
        d *= exp(fac - 1.0);
        e *= exp(fac - 1.0);
      } else {
        e *= fac;
        if (srad) er *= SQR(SQR(fac));
      }
    }
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = 0.0;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    if (gmc) {
      uh(m,IEN,k,j,i) = e + d*StarLinInterp(pgc, rlo, dr, nf, r);
    } else {
      uh(m,IEN,k,j,i) = e + d*gm*(1.0/rin - 1.0/r);
    }
    ur(m,radvet::VET_E,k,j,i) = fmax(er, efl);
    ur(m,radvet::VET_F1,k,j,i) = StarLinInterp(cF, rlo, dr, nf, r);
    ur(m,radvet::VET_F2,k,j,i) = 0.0;
    ur(m,radvet::VET_F3,k,j,i) = 0.0;
  });
  // the comoving x1 face fluxes of the implicit transport (allocated only there)
  auto ff0 = pvet->f0x1;
  if (ff0.extent_int(0) >= nmb1 + 1) {
    const int e3 = ff0.extent_int(1) - 1, e2 = ff0.extent_int(2) - 1;
    const int e1 = ff0.extent_int(3) - 1;
    par_for("star_icf", DevExeSpace(), 0, nmb1, 0, e3, 0, e2, 0, e1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      ff0(m,k,j,i) = StarLinInterp(cF, rlo, dr, nf, x1f(m,i));
    });
  }
  if (hlin) StarProfileState(pin, pm, prof, srad, sdef, col);
  if (smhd) StarSeedField(pin, pm);
  if (pin->DoesParameterExist("problem","star_gas_file")) {
    StarGasFile(pin->GetString("problem","star_gas_file"), pm);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarGasFile
//! \brief (TEST) problem/star_gas_file: rho, eint and E of every cell from a file, v = 0
//! (the light of a given state: with steady_init = steady, nlim = 0 and no star_ic_equil
//! only E and F change).  File: 4 int32 (panels, nx3, nx2, nx1 of the mesh), then float64
//! rho, eint, E, each [panel][k][j][i]

void StarGasFile(const std::string &fn, Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int g1 = pm->mesh_indcs.nx1, g2 = pm->mesh_indcs.nx2, g3 = pm->mesh_indcs.nx3;
  const int np = pm->use_cubed_sphere ? 6 : 1;
  FILE *f = std::fopen(fn.c_str(), "rb");
  int32_t h[4] = {0, 0, 0, 0};
  if (f == nullptr || std::fread(h, 4, 4, f) != 4 || h[0] != np || h[1] != g3 ||
      h[2] != g2 || h[3] != g1) {
    StarFatal("problem/star_gas_file: not there or not of this mesh", __FILE__, __LINE__);
  }
  auto fl = radvet::FluidRef::Get(pmbp);
  auto hu = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.u0);
  auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pradvet->u0);
  const size_t nv = static_cast<size_t>(np)*g3*g2*g1;
  std::vector<double> b(nx1);
  for (int m = 0; m < pmbp->nmb_thispack; ++m) {
    const auto &l = pm->lloc_eachmb[pmbp->gids + m];
    const int p = pm->use_cubed_sphere ? static_cast<int>(l.panel) : 0;
    for (int v = 0; v < 3; ++v) {
      for (int k = 0; k < nx3; ++k) {
        for (int j = 0; j < nx2; ++j) {
          const size_t q = v*nv + (((static_cast<size_t>(p)*g3 + l.lx3*nx3 + k)*g2 +
                                   l.lx2*nx2 + j)*g1 + l.lx1*nx1);
          if (std::fseek(f, 16 + 8*q, SEEK_SET) != 0 ||
              std::fread(b.data(), 8, nx1, f) != static_cast<size_t>(nx1)) {
            StarFatal("problem/star_gas_file: too short", __FILE__, __LINE__);
          }
          for (int i = 0; i < nx1; ++i) {
            if (v == 0) {
              hu(m,IDN,k+ks,j+js,i+is) = b[i];
              for (int c : {IM1, IM2, IM3}) hu(m,c,k+ks,j+js,i+is) = 0.0;
            } else if (v == 1) {
              hu(m,IEN,k+ks,j+js,i+is) = b[i];   // (+ rho Phi below)
            } else {
              hr(m,radvet::VET_E,k+ks,j+js,i+is) = b[i];
            }
          }
        }
      }
    }
  }
  std::fclose(f);
  Kokkos::deep_copy(fl.u0, hu);
  Kokkos::deep_copy(pmbp->pradvet->u0, hr);
  auto uh = fl.u0;
  auto x1v = pmbp->pcoord->x1v;
  auto pg = star_phig_;
  const bool gmc = star_gmc_;
  const Real rlo = star_rlo_, dr = star_dr_, gm = star_gm_, rin = star_rin_;
  const int nf = star_nf_;
  par_for("star_gasf", DevExeSpace(), 0, pmbp->nmb_thispack - 1, ks, ks + nx3 - 1, js,
  js + nx2 - 1, is, is + nx1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    uh(m,IEN,k,j,i) += uh(m,IDN,k,j,i)*(gmc ? StarLinInterp(pg, rlo, dr, nf, r) :
                                        gm*(1.0/rin - 1.0/r));
  });
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: star_gas_file: rho, eint, E of " << fn << ", v = 0"
              << std::endl;
  }
}

}  // namespace star
