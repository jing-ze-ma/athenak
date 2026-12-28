//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_equil.cpp
//! \brief star_vet (piece): the balance of the first state with its own rays: the thin
//! atmosphere (StarIcPost) and the whole star (StarIcEquil).
//!
//!  called from: star_vet.cpp, star_vet_io.cpp

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"
#include "hydro/hydro_wball.hpp"   // (WbRadRef: the wb_level rr potentials)

namespace star {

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

//! \fn void StarAtmSet
//! \brief a_ref = a (cells ia..ie) and the Phi_eff that StarAtmPhiEff makes of it.  A
//! balanced start's end and its restart both go through here, from the same column's
//! pc0, pf0: the same bits
void StarAtmSet(MeshBlockPack *pmbp, const int ia, const int ie,
                const std::vector<Real> &a, const std::vector<Real> &pc0,
                const std::vector<Real> &pf0, const std::vector<Real> &p0c,
                const std::vector<Real> &p0f, const std::vector<Real> &x1v,
                const std::vector<Real> &x1f) {
  std::vector<Real> pc, pf;
  StarAtmPhiEff(ia, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
  StarAtmWrite(pmbp, ia, a, pc, pf);
}

//! \fn std::vector<Real> StarPhiMatch
//! \brief Phi_eff of the x1 WB pair from a_ref, cell by cell, ghosts included: over cell
//! i the true potential's own difference minus a_ref,i dr, zero shift at the first face
//! at or above rin.  The hydro then gives a cell rho a_ref,i, which is what the radiation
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
//! \brief the start's line: the largest |a_hydro - a_ref|/g over the active cells,
//! a_hydro the acceleration that Phi_eff gives the gas for the reference (round-off). cum
//! not empty: a restart file from before StarPhiMatch, whose run took Phi_eff from cum,
//! the integral of the column's kt F/c: also what its gas felt in the cells that still
//! hold the pgen's own a_ref (aref0)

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

//! the slope of a_ref inside every cell, from Phi_0 and Phi_eff at the x1 faces, as the
//! run takes it (hydro::WbPush)
std::vector<Real> StarPushSlope(const std::vector<Real> &p0f, const std::vector<Real> &pf,
                                const std::vector<Real> &x1f,
                                const std::vector<Real> &x1v) {
  const int n = static_cast<int>(x1v.size());
  auto at = [&](const int i) {
    return ((p0f[i+1] - p0f[i]) - (pf[i+1] - pf[i]))/(x1f[i+1] - x1f[i]);
  };
  std::vector<Real> s(n, 0.0);
  for (int i=1; i<n-1; ++i) {
    const WBWidths g{x1v[i] - x1f[i], x1f[i+1] - x1v[i], x1v[i] - x1v[i-1],
                     x1v[i+1] - x1v[i]};
    s[i] = WBLimited(g, (at(i) - at(i-1))/g.dl, (at(i+1) - at(i))/g.dr);
  }
  return s;
}

//! the WB stencil's pressures at the x1 faces i and i + 1 of the column's cell i at the
//! trial rho di (its own T; the neighbours' bd, be, tc; Phi_eff pc, pf; ps:
//! StarPushSlope): the hydrostatic walk of star_ic_balance, StarIcPost and StarIcEquil
//! (x1f, x1v: the column's faces and centres)
void StarWalkFaceP(const EOS_Data &eos, const WBOption wbo, const std::vector<Real> &bd,
                   const std::vector<Real> &be, const std::vector<Real> &tc,
                   const std::vector<Real> &pc, const std::vector<Real> &pf,
                   const std::vector<Real> &x1f, const std::vector<Real> &x1v,
                   const std::vector<Real> &ps, const int i, const Real di, Real &pimh,
                   Real &piph) {
  Real ei, p, cr, ct, cv;
  eos.ThermoAt(di, tc[i], ei, p, cr, ct, cv);
  WBState s0, s1, s2, s3, s4;
  WBBackgroundStencil(eos, wbo, bd[i-1], di, bd[i+1], be[i-1], ei, be[i+1],
                      pc[i-1], pf[i], pc[i], pf[i+1], pc[i+1], s0, s1, s2, s3, s4,
                      tc[i-1], tc[i], tc[i+1],
                      WBWidths{x1v[i] - x1f[i], x1f[i+1] - x1v[i], x1v[i] - x1v[i-1],
                               x1v[i+1] - x1v[i], ps[i]});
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
  std::vector<Real> pc, pf, ps;   // (ps: of the pass before, as a_ref)
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, pc, pf, x1f, x1v, ps, i, di, pimh, piph);
  };
  // a_ref of the cells ia..ie: start from the pgen's
  std::vector<Real> a(ie - ia + 1), an(ie - ia + 1);
  for (int i=ia; i<=ie; ++i) a[i - ia] = ar0[i];
  int ilast = ia - 1, npass = 0, iprev = -1;
  Real rmx = 0.0, chg = 0.0, chw = 0.0;
  for (int pass=0; pass<60; ++pass) {
    ++npass;
    iprev = ilast;
    StarAtmPhiEff(ia, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
    ps = StarPushSlope(p0f, pf, x1f, x1v);
    // outward: PL_i(d_i) = PR_{i-1}(d_{i-1}), from ia; stop where rho reaches the floor
    for (int i=ia; i<=ie+1; ++i) {
      bd[i] = d0[i];
      Real p, cr, ct, cv;
      eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
    }
    // (repeated, as StarBalance: the slope of p/rho)
    Real ch = 1.0;
    for (int it=0; it<40 && ch > kStarWalkEnd; ++it) {
      const int il0 = ilast;
      ch = 0.0;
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
        ch = std::max(ch, fabs(exp(r.first)/bd[i] - 1.0));
        bd[i] = exp(r.first);
        Real p, cr, ct, cv;
        eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
        ilast = i;
      }
      if (it > 0 && ilast != il0) ch = 1.0;   // (the march's end moved)
      for (int i=ilast+1; i<=ie; ++i) {
        bd[i] = d0[i];
        Real p, cr, ct, cv;
        eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
      }
    }
    chw = ch;
    if (ilast < ia) break;
    // the module's face-mean force at this state (cells ia..ilast; the floor above keeps
    // the pgen's a_ref)
    std::vector<Real> kd, kt, kk;
    for (int i=ia-1; i<=ie+1; ++i) {
      kd.push_back(bd[i]);
      kt.push_back(tc[i]);
    }
    StarKtEval(pvet->otab, kd, kt, kk);
    // (the faces' depth factors, as StarBalance; fk[q] = cell q's low face)
    std::vector<Real> fk(kd.size() + 1, 1.0);
    std::vector<Real> gk(ie + 1, 1.0);
    StarKirch(pvet, eos, bd, tc, x1f, x1v, ia, ie, gk);
    std::copy(gk.begin() + ia, gk.end(), fk.begin() + 1);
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
  StarWalkSettled("star_ic_rad_atm_post", chw);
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
//! \fn bool StarEquilMix
//! \brief Anderson mixing of star_ic_equil's rounds.  A round maps the shells' rho, T
//! and E, x = their ln, to G(x): T and E after one large radiation step at that rho, rho
//! of the march in the force of that light.  The next x is the combination of the last
//! kEqMix rounds whose residual G(x) - x is the least in the mean square, exact for a
//! linear map.  In the mean each entry counts by its cell's pressure rho T, as its change
//! moves the gas: by ln alone the near-empty top, whose rho jumps by e^6 in the first
//! rounds, led the fit, and the column of a star with a density inversion ran away (the
//! rounds alone do, too).  x0: what the round began with; xg: G, on return the mixed one,
//! both rho, T, E, a third of the entries each.  Only
//! the entries with use in all of the rounds held are mixed (not the cells at the
//! floor).  False: nothing to mix yet, or a step beyond 0.5 in ln (xg unchanged)

bool StarEquilMix(const std::vector<Real> &x0, std::vector<Real> &xg,
                  const std::vector<bool> &use) {
  constexpr int kEqMix = 20;   // (memory only: a longer one never makes the fit worse)
  const int n = static_cast<int>(xg.size());
  const Real off = std::numeric_limits<Real>::quiet_NaN();
  std::vector<Real> g(n, 0.0), f(n, 0.0);
  for (int i=0; i<n; ++i) {
    if (!use[i]) {
      f[i] = off;
      continue;
    }
    g[i] = log(xg[i]);
    f[i] = g[i] - log(x0[i]);
  }
  star_eq_g_.push_back(g);
  star_eq_f_.push_back(f);
  if (static_cast<int>(star_eq_g_.size()) > kEqMix + 1) {
    star_eq_g_.erase(star_eq_g_.begin());
    star_eq_f_.erase(star_eq_f_.begin());
  }
  const int k = static_cast<int>(star_eq_g_.size()) - 1;   // differences held
  if (k < 1) return false;
  std::vector<bool> on(n, false);
  for (int i=0; i<n; ++i) {
    on[i] = true;
    for (const auto &q : star_eq_f_) on[i] = on[i] && std::isfinite(q[i]);
  }
  // normal equations of |f_k - sum_j c_j (f_{j+1} - f_j)|^2
  Real m[kEqMix][kEqMix] = {}, b[kEqMix] = {}, c[kEqMix] = {};
  const int n3 = n/3;
  Real gm = -std::numeric_limits<Real>::max();
  for (int i=0; i<n3; ++i) {
    if (on[i]) gm = std::max(gm, g[i] + g[n3+i]);
  }
  Real tr = 0.0;
  for (int u=0; u<k; ++u) {
    for (int i=0; i<n; ++i) {
      if (!on[i]) continue;
      const Real w = exp(g[i%n3] + g[n3 + i%n3] - gm);   // (rho T over the largest)
      const Real du = w*(star_eq_f_[u+1][i] - star_eq_f_[u][i]);
      for (int v=0; v<k; ++v) m[u][v] += du*(star_eq_f_[v+1][i] - star_eq_f_[v][i]);
      b[u] += du*f[i];
    }
    tr = std::max(tr, m[u][u]);
  }
  for (int u=0; u<k; ++u) m[u][u] *= 1.0 + 1.0e-12;
  for (int q=0; q<k; ++q) {   // (symmetric, positive: no pivoting)
    if (!(m[q][q] > 1.0e-30*tr)) return false;
    for (int u=q+1; u<k; ++u) {
      const Real w = m[u][q]/m[q][q];
      for (int v=q; v<k; ++v) m[u][v] -= w*m[q][v];
      b[u] -= w*b[q];
    }
  }
  for (int q=k-1; q>=0; --q) {
    c[q] = b[q];
    for (int v=q+1; v<k; ++v) c[q] -= m[q][v]*c[v];
    c[q] /= m[q][q];
  }
  std::vector<Real> x(g);
  for (int i=0; i<n; ++i) {
    if (!on[i]) continue;
    for (int u=0; u<k; ++u) x[i] -= c[u]*(star_eq_g_[u+1][i] - star_eq_g_[u][i]);
    if (!(fabs(x[i] - g[i]) < 0.5)) return false;
  }
  for (int i=0; i<n; ++i) {
    if (on[i]) xg[i] = exp(x[i]);
  }
  return true;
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
//!     f_i/rho_i solved with rho_i in each face solve; e from (rho, T).  What the light's
//!     push does when rho changes: in a held cell T, so grad P_rad = -f, stays, whatever
//!     rho; in a cell in radiative equilibrium the flux stays, so f/rho.  The march holds
//!     the one that stays (star_ic_equil_accel; false: f everywhere).
//! It stops (no update) when both residuals -- the measured module deposit and the WB
//! face condition, as accelerations / g -- are below star_ic_equil_tol, after
//! star_ic_equil_maxit rounds.  With star_ic_equil_last_march and star_ic_equil_accel
//! the last march is measured, too, the rounds also end when six in a row bring no new
//! smallest residual, and the start is the best round's state.
//! These rounds make ONE radiation pass each (rad_vet icr_mode) after the first, which
//! relaxes the light: T and E are mixed together with rho (StarEquilMix), so the rounds
//! themselves relax them.  Six rounds without a new smallest residual: back to the best
//! one, its light relaxed, and on from there; the second time in a row that this brings
//! nothing, the start is that round's state.
//! The star_seed factor is applied after it (deferred).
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
  if (star_eq_it_ == 1) {   // (the column's own, which a restart starts from)
    star_eq_c0_ = pc0;
    star_eq_f0_ = pf0;
  }
  auto hu = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.u0);
  auto hp0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.phicc0);
  const StarEmagH emh = StarEmagHost(pmbp);   // (<mhd>: |B|^2/2, the field kept)
  auto hf0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->f0x1);
  auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->u0);
  auto har = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->area.x1f);
  const bool hdm = (pvet->icr_dm.extent_int(0) == nmb);
  if (!hdm || !(pvet->icr_dm_dt > 0.0)) {
    StarFatal("star_ic_equil: no force pass from <rad_vet>/ic_rad", __FILE__, __LINE__);
  }
  auto hdmv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->icr_dm);
  const Real dtm = pvet->icr_dm_dt;
  // shell sums per x1 index: rho, T, the net deposit dm, count, E; per x1 face: F0 area
  std::vector<Real> sh(5*n1, 0.0), lf(n1 + 1, 0.0), af(n1 + 1, 0.0);
  // <mesh>/layout_invariant: the shell sums order-independent (ReproSum);
  // slots [0, 5 n1) sh, [5 n1, 6 n1 + 1) lf, [6 n1 + 1, 7 n1 + 2) af
  const bool lay = pm->layout_invariant;
  repro::ReproVec rv(lay ? 7*n1 + 2 : 0);
  const int olf = 5*n1, oaf = 6*n1 + 1;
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
            rv.Add(5*g, d);
            rv.Add(5*g + 1, eos.Temperature(d, e));
            rv.Add(5*g + 2, hdmv(m,k,j,i));
            rv.Add(5*g + 3, 1.0);
            rv.Add(5*g + 4, hr(m,radvet::VET_E,k,j,i));
          } else {
            sh[5*g] += d;
            sh[5*g + 1] += eos.Temperature(d, e);
            sh[5*g + 2] += hdmv(m,k,j,i);
            sh[5*g + 3] += 1.0;
            sh[5*g + 4] += hr(m,radvet::VET_E,k,j,i);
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
    for (int q=0; q<5*n1; ++q) {sh[q] = rv.Value(q);}
    for (int i=0; i<=n1; ++i) {
      lf[i] = rv.Value(olf + i);
      af[i] = rv.Value(oaf + i);
    }
  }
#if MPI_PARALLEL_ENABLED
  if (!lay) {
    MPI_Allreduce(MPI_IN_PLACE, sh.data(), 5*n1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, lf.data(), n1 + 1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, af.data(), n1 + 1, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  // the 1-D column on x1 indices: rho, T, e, the force per volume f = dm/dt + rho a_ref
  std::vector<Real> bd(n1, 0.0), be(n1, 0.0), tc(n1, 0.0), d0(n1, 0.0), fv(n1, 0.0);
  // E, and the mix's T and E over the round's
  std::vector<Real> er(n1, 0.0), qt(n1, 1.0), qe(n1, 1.0);
  std::vector<Real> qh(n1, 1.0);   // (the hold: the factor of a convection zone's T)
  std::vector<Real> resm(n1, 0.0), resh(n1, 0.0);
  for (int i=is; i<=ie; ++i) {
    const Real cnt = sh[5*i + 3];
    bd[i] = sh[5*i]/cnt;
    tc[i] = sh[5*i + 1]/cnt;
    er[i] = sh[5*i + 4]/cnt;
    d0[i] = bd[i];
    const Real dmi = sh[5*i + 2]/cnt;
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
  std::vector<Real> pc, pf, ps;   // (ps: of the pass before, as a_ref)
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, pc, pf, x1f, x1v, ps, i, di, pimh, piph);
  };
  // the floor: the cells at the column's floor density are not hydrostatic (sponge)
  auto above = [&](const int i) { return bd[i] > dfl*(1.0 + 1.0e-6); };
  // residual 2: the WB face condition at the current state with the current Phi_eff,
  // as an acceleration (Delta p / (rho_face dr)) / g, interior faces below the floor
  pc = pc0;
  pf = pf0;
  ps = StarPushSlope(p0f, pf, x1f, x1v);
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
  // (the hold: a convection zone too hot for L_in pushes nothing: L is in the residual)
  const Real rnow = std::max(std::max(rmm, rmh), star_eq_hold_ ? ldv : 0.0);
  const bool conv = (rnow < star_eq_tol_);
  // (the rounds have ended, too, when six in a row bring no new smallest residual: the
  // force's own rounding, or a layer that does not settle; the mixed rounds swing, so
  // fewer would end them early: t9 stood at 4e-3 g for four and went on to 1e-4)
  if (star_eq_it_ == 1 || rnow < star_eq_rmin_) {
    star_eq_rmin_ = rnow;
    star_eq_imin_ = star_eq_ibest_ = star_eq_it_;
  }
  // mix: the rounds are mixed (StarEquilMix), end by themselves and keep the best one.
  // Not where the march holds the force of a volume in every cell (star_ic_equil_accel =
  // false): its thin top runs away, one mix for the whole column would carry that down
  // into the star and the top would name the best round.  Those do star_ic_equil_maxit
  // plain rounds
  const bool mix = star_eq_last_ && star_eq_acc_;
  // and (star_ic_equil_last_march) end on the march of the last, which is not measured
  const bool stop = mix ? (star_eq_it_ > star_eq_maxit_ || star_eq_back_ ||
                           star_eq_it_ >= star_eq_imin_ + 6) :
                          (star_eq_it_ >= star_eq_maxit_);
  const bool done = conv || stop, lastm = !conv && !mix && stop && star_eq_last_;
  if (global_variable::my_rank == 0) {
    std::printf("star_vet: star_ic_equil round %d: module residual max |a_net|/g = %.3e "
                "(r %.5e), WB face residual %.3e (r %.5e), max |L(face)/L_in - 1| = "
                "%.3e (r %.5e), L_in %.10e, L_top %.10e%s\n", star_eq_it_, rmm, rrm, rmh,
                rrh, ldv, rld, lin, lf[ie+1] + lm[ie+1],
                conv ? " CONVERGED" :
                       (lastm ? " (the last round: march, then stop)" : ""));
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
    // Phi_eff as a restart makes it (after round 1 it is still the column's, summed from
    // another face: other last digits)
    StarAtmSet(pmbp, is, ie, star_eq_a_, star_eq_c0_, star_eq_f0_, p0c, p0f, x1v, x1f);
    pvet->icr_fmeas = false;
    pm->pgen->user_icpost_again = false;
    if (global_variable::my_rank == 0) {
      std::printf("star_vet: star_ic_equil: done after %d rounds%s\n", star_eq_it_,
                  star_eq_seed_ ? " (deferred star_seed applied)" : "");
    }
  };
  // the state of the best round so far (gas and light, the a_ref and Phi_eff it was
  // measured with)
  if (star_eq_it_ == star_eq_ibest_ && mix) {
    star_eq_bu_ = Kokkos::create_mirror(Kokkos::HostSpace(), fl.u0);
    Kokkos::deep_copy(star_eq_bu_, hu);
    star_eq_br_ = Kokkos::create_mirror(Kokkos::HostSpace(), pvet->u0);
    Kokkos::deep_copy(star_eq_br_, hr);
    star_eq_ba_.assign(ar0.begin() + is, ar0.begin() + ie + 1);
    star_eq_bc_ = pc0;
    star_eq_bf_ = pf0;
    if (star_eq_hold_) {
      star_eq_bm_ = Kokkos::create_mirror(Kokkos::HostSpace(), star_fm_);
      Kokkos::deep_copy(star_eq_bm_, star_fm_);
    }
  }
  // the convective hold's scaffold, from its host copy
  auto scaffold = [&](const HostArray1D<Real> &h) {
    Kokkos::deep_copy(star_fm_, h);
    if (star_ad_) Kokkos::deep_copy(star_fsub_, star_fm_);
    StarApplyMltW(pm, star_mw_, 0.0);
    star_lmx_ = 0.0;
    const int nr = std::min(h.extent_int(0), static_cast<int>(star_r2o_.size()));
    for (int i=0; i<nr; ++i) star_lmx_ = std::max(star_lmx_, h(i)*star_r2o_[i]);
  };
  // (mixed rounds: one radiation pass each from here on)
  pvet->icr_mode = mix ? radvet::VET_ICR_ONE : radvet::VET_ICR_FULL;
  if (done && !lastm) {
    if (!conv && !mix) {
      StarFatal("problem/star_ic_equil: not converged in star_ic_equil_maxit rounds",
                __FILE__, __LINE__);
    }
    if (!conv && !star_eq_back_) {
      // back to the best round, its radiation relaxed to the end.  From there the rounds
      // go on with an empty memory, unless the last return brought nothing: that one ends
      star_eq_back_ = star_eq_it_ > star_eq_maxit_ || !(star_eq_rmin_ < star_eq_rgo_);
      if (global_variable::my_rank == 0) {
        std::printf("star_vet: star_ic_equil: back to round %d, residual %.3e%s\n",
                    star_eq_ibest_, star_eq_rmin_, star_eq_back_ ? " (the end)" : "");
      }
      Kokkos::deep_copy(fl.u0, star_eq_bu_);
      Kokkos::deep_copy(pvet->u0, star_eq_br_);
      StarAtmWrite(pmbp, is, star_eq_ba_, star_eq_bc_, star_eq_bf_);
      if (star_eq_hold_) scaffold(star_eq_bm_);
      star_eq_rgo_ = star_eq_rmin_;
      star_eq_imin_ = star_eq_it_ + 1;   // (six rounds from there)
      star_eq_g_.clear();
      star_eq_f_.clear();
      star_eq_ts_.clear();
      pvet->icr_mode = star_eq_back_ ? radvet::VET_ICR_FULL : radvet::VET_ICR_ROUGH;
      pm->pgen->user_icpost_again = true;
      return;
    }
    finish(std::vector<Real>(ar0.begin() + is, ar0.begin() + ie + 1));
    if (global_variable::my_rank == 0) {
      std::printf("star_vet: star_ic_equil: the push left: %.3e g in the cell at r %.5e, "
                  "%.3e g at the face r %.5e\n", rmm, rrm, rmh, rrh);
    }
    star_eq_bu_ = star_eq_br_ = HostArray5D<Real>();   // (the rounds' memory: given back)
    star_eq_bm_ = HostArray1D<Real>();
    star_eq_ts_.clear();
    star_eq_es_.clear();
    star_eq_g_.clear();
    star_eq_f_.clear();
    return;
  }
  // the convective hold (mlt_flux_frozen).  A convection zone of the column that carries
  // more than its light somewhere (F_MLT > F_rad) lies on its adiabat: convection sets
  // the T gradient, and the light has no say.  Such a zone, to its ends, keeps the
  // column's T up to one factor.  How hot it is follows from the layers above it, which
  // must let L_in through: L at its outer face goes as E there over the depth above, so
  // its T takes (L_in/L)^1/4 a round (mixed with the rest), and F_MLT = (L_in -
  // L_rad)/area between its cells is what their light leaves over.  Everywhere else, weak
  // convection zones too, the light sets T: radiative equilibrium under the column's own
  // F_MLT, a given flux of heat
  bool rel = false;   // cells were released
  HostArray1D<Real> hfm;
  if (star_eq_hold_) {
    hfm = Kokkos::create_mirror(Kokkos::HostSpace(), star_fm_);
    Kokkos::deep_copy(hfm, star_fm_);
    const int nff = hfm.extent_int(0);
    int nrl = 0, nhl = 0;
    if (star_eq_held_.empty()) {
      auto fc = [&](const int i) {
        return i < static_cast<int>(star_fmf_.size()) ? star_fmf_[i] : 0.0;
      };
      star_eq_held_.assign(n1, false);
      for (int i=is; i<=ie+1; ++i) {   // (faces i .. l-1: a zone)
        int l = i;
        Real fx = 0.0;
        for (; l<=ie+1 && fc(l) > 0.0; ++l) fx = std::max(fx, fc(l));
        for (int g=std::max(i-1, is); fx > 0.5 && g<std::min(l, ie+1); ++g) {
          star_eq_held_[g] = true;
        }
        i = l;
      }
      for (int g=is; g<=ie; ++g) nrl += star_eq_held_[g] ? 0 : 1;
    }
    Real dmx = 0.0, rdx = 0.0, fmn = 0.0, rmn = 0.0, qmx = 0.0, rqx = 0.0;
    for (int b=ie+1; b>is; --b) {   // (b: the outer face of a zone, g its cells)
      if (!star_eq_held_[b-1] || (b <= ie && star_eq_held_[b])) continue;
      const Real lb = lf[b] + lm[b];
      const Real q = (nrl > 0 || !(lb > 0.0)) ? 1.0 : pow(lin/lb, 0.25);
      for (int g=b-1; g>=is && star_eq_held_[g]; --g) qh[g] = q;
      if (fabs(q - 1.0) > fabs(qmx)) {
        qmx = q - 1.0;
        rqx = x1f[b];
      }
    }
    for (int i=is; i<=ie+1 && i<nff; ++i) {
      if (!(af[i] > 0.0)) continue;
      const bool in = star_eq_held_[i == is ? is : i-1] && (i > ie || star_eq_held_[i]);
      const Real fn = in ? (lin - lf[i])/af[i] : hfm(i);
      if (fn*af[i]/lin < fmn) {
        fmn = fn*af[i]/lin;
        rmn = x1f[i];
      }
      const Real dl = std::fabs(fn - hfm(i))*af[i]/lin;
      if (dl > dmx) {
        dmx = dl;
        rdx = x1f[i];
      }
      hfm(i) = fn;
    }
    for (int g=is; g<=ie; ++g) nhl += star_eq_held_[g] ? 1 : 0;
    rel = (nrl > 0);
    if (rel && pvet->icr_hold.extent_int(0) == nmb) {
      auto hh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->icr_hold);
      for (int m=0; m<nmb; ++m) {
        const int o = row0(m);
        for (int k=ks; k<=ke; ++k) {
          for (int j=js; j<=je; ++j) {
            for (int i=is; i<=ieb; ++i) {
              if (!star_eq_held_[i + o]) hh(m,k,j,i) = 0.0;
            }
          }
        }
      }
      Kokkos::deep_copy(pvet->icr_hold, hh);
    }
    if (global_variable::my_rank == 0) {
      std::printf("star_vet: star_ic_equil round %d hold: %d shells held, %d released; "
                  "max dT/T of a zone %.3e (outer face r %.5e); max |dL_MLT|/L_in %.3e "
                  "(r %.5e), min L_MLT/L_in %.3e (r %.5e)\n", star_eq_it_, nhl, nrl, qmx,
                  rqx, dmx, rdx, fmn, rmn);
    }
  }
  // ---- the update: a = f/rho, Phi_eff from a above x1f(is), rho re-marched
  // star_ic_equil_accel: f/rho itself is held (kappa F/c: at the steady state F is L's,
  // whatever rho), not f, whose a = f/rho grows as rho falls in the optically thin cells.
  // But f in the cells whose T is held: there f = -grad P_rad(T) and F goes as 1/rho,
  // convection carrying the rest (f/rho held: 5 x the last round's error, every round)
  auto arad = [&](const int i, const Real d) {
    const bool thld = star_eq_hold_ && star_eq_held_[i];
    return fv[i]/((star_eq_acc_ && !thld) ? d0[i] : d);
  };
  std::vector<Real> a(ie - is + 1), an(ie - is + 1);
  // (every cell, the wall's too: one that kept the column march's a_ref would be pushed
  // by its difference from the rays' force, 1e-6 g deep in a star and 2e-3 g near tau =
  // 3, whatever the number of rounds)
  for (int i=is; i<=ie; ++i) a[i - is] = above(i) ? fv[i]/bd[i] : ar0[i];
  std::vector<Real> ap(a);   // a of the previous pass (convergence of the passes)
  int ilast = ie, npass = 0, nstop = 0, istop = -1;   // (nstop: passes stopped early)
  Real chg = 0.0, rmx = 0.0, rstop = 0.0, chw = 0.0;   // (chw: rho's change in a pass)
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
    ps = StarPushSlope(p0f, pf, x1f, x1v);
    rmx = 0.0;
    chw = 0.0;
    ghosts();
    // from the wall cell (its rho kept) to the floor: at fixed f the march is stable only
    // outward, a rho error grows inward like (rho_in/rho_out)^(Gamma/(1 - Gamma))
    ilast = is;
    bool flo = false;   // the march fell to the floor: the cells above it take the floor
    // where the solved rho reaches the floor the march ends, whatever the last round's
    // column had there (a row held at that column's floor stayed on it although the new
    // column lies above: too large a pressure step, an outward push of 0.1 g).  No row
    // flips between the rounds: its rho is max(solved, floor), continuous
    for (int i=is+1; i<=ie; ++i) {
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
      chw = std::max(chw, fabs(exp(r.first)/bd[i] - 1.0));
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
      an[i - is] = (i <= ilast) ? arad(i, bd[i]) : ar0[i];
      chg = std::max(chg, fabs(an[i - is]/ap[i - is] - 1.0));
    }
    a = an;
    ap = an;
    if (chg < 1.0e-14 && chw < kStarWalkEnd) break;
  }
  StarWalkSettled("star_ic_equil", chw);
  StarAtmPhiEff(is, ie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
  // the next round's rho, T and E: this one's, mixed with the last rounds'
  if (mix && rel) {
    // (cells were released: the rounds map to another state from here on.  Their memory
    // and the best round so far are of the old one)
    star_eq_g_.clear();
    star_eq_f_.clear();
    star_eq_ts_.clear();
    star_eq_rmin_ = star_eq_rgo_ = std::numeric_limits<Real>::max();
    star_eq_imin_ = star_eq_it_ + 1;
  }
  for (int i=is; star_eq_hold_ && i<=ie; ++i) {
    if (qh[i] == 1.0) continue;
    qt[i] = qh[i];
    qe[i] = SQR(SQR(qh[i]));
    tc[i] *= qt[i];
    er[i] *= qe[i];
    setcell(i);
  }
  if (star_eq_hold_) ghosts();
  if (mix) {
    if (static_cast<int>(star_eq_ts_.size()) == n1) {
      const Real df1 = dfl*(1.0 + 1.0e-6);
      std::vector<Real> x0(d0), xg(bd);
      std::vector<bool> use(3*n1, false);
      x0.insert(x0.end(), star_eq_ts_.begin(), star_eq_ts_.end());
      x0.insert(x0.end(), star_eq_es_.begin(), star_eq_es_.end());
      xg.insert(xg.end(), tc.begin(), tc.end());
      xg.insert(xg.end(), er.begin(), er.end());
      for (int i=is; i<=ie; ++i) {
        use[i] = use[n1+i] = use[2*n1+i] = d0[i] > df1 && bd[i] > df1;
      }
      if (StarEquilMix(x0, xg, use)) {
        for (int i=is; i<=ie; ++i) {
          if (!use[i]) continue;
          bd[i] = std::max(xg[i], dfl);
          qt[i] *= xg[n1+i]/tc[i];
          qe[i] *= xg[2*n1+i]/er[i];
          tc[i] = xg[n1+i];
          er[i] = xg[2*n1+i];
          setcell(i);
        }
        ghosts();
      }
    }
    star_eq_ts_ = tc;
    star_eq_es_ = er;
  }
  if (star_eq_hold_) scaffold(hfm);
  // write back: rho, T and E of every cell times their shell's ratios, e from (rho, T),
  // v kept; a_ref and Phi_eff of the last pass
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
          const Real q = bd[i + o]/d0[i + o], w = qt[i + o];
          hr(m,radvet::VET_E,k,j,i) *= qe[i + o];
          if (q == 1.0 && w == 1.0) continue;
          const Real dold = hu(m,IDN,k,j,i);
          const Real v1 = hu(m,IM1,k,j,i)/dold, v2 = hu(m,IM2,k,j,i)/dold;
          const Real v3 = hu(m,IM3,k,j,i)/dold;
          const Real eo = hu(m,IEN,k,j,i) - 0.5*dold*(v1*v1 + v2*v2 + v3*v3)
                          - dold*hp0(m,k,j,i) - emh(m,k,j,i);
          StarSetCell(eos, hu, m, k, j, i, dold*q, eos.Temperature(dold, eo)*w,
                      hp0(m,k,j,i), emh(m,k,j,i));
        }
      }
    }
  }
  Kokkos::deep_copy(fl.u0, hu);
  if (mix) Kokkos::deep_copy(pvet->u0, hr);
  StarAtmWrite(pmbp, is, a, pc, pf);
  pm->pgen->user_icpost_again = true;
  if (lastm) finish(a);
  // divergence watch: two rounds in a row whose residual (module force, WB faces: what
  // the rounds are to bring down) is above the first round's stop the equilibrium (loud).
  // The rounds' changes of rho and T are reported only: they pass through 0 where a
  // converging round overshoots, and grow after it
  Real dta = 0.0, dra = 0.0;
  for (int i=is+1; i<=ie; ++i) {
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
    std::printf("star_vet: star_ic_equil round %d changed: max |drho/rho| %.3e, "
                "max |dT/T| %.3e%s\n", star_eq_it_, dra, dta,
                star_eq_nbad_ > 0 ? " (residual above round 1's)" : "");
  }
  // (mixed rounds may swing: they end by themselves.  The last march is final: its thin
  // top may have grown, reported above, not fatal)
  if (star_eq_nbad_ >= 2 && !mix && !lastm) {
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

}  // namespace star
