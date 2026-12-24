//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_ledger.cpp
//! \brief ledgers of L_z and boundary energy, timers, end-of-run reports.

#include <cstdio>
#include <iostream>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"
#include "utils/x1_rows.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReportCounters
//! \brief one line at the end of the run: cost and health of the implicit energy
//! exchange solve (failures: cells that hit the iteration cap above the tolerance)

void RadiationVet::ReportCounters() {
  if (!coupling) return;
  cnt.modify_device();
  cnt.sync_host();
  Real nsolve = cnt.h_view(VET_CNT_NSOLVE);
#if MPI_PARALLEL_ENABLED
  {
    Real loc[VET_NCNT], glob[VET_NCNT];
    for (int n=0; n<VET_NCNT; ++n) {loc[n] = cnt.h_view(n);}
    MPI_Reduce(loc, glob, VET_NCNT, MPI_ATHENA_REAL, MPI_SUM, 0, MPI_COMM_WORLD);
    Real lmax = cnt.h_view(VET_CNT_ITMAX), gmax;
    MPI_Reduce(&lmax, &gmax, 1, MPI_ATHENA_REAL, MPI_MAX, 0, MPI_COMM_WORLD);
    for (int n=0; n<VET_NCNT; ++n) {cnt.h_view(n) = glob[n];}
    cnt.h_view(VET_CNT_ITMAX) = gmax;
    nsolve = cnt.h_view(VET_CNT_NSOLVE);
  }
#endif
  if (global_variable::my_rank != 0) return;
  Real mean = (nsolve > 0.0) ? (cnt.h_view(VET_CNT_ITSUM)/nsolve) : 0.0;
  std::cout << "<rad_vet> implicit energy solve: cells=" << nsolve
            << " iterations mean=" << mean << " max=" << cnt.h_view(VET_CNT_ITMAX)
            << " FAILURES=" << cnt.h_view(VET_CNT_NFAIL)
            << " (no bracket: " << cnt.h_view(VET_CNT_NBRAK) << ")" << std::endl;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LzBook
//! \brief books the cells' sum s of the L_z the gas did not take (a write-back, or with
//! start the stage start's increment) in the L_z ledger; total and K1's sum in <rad_vet>.
//! Stage-1 part weighted 1/2 (Heun), stage-2 parts pending until stage 2 is accepted (a
//! backward-Euler redo drops them, Time2Restore); an s after that (the stored state's
//! flux_cone, FluxConeState; the floor-gas cap, FloorGasCap) is booked at once.  3-D
//! spherical polar: sr (si: the inner one's) the radiation's torque through the physical
//! x1 faces, not in s, booked alike outside the ledger (cln_lzr, cln_lzi; Lz_rflx;
//! <rad_vet>/lz_ledger_rbt).

void RadiationVet::LzBook(const Real s, const bool start, const Real sr, const Real si) {
  const Real w = 0.5;
  if (t2_solve == VET_T2S_STAGE1) {
    cln_lzp = (start ? 0.0 : cln_lzp) + w*s;
    cln_lzr[4] = (start ? 0.0 : cln_lzr[4]) + w*sr;
    cln_lzi[4] = (start ? 0.0 : cln_lzi[4]) + w*si;
    return;
  }
  if (t2_solve == VET_T2S_STAGE2 && start) {
    cln_lzp += s;
    cln_lzr[4] += sr;
    cln_lzi[4] += si;
    return;
  }
  cln_lzl += cln_lzp + s;
  const Real d = cln_lzr[4] + sr, di = cln_lzi[4] + si;
  const bool add = (pmy_pack->pmesh->ncycle == cln_lzrc);
  cln_lzr[0] += d;
  cln_lzi[0] += di;
  cln_lzra = (add ? cln_lzra : 0.0) + d;
  cln_lzia = (add ? cln_lzia : 0.0) + di;
  cln_lzrc = pmy_pack->pmesh->ncycle;
  cln_lzrf = cln_lzra/pmy_pack->pmesh->dt;
  cln_lzif = cln_lzia/pmy_pack->pmesh->dt;
  cln_lzp = cln_lzr[4] = cln_lzi[4] = 0.0;
  cln_lzpin->SetReal("rad_vet", VetLzKey(false), cln_lzl);
  cln_lzpin->SetReal("rad_vet", VetLzKey(true), cln_lzs1);
  if (cln_lzro) {
    char t[192];
    std::snprintf(t, sizeof(t), "%.17e %.17e %.17e %.17e %.17e %.17e", cln_lzr[0],
                  cln_lzr[1], cln_lzrf, cln_lzi[0], cln_lzi[1], cln_lzif);
    cln_lzpin->SetString("rad_vet", "lz_ledger_rbt", t);
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && !cln_insteady) {
    std::printf("CLEAN LZ%s cycle %d t2s %d ledger %.16e\n", (cln_lza == 2) ? "" : "B",
                pmy_pack->pmesh->ncycle, t2_solve, cln_lzl);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LzBookFluid
//! \brief books s, L_z the fluid lost outside the radiation solve (hydro vceil_phi, its
//! stage share applied), in the L_z ledger at once (and its restart value)

void RadiationVet::LzBookFluid(const Real s) {
  cln_lzl += s;
  cln_lzpin->SetReal("rad_vet", VetLzKey(false), cln_lzl);
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::LzTotal
//! \brief history L_z: sum V R (p_phi + F_phi/c^2) of gas and radiation plus the L_z
//! ledger (LzBook); 0 before the first solve and on Cartesian meshes.  part 1: the gas's
//! of ug (default u0) alone, 2: the radiation's alone (p_ledger_lz; spherical polar: each
//! cell's halves of its x3 faces' F, which the restart file holds)

Real RadiationVet::LzTotal(const int part, const DvceArray5D<Real> *ug) {
  if (!cln_init || !(sph_geom || cs_geom)) return 0.0;
  SolveArgs x = MakeArgs();
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool fo = fl.on && part != 2;
  auto uh = ug ? *ug : fl.u0;
  auto ur = u0;
  auto f3 = f0x3;
  const Real ic2 = (part == 1) ? 0.0 : 1.0/(x.c*x.c);
  const bool fh = (part == 2) && x.sph;   // (its x3 faces' halves, as LzBook's dlz)
  const Real s = SumExact(pmy_pack, "cln_lztot",
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    Real p[3] = {0.0, 0.0, 0.0};
    if (fo) GasMomentum(x, uh, m, k, j, i, p);
    const Real r = LzArm(x, m, k, j, i);
    const Real v = CellVolume(x, m, k, j, i);
    const Real f = fh ? 0.5*(f3(m,k,j,i) + f3(m,k+1,j,i)) : ur(m,VET_F3,k,j,i);
    s0 += v*r*(p[2] + f*ic2);
  });
  return s + ((cln_lzbook && part == 0) ? cln_lzl + cln_lzp : 0.0);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::EventTotals
//! \brief limiter totals for the event log, summed over ranks (collective).
//! Slots: 0..6 unused (0); 7 opac-Newton face terms dropped; 8 E floor raises;
//! 9 floor energy created (x volume); 10 of which solve undershoot; 11-12 closure clips

void RadiationVet::EventTotals(Real *v) {
  for (int q = 0; q < 13; ++q) {v[q] = 0.0;}
  if (opn_nskip_d.extent_int(0) > 0) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), opn_nskip_d);
    v[7] = h(0);
  }
  if (pos_cnt_d.extent_int(0) >= VET_POS_N) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pos_cnt_d);
    v[8] = h(VET_POS_FLR);
    v[9] = h(VET_POS_FLR_UN);
    v[10] = h(VET_POS_FLRS);
  }
  if (acl_cnt_d.extent_int(0) == 2) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), acl_cnt_d);
    v[11] = h(0);
    v[12] = h(1);
  }
#if MPI_PARALLEL_ENABLED
  Real g[6];
  MPI_Allreduce(&v[7], g, 6, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  for (int q = 0; q < 6; ++q) {v[7+q] = g[q];}
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ImplicitReport
//! \brief end-of-run report: timers and positivity bookings

void RadiationVet::ImplicitReport() {
  // positivity counters and hydro floor energy (collective: same pos keys on all ranks)
  Real hfl = pmy_pack->pmesh->ecounter.flr_de_v;
  {
    auto hpc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pos_cnt_d);
    for (int q = 0; q < VET_POS_N; ++q) {pos_cnt[q] = hpc(q);}
#if MPI_PARALLEL_ENABLED
    Real g[VET_POS_N];
    MPI_Allreduce(pos_cnt, g, VET_POS_N, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    for (int q = 0; q < VET_POS_N; ++q) {pos_cnt[q] = g[q];}
    Real gd = 0.0;
    MPI_Allreduce(&pos_un_drop, &gd, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    pos_un_drop = gd;
    MPI_Allreduce(MPI_IN_PLACE, &hfl, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  }
  if (global_variable::my_rank != 0) return;
  std::cout << "<rad_vet> flux_cone: cell-solves cut=" << cln_fcn[0] << " momentum cut"
            << " (x volume, signed)=" << cln_fcn[1] << " " << cln_fcn[2] << " "
            << cln_fcn[3] << std::endl;
  std::cout << "<rad_vet> vet-positivity: gas cell-solves=" << pos_cnt[VET_POS_GAS]
            << " energy moved rad->gas=" << pos_cnt[VET_POS_GAS_DE]
            << " | E floor raises cell-solves=" << pos_cnt[VET_POS_FLR]
            << " energy from gas=" << pos_cnt[VET_POS_FLR_DE]
            << " energy created=" << pos_cnt[VET_POS_FLR_UN] << " (code units x volume)"
            << " [in discarded attempts, rolled back: " << pos_un_drop << "]"
            << " taken from the column's radiation (implicit_pos_floor_cons)="
            << pos_cnt[VET_POS_FLR_MV]
            << " | gas raises paid by the kinetic energy (floor_from_ekin) cell-solves="
            << pos_cnt[VET_POS_EKIN] << " energy=" << pos_cnt[VET_POS_EKIN_DE]
            << " | hydro EOS floors energy created=" << hfl
            << " | thin_ej energy E <- J signed=" << pos_cnt[VET_POS_TEJ]
            << " abs=" << pos_cnt[VET_POS_TEJA] << std::endl;
}

namespace {

const Real kT2G = imex_sdirk2::Gamma();   // shared tableau

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BoundaryEnergyAcc
//! \brief the history's x1 boundary energy cln_lacc, booking the flux that moved E: stage
//! 0 starts a backward-Euler step (its solves add h A Phi); stage 1 / 2 the old vector of
//! a sdirk2 stage, w x (energy of Y2) + A (c1 t2pf1 + c2 t2pf2) at the donors' limiter
//! R; the stage solve adds g dt A Phi

void RadiationVet::BoundaryEnergyAcc(int stage, Real c1, Real c2, Real w, Real dt) {
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (stage != 2) {   // (a new step, also one that is redone)
    cln_lsh.clear();
    cln_lsdt = dt;
  } else if (t2_lim) {
    ShellEnergyAcc(-c2, true);
  }
  if (!(sph_geom || cs_geom)) return;
  if (cln_lacc.extent_int(0) <= nmb1) {
    RV_REALLOC(cln_lacc, nmb1 + 1, 4, u0.extent_int(2), u0.extent_int(3));
  }
  if (stage == 0 || stage == 1) {cln_ldt = dt;}
  if (stage == 0) {Kokkos::deep_copy(DevExeSpace(), cln_lacc, 0.0); return;}
  const bool two = (stage != 1), ok1 = t2pf1_ok;
  if (t2pf1.extent_int(0) <= nmb1 || (two && !t2pf2_ok)) {cln_ldt = 0.0; return;}
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie;
  auto la = cln_lacc;
  auto p1 = t2pf1, p2 = t2pf2;
  auto g1 = t2f1;
  auto iw_ = iw;
  auto ar = pmy_pack->pcoord->area.x1f;   // (the x1 face area of the clean fluxes)
  const bool lim = ok1;   // (the limiter's R in iw slot Time2FctSlot(0))
  const int sr = Time2FctSlot(0);
  const Real crp = chat/c_light, cc2 = two ? c2 : 0.0;
  par_for("cln_bndacc", DevExeSpace(), 0, nmb1, 0, 1, id.ks, id.ke, id.js, id.je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    const int i = s ? ie + 1 : is;
    const Real g = ar(m,k,j,i)*(c1*(ok1 ? p1(m,0,k,j,i) : crp*g1(m,k,j,i)) +
                                OldPart(cc2, p2(m,0,k,j,i)));
    const Real rd = lim ? iw_(m,sr,k,j,(g > 0.0) ? i - 1 : i) : 1.0;
    la(m,2+s,k,j) = OldPart(w, la(m,s,k,j)) + rd*g;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ShellEnergyAcc
//! \brief adds wt x (shell sums of a solve's A Phi, A (4/3) v_f E_f) to the step's
//! cln_lsh, at the end of each write-back.  The sdirk2 step is U^n + dt ((1 - g) K2 + g
//! K3) (K1 has no weight, imex_sdirk2::Make): wt (w0 g + c32) dt of the stage-1 solve, g
//! dt of the stage-2 one; a backward-Euler solve: its h.  Phi: t2pf*, what moved E
//! (after clean_wb_fct, the coarse faces of 2:1 layers the fine ones' mean).  v_f: the
//! solution's gas, the two cells' mean, plus the slip that carried E (advect_face =
//! hydro); at the mesh's ends the end cell's.  cut: the share 1 - R of Phi of K2 that
//! Time2FaceFct kept out of stage 2 (R the donor's; its small part of v E is not taken
//! out)

void RadiationVet::ShellEnergyAcc(const Real wt, const bool cut) {
  auto pf = (cut || t2_solve == VET_T2S_STAGE1) ? t2pf2 : t2pf1;
  if (!cln_lson || cln_insteady || pf.extent_int(0) < pmy_pack->nmb_thispack) return;
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = id.is, ie = id.ie, nx1 = id.nx1;
  const int nr = x1rows::Rows(pm), gt = x1rows::Ie(pm) + 1, n = gt + 1;
  auto row = x1rows::Of(pmy_pack);
  auto ar = pmy_pack->pcoord->area.x1f;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto sl = cln_slip;
  auto iw_ = iw;
  const SolveArgs x = MakeArgs();
  const bool crv = sph_geom || cs_geom, hsl = sl.size() > 0;
  const bool un = crv && pm->X1Uneven(), hv = uh.extent_int(0) >= nmb;
  const int sr = Time2FctSlot(0);
  // (the neighbour row's velocity across a MeshBlock face along x1)
  DvceArray5D<Real> vg;
  if (nr > 1 && hv && !cut) {
    vg = ScratchView<DvceArray5D<Real>>("cln_lshv", nmb, 1, u0.extent_int(2),
                                        u0.extent_int(3), u0.extent_int(4));
    auto v = vg;
    par_for("cln_lshv", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      v(m,0,k,j,i) = uh(m,IM1,k,j,i)/uh(m,IDN,k,j,i);
    });
    GhostFill(vg, 0, 1, false, 0, 1);
  }
  std::vector<Real> s;
  repro::ShellSums("cln_ledg", cut ? 1 : 2, n, nmb, id.ks, id.ke, id.js, id.je, is, gt,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int g) {
    const int i = g - nx1*row(m);   // (a MeshBlock's low faces, the mesh's top one)
    if (i < is || i > ie + 1 || (i > ie && g < gt)) return 0.0;
    const Real a = crv ? ar(m,k,j,i) : 1.0/(InvDx(x, 1, m)*InvDx(x, 2, m));
    if (q == 0) {
      const Real phi = a*pf(m,0,k,j,i);
      return cut ? (1.0 - iw_(m,sr,k,j,(phi > 0.0) ? i - 1 : i))*phi : phi;
    }
    if (!hv) return 0.0;
    const int l = (g == is) ? i : i - 1, r = (g == gt) ? i - 1 : i;
    auto v = [&](const int c) {
      return (nr > 1) ? vg(m,0,k,j,c) : uh(m,IM1,k,j,c)/uh(m,IDN,k,j,c);
    };
    const Real gl = (l == r) ? 0.5 : FaceMeanL(x1f, un, m, i);
    const Real vf = gl*v(l) + (1.0 - gl)*v(r) + (hsl ? sl(m,0,k,j,i) : 0.0);
    // (advect_light = gas: E_f is what the flux carried)
    const Real de = (x.alg && l != r) ? AdvectLight(x, 0, m, k, j, i) : 0.0;
    return 4.0*vf*(gl*x.w(m,CLW_X,k,j,l) + (1.0 - gl)*x.w(m,CLW_X,k,j,r))*a/3.0 + de*a;
  }, s, true);
  if (cln_lsh.empty()) cln_lsh.assign(2*n, 0.0);
  for (size_t q = 0; q < s.size(); ++q) cln_lsh[q] += wt*s[q];
}

//! \fn Real RadiationVet::EbndEsrc
//! \brief ebnd_split: (chat/c) sum esrc V over the active cells, all ranks (0 without
//! esrc)

Real RadiationVet::EbndEsrc() {
  if (!esrc_on) return 0.0;
  auto es_ = esrc;
  auto &vol = pmy_pack->pcoord->volume;
  // (GlobalSums: layout- and rank-invariant under layout_invariant)
  const Real l = GlobalSums(pmy_pack, "vet_ebnd_src", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    s0 += es_(m,k,j,i)*vol(m,k,j,i);
  })[0];
  return (chat/c_light)*l;
}

//! \fn void RadiationVet::EbndStart / EbndStage1 / EbndAccept
//! \brief Ebnd: L at the step start (face flux of K1), of the accepted stage-1 solve
//! (K2), and the step's applied energy at acceptance (after the dt_retry check)

void RadiationVet::EbndStart() {
  if (!ebnd_on) return;
  if (ebnd_split) ebnd_s1 = ebnd_s3_ok ? ebnd_s3 : EbndEsrc();
}

void RadiationVet::EbndStage1() {
  if (!ebnd_on) return;
  if (ebnd_split) ebnd_s2 = EbndEsrc();
  if (ebnd_split) ebnd_u2 = (cln_flrun > 0.0) ? cln_flrun/dt_sub : 0.0;
}

void RadiationVet::EbndAccept(Real dt, bool t2step) {
  HrTdAccept();   // the rays' step, once accepted
  if (!ebnd_on) return;
  // the step's applied energy of the slopes l1 (K1), l2 (K2), l3 (K3)
  auto applied = [&](const Real l1, const Real l2, const Real l3) {
    if (t2step) {
      const Real g = kT2G;
      const Real wy = 0.5;   // weight of Y1 in the stage-2 start
      return dt*((wy*t2_a21 + t2_c31)*l1 + (wy*g + t2_c32)*l2 + g*l3);
    }
    return dt*l3;
  };
  // f0x1 is the face momentum; the energy through the physical x1 faces is
  // BoundaryEnergyAcc's
  Real lc[2] = {0.0, 0.0};
  if (!(cln_ldt > 0.0) && global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d: Ebnd without the step's boundary energy "
                "(BoundaryEnergyAcc), its faces take 0\n", pmy_pack->pmesh->ncycle);
  }
  if (cln_ldt > 0.0) {
    auto la = cln_lacc;
    auto &bcs = pmy_pack->pmb->mb_bcs;
    const int is = pmy_pack->pmesh->mb_indcs.is, ie = pmy_pack->pmesh->mb_indcs.ie;
    // (GlobalSums: the physical x1 faces in the end cells, layout- and rank-invariant)
    const auto l2 = GlobalSums(pmy_pack, "vet_ebnd_cln", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                  Real &si, Real &so) {
      for (int s = 0; s < 2; ++s) {
        const BoundaryFlag f = bcs.d_view(m, s ? BoundaryFace::outer_x1 :
                                                 BoundaryFace::inner_x1);
        if (f == BoundaryFlag::block || f == BoundaryFlag::periodic) continue;
        if (i == (s ? ie : is)) (s ? so : si) += la(m,s,k,j);
      }
    });
    lc[0] = l2[0];
    lc[1] = l2[1];
  }
  if (ebnd_split) {
    ebnd_acc_in += lc[0];
    ebnd_acc_out += lc[1];
    const Real s3 = EbndEsrc();
    ebnd_acc_src += applied(ebnd_s1, ebnd_s2, s3);
    const Real u3 = (cln_flrun > 0.0) ? cln_flrun/dt_sub : 0.0;
    ebnd_acc_un += applied(ebnd_u3, ebnd_u2, u3);
    ebnd_u3 = u3;
    ebnd_s3 = s3;
    ebnd_s3_ok = true;
    ebnd_acc = ebnd_acc_in - ebnd_acc_out;
    return;
  }
  ebnd_acc += lc[0] - lc[1];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2Report
//! \brief end-of-run counters of the sdirk2 steps (rank 0)

void RadiationVet::Time2Report() {
  if (global_variable::my_rank != 0) return;
  std::cout << "<rad_vet> time_scheme=" << (t2_beonly ? "sdirk2(be_only)" : "sdirk2")
            << ": stage steps=" << t2_nstep
            << " backward-Euler steps=" << t2_nbe << " stage fallbacks=" << t2_nfall;
  // global sums
  std::cout << " face_fct calls=" << t2_ffct_calls << " skipped(no face flux)="
            << t2_ffct_nop << " K1 flux from U^n=" << t2_ffct_fill << " limited cells="
            << t2_ffct_cells << " max rounds="
            << t2_ffct_rmax << " withheld E x vol=" << t2_ffct_de << " left (Q<=0)="
            << t2_ffct_left << " emptied (E < " << t2_ffct_emin << " E^n) cells="
            << t2_ffct_nemp << " min E/E^n="
            << t2_ffct_qmin << " stage start E raised from the gas=" << t2_spos_n
            << " (gas at its floor=" << t2_spos_un << ")"
            << " (rank 0: rounds=" << zl_rounds << " R exchanges="
            << zl_halos;
  std::cout << ")";
  std::cout << " clean_wb_fct fired=" << cln_wbn << " rounds=" << cln_wbr << " kept="
            << cln_wbk;
  // RotAlignDt calls that shortened dt (NewTimeStep calls, incl. the start-up ones)
  if (vgd_rot_dt > 0.0) {std::cout << " rotate_align shortened dt=" << vgd_rot_nalign;}
  std::cout << std::endl;
  if (t2_abe > 0) {
    std::cout << "<rad_vet> time2_auto_be=" << t2_abe << ": skipped-stage BE steps="
              << t2_abe_n << " stage retries=" << t2_abe_ntry << " (succeeded "
              << t2_abe_nok << ")" << std::endl;
  }
  // the wall-time split (rank 0, fenced; accepted cycles by kind)
  std::cout << "<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps " << t2w_clean
            << " | failed stage attempts " << t2w_fail << " | their BE redo " << t2w_redo
            << " | auto_be steps " << t2w_abe << " | other BE steps " << t2w_be
            << " | discarded dt_retry attempts " << t2w_retry << std::endl;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCartReport
//! \brief counters of the adaptive periodic x1 sweep (rank 0)

void RadiationVet::ScCartReport() {
  if (global_variable::my_rank != 0) return;
  if (vet_x1_nbuild > 0.0) {   // adaptive periodic x1 sweep
    std::cout << "<rad_vet> vet_sc periodic x1 sweep (vet_x1_ptol=" << vet_x1ptol
              << ", cap vet_x1_npass=" << vet_x1npass << "): builds=" << vet_x1_nbuild
              << " passes mean=" << vet_x1_npsum/vet_x1_nbuild << " max=" << vet_x1_npmax
              << " builds that hit the cap=" << vet_x1_ncap << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::ScOosAll
//! \brief vgd_i's out-of-slab accesses (reads of a slot outside a shell's slab, which
//! return the out-of-slab slot) summed over the ranks; every rank calls it

Real RadiationVet::ScOosAll() {
  Real no = 0.0;
  if (vgd_i.oos.extent(0) > 0) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_i.oos);
    no = h(0);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &no, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  return no;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRayReport
//! \brief one cost line at the end of the run (rank 0)

void RadiationVet::VetRayReport() {
  if (global_variable::my_rank != 0 || !vgd_on) return;
  std::cout << "<rad_vet> vet_gd: " << vray_ncall << " builds checked; lateral "
            << "reads clamped to the ghost band (rank 0, all sweeps): " << vray_nclamp
            << std::endl;
  std::cout << "<rad_vet> vet_gd: rank 0 fenced seconds: source " << vgd_tsrc
            << ", sweeps " << vgd_tswp << " (of which per-shell halo+walls "
            << vgd_thalo << ", of which MPI wait " << vgd_tmpi
            << "), tables (rotation) " << vgd_ttab << std::endl;
  std::cout << "<rad_vet> vet_gd halo (rank 0): exchanges " << vgd_nexch
            << ", bytes sent "
            << vgd_nbyte << " (" << ((vgd_nexch > 0.0) ? vgd_nbyte/vgd_nexch : 0.0)
            << " per exchange), post " << vgd_tpost << " s, partners "
            << vgd_prk.size() << "; band-clamped lateral reads (ALL ranks, all "
            << "sweeps) "
            << vgd_nclamp_all << std::endl;
  if (vgd_ipc_state == 1) {
    std::cout << "<rad_vet> vet_gd_halo_ipc (rank 0): largest kept receive "
              << vgd_ipc_kfr << " of its partner's region; pair exchanges over MPI (no "
              << "room yet) " << vgd_ipc_nmpi << std::endl;
  }
  if (vgd_csg || vgd_gbc) {   // cs or sp global band
    std::cout << "<rad_vet> vet_gd " << (vgd_csg ? "cs" : "global")
              << " band (rank 0): " << ((vgd_cscomp || vgd_gbc) ? "compact" : "dense")
              << ", intensity values sent "
              << vgd_csvsent << " of dense " << vgd_csvdense << " ("
              << ((vgd_csvdense > 0.0) ? vgd_csvsent/vgd_csvdense : 0.0)
              << "); list builds " << vgd_csnbuild << " (" << vgd_cstbuild << " s)"
              << std::endl;
  }
  if (vgd_csg && vgd_cscomp) {   // where the list builds go
    std::cout << "<rad_vet> cs list builds (rank 0 s): mask kernel "
              << vgd_cstb_k << ", download+check " << vgd_cstb_d << ", mark exchange "
              << vgd_cstb_m << ", host lists " << vgd_cstb_h << ", upload "
              << vgd_cstb_u << "; mask stride " << vgd_csper << " (padded)"
              << std::endl;
  }
  {
    // ragged band: accesses outside a shell's slab (must be 0; the tests fail on it)
    std::cout << "<rad_vet> vet_gd ragged band (all ranks): out-of-slab accesses "
              << vgd_oos_all << std::endl;
    if (vgd_ring) {
      std::cout << "<rad_vet> vet_gd_band_ring (rank 0): sweeps " << vgd_rg_nk
                << ", dense band saves " << vgd_rg_ndense << ", save store "
                << vgd_rg_store.extent(0)*sizeof(Real)/1.0e9 << " GB" << std::endl;
    }
  }
  if (vgd_hcomp > 0) {
    std::cout << "<rad_vet> (rank 0) vet_gd halo lists "
              << vgd_hl_nmade << " made, " << vgd_hl_bytes/1048576.0 << " MB of "
              << vgd_hl_cap/1048576.0 << " (key " << vgd_hl_mb
              << ", GPU: <= free/2); exchanges by list " << vgd_hl_nuse << ", dense "
              << vgd_hl_ndense << std::endl;
  }
  if (vgd_hx_on) {
    std::cout << "<rad_vet> (rank 0) vet_gd_halo_exact lists made "
              << vgd_hx_nmade << ", fallbacks " << vgd_hx_nfall
              << " (marked reads outside the masks' region " << vgd_hx_nout
              << ")" << std::endl;
  }
  std::cout << "<rad_vet> (rank 0) exact-list batches " << vgd_hxb_ngroup
            << " (group " << vgd_hxb_g << ", " << vgd_hxb_t << " s, list reallocs "
            << vgd_hxb_nrealloc << ")" << std::endl;
}

}  // namespace radvet
