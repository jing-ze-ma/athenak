//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk.cpp
//! \brief rad_vet/ray_trk: the rays as shared straight tracks through a spherical-polar
//! wedge (periodic theta and phi, one GPU, any MeshBlock layout), in place of the sweep.
//!
//! The discrete E row with them (h: the stage's c dt; V, A: the true volumes and areas,
//! which a cell's crossings sample exactly; <> the mean over them; T the lines' source):
//!   V (E - E^n)/h + sum_f A_f g_f E_donor = V [kP a T^4 - kE E]
//! g_f = the lines' face flux F_f over the donor's told light J' (FaceBracket).  The
//! lines' own balance is sum_f A_f F_f = V <chi_l (T - I)> + V q (J^n - J), so with
//!   J' = <I> - <chi_l (T - S_c)>/chi_c
//! (S_c the cell's own source, the row's) E = J' solves the row: a crossing's source that
//! does not average to S_c is no exchange with the gas (of scattered light it was some
//! 1/kP of it), only ratios are told.  T is the cell's own linear S at every depth (its
//! mean is S_c to the crossings' mean place in the cell).  Its small steps at the faces of
//! opaque cells would spoil the lines' face flux there; those faces are the diffusion
//! branch's (their thin share, TRK_C1, is 0) and take only P = J/3 from the lines
//! The tallied moments and face stresses are taken exact for isotropic light: P = P(I -
//! m) + m P_iso, m the mean light of the cell or face (the sampled set's own second
//! moments are 1/3 to a per cent only); energy fluxes need none of it.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_closure.cpp (TraceRays),
//!    rad_vet_closure_td.cpp

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"
#include "rad_vet/closure/rays/sc_trk_geo.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

namespace {
[[noreturn]] void TrkFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_trk: ", msg);
}
template <class V>
void Put(V &d, const char *nm, const std::vector<typename V::non_const_value_type> &h) {
  d = V(std::string(nm), std::max<size_t>(h.size(), 1));
  auto m = Kokkos::create_mirror_view(d);
  for (size_t q = 0; q < h.size(); ++q) {m(q) = h[q];}
  Kokkos::deep_copy(d, m);
}

// the cell in place of (j, k) past a theta end (w0, w1: TrkData::wt) or a phi end
struct TrkCol {int j, k;};
KOKKOS_INLINE_FUNCTION
TrkCol TrkAcross(int j, int k, const int n2, const int n3, const int w0, const int w1) {
  if (j < 0 || j >= n2) {
    const int w = (j < 0) ? w0 : w1;
    if (w == 0) {
      j = (j + n2) % n2;
    } else {
      j = (j < 0) ? 0 : n2 - 1;
      if (w == 2) {k += n3/2;}
    }
  }
  return {j, (k + n3) % n3};
}

// x1 mirrors: a line enters with the light that left the same surface cell towards the
// mirrored direction ((mu, -t) beside its own (mu, t) outwards), here the mean of the
// three nearest exits.  Inner face: the line of the same p, psi + pi, exactly
void TrkMirrors(TrkData &D, const trk::Set &S) {
  if (!D.mir[0] && !D.mir[1]) {return;}
  const int nl = D.nl, n3 = D.n3;
  D.eo = DvceArray2D<TrkReal>("trk_eo", 2*nl, n3);
  D.ei = DvceArray2D<TrkReal>("trk_ei", 2*nl, n3);
  D.mw = DvceArray2D<TrkReal>("trk_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("trk_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("trk_md", 2*nl, 3);
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  std::vector<std::vector<int>> at(2*D.n2);   // the ends in a surface cell's row
  auto seg = [&](const int e) {
    const trk::Line &l = S.ln[e/2];
    return S.sg[(e % 2) ? l.s0 + l.ns - 1 : l.s0];
  };
  for (int e = 0; e < 2*nl; ++e) {
    const bool in = (e % 2 == 0 && S.ln[e/2].core);
    at[(in ? 0 : D.n2) + seg(e).j].push_back(e);
  }
  for (auto &v : at) {
    for (int e : v) {
      const double *u = S.ln[e/2].ue[e % 2];
      int b[3] = {e, e, e};
      double d[3] = {1.0e300, 1.0e300, 1.0e300};
      for (int o : v) {
        const double *w = S.ln[o/2].ue[o % 2];
        double q = SQR(w[0] - u[0]) + SQR(w[1] + u[1]) + SQR(w[2] + u[2]);
        int c = o;
        for (int a = 0; a < 3; ++a) {
          if (q < d[a]) {std::swap(q, d[a]); std::swap(c, b[a]);}
        }
      }
      double sw = 0.0, g[3];
      for (int a = 0; a < 3; ++a) {
        g[a] = (d[a] < 1.0e299) ? S.ln[b[a]/2].wd/(d[a] + 1.0e-14) : 0.0;
        sw += g[a];
      }
      for (int a = 0; a < 3; ++a) {
        mw(e,a) = g[a]/sw;
        ms(e,a) = b[a];
        md(e,a) = ((seg(e).dk - seg(b[a]).dk) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

// the mirrors' entering light from the last pass's exits; its largest change
Real TrkTurn(TrkData &D, const bool first) {
  auto eo = D.eo, ei = D.ei, mw = D.mw;
  auto ms = D.ms, md = D.md;
  const int n3 = D.n3;
  Real dm = 0.0, vm = 0.0;
  Kokkos::parallel_reduce("trk_turn", Kokkos::RangePolicy<DevExeSpace>(0, 2*D.nl*n3),
  KOKKOS_LAMBDA(const int t, Real &d, Real &v) {
    const int e = t/n3, a = t % n3;
    TrkReal x = 0.0;
    for (int b = 0; b < 3; ++b) {x += mw(e,b)*eo(ms(e,b),(a + md(e,b)) % n3);}
    d = fmax(d, first ? fabs(x) : fabs(x - ei(e,a)));
    v = fmax(v, fabs(x));
    ei(e,a) = x;
  }, Kokkos::Max<Real>(dm), Kokkos::Max<Real>(vm));
  return (vm > 0.0) ? dm/vm : 0.0;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkSetup
//! \brief the lines of the global mesh and their tables

void RadiationVet::TrkSetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  if (!pm->use_spherical_polar || !pm->three_d || pm->use_grid_stretch_theta || pm->layered) {
    TrkFatal("a 3-D spherical-polar wedge with uniform theta only");
  }
  if (global_variable::nranks > 1) {TrkFatal("one GPU only");}
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {TrkFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  int wt[2];
  for (int e = 0; e < 2; ++e) {
    const auto f = pm->mesh_bcs[e ? BoundaryFace::outer_x2 : BoundaryFace::inner_x2];
    wt[e] = (f == BoundaryFlag::periodic) ? 0 : ((f == BoundaryFlag::reflect) ? 1 :
            ((f == BoundaryFlag::polar) ? 2 : -1));
    if (wt[e] < 0) {TrkFatal("periodic, reflecting or polar x2 only");}
    if (wt[e] == 2 && (pm->mesh_indcs.nx3 % 2 != 0 ||
        fabs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) > 1.0e-9)) {
      TrkFatal("a pole: an even number of cells over 2 pi in x3 only");
    }
  }
  if (ibm_n > 0) {TrkFatal("no beam at the x1 faces");}
  trk = std::make_shared<TrkData>();
  TrkData &D = *trk;
  auto &mi = pm->mesh_indcs;
  D.n1 = mi.nx1; D.n2 = mi.nx2; D.n3 = mi.nx3;
  D.wt[0] = wt[0]; D.wt[1] = wt[1];
  D.rf.assign(D.n1 + 1, 0.0);
  D.tf.assign(D.n2 + 1, 0.0);
  D.org = DvceArray2D<int>("trk_org", nmb, 3);
  auto oh = Kokkos::create_mirror_view(D.org);
  auto xf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx1f);
  auto &ms = pm->mesh_size;
  for (int m = 0; m < nmb; ++m) {
    auto &l = pm->lloc_eachmb[pmy_pack->gids + m];
    oh(m,0) = l.lx1*id.nx1;
    oh(m,1) = l.lx2*id.nx2;
    oh(m,2) = l.lx3*id.nx3;
    for (int i = 0; i <= id.nx1; ++i) {D.rf[oh(m,0) + i] = xf(m, id.is + i);}
  }
  Kokkos::deep_copy(D.org, oh);
  trk::Mesh M;
  M.n1 = D.n1; M.n2 = D.n2; M.n3 = D.n3;
  M.ta = ms.x2min;
  M.dt = (ms.x2max - ms.x2min)/D.n2;
  M.dp = (ms.x3max - ms.x3min)/D.n3;
  M.rf = D.rf;
  for (int j = 0; j <= D.n2; ++j) {
    D.tf[j] = ms.x2min + j*M.dt;
    M.cf.push_back(cos(D.tf[j]));
  }
  M.tf = D.tf;
  M.wt[0] = wt[0]; M.wt[1] = wt[1];
  const int nth = std::min(std::max(1u, std::thread::hardware_concurrency()), 16u);
  const trk::Set S = trk::Build(M, 4, 0.0, trk_set[0], trk_set[1], trk_set[2], 1, nth,
                              trk_set[3], trk_set[4]);
  const int n2 = D.n2, n3 = D.n3;
  const size_t ns = S.sg.size();
  D.ns = ns; D.nl = S.ln.size(); D.nc = D.n1*n2; D.w = S.ln[0].wd;
  const int nl = D.nl, nc = D.nc;
  if (ns*2 > 0xffffffffull) {TrkFatal("too many segments");}
  auto cid = [&](const trk::Seg &g) {return g.i*n2 + g.j;};
  std::vector<double> sw(ns), vs(nc, 0.0), vt(nc);
  for (auto &l : S.ln) {
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      sw[s] = l.wd;
      vs[cid(S.sg[s])] += 2.0*l.wd*S.wl[s];
    }
  }
  std::vector<TrkReal> vr(nc), hr(D.n1);
  std::vector<Real> a1((D.n1 + 1)*n2), a2(D.n1*(n2 + 1)), a3(D.n1*n2);
  double r0 = 1.0e300, r1 = 0.0;
  for (int i = 0; i <= D.n1; ++i) {
    for (int j = 0; j < n2; ++j) {
      a1[i*n2 + j] = SQR(D.rf[i])*(M.cf[j] - M.cf[j+1])*M.dp;
    }
  }
  for (int i = 0; i < D.n1; ++i) {
    const double ra = D.rf[i], rb = D.rf[i+1], h = 0.5*(rb - ra)*(rb + ra);
    hr[i] = rb - ra;
    for (int j = 0; j <= n2; ++j) {a2[i*(n2 + 1) + j] = h*sin(D.tf[j])*M.dp;}
    for (int j = 0; j < n2; ++j) {
      const int c = i*n2 + j;
      a3[c] = h*M.dt;
      vt[c] = 4.0*M_PI*(M.cf[j] - M.cf[j+1])*M.dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
      if (!(vs[c] > 0.0)) {TrkFatal("a cell without a line: a finer set (ray_trk_n)");}
      vr[c] = 1.0;   // (the crossings' lengths are scaled to the true volume, below)
      r0 = std::min(r0, vs[c]/vt[c]);
      r1 = std::max(r1, vs[c]/vt[c]);
    }
  }
  Put(D.vr, "trk_vr", vr); Put(D.hr, "trk_hr", hr);
  Put(D.a1, "trk_a1", a1); Put(D.a2, "trk_a2", a2); Put(D.a3, "trk_a3", a3);
  // batches: the light store of one within ray_trk_store GB
  D.bl = {0};
  D.bs = {0};
  size_t mxs = 0;
  for (int l = 1; l < nl; ++l) {
    const size_t e = S.ln[l].s0 + S.ln[l].ns;
    if ((e - D.bs.back())*2.0*n3*sizeof(TrkLight) > trk_store*1.0e9) {
      D.bl.push_back(l);
      D.bs.push_back(S.ln[l].s0);
    }
  }
  D.bl.push_back(nl);
  D.bs.push_back(ns);
  D.nb = D.bl.size() - 1;
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  TrkMirrors(D, S);
  for (int b = 0; b < D.nb; ++b) {mxs = std::max(mxs, D.bs[b+1] - D.bs[b]);}
  std::vector<int> sb(ns);
  for (int b = 0; b < D.nb; ++b) {
    for (size_t s = D.bs[b]; s < D.bs[b+1]; ++s) {sb[s] = b;}
  }
  std::vector<TrkSeg> sg(ns);
  std::vector<TrkEnt> en(2*ns);
  std::vector<unsigned> off(6*static_cast<size_t>(nc)*D.nb + 1, 0);
  for (size_t s = 0; s < ns; ++s) {
    const trk::Seg &g = S.sg[s];
    const size_t c = cid(g) + static_cast<size_t>(nc)*sb[s];
    ++off[6*c + g.xf + 1];
    ++off[6*c + g.xb + 1];
    TrkSeg &o = sg[s];
    // (one scale per cell, so that its crossings sample its true volume)
    o.c = cid(g); o.dk = g.dk; o.len = S.wl[s]*(vt[cid(g)]/vs[cid(g)]);
    for (int a = 0; a < 3; ++a) {o.n[a] = g.n[a];}
    for (int a = 0; a < 6; ++a) {o.xi[a] = g.xi[a];}
  }
  for (size_t q = 1; q < off.size(); ++q) {off[q] += off[q-1];}
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    for (size_t s = 0; s < ns; ++s) {
      const trk::Seg &g = S.sg[s];
      const int c = cid(g);
      for (int d = 0; d < 2; ++d) {
        TrkEnt &e = en[at[6*(c + static_cast<size_t>(nc)*sb[s]) + (d ? g.xb : g.xf)]++];
        e.id = 2*(s - D.bs[sb[s]]) + d;
        e.dk = g.dk;
        e.wl = sw[s]*S.wl[s]/vs[c];
        e.wq = sw[s]/D.w;
        for (int a = 0; a < 3; ++a) {
          e.n[a] = d ? -g.n[a] : g.n[a];
          e.f[a] = d ? -g.fe[a] : g.fx[a];
        }
      }
    }
  }
  std::vector<int> s0(nl + 1), c0(nl), k0(nl), bdk;
  std::vector<char> core(nl);
  std::vector<unsigned> bo(n2 + 1, 0), bent;
  std::vector<TrkReal> bwq;
  std::vector<std::vector<int>> bj(n2);
  for (int l = 0; l < nl; ++l) {
    s0[l] = S.ln[l].s0; core[l] = S.ln[l].core; c0[l] = S.ln[l].j0; k0[l] = S.ln[l].k0;
    if (core[l]) {bj[c0[l]].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < n2; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
      bdk.push_back(k0[l]);
      bwq.push_back(S.ln[l].wd/D.w);
    }
    bo[j+1] = bent.size();
  }
  D.bf = DvceArray2D<TrkReal>("trk_bf", std::max<size_t>(bent.size(), 1), 3);
  auto bfh = Kokkos::create_mirror_view(D.bf);
  for (size_t e = 0; e < bent.size(); ++e) {
    for (int a = 0; a < 3; ++a) {bfh(e,a) = S.sg[s0[bent[e]]].fe[a];}
  }
  Kokkos::deep_copy(D.bf, bfh);
  Put(D.sg, "trk_sg", sg); Put(D.en, "trk_en", en); Put(D.off, "trk_off", off);
  Put(D.s0, "trk_s0", s0); Put(D.c0, "trk_c0", c0); Put(D.k0, "trk_k0", k0);
  D.lo = DvceArray1D<int>("trk_lo", nl);
  D.hi = DvceArray1D<int>("trk_hi", nl);
  Put(D.core, "trk_core", core); Put(D.boff, "trk_boff", bo);
  Put(D.bent, "trk_bent", bent); Put(D.bdk, "trk_bdk", bdk); Put(D.bwq, "trk_bwq", bwq);
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.cs = DvceArray1D<TrkCell>("trk_cs", nt);
  D.gd = DvceArray1D<TrkVec>("trk_gd", nt);
  D.be = DvceArray1D<TrkVec>("trk_be", nt);
  D.q = DvceArray1D<TrkLight>(Kokkos::view_alloc("trk_q", Kokkos::WithoutInitializing),
                              2*mxs*n3);
  D.b0 = DvceArray1D<TrkCell>("trk_b0", static_cast<size_t>(nl)*n3);
  D.u = DvceArray2D<Real>("trk_u", TRK_N, nt);
  D.bu = DvceArray2D<Real>("trk_bu", 5, n2*n3);
  RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
  RV_REALLOC(fvc_xn, nmb, id.nx3, id.nx2, id.nx1);
  std::printf("<rad_vet> ray_trk: set %d %d %d, %d lines, %zu segments x %d lanes, %d "
              "batches (%.2f GB light), sampled/true volume %.4f .. %.4f\n", trk_set[0],
              trk_set[1], trk_set[2], nl, ns, n3, D.nb,
              2.0*mxs*n3*sizeof(TrkLight)/1.0e9, r0, r1);
  // the tallies of I = 1
  Kokkos::deep_copy(D.q, TrkLight{1.0, 0.0, 0.0, 1.0});
  Kokkos::deep_copy(D.b0, TrkCell{0.0, 1.0});
  for (int b = 0; b < D.nb; ++b) {TrkBook(b, 0.0);}
  D.iso = DvceArray2D<Real>("trk_iso", TRK_N, nc);
  D.biso = DvceArray2D<Real>("trk_biso", 5, n2);
  auto u = D.u, iso = D.iso, bu = D.bu, bis = D.biso;
  par_for("trk_iso", DevExeSpace(), 0, nc - 1, 0, TRK_N - 1,
  KOKKOS_LAMBDA(const int c, const int v) {iso(v,c) = u(v,static_cast<size_t>(c)*n3);});
  par_for("trk_isob", DevExeSpace(), 0, n2 - 1, 0, 4,
  KOKKOS_LAMBDA(const int j, const int v) {bis(v,j) = bu(v,j*n3);});
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Set with the
//! rays' tables: a restart's first rows read it before the first ray build

void RadiationVet::TrkHin() {
  if (trk == nullptr) {TrkSetup();}
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks, n1 = D.n1, n2 = D.n2;
  auto org = D.org;
  auto iso = D.iso, bis = D.biso;
  auto a1 = D.a1;
  const Real w4 = D.w/(4.0*M_PI);
  auto hin = vgd_hin;
  par_for("trk_hin", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int gj = org(m,1) + j;
    for (int s = 0; s < 8; ++s) {hin(m,ks+k,js+j,s) = 0.0;}
    hin(m,ks+k,js+j,0) = w4*bis(1,gj)/a1(gj);
    hin(m,ks+k,js+j,4) = w4*iso(TRK_F+6,(n1 - 1)*n2 + gj)/a1(n1*n2 + gj);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, and S's slopes

void RadiationVet::TrkLoad() {
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = D.n1, n2 = D.n2, n3 = D.n3;
  auto cs = D.cs;
  auto be = D.be, gd = D.gd;
  auto hr = D.hr;
  auto org = D.org;
  auto v = vray_cs;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  const bool dop = ScDop();
  par_for("trk_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int64_t t = static_cast<int64_t>((org(m,0) + i - id.is)*n2 + org(m,1) + j -
                                           id.js)*n3 + org(m,2) + k - id.ks;
    cs(t).chi = exp(v(m,0,k,j,i));
    cs(t).s = exp(v(m,1,k,j,i));
    if (dop) {
      const Real bx = v(m,2,k,j,i), by = v(m,3,k,j,i), bz = v(m,4,k,j,i);
      const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
      const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
      be(t).a = st*(cp*bx + sp*by) + ct*bz;
      be(t).b = ct*(cp*bx + sp*by) - st*bz;
      be(t).c = cp*by - sp*bx;
      be(t).d = 1.0/sqrt(1.0 - (bx*bx + by*by + bz*bz));
    }
  });
  // S's change over half a cell along r, theta, phi: the two one-sided slopes per optical
  // depth, each weighted by its neighbour's optical depth (exact for S linear in optical
  // depth; an opaque body beside a vacuum keeps its own S)
  // Neighbours together thinner than the cell do not resolve its slope: they count over the
  // cell's own depth.  S >= 0 at every place of the cell if the three changes add up to <=
  // S: the slope is scaled to that where it exceeds it, elsewhere it stays the linear one
  const int w0 = D.wt[0], w1 = D.wt[1];
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const int i = t/(n2*n3), j = (t/n3) % n2, k = t % n3;
    auto at = [&](const int ii, const int jj, const int kk) {
      const TrkCol q = TrkAcross(jj, kk, n2, n3, w0, w1);
      return (ii*n2 + q.j)*n3 + q.k;
    };
    const TrkCell c = cs(t), z = {0.0, c.s};
    auto sl = [&](const TrkCell l, const TrkReal hl, const TrkReal h, const TrkCell u,
                  const TrkReal hu) {
      const TrkReal tl = l.chi*hl, tc = c.chi*h, tu = u.chi*hu;
      return tc*(tl*((c.s - l.s)/(tl + tc)) + tu*((u.s - c.s)/(tu + tc)))/
             Kokkos::fmax(tl + tu, tc);
    };
    TrkVec g;
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    g.a = sl(i > 0 ? cs(at(im,j,k)) : z, hr(im), hr(i),
             i < n1 - 1 ? cs(at(ip,j,k)) : z, hr(ip));
    g.b = sl(cs(at(i,j-1,k)), 1.0, 1.0, cs(at(i,j+1,k)), 1.0);
    g.c = sl(cs(at(i,j,k-1)), 1.0, 1.0, cs(at(i,j,k+1)), 1.0);
    g.d = 0.0;
    const TrkReal f = TrkReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a) + Kokkos::fabs(g.b) +
                                             Kokkos::fabs(g.c) + TrkReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    gd(t) = g;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkCut
//! \brief the lines' parts below the ray cut

void TrkCut(TrkData &D, const int ic) {
  if (ic == D.ic) {return;}
  D.ic = ic;
  auto s0 = D.s0, lo = D.lo, hi = D.hi;
  auto sg = D.sg;
  const int cc = ic*D.n2;
  // (r has one minimum along a line: its segments below a shell are one run)
  Kokkos::parallel_for("trk_cut", Kokkos::RangePolicy<DevExeSpace>(0, D.nl),
  KOKKOS_LAMBDA(const int l) {
    int a = 0, b = 0;
    for (int s = s0(l); s < s0(l+1); ++s) {
      if (sg(s).c < cc) {
        if (b == 0) {a = s;}
        b = s + 1;
      }
    }
    lo(l) = a;
    hi(l) = b;
  });
}

// 1 - (1 - e^-d)/d and that over d
KOKKOS_INLINE_FUNCTION
void TrkGH(const TrkReal d, const TrkReal e, TrkReal &g, TrkReal &h) {
  if (d < TrkReal(0.1)) {
    h = TrkReal(1.0/5040) - d*(TrkReal(1.0/40320) - d*TrkReal(1.0/362880));
    h = TrkReal(1.0/120) - d*(TrkReal(1.0/720) - d*h);
    h = TrkReal(0.5) - d*(TrkReal(1.0/6) - d*(TrkReal(1.0/24) - d*h));
    g = d*h;
  } else {
    const TrkReal di = 1/d;
    g = 1 - e*di;
    h = g*di;
  }
}

// a crossing of depth d, source y S (S linear, Sa to Sb), entered with I - Sa = D: the
// exit's I - Sb and the mean I - (Sa + Sb)/2
KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean) {
  const TrkReal e = -Kokkos::expm1(-d);
  TrkReal g, h;
  TrkGH(d, e, g, h);
  const TrkReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), p = 1 - g;
  out = zb + (D - za)*(1 - e) - dT*p;
  mean = TrkReal(0.5)*(za + zb) + (D - za)*p - dT*h;
}

// the same with the time term, ql = its depth, Io the stored mean (ray_trk_old = 1;
// TrkWalk)
KOKKOS_INLINE_FUNCTION
void TrkCrossOld(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkReal o0, m0, o1, m1, g, h;
  TrkCross(d, y, Sa, Sb, D, o0, m0);
  const TrkReal d1 = d + ql, w = ql/d1, e = -Kokkos::expm1(-d1);
  TrkCross(d1, y*d/d1, Sa, Sb, D, o1, m1);
  TrkGH(d1, e, g, h);
  const TrkReal M = TrkReal(0.5)*(Sa + Sb) + m0;
  const TrkReal in = 1/(Kokkos::fabs(Io) + Kokkos::fabs(M) + TrkReal(1e-35));
  const TrkReal u = Io*in, v = M*in, df = (Io - M)*in, k = 1/(u*u + v*v + TrkReal(1e-30));
  const TrkReal a1 = df*(u + v)*k, bt = Io*df*df*k;
  out = o0 + a1*(o0 - o1) + bt*w*e;
  mean = m0 + a1*(m0 - m1) + bt*w*g;
}

// the same with the time term q (Io - <I>), ql = its depth, Io the stored mean (ray_trk_old = 3).
// M, o: the static mean and exit light for what enters now.  A change that enters slowly
// reaches the exit after the whole crossing, the mean after half of it: the exit's change is
// P times the mean's, P = p/h (p = (1 - e^-d)/d, h = (1 - p)/d): 2 in a vacuum, 1 where
// thick.  With x = mean/M (rho = o/M):
//   filling (Io < M): exit = o ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing;
//   emptying: exit = o + P rho (mean - M);  one value and slope at x = 1.
// The crossing's balance, (d + ql) mean + exit = d M + o + ql Io, gives x.  Settled: x = 1,
// the static light for any dt; the closure holds no dt (the order in time is the steps').
// Io < 0 (sdirk2's second stage where light fell): the filling's line without its square.
// Sharper fronts than form 1 and the box of a constant exit ratio (kernel: trk_ver frontx,
// stab).  Io >= 0 as TrkWalk hands it over
KOKKOS_INLINE_FUNCTION
void TrkCrossFill(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkCross(d, y, Sa, Sb, D, out, mean);
  TrkReal g, h;
  TrkGH(d, -Kokkos::expm1(-d), g, h);
  const TrkReal Sm = TrkReal(0.5)*(Sa + Sb), M = Sm + mean, o = Sb + out, P = (1 - g)/h;
  const bool lit = M > TrkReal(1.0e-10)*Kokkos::fabs(Io) + TrkReal(1.0e-35) && o > 0;
  const TrkReal rho = lit ? o/M : TrkReal(1.0), b = d + ql + P*rho;
  if (!lit || Io >= M) {
    const TrkReal de = ql*(Io - M)/b;
    mean += de;
    out += P*rho*de;
    return;
  }
  const TrkReal c = ql*(M - Io)/M, a = rho*(P - 1);   // (z = 1 - x)
  const TrkReal z = 2*c/(b + Kokkos::sqrt(Kokkos::fmax(b*b - 4*a*c, TrkReal(0.0))));
  if (z < TrkReal(0.5)) {
    mean -= M*z;
    out -= o*z*(P - (P - 1)*z);
    return;
  }
  const TrkReal B = d + ql + rho*(2 - P), C = d + rho + ql*Io/M;
  const TrkReal x = (C > 0) ? 2*C/(B + Kokkos::sqrt(B*B + 4*a*C)) : C/B;
  mean = M*x - Sm;
  out = o*x*((2 - P) + ((C > 0) ? (P - 1)*x : TrkReal(0.0))) - Sb;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkWalk
//! \brief the lines of batch ib, both ways: the light of every crossing into the store and
//! its mean into trk_cur (the time term's next old light)

//! Old light: q, Io of the step's second-order formula, V of I^n and I^{n-1} (or of the
//! stages), mixed with backward Euler's, I^n, crossing by crossing: V < 0 where the light
//! falls more than 4 x in a step.  With r = q_be/q_2, th = min(1, V/(r I^n)) >= 0:
//! q = q_2 (r + (1 - r) th), q Io = q_2 ((1 - th) r I^n + th V) >= 0; th = 1 (second order)
//! while the light keeps half of itself.  A line's time term shapes the closure alone (the
//! row has its own), so its energy balance does not see th.  D.nneg[2] counts th < 1.
//! The time term of a crossing: TrkCrossFill, or (ray_trk_old = 1, first order in time)
//! TrkCrossOld: Io(s) = al Is(s) + bt with the stored mean Io, Is the static light of the crossing for what enters it now, M its
//! mean.  al = 2 r^2/(1 + r^2), r = Io/M: al, bt >= 0 for Io >= 0, and Io = M gives I =
//! Is: the settled light does not depend on dt.  (Io put back flat decays as
//! exp(-(chi + q) s), a settled state of its own for every dt.)  I = Is + (al - 1)(Is - Ia)
//! + bt W, Ia the light of depth d + ql without old light, W the answer to a unit Io

template <bool DOP, bool TD>
void RadiationVet::TrkWalk(const int ib, const bool first) {
  TrkData &D = *trk;
  const int n3 = D.n3;
  const size_t sb = D.bs[ib];
  auto sg = D.sg;
  auto s0 = D.s0, c0 = D.c0, k0 = D.k0;
  auto core = D.core;
  auto cs = D.cs;
  auto gd = D.gd, be = D.be;
  auto q = D.q;
  auto b0 = D.b0;
  const int form = trk_old;
  const bool keep = D.wr;
  auto in0 = trk_s2 ? vgd_tdp : vgd_tds;   // (I^n beside x, TrkTdVec)
  const bool mix = trk_s2;
  const TrkReal v0 = trk_b[0], v1 = trk_b[1];
  const bool m0 = D.mir[0], m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei;
  const TrkReal rb = trk_s2 ? 1.0/(c_light*pmy_pack->pmesh->dt*vgd_tdq) : 1.0;
  auto vr = D.vr;
  auto old = vgd_tds;
  auto cur = trk_cur;
  // (q < 0: the moments of I^n itself, the limit q -> infinity)
  const TrkReal tq = (vgd_tdq < 0.0) ? 1.0e30 : vgd_tdq;
  const TrkReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  auto lo = D.lo, hi = D.hi;
  const TrkReal bot = VetBathLo();
  Real n0 = 0.0, nx = 0.0, nb = 0.0, nn = 0.0;
  Kokkos::parallel_reduce("trk_walk", Kokkos::RangePolicy<DevExeSpace>(D.bl[ib]*n3,
                          D.bl[ib+1]*n3),
  KOKKOS_LAMBDA(const int t, Real &ng, Real &ns, Real &nt, Real &nv) {
    (void) v0; (void) v1; (void) in0; (void) rb; (void) mix; (void) form; (void) keep; (void) cur; (void) ei;
    (void) be; (void) old; (void) tq; (void) vr;   // (captured outside the constexpr branches)
    const int l = t/n3, a = t % n3;
    const int64_t sa = s0(l), se = s0(l+1);
    // a crossing: optical depth d, its time term's ql and old light, T = xa Sx; Sx at its
    // two ends from the
    // cell's S and slopes
    struct Cr {TrkReal d, ql, xa, io, chi, sc, sin, sout, be1, neg;};
    auto get = [&](const int64_t s, const int dir) {
      const TrkSeg g = sg(s);
      int k = a + g.dk;
      if (k >= n3) {k -= n3;}
      const int64_t c = static_cast<int64_t>(g.c)*n3 + k;
      const TrkCell x = cs(c);
      const TrkVec G = gd(c);
      Cr o;
      o.chi = x.chi; o.sc = x.s;
      TrkReal cl = x.chi;
      o.xa = 1.0;
      if constexpr (DOP) {
        const TrkVec b = be(c);
        const TrkReal sn = dir ? -1.0 : 1.0;
        const TrkReal gm = b.d*(1 - sn*(g.n[0]*b.a + g.n[1]*b.b + g.n[2]*b.c));
        const TrkReal i2 = 1/(gm*gm);
        cl *= gm;
        o.xa = i2*i2;
      }
      o.ql = o.io = o.be1 = o.neg = 0.0;
      if constexpr (TD) {
        o.ql = tq/vr(g.c)*g.len;
        o.io = static_cast<TrkReal>(static_cast<Real>(old(0,0,0,2*s + dir,a)));
        if (mix) {
          const TrkReal in = static_cast<TrkReal>(static_cast<Real>(
                             in0(0,0,0,2*s + dir,a)));
          const TrkReal i0 = rb*in;
          o.io = v0*o.io + v1*in;
          if (o.io < 0) {o.neg = 1.0;}
          if (o.io < i0) {
            const TrkReal th = (o.io > 0) ? o.io/i0 : TrkReal(0.0);
            const TrkReal qf = rb + (1 - rb)*th;
            o.io = ((1 - th)*i0 + th*o.io)/qf;
            o.ql *= qf;
            o.be1 = 1.0;
          }
        }
      }
      o.d = cl*g.len;
      const int e = dir ? 3 : 0, f = 3 - e;
      o.sin = x.s + (g.xi[e]*G.a + g.xi[e+1]*G.b + g.xi[e+2]*G.c);
      o.sout = x.s + (g.xi[f]*G.a + g.xi[f+1]*G.b + g.xi[f+2]*G.c);
      return o;
    };
    const int64_t blo = lo(l), bhi = hi(l);   // (below the ray cut)
    for (int dir = 0; dir < 2; ++dir) {
      const int st = dir ? -1 : 1;
      const int64_t e0 = dir ? se - 1 : sa, e1 = dir ? sa - 1 : se;
      const int64_t up = dir ? blo - 1 : bhi;   // (the first segment past the cut)
      const bool cut = (dir == 0) && core(l);   // (it starts at the mesh's inner face)
      // fresh: the line comes up through the cut; dif: it starts with the diffusion
      // intensity S - n.grad S/chi of its first cell (its S and old light)
      bool fresh = (e0 >= blo && e0 < bhi), dif = fresh || (cut && !emi && !m0);
      int64_t s = fresh ? up : e0;
      if (s == e1) {continue;}
      Cr c = get(s, dir);
      TrkReal Sa = c.sin, Dp = 0.0;
      auto cross = [&](const Cr &x, const Cr &y) {
        return (x.chi*x.sout + y.chi*y.sin)/(x.chi + y.chi);
      };
      if (fresh) {
        Sa = cross(get(s - st, dir), c);
      } else {
        // (at a mirror: the light that came out; before the first pass the source)
        Dp = (cut ? m0 : m1) ? (mf ? TrkReal(0.0) : ei(2*l + dir,a) - Sa) :
                               (cut ? bot : top) - Sa;
      }
      while (true) {
        const int64_t s1 = s + st;
        const bool nxt = (s1 != e1);
        Cr n;
        if (nxt) {n = get(s1, dir);}
        const TrkReal Sb = nxt ? cross(c, n) : c.sout;
        if (dif) {
          Dp = (c.xa - 1)*Sa - c.xa*(Sb - Sa)/c.d;
          if constexpr (TD) {   // (and its lag behind a changing source)
            Dp += c.ql/(c.d + c.ql)*(c.io - (Sa + Dp + TrkReal(0.5)*c.xa*(Sb - Sa)));
          }
          dif = false;
          if (fresh) {   // (the light through the cut face: the exit of the cell below)
            TrkLight o = {Sa + Dp, Dp, 0.0, Sa};
            q((2*(s - st - sb) + dir)*n3 + a) = o;
          }
        }
        if (cut && s == e0) {b0(t).chi = Dp; b0(t).s = Sa;}
        nt += c.be1;
        nv += c.neg;
        // the source: the cell's own linear S at every depth (Sa, Sb, one value on both
        // sides of a crossing, are only the reference the stored exits are taken from)
        const TrkReal Ta = c.sin, Tb = c.sout;
        const TrkReal Sm = TrkReal(0.5)*(Ta + Tb);
        TrkReal dn, dm;   // (the exit's I - Sb, <I> - <Sx>)
        if constexpr (TD) {
          if (form == 1) {
            TrkCrossOld(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
          } else {
            TrkCrossFill(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
          }
        } else {
          TrkCross(c.d, c.xa, Ta, Tb, Dp + (Sa - Ta), dn, dm);
        }
        TrkLight o;
        o.i = Sm + dm;
        Dp = dn + (Tb - Sb);
        o.d = Dp;
        o.s = Sb;
        o.x = Sm - c.sc;
        if (o.i < 0) {ng += 1.0;}
        if (Sb < 0) {ns += 1.0;}
        if (keep) {
          cur(0,0,0,2*s + dir,a) = static_cast<Real>(o.i);
        }
        q((2*(s - sb) + dir)*n3 + a) = o;
        if (!nxt) {
          if (m0 || m1) {eo(2*l + 1 - dir,a) = Sb + Dp;}
          break;
        }
        if (s1 >= blo && s1 < bhi) {   // (it leaves the rays; past the cut it is new)
          if (up == e1) {break;}
          s = up;
          c = get(s, dir);
          Sa = cross(get(s - st, dir), c);
          fresh = dif = true;
          continue;
        }
        fresh = false;
        Sa = Sb;
        c = n;
        s = s1;
      }
    }
  }, Kokkos::Sum<Real>(n0), Kokkos::Sum<Real>(nx), Kokkos::Sum<Real>(nb),
     Kokkos::Sum<Real>(nn));
  D.nneg[0] += n0;
  D.nneg[2] += nb;
  D.nneg[3] += nn;
  D.nneg[1] += nx;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBook
//! \brief every cell's own crossings of batch ib in a fixed order (no atomics); top: the
//! light entering through the outer face (its exits hold the net light)

void RadiationVet::TrkBook(const int ib, const Real top) {
  TrkData &D = *trk;
  const int n1 = D.n1, n2 = D.n2, n3 = D.n3, nc = D.nc;
  auto en = D.en;
  auto off = D.off;
  auto q = D.q;
  auto u = D.u;
  auto cs = D.cs;
  auto be = D.be;
  auto vr = D.vr;
  const bool dop = D.iso.is_allocated() && ScDop(), add = ib > 0;
  const size_t ob = 6*static_cast<size_t>(nc)*ib;
  const TrkReal tp = top;
  const int ic = D.ic;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<DevExeSpace>(0, nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;
    const bool out = (c/n2 == n1 - 1);
    // (below the ray cut: only the light the cell under it sends up)
    const bool blw = (c/n2 < ic);
    if (c/n2 < ic - 1) {return;}
    const TrkCell x = cs(t);
    TrkVec b = {0.0, 0.0, 0.0, 1.0};
    if (dop) {b = be(t);}
    Real m[TRK_F] = {0.0};
    unsigned e = off(ob + 6*c);
    for (int f = 0; f < 6; ++f) {
      Real F[5] = {0.0};
      const unsigned e1 = off(ob + 6*c + f + 1);
      if (blw && f != 1) {
        e = e1;
        continue;
      }
      for (; e < e1; ++e) {
        const TrkEnt E = en(e);
        int a = k - E.dk;
        if (a < 0) {a += n3;}
        const TrkLight v = q(static_cast<size_t>(E.id)*n3 + a);
        const Real wi = E.wl*v.i;
        m[TRK_J] += wi;
        for (int r = 0; r < 3; ++r) {
          const Real wn = wi*E.n[r];
          m[TRK_K+r] += wn*E.n[r];
          const bool up = E.n[r] > 0;
          m[(up ? TRK_HP : TRK_HM) + r] += wn;
          for (int s = 0; s < 3 && up; ++s) {m[TRK_KP+3*r+s] += wn*E.n[s];}
          if (r == 0 && !up) {
            for (int s = 0; s < 3; ++s) {m[TRK_KM+s] += wn*E.n[s];}
          }
        }
        m[TRK_K+3] += wi*E.n[0]*E.n[1];
        m[TRK_K+4] += wi*E.n[0]*E.n[2];
        m[TRK_K+5] += wi*E.n[1]*E.n[2];
        const Real g = b.d*(1.0 - (E.n[0]*b.a + E.n[1]*b.b + E.n[2]*b.c));
        // (C1: the light against the source of its own crossing: what a cell's S changes
        // across it is no distance from thermal light, an opaque cell on a steep S is thick)
        m[TRK_C1] += E.wl*fabs(v.i - (static_cast<Real>(v.x) + x.s)/SQR(SQR(g)));
        // (X: r chi_l (S_l - I) less the cell's own chi_l (S_c,l - I))
        const Real cl = x.chi*g, i4 = 1.0/SQR(SQR(g)), rr = vr(c);
        m[TRK_X] += E.wl*cl*(i4*v.x + (rr - 1.0)*(i4*(static_cast<Real>(v.x) + x.s) - v.i));
        F[0] += E.wq*((out && f == 1) ? v.d + (v.s - tp) : v.d);
        const Real w = E.wq*(static_cast<Real>(v.d) + v.s);
        F[1] += w;
        for (int r = 0; r < 3; ++r) {F[2+r] += w*E.f[r];}
      }
      for (int r = 0; r < 5; ++r) {
        u(TRK_F+5*f+r,t) = (add ? u(TRK_F+5*f+r,t) : 0.0) + F[r];
      }
    }
    for (int r = 0; r < TRK_F; ++r) {u(r,t) = (add ? u(r,t) : 0.0) + m[r];}
  });
  if (ib + 1 < D.nb || ic > 0) {return;}
  auto bo = D.boff, bent = D.bent;
  auto bdk = D.bdk;
  auto bwq = D.bwq;
  auto bf = D.bf;
  auto b0 = D.b0;
  auto bu = D.bu;
  Kokkos::parallel_for("trk_bookcut", Kokkos::RangePolicy<DevExeSpace>(0, n2*n3),
  KOKKOS_LAMBDA(const int t) {
    const int j = t/n3, k = t % n3;
    Real F[5] = {0.0};
    for (unsigned e = bo(j); e < bo(j+1); ++e) {
      int a = k - bdk(e);
      if (a < 0) {a += n3;}
      const TrkCell v = b0(static_cast<size_t>(bent(e))*n3 + a);
      F[0] += bwq(e)*v.chi;
      const Real w = bwq(e)*(static_cast<Real>(v.chi) + v.s);
      F[1] += w;
      for (int r = 0; r < 3; ++r) {F[2+r] += w*bf(e,r);}
    }
    for (int r = 0; r < 5; ++r) {bu(r,t) = F[r];}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::TrkPass() {
  if (trk == nullptr) {TrkFatal("no lines");}
  TrkData &D = *trk;
  TrkLoad();
  // shells new to the rays: their old light, isotropic S
  if (vray_icut < D.ic && trk_old != 0) {
    const int c0 = vray_icut*D.n2, c1 = D.ic*D.n2, n3 = D.n3;
    auto sg = D.sg;
    auto cs = D.cs;
    for (const RayArr5D &a : {vgd_tds, vgd_tdp, vgd_tdo}) {
      if (!a.is_allocated()) {continue;}
      const RayArr5D o = a;
      Kokkos::parallel_for("trk_oldcut", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.ns)*n3),
      KOKKOS_LAMBDA(const int64_t t) {
        const int64_t s = t/n3;
        const int k = t % n3;
        const TrkSeg g = sg(s);
        if (g.c < c0 || g.c >= c1) {return;}
        const Real v = cs(static_cast<size_t>(g.c)*n3 + (k + g.dk) % n3).s;
        o(0,0,0,2*s,k) = v;
        o(0,0,0,2*s+1,k) = v;
      });
    }
    if (cln_verbose > 0 && vgd_tds.is_allocated()) {   // (the walk's line, HrTdBase)
      int64_t nr = 0;
      Kokkos::parallel_reduce("trk_oldcut_n", Kokkos::RangePolicy<DevExeSpace>(0, D.ns),
      KOKKOS_LAMBDA(const int q, int64_t &a) {
        if (sg(q).c >= c0 && sg(q).c < c1) {++a;}
      }, nr);
      std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): %lld crossings of "
                  "the lines\n", pmy_pack->pmesh->ncycle, D.ic, vray_icut, vray_icut,
                  static_cast<long long>(2*nr*n3));
    }
  }
  TrkCut(D, vray_icut);
  // (a build that HrTdKeep does not keep, the moments of I^n itself, writes no light)
  const bool kept = trk_old != 0 &&
                    (vgd_tdq > 0.0 || vgd_tdf || cln_insteady || vgd_tds1);
  if (kept) {TrkTdSpare();}
  D.nneg[0] = D.nneg[1] = D.nneg[2] = D.nneg[3] = 0.0;
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool dop = ScDop(), td = (vgd_tdq != 0.0 && trk_old != 0);
  auto walk = [&](const int b, const bool first) {
    if (dop) {
      if (td) {TrkWalk<true, true>(b, first);} else {TrkWalk<true, false>(b, first);}
    } else {
      if (td) {TrkWalk<false, true>(b, first);} else {TrkWalk<false, false>(b, first);}
    }
  };
  if (D.mir[0] || D.mir[1]) {   // passes until the mirrors' light stays, from S each time
    const int npm = 64;         // (so that a restart repeats them)
    const Real tol = 1.0e-10;
    Real d0 = 0.0;
    int np = 0;
    bool ok = false;
    D.wr = false;   // (the last walk alone writes the new light, maybe over the old)
    while (!ok && np < npm) {
      for (int b = 0; b < D.nb; ++b) {walk(b, np == 0);}
      const Real d = TrkTurn(D, np == 0);
      const Real g = (np > 1 && d0 > 0.0) ? std::min(d/d0, 0.999) : 0.5;
      ok = (np > 0 && d/(1.0 - g) < tol);
      d0 = d;
      ++np;
    }
    if (!ok && cln_verbose > 0) {
      std::printf("RAYTRK cycle %d: mirrors, last change %.1e after %d passes\n",
                  pmy_pack->pmesh->ncycle, d0, np);
    }
    D.nneg[0] = D.nneg[1] = D.nneg[2] = D.nneg[3] = 0.0;
  }
  D.wr = kept;
  for (int b = 0; b < D.nb; ++b) {
    walk(b, false);
    TrkBook(b, top);
  }
  if (cln_verbose > 0 && D.nneg[0] + D.nneg[1] + D.nneg[2] > 0.0) {
    std::printf("RAYTRK cycle %d q %.3e: crossings with mean light < 0: %.0f, with S < 0: "
                "%.0f, first order in time: %.0f (old light < 0: %.0f) of %.0f\n", pmy_pack->pmesh->ncycle,
                vgd_tdq, D.nneg[0], D.nneg[1], D.nneg[2], D.nneg[3], 2.0*D.ns*D.n3);
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int n1 = D.n1, n2 = D.n2, n3 = D.n3;
  auto org = D.org;
  auto u = D.u, iso = D.iso, bu = D.bu, bis = D.biso;
  auto a1 = D.a1, a2 = D.a2, a3 = D.a3;
  auto cl = cln_s;
  const int ic = D.ic;
  auto cs = D.cs;
  auto sb = fvc_dsb, xn = fvc_xn;
  const Real w4 = D.w/(4.0*M_PI);
  const int w0 = D.wt[0], w1 = D.wt[1];
  const bool x0 = D.mir[0], x1 = D.mir[1];
  par_for("trk_faces", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3, 0, nx2, 0,
          nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int hi = (i == nx1) + (j == nx2) + (k == nx3);
    if (hi > 1) {return;}
    const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k;
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
      xn(m,k,j,i) = 0.0;
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the cells below (L) and above (R) the face; a sum of L's exits through its high
      // face and R's through its low one (travel against +dir: its momentum flux along
      // +dir is minus its exit sum)
      const int il = gi - (dir == 0);
      const TrkCol ql = TrkAcross(gj - (dir == 1), gk - (dir == 2), n2, n3, w0, w1);
      const TrkCol qr = TrkAcross(gj, gk, n2, n3, w0, w1);
      const int jl = ql.j, kl = ql.k, jr = qr.j, kr = qr.k;
      // a theta mirror: the light that comes back is the cell's own, u_theta turned
      const bool ml = (dir == 1 && gj == 0 && w0 == 1);
      const bool mh = (dir == 1 && gj == n2 && w1 == 1);
      const bool xl = (dir == 0 && gi == 0 && x0), xh = (dir == 0 && gi == n1 && x1);
      const int cl_ = il*n2 + jl, cr_ = gi*n2 + jr;
      const size_t tl = static_cast<size_t>(cl_)*n3 + kl;
      const size_t tr = static_cast<size_t>(cr_)*n3 + kr;
      if (gi < ic) {   // (below the ray cut: of the isotropic cells beside the face)
        const Real el = cs((dir == 0 && gi == 0) ? tr : tl).s, er = cs(tr).s;
        const int n = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3);
        cl(m,n,ks+k,js+j,is+i) = 0.25*(el - er);
        for (int c = 0; c < 3; ++c) {
          cl(m,n+1+c,ks+k,js+j,is+i) = (c == dir) ? (el + er)/6.0 : 0.0;
        }
        continue;
      }
      const int sl = TRK_F + 5*(2*dir + 1), sr = TRK_F + 10*dir;
      Real f[5], o[5];
      for (int r = 0; r < 5; ++r) {
        const Real s = (r == 1) ? 1.0 : -1.0;
        Real l, lo, h, ho;
        if (dir == 0 && gi == 0) {   // the cut: the entering light
          l = bu(r, jr*n3 + kr);
          lo = bis(r, jr);
        } else {
          l = u(sl + r, tl);
          lo = iso(sl + r, cl_);
        }
        if (dir == 0 && gi == n1) {   // the top: the entering light mirrors the exits
          h = (r == 0) ? 0.0 : s*top*lo;
          ho = s*lo;
        } else {
          h = u(sr + r, tr);
          ho = iso(sr + r, cr_);
        }
        if (ml) {l = (r == 3) ? -h : h; lo = (r == 3) ? -ho : ho;}
        if (mh) {h = (r == 3) ? -l : l; ho = (r == 3) ? -lo : lo;}
        if (xl) {l = (r == 2) ? -h : h; lo = (r == 2) ? -ho : ho;}   // (x1: u_r turned)
        if (xh) {h = (r == 2) ? -l : l; ho = (r == 2) ? -lo : lo;}
        f[r] = l + s*h;
        o[r] = lo + s*ho;
      }
      const Real ar = (dir == 0) ? a1(gi*n2 + jr) : ((dir == 1) ?
                      a2(gi*(n2 + 1) + gj) : a3(gi*n2 + jr));
      const int n = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3);
      const Real wa = (ar > 1.0e-12*a1(gi*n2 + jr)) ? w4/ar : 0.0;   // (0: the axis)
      const Real mi = (o[1] > 0.0) ? f[1]/o[1] : 0.0;
      cl(m,n,ks+k,js+j,is+i) = wa*f[0];
      for (int c = 0; c < 3; ++c) {
        cl(m,n+1+c,ks+k,js+j,is+i) = wa*(f[2+c] - mi*o[2+c]) + ((c == dir) ? mi/3.0 : 0.0);
      }
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkClosure
//! \brief ClosureFromSc's cell moments from the tallies

void RadiationVet::TrkClosure() {
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n2 = D.n2, n3 = D.n3;
  auto org = D.org;
  auto u = D.u, iso = D.iso;
  auto cs = cln_s;
  auto sc = D.cs;
  auto a1 = D.a1;
  const int n1 = D.n1, ic = D.ic;
  const Real w4 = D.w/(4.0*M_PI);
  auto valid = cln_v;
  auto iw_ = iw;
  const Real ray_min = cln_raymin;
  const int kb = KpSlot(false);
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX);
  if (cln_verbose > 0) {
    Real nj = 0.0;
    Kokkos::parallel_reduce("trk_nj", Kokkos::RangePolicy<DevExeSpace>(D.ic*n2*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a) {
      if (!(u(TRK_J,t)/iso(TRK_J,t/n3) > u(TRK_X,t)/sc(t).chi)) {a += 1.0;}
    }, Kokkos::Sum<Real>(nj));
    if (nj > 0.0) {
      std::printf("RAYTRK cycle %d: told J <= 0 in %.0f cells\n", pmy_pack->pmesh->ncycle,
                  nj);
    }
  }
  par_for("trk_closure", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int gi = org(m,0) + i - id.is, c = gi*n2 + org(m,1) + j - id.js;
    const size_t t = static_cast<size_t>(c)*n3 + org(m,2) + k - id.ks;
    const Real jm = u(TRK_J,t)/iso(TRK_J,c);   // (the shares' float sum taken out)
    // (a moment: the sampled one of I - J, J's exact)
    auto mo = [&](const int s, const Real ex) {return u(s,t) + jm*(ex - iso(s,c));};
    Real q[CLN_N] = {0.0};
    for (int a = 0; a < 4; ++a) {
      q[CLN_F2+a] = cs(m,CLN_F2+a,k,j,i);
      q[CLN_FX+a] = cs(m,CLN_FX+a,k,j,i);
      q[CLN_F3+a] = cs(m,CLN_F3+a,k,j,i);
    }
    const Real en = iw_(m,VET_IW_EN,k,j,i);
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        q[CLN_HP+a] = 0.25*en;
        q[CLN_HM+a] = -0.25*en;
        q[kb+4*a] = en/6.0;
      }
      q[CLN_KMX] = en/6.0;
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      return;
    }
    // (J': file head)
    q[CLN_J] = q[CLN_JR] = jm - u(TRK_X,t)/static_cast<Real>(sc(t).chi);
    for (int a = 0; a < 6; ++a) {q[CLN_D11+a] = mo(TRK_K+a, (a < 3) ? 1.0/3.0 : 0.0);}
    for (int a = 0; a < 3; ++a) {
      q[CLN_HP+a] = mo(TRK_HP+a, 0.25);
      q[CLN_HM+a] = mo(TRK_HM+a, -0.25);
      q[CLN_KMX+a] = mo(TRK_KM+a, (a == 0) ? 1.0/6.0 : 0.0);
      for (int b = 0; b < 3; ++b) {
        q[kb+3*a+b] = mo(TRK_KP+3*a+b, (a == b) ? 1.0/6.0 : 0.0);
      }
    }
    // the end cells' outward half ranges: the light the lines take out through the mesh's
    // x1 face (read by that face only; the face slots beyond the top are x1 ghosts)
    if (gi == 0 && opn) {q[CLN_HM] = -w4*u(TRK_F+1,t)/a1(c);}
    if (gi == n1 - 1) {q[CLN_HP] = w4*u(TRK_F+6,t)/a1(c + n2);}
    q[CLN_C1] = u(TRK_C1,t);
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
  });
  HrShapes();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdInit
//! \brief the old light (one value per crossing and lane, 2*segment + way) made at the
//! first build: the cells' E (rays_td_init = local), else the first build's static light

void RadiationVet::TrkTdInit() {
  if (t2_beonly) {vgd_tds2 = false;}
  if (trk == nullptr) {TrkSetup();}   // (a redo of the start makes I^0 again)
  TrkData &D = *trk;
  const int n3 = D.n3, n2 = D.n2;
  const size_t ns = D.ns;
  if (trk_old == 0) {trk_nch = 0;}
  const size_t nst = (trk_old == 0) ? 1 : 2*ns;   // (static lines: none held)
  const int nsl = (trk_old == 0) ? 1 : n3;
  if (D.nch == 0 && trk_old != 0) {   // a cell's crossings, in the segments' order
    auto g = Kokkos::create_mirror_view_and_copy(HostMemSpace(), D.sg);
    std::vector<int> po(D.nc + 1, 0), pl(ns);
    for (size_t s = 0; s < ns; ++s) {++po[g(s).c + 1];}
    for (int c = 0; c < D.nc; ++c) {
      D.nch = std::max(D.nch, 2*po[c+1]);
      po[c+1] += po[c];
    }
    std::vector<int> at(po.begin(), po.end() - 1);
    for (size_t s = 0; s < ns; ++s) {pl[at[g(s).c]++] = static_cast<int>(s);}
    Put(D.po, "trk_po", po);
    Put(D.pl, "trk_pl", pl);
    trk_nch = D.nch;
    std::printf("<rad_vet> ray_trk: a restart file holds %d values per cell and light, "
                "%.1f used on average\n", D.nch, 2.0*ns/D.nc);
  }
  const bool rf = vgd_tdrh.extent_int(0) == pmy_pack->nmb_thispack &&
                  vgd_tdrh.extent_int(1) == HrTdNch();
  if (pmy_pack->pmesh->ncycle > 0 && !rf) {
    std::printf("<rad_vet> NOTE ray_trk: the restart file has no old light of the lines, "
                "they start from the restart state\n");
  }
  vgd_tds = RayArr5D(Kokkos::view_alloc("trk_old", Kokkos::WithoutInitializing), 1, 1, 1,
                     nst, nsl);
  if (trk_old == 0) {   // (else TrkTdSpare)
    trk_cur = RayArr5D("trk_cur", 1, 1, 1, nst, nsl);
  }
  vgd_tdb0 = 0;
  vgd_tdf = !rf && !vgd_tdloc;
  vgd_tdal = !rf && vgd_tdloc;
  vgd_tdook = false;
  vgd_tdoa = -1.0e300;
  if (rf) {   // the file's light and its cut, as after the build that made them
    auto &id = pmy_pack->pmesh->mb_indcs;
    TrkRstLoad(vgd_tds, 0);
    TrkCut(D, std::max(cln_rcut, 0));
    vgd_tda = vgd_tdrh(0, HrTdNch() - 1, id.ks, id.js, id.is);
    const Real lt = vgd_tdrh(0, 2*D.nch, id.ks, id.js, id.is);
    if (lt > -1.0e299) {
      HrTdOldSync();
      vgd_tdo = RayArr5D(Kokkos::view_alloc("trk_tdo", Kokkos::WithoutInitializing),
                         vgd_tds.layout());
      TrkRstLoad(vgd_tdo, D.nch);
      vgd_tdohv = false;
      vgd_tdot = lt;
      vgd_tdoa = vgd_tda;
      vgd_tdook = true;
    }
    vgd_tdrcyc = pmy_pack->pmesh->ncycle;   // (a redo of this step: HrTdRedo)
    vgd_tdrta = vgd_tda;
    vgd_tdrok = vgd_tdook;
    vgd_tdrot = vgd_tdot;
    vgd_tdroa = vgd_tdoa;
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
  if (rf || !vgd_tdloc || trk_old == 0) {return;}
  auto &id = pmy_pack->pmesh->mb_indcs;
  DvceArray1D<Real> e("trk_e", static_cast<size_t>(D.nc)*n3);
  auto org = D.org;
  auto u0_ = u0;
  par_for("trk_e0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    e(static_cast<size_t>((org(m,0) + i - id.is)*n2 + org(m,1) + j - id.js)*n3 +
      org(m,2) + k - id.ks) = fmax(u0_(m,VET_E,k,j,i), 0.0);
  });
  auto ts = vgd_tds;
  auto sg = D.sg;
  Kokkos::parallel_for("trk_old0", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(2*ns)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int64_t h = t/n3;
    const int a = t % n3;
    const TrkSeg g = sg(h/2);
    ts(0,0,0,h,a) = e(static_cast<size_t>(g.c)*n3 + (a + g.dk) % n3);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRst, TrkRstLoad
//! \brief the old light x in the restart file: a cell's crossings (two ways each) are its
//! channels, so the file does not depend on the MeshBlocks.  TrkRst: channels c0 .. of the
//! record into vgd_tdr, which holds q0 .. of MeshBlocks m0 ..; TrkRstLoad: from vgd_tdrh

void RadiationVet::TrkRst(const RayArr5D &x, const int m0, const int q0, const int c0) {
  if (trk_old == 0) {return;}
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, n2 = D.n2, n3 = D.n3, nh = D.nch;
  const int ic = D.ic;
  auto vr = vgd_tdr;
  auto po = D.po, pl = D.pl;
  auto sg = D.sg;
  auto org = D.org;
  par_for("trk_rst", DevExeSpace(), 0, vr.extent_int(0) - 1, 0, vr.extent_int(1) - 1, 0,
          id.nx3 - 1, 0, id.nx2 - 1, 0, id.nx1 - 1,
  KOKKOS_LAMBDA(const int m, const int q, const int k, const int j, const int i) {
    const int h = q + q0 - c0, gi = org(m+m0,0) + i, c = gi*n2 + org(m+m0,1) + j;
    if (h < 0 || h >= nh || gi < ic || h/2 >= po(c+1) - po(c)) {return;}
    const int s = pl(po(c) + h/2);
    const int a = (org(m+m0,2) + k - sg(s).dk + n3) % n3;
    vr(m,q,ks+k,js+j,is+i) = x(0,0,0,2*static_cast<int64_t>(s) + h % 2,a);
  });
}

void RadiationVet::TrkRstLoad(const RayArr5D &x, const int q0) {
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, n2 = D.n2, n3 = D.n3;
  auto po = D.po, pl = D.pl;
  auto sg = D.sg;
  auto org = D.org;
  Kokkos::deep_copy(x, RayReal(0.0));
  if (trk_old == 0) {return;}
  for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
    for (int c0 = 0; c0 < D.nch; c0 += kHrTdRstC) {
      const int nc = std::min(D.nch - c0, kHrTdRstC);
      DvceArray4D<Real> t(Kokkos::view_alloc("trk_rstc", Kokkos::WithoutInitializing), nc,
                          vgd_tdrh.extent_int(2), vgd_tdrh.extent_int(3),
                          vgd_tdrh.extent_int(4));
      deep_copy_across::DeepCopyAcross(t, Kokkos::subview(vgd_tdrh, m, 
                       std::make_pair(q0 + c0, q0 + c0 + nc), Kokkos::ALL, Kokkos::ALL,
                       Kokkos::ALL));
      par_for("trk_rstl", DevExeSpace(), 0, nc - 1, 0, id.nx3 - 1, 0, id.nx2 - 1, 0,
              id.nx1 - 1,
      KOKKOS_LAMBDA(const int q, const int k, const int j, const int i) {
        const int h = q + c0, c = (org(m,0) + i)*n2 + org(m,1) + j;
        if (h/2 >= po(c+1) - po(c)) {return;}
        const int s = pl(po(c) + h/2);
        const int a = (org(m,2) + k - sg(s).dk + n3) % n3;
        x(0,0,0,2*static_cast<int64_t>(s) + h % 2,a) = t(q,ks+k,js+j,is+i);
      });
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdCopy, TrkTdSpare, TrkTdVec
//! \brief the stored lights: I^n (vgd_tds) and one more, x.  TrkTdVec: x (vgd_tdp) beside
//! I^n for the second-order build, whose old light V = b0 x + b1 I^n is made crossing by
//! crossing (TrkWalk), not stored: x = I^{n-1} (BDF2) or the stage 1 light (SDIRK2).
//! TrkTdSpare: where a build writes: the second-order one over x (a crossing reads its own
//! value, then writes it), any other over the second light.  Under dt_retry a step tried
//! again needs I^{n-1}: the BDF2 build then writes into a third light.  TrkTdCopy: the
//! last build's light is I^{n+1}

static bool SameLight(const RayArr5D &a, const RayArr5D &b) {
  return a.is_allocated() && b.is_allocated() && a.data() == b.data();
}

void RadiationVet::TrkTdCopy() {
  std::swap(vgd_tds, trk_cur);
  if (SameLight(vgd_tds, trk_cur)) {trk_cur = RayArr5D();}
}

void RadiationVet::TrkTdSpare(const bool own) {
  if (own) {   // (memory of its own, for a walk whose light goes into the held ones; the
    if (!trk_cur.is_allocated()) {   // build's TrkTdSpare() after it frees or takes it)
      trk_cur = RayArr5D(Kokkos::view_alloc("trk_cur", Kokkos::WithoutInitializing),
                         vgd_tds.layout());
    }
    return;
  }
  if (trk_s2) {
    // (x: ClosureIterate and HrTdAccept swap it into vgd_tds for the build)
    const bool bdf = SameLight(vgd_tdo, vgd_tds);
    if (!(bdf && dtr_on)) {
      trk_cur = vgd_tds;
      if (bdf) {vgd_tdo = RayArr5D();}
    } else if (!trk_cur.is_allocated()) {
      trk_cur = RayArr5D(Kokkos::view_alloc("trk_cur", Kokkos::WithoutInitializing),
                         vgd_tds.layout());
    }
    return;
  }
  RayArr5D a;
  for (RayArr5D *p : {&trk_cur, &vgd_tdp, &vgd_tdo}) {
    if (!a.is_allocated() && p->is_allocated() && !SameLight(*p, vgd_tds)) {a = *p;}
    *p = RayArr5D();
  }
  trk_cur = a.is_allocated() ? a : RayArr5D(
      Kokkos::view_alloc("trk_cur", Kokkos::WithoutInitializing), vgd_tds.layout());
}

void RadiationVet::TrkTdVec(const bool bdf, const Real b0, const Real b1) {
  if (bdf) {
    // (a light of no use: the step before's I^{n-1}, or a discarded attempt's)
    if (!trk_cur.is_allocated() || SameLight(trk_cur, vgd_tdo)) {trk_cur = vgd_tdp;}
    if (SameLight(trk_cur, vgd_tds) || SameLight(trk_cur, vgd_tdo)) {
      trk_cur = RayArr5D();
    }
    vgd_tdp = vgd_tdo;   // (the same memory)
  } else {
    vgd_tdp = trk_cur;
    trk_cur = RayArr5D();
  }
  trk_b[0] = b0;
  trk_b[1] = b1;
}

}  // namespace radvet
