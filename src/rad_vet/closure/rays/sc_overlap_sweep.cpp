//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap_sweep.cpp
//! \brief STUDY (scgeo): the overlap table's sweep kernel of the plain shells (inward
//! below the top shell, outward above the first one).
//!
//! On logarithmic shells a ray's chord over r and its upwind stencil are the same in every
//! shell: made once per reader (sc_sph_sweep_body.inc's formulas on one shell), read here.
//! ln chi, ln S of the two shells in use lie packed by cell, the cell's own chi, S and
//! Gamma's parts are made once per cell.  Rays at a material edge (the corner rule,
//! ScEdgeShare) go to the list vgd_edl, which the general kernel runs.

#include <cmath>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"

namespace radvet {

namespace {
struct GeoTab {
  bool made = false;
  // (reader of pass p): 4 (stencil base in the band planes) + kind: 0 not this pass's,
  // 1 from the shell before, 2 turned, 3 turned below the cell's inner face
  DvceArray1D<int> b[2];
  // (reader, 0..3): ds/r, dso/r (kind 3: half the chord below the inner face), uj, uk
  Kokkos::View<Real**, Kokkos::LayoutLeft, DevMemSpace> g[2];
  DvceArray2D<Real> p[2];        // (band cell, 0..1) of shell i in slot i % 2: ln chi, ln S
  DvceArray2D<Real> o[2];        // (cell, 0..5): chi, S, beta, sqrt(1 - beta^2)
  int held[2] = {-1, -1};        // the slots' shells
  HostArray1D<int> edge;         // (i): the shell has a material edge
};
GeoTab *gt = nullptr;   // (never freed: outlives Kokkos::finalize without a destructor)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvGeo
//! \brief the readers' geometry, once, from the middle shell

void RadiationVet::ScOvGeo() {
  if (gt == nullptr) {gt = new GeoTab;}
  GeoTab &T = *gt;
  if (T.made) {return;}
  T.made = true;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb = pmy_pack->nmb_thispack;
  const int l = (vgd_scut + indcs.nx1)/2, i = indcs.is + l;
  auto dir_ = vgd_dir;
  auto tg_ = vgd_trig;
  auto x1v = pmy_pack->pcoord->x1v;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  Real sprd = 0.0;
  Kokkos::parallel_reduce("scf_log", Kokkos::RangePolicy<>(DevExeSpace(), indcs.is,
                                                           indcs.ie + 1),
  KOKKOS_LAMBDA(const int q, Real &v) {
    v = fmax(v, fabs(x1f(0,q)/x1v(0,q)*(x1v(0,i)/x1f(0,i)) - 1.0));
    v = fmax(v, fabs(x1f(0,q+1)/x1v(0,q)*(x1v(0,i)/x1f(0,i+1)) - 1.0));
  }, Kokkos::Max<Real>(sprd));
  if (sprd > 1.0e-10) {ScFatal("SCF_TABLE: the shells' faces are not logarithmic");}
  for (int p = 0; p < 2; ++p) {
    const bool inw = (p == 0);
    auto L_ = vgd_shl[p];
    Kokkos::realloc(T.b[p], vgd_shn[p]);
    Kokkos::realloc(T.g[p], vgd_shn[p], 4);
    auto b_ = T.b[p];
    auto g_ = T.g[p];
    int nclp = 0;
    Kokkos::parallel_reduce("scf_geo", Kokkos::RangePolicy<>(DevExeSpace(), 0, vgd_shn[p]),
    KOKKOS_LAMBDA(const int c, int &clp) {
      int d, m, k, j;
      ScShCode(L_(c), n, nkj, nx2, wb, wb, d, m, k, j);
      const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
      const Real st = tg_(m,k-wb,j-wb,0), ct = tg_(m,k-wb,j-wb,1);
      const Real sp = tg_(m,k-wb,j-wb,2), cp = tg_(m,k-wb,j-wb,3);
      const Real mr = nx*st*cp + ny*st*sp + nz*ct;
      b_(c) = 0;
      if (inw != ScInward(mr)) {return;}
      const Real r = x1v(m,i), zr = r*fabs(mr), p2 = fmax(r*r - zr*zr, 0.0);
      int typ, iu;
      Real ds, dso;
      ScRayChord(inw, l, 0, m, i, zr, p2, x1v, x1f, true, typ, iu, ds, dso);
      const Real xu = r*st*cp - ds*nx, yu = r*st*sp - ds*ny, zu = r*ct - ds*nz;
      const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
      const Real thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
      Real dph = atan2(yu, xu) - lg_.Ph(mbsize, m, k, wb);
      dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
      const int sj = lg_.Sj(m, wb), sk = lg_.Sk(m, wb);
      const Real fj = (j + sj) + (thu - lg_.Th(mbsize, m, j, wb))/lg_.Dx2(mbsize, m);
      const Real fk = (k + sk) + dph/lg_.Dx3(mbsize, m);
      const int j0 = static_cast<int>(floor(fj)) - sj;
      const int k0 = static_cast<int>(floor(fk)) - sk;
      if (j0 < 0 || j0 > c2 - 2 || k0 < 0 || k0 > c3 - 2) {
        ++clp;
        return;
      }
      const Real rf = x1f(m,i);
      const bool low = (typ == 3 && p2 < rf*rf);
      b_(c) = 4*((m*c3 + k0)*c2 + j0) + ((typ == 1) ? 1 : (low ? 3 : 2));
      g_(c,0) = ds/r;
      g_(c,1) = (low ? sqrt(rf*rf - p2) : dso)/r;
      g_(c,2) = fj - floor(fj);
      g_(c,3) = fk - floor(fk);
    }, nclp);
    if (nclp > 0) {ScFatal("SCF_TABLE: an upwind point beyond the band");}
  }
  for (int s = 0; s < 2; ++s) {
    Kokkos::realloc(T.p[s], nmb*c3*c2, 2);
    Kokkos::realloc(T.o[s], nmb*nkj, 6);
  }
  Kokkos::realloc(T.edge, indcs.nx1 + 2*indcs.ng);
  if (global_variable::my_rank == 0) {
    std::cout << "SCF_TABLE geometry " << (vgd_shn[0] + vgd_shn[1])*36.0/1048576.0
              << " MiB, planes " << (T.p[0].size() + T.o[0].size())*16.0/1048576.0
              << " MiB, faces' spread " << sprd << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScOvShell
//! \brief the readers of plain shell i; true: rays at a material edge may wait in vgd_edl

bool RadiationVet::ScOvShell(const bool inw, const int i) {
  ScOvGeo();
  GeoTab &T = *gt;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb1 = pmy_pack->nmb_thispack - 1, iu = inw ? (i + 1) : (i - 1);
  const int bko = indcs.ks - wb, bjo = indcs.js - wb;   // (band -> mesh index)
  auto cs_ = vgd_cs;
  auto bv_ = vray_bf;
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  if (inw && i == indcs.ie - 1) {
    // a new sweep: which shells have a stencil with max/min chi > kVetCornerRatio
    T.held[0] = T.held[1] = -1;
    DvceArray1D<int> ed("scf_edge", T.edge.extent(0));
    par_for("scf_edge", vgd_cur, 0, nmb1, 0, c3 - 2, 0, c2 - 2, indcs.is, indcs.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int q) {
      const Real a = cs_(m,0,k,j,q), b = cs_(m,0,k,j+1,q), c = cs_(m,0,k+1,j,q);
      const Real d = cs_(m,0,k+1,j+1,q);
      if (!(fmax(fmax(a, b), fmax(c, d)) - fmin(fmin(a, b), fmin(c, d)) <
            (1.0 - 1.0e-9)*log(kVetCornerRatio))) {
        ed(q) = 1;
      }
    });
    Kokkos::deep_copy(vgd_cur, T.edge, ed);
    vgd_cur.fence();
  }
  for (const int q : {iu, i}) {
    if (T.held[q % 2] == q) {continue;}
    T.held[q % 2] = q;
    auto p_ = T.p[q % 2];
    auto o_ = T.o[q % 2];
    par_for("scf_plane", vgd_cur, 0, nmb1, 0, c3 - 1, 0, c2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const int c = (m*c3 + k)*c2 + j;
      p_(c,0) = cs_(m,0,k,j,q);
      p_(c,1) = cs_(m,1,k,j,q);
      if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {return;}
      const int a = (m*nx3 + k - wb)*nx2 + j - wb;
      o_(a,0) = exp(p_(c,0));
      o_(a,1) = exp(p_(c,1));
      Real b2 = 0.0;
      for (int v = 0; v < 3; ++v) {
        o_(a,2+v) = dop ? bv_(m,v,k+bko,j+bjo,q) : 0.0;
        b2 += SQR(o_(a,2+v));
      }
      o_(a,5) = sqrt(1.0 - b2);
    });
  }
  const bool edge = (T.edge(iu) != 0 || T.edge(i) != 0);
  if (edge) {
    if (vgd_edl.extent_int(0) < vgd_shn[inw ? 0 : 1]) {
      Kokkos::realloc(vgd_edl, vgd_shn[inw ? 0 : 1]);
    }
    if (!vgd_edn.is_allocated()) {
      vgd_edn = Kokkos::View<int, DevMemSpace>("vet_vgd_edn");
    }
    Kokkos::deep_copy(vgd_cur, vgd_edn, 0);
  }
  auto E_ = vgd_edl;
  auto En_ = vgd_edn;
  auto L_ = vgd_shl[inw ? 0 : 1];
  auto b_ = T.b[inw ? 0 : 1];
  auto g_ = T.g[inw ? 0 : 1];
  auto pu_ = T.p[iu % 2];
  auto pi_ = T.p[i % 2];
  auto o_ = T.o[i % 2];
  auto dir_ = vgd_dir;
  auto vi_ = vgd_i;
  auto x1v = pmy_pack->pcoord->x1v;
  const ScTdK tdk_ = ScTd();
  const ScOvK ovk_ = ScOvGet(inw ? 0 : 1);
  Kokkos::parallel_for("scf_shell", ScShellPol(vgd_cur, 0, vgd_shn[inw ? 0 : 1]),
  KOKKOS_LAMBDA(const int c) {
    const int kind = b_(c) & 3, q = b_(c) >> 2, t = L_(c);
    if (kind == 0) {return;}
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    const Real uj = g_(c,2), uk = g_(c,3);
    // (a turned ray starts on its own shell)
    const DvceArray2D<Real> &p = (kind == 1) ? pu_ : pi_;
    auto lin = [&](const DvceArray2D<Real> &f, const int v) {
      return ScLerp(ScLerp(f(q,v), f(q+1,v), uj), ScLerp(f(q+c2,v), f(q+c2+1,v), uj), uk);
    };
    const Real lc = lin(p, 0);
    if (edge && kind != 3) {
      const Real w = (1.0 - uk)*((1.0 - uj)*SQR(p(q,0) - lc) + uj*SQR(p(q+1,0) - lc))
                     + uk*((1.0 - uj)*SQR(p(q+c2,0) - lc) + uj*SQR(p(q+c2+1,0) - lc));
      if (4.0*w > SQR(log(kVetCornerRatio))) {   // (ScEdgeShare > 0)
        E_(Kokkos::atomic_fetch_add(&En_(), 1)) = t;
        return;
      }
    }
    const int a = t/n;
    const Real gc = (1.0 - (dir_(d,0)*o_(a,2) + dir_(d,1)*o_(a,3) + dir_(d,2)*o_(a,4)))
                    /o_(a,5);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = o_(a,0)*gc, s0 = o_(a,1)*gs;
    const Real chu = exp(lc)*gc, su = exp(lin(p, 1))*gs;
    const Real r = x1v(m,i), ds = r*g_(c,0), dso = r*g_(c,1);
    const Real iu0 = ovk_.Foot(t);
    Real iv;
    if (kind == 3) {
      // through the shell below (ScSegFinish's turned ray): its part 2 dso
      const int z = (m*c3 + k)*c2 + j;
      const Real e1 = exp(-chu*(0.5*ds - dso)), e3 = exp(-ch0*(0.5*ds - dso));
      const Real e2 = exp(-exp(0.5*(lin(pu_, 0) + pu_(z,0)))*gc*2.0*dso);
      const Real sl = exp(0.5*(lin(pu_, 1) + pu_(z,1)))*gs;
      iv = ((iu0*e1 + su*(1.0 - e1))*e2 + sl*(1.0 - e2))*e3 + s0*(1.0 - e3);
    } else {
      iv = VetSegSplit(iu0, su, s0, chu*(ds - dso), ch0*dso, 3);
    }
    vi_(m,d,k,j,i) = tdk_.Step(fmax(iv, 0.0), ch0, ds, s0, m, d, k, j, i);
  });
  return edge;
}

}  // namespace radvet
