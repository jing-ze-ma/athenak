//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_budget.cpp
//! \brief STUDY, never merge: the energy budget of the cells in the boxes of env
//! VET_BUDGET = k0:k1,j0:j1,i0:i1[;...] (mesh indices from 0, ends included), read back
//! from the stored arrays; nothing of the solve changes.  Binary doubles per rank, records
//! in tests/vet_clean/budget.py: vet_budget.r.<rank> (one per cell and write-back) and
//! vet_budget.g.<rank> (the gas, E and stage increment along the cycle)

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

namespace radvet {

namespace {
constexpr int kNR = 168, kNG = 16, kNF = 23;   // record lengths; values per face
struct Budget {
  bool init = false;
  int n = 0;                       // this rank's cells
  DvceArray2D<int> c;              // m, k, j, i; global k, j, i
  DvceArray2D<Real> r, g;
  std::FILE *fr = nullptr, *fg = nullptr;
};
Budget &bud = *new Budget;   // (never freed: its views may not outlive Kokkos)

void Put(const DvceArray2D<Real> &a, const int nv, std::FILE *f) {
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), a);
  std::vector<double> b(nv);
  for (int q = 0; q < bud.n; ++q) {
    for (int v = 0; v < nv; ++v) b[v] = h(q,v);
    std::fwrite(b.data(), sizeof(double), nv, f);
  }
  std::fflush(f);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::BudgetOn
//! \brief the boxes' cells of this rank (first call); false without the variable

bool RadiationVet::BudgetOn() {
  if (bud.init) return bud.n > 0;
  bud.init = true;
  const char *ev = std::getenv("VET_BUDGET");
  if (ev == nullptr) return false;
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  std::vector<int> l;
  const std::string s(ev);
  for (size_t p = 0; p < s.size(); p = s.find(';', p) + 1) {
    int b[6];
    if (std::sscanf(s.c_str() + p, "%d:%d,%d:%d,%d:%d", &b[0], &b[1], &b[2], &b[3],
                    &b[4], &b[5]) != 6) {
      RadVetFatal("VET_BUDGET: want k0:k1,j0:j1,i0:i1[;...]");
    }
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      const LogicalLocation &lo = pm->lloc_eachmb[pmy_pack->gids + m];
      const int o3 = lo.lx3*id.nx3, o2 = lo.lx2*id.nx2, o1 = lo.lx1*id.nx1;
      for (int k = b[0]; k <= b[1]; ++k) {
        for (int j = b[2]; j <= b[3]; ++j) {
          for (int i = b[4]; i <= b[5]; ++i) {
            if (k < o3 || k >= o3 + id.nx3 || j < o2 || j >= o2 + id.nx2 || i < o1 ||
                i >= o1 + id.nx1) continue;
            for (const int v : {m, k - o3 + id.ks, j - o2 + id.js, i - o1 + id.is, k, j,
                                i}) l.push_back(v);
          }
        }
      }
    }
    if (s.find(';', p) == std::string::npos) break;
  }
  bud.n = static_cast<int>(l.size())/7;
  if (global_variable::my_rank == 0) std::printf("STUDY VET_BUDGET = %s\n", ev);
  if (bud.n == 0) return false;
  Kokkos::realloc(bud.c, bud.n, 7);
  Kokkos::realloc(bud.r, bud.n, kNR);
  Kokkos::realloc(bud.g, bud.n, kNG);
  auto h = Kokkos::create_mirror_view(bud.c);
  for (int q = 0; q < 7*bud.n; ++q) h(q/7,q%7) = l[q];
  Kokkos::deep_copy(bud.c, h);
  const std::string rk = std::to_string(global_variable::my_rank);
  bud.fr = std::fopen(("vet_budget.r." + rk).c_str(), "wb");
  bud.fg = std::fopen(("vet_budget.g." + rk).c_str(), "wb");
  if (bud.fr == nullptr || bud.fg == nullptr) RadVetFatal("VET_BUDGET: no output file");
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BudgetFaces
//! \brief WriteBack, after h div Phi: each face's energy flux in FaceWeights' parts

void RadiationVet::BudgetFaces(const SolveArgs *px) {
  if (!BudgetOn()) return;
  auto c = bud.c;
  auto r = bud.r;
  const Real cy = pmy_pack->pmesh->ncycle, st = t2_solve;
  par_for("vet_budf", DevExeSpace(), 0, bud.n - 1, KOKKOS_LAMBDA(const int q) {
    const SolveArgs &x = *px;
    const int m = c(q,0), k = c(q,1), j = c(q,2), i = c(q,3);
    const Real hd[6] = {1.0, cy, st, static_cast<Real>(c(q,4)), static_cast<Real>(c(q,5)),
                        static_cast<Real>(c(q,6))};
    for (int v = 0; v < kNR; ++v) r(q,v) = (v < 6) ? hd[v] : 0.0;
    const Real cl[10] = {x.w(m,CLW_X,k,j,i), x.w(m,CLW_EO,k,j,i), x.w(m,CLW_EI,k,j,i),
                         x.w(m,CLW_T,k,j,i), x.op(m,VET_OP_T,k,j,i),
                         x.op(m,VET_OP_P,k,j,i), x.op(m,VET_OP_E,k,j,i), x.h,
                         x.w(m,CLW_Q,k,j,i), x.cs(m,CLN_JR,k,j,i)};
    for (int v = 0; v < 10; ++v) r(q,6+v) = cl[v];
    // the rays' H of cell (kk,jj,ii) along d: both half ranges (p 1: + only, 2: - only)
    auto ray = [&](const int d, const int kk, const int jj, const int ii, const int p) {
      return ((p != 2 ? x.cs(m,CLN_HP+d,kk,jj,ii) : 0.0) +
              (p != 1 ? x.cs(m,CLN_HM+d,kk,jj,ii) : 0.0))*x.cs(m,CLN_JR,kk,jj,ii);
    };
    for (int d = 0; d < x.nf; ++d) r(q,164+d) = ray(d, k, j, i, 0);
    r(q,167) = x.cs(m,CLN_C1,k,j,i);
    for (int s = 0; s < 2*x.nf; ++s) {
      const int d = s/2, hi = s%2, o = 26 + kNF*s;
      const int kf = k + hi*(d == 2), jf = j + hi*(d == 1), iff = i + hi*(d == 0);
      const int kl = kf - (d == 2), jl = jf - (d == 1), il = iff - (d == 0);
      r(q,o) = DivW(x, d, m, k, j, i, hi);
      if (IsBoundaryFace(x, d, m, kf, jf, iff)) {
        r(q,o+1) = FaceFlux(x, CLW_X, d, m, kf, jf, iff, true);
        r(q,o+12) = r(q,o+13) = r(q,o+1);   // (a physical face: as explicit)
        continue;
      }
      const auto &fc = x.fc[d];
      const Real el = x.w(m,CLW_X,kl,jl,il), er = x.w(m,CLW_X,kf,jf,iff);
      const Real w = fc(m,CLF_W,kf,jf,iff), th = fc(m,CLF_TH,kf,jf,iff);
      const FaceMet fm = FaceMetric(x, d, m, kf, jf, iff);
      const Real gs = (1.0 - w)*HrDiffusion(x, d, m, kf, jf, iff)*(x.sph ? 1.0 : 1.0/fm.v);
      const Real dl = FaceDnn(x, d, m, kf, jf, iff, kl, jl, il);
      const Real dr = FaceDnn(x, d, m, kf, jf, iff, kf, jf, iff);
      Real pl = w*x.c*fc(m,CLF_HP,kf,jf,iff), pr = w*x.c*fc(m,CLF_HM,kf,jf,iff);
      AreaStream(x, d, m, kf, jf, iff, w, pl, pr);
      const Real df = gs*((fm.a*dl - (x.sph ? fm.hr*SphFaceFactor(x, 2, d, m, kf, jf, iff)
                                            : 0.0))*el -
                          (fm.a*dr + (x.sph ? fm.hr*SphFaceFactor(x, 3, d, m, kf, jf, iff)
                                            : 0.0))*er);
      const Real mq = MemoryUpwind(x, d, m, kf, jf, iff);
      Real bt = 0.0;
      if (x.feedback) {
        const Real b = -0.25*(1.0 - w)*th*x.c*
                       (FaceNormalPart(x, CLW_BT, d, m, kf, jf, iff, kl, jl, il) +
                        FaceNormalPart(x, CLW_BT, d, m, kf, jf, iff, kf, jf, iff))*x.h*x.c;
        bt = b*(x.op(m,VET_OP_E,kl,jl,il)*(1.0 - x.w(m,CLW_GX,kl,jl,il))*el +
                x.op(m,VET_OP_E,kf,jf,iff)*(1.0 - x.w(m,CLW_GX,kf,jf,iff))*er);
      }
      Real al, ar;
      FaceWeights(x, d, m, kf, jf, iff, al, ar);
      const bool xq = x.xq >= 0;
      const Real dn = xq ? fc(m,x.xq,kf,jf,iff)*el + fc(m,x.xq+1,kf,jf,iff)*er
                         : FaceCross(x, CLW_X, d, m, kf, jf, iff);
      const Real ex = FaceSource(x, d, m, kf, jf, iff);
      const Real me = (mq > 0.0) ? mq*el : mq*er;
      const Real v[14] = {fc(m,CLF_PT,kf,jf,iff), w, th, hi ? er : el, df, pl*el, pr*er,
                          me, 0.0, bt, dn, ex, 0.0, xq ? fc(m,CLF_XC,kf,jf,iff) : dn};
      for (int u = 0; u < 14; ++u) r(q,o+1+u) = v[u];
      // (the rest of al E_L + ar E_R is the gas's a E, FaceWeights' donor share in it)
      const Real tot = al*el + ar*er + (xq ? 0.0 : dn);
      r(q,o+9) = tot - df - pl*el - pr*er - me - bt - dn;
      r(q,o+13) = tot + ex;   // (against o+1)
      r(q,o+15) = RayFace(x, d, m, kf, jf, iff);
      const int kn = hi ? kf : kl, jn = hi ? jf : jl, in = hi ? iff : il;
      r(q,o+16) = x.op(m,VET_OP_T,kn,jn,in);
      r(q,o+17) = ray(d, kn, jn, in, 0);
      r(q,o+18) = x.cs(m,CLN_JR,kn,jn,in);
      r(q,o+19) = ray(d, kl, jl, il, 1);
      r(q,o+20) = ray(d, kf, jf, iff, 2);
      r(q,o+21) = RayFaceDepth(x, d, m, kf, jf, iff, r(q,o+15));
      r(q,o+22) = x.cs(m,CLN_C1,kn,jn,in);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BudgetCells
//! \brief WriteBack: ph 0 after the cells' update, 1 after the columns' raises (written)

void RadiationVet::BudgetCells(const SolveArgs *px, const int ph) {
  if (!BudgetOn()) return;
  auto c = bud.c;
  auto r = bud.r;
  auto e = u0, uh = FluidRef::Get(pmy_pack).u0;
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  auto pf = pfc_def, pg = pgc_def;
  const bool sl = (t2_solve != VET_T2S_NONE);
  par_for("vet_budc", DevExeSpace(), 0, bud.n - 1, KOKKOS_LAMBDA(const int q) {
    const SolveArgs &x = *px;
    const int m = c(q,0), k = c(q,1), j = c(q,2), i = c(q,3);
    if (ph == 0) {
      r(q,16) = x.w(m,CLW_Q,k,j,i);
      r(q,17) = e(m,VET_E,k,j,i);
      r(q,18) = sl ? kk(m,VET_T2_E,k,j,i) : 0.0;
      r(q,19) = sl ? kk(m,VET_T2_EN,k,j,i) : 0.0;
      r(q,20) = x.w(m,CLW_JV,k,j,i);
      r(q,21) = pf(m,k,j,i)/CellVolume(x, m, k, j, i);
      r(q,22) = pg(m,k,j,i)/CellVolume(x, m, k, j, i);
      r(q,23) = uh(m,IEN,k,j,i);
    } else {
      r(q,24) = e(m,VET_E,k,j,i);
      r(q,25) = uh(m,IEN,k,j,i);
    }
  });
  if (ph == 1) Put(bud.r, kNR, bud.fr);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BudgetGas
//! \brief the gas, E and the stage increment at point tag of the cycle

void RadiationVet::BudgetGas(const int tag, const int stage) {
  if (!BudgetOn()) return;
  auto c = bud.c;
  auto g = bud.g;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto e = u0, uh = fl.u0, u1h = fl.u1, in = t2inc;
  auto ph = fl.phicc0;
  const bool hp = fl.use_etotgrav, hi = t2inc.extent_int(0) > 0;
  const Real cy = pmy_pack->pmesh->ncycle, dt = pmy_pack->pmesh->dt;
  par_for("vet_budg", DevExeSpace(), 0, bud.n - 1, KOKKOS_LAMBDA(const int q) {
    const int m = c(q,0), k = c(q,1), j = c(q,2), i = c(q,3);
    const Real v[kNG] = {static_cast<Real>(tag), cy, static_cast<Real>(stage),
        static_cast<Real>(c(q,4)), static_cast<Real>(c(q,5)), static_cast<Real>(c(q,6)),
        uh(m,IDN,k,j,i), uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i),
        uh(m,IEN,k,j,i), e(m,VET_E,k,j,i), hi ? in(m,VET_T2_E,k,j,i) : 0.0,
        hi ? in(m,VET_T2_EN,k,j,i) : 0.0, hp ? ph(m,k,j,i) : 0.0,
        (tag == 1) ? u1h(m,IEN,k,j,i) : dt};
    for (int u = 0; u < kNG; ++u) g(q,u) = v[u];
  });
  Put(bud.g, kNG, bud.fg);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BudgetFlux
//! \brief the hydro's update of stage `stage`: - b dt (A/V) F of the six faces, total
//! energy (tag 100) and mass (tag 101), + = in, and the stage's weights

void RadiationVet::BudgetFlux(const int stage, const Real g0, const Real g1,
                              const Real bdt) {
  if (!BudgetOn()) return;
  auto c = bud.c;
  auto g = bud.g;
  auto f1 = FluidRef::Get(pmy_pack).uflx->x1f, f2 = FluidRef::Get(pmy_pack).uflx->x2f;
  auto f3 = FluidRef::Get(pmy_pack).uflx->x3f;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  const Real cy = pmy_pack->pmesh->ncycle;
  const int nf = x.nf;
  for (int n = 0; n < 2; ++n) {
    const int iv = n ? IDN : IEN;
    par_for("vet_budh", DevExeSpace(), 0, bud.n - 1, KOKKOS_LAMBDA(const int q) {
      const int m = c(q,0), k = c(q,1), j = c(q,2), i = c(q,3);
      const Real h[9] = {100.0 + n, cy, static_cast<Real>(stage),
          static_cast<Real>(c(q,4)), static_cast<Real>(c(q,5)), static_cast<Real>(c(q,6)),
          g0, g1, bdt};
      for (int u = 0; u < kNG; ++u) g(q,u) = (u < 9) ? h[u] : 0.0;
      for (int s = 0; s < 2*nf; ++s) {
        const int d = s/2, hi = s%2;
        const Real f = (d == 0) ? f1(m,iv,k,j,i+hi) : ((d == 1) ? f2(m,iv,k,j+hi,i) :
                                                                  f3(m,iv,k+hi,j,i));
        g(q,9+s) = (hi ? -bdt : bdt)*DivW(*px, d, m, k, j, i, hi)*f;
      }
    });
    Put(bud.g, kNG, bud.fg);
  }
}

}  // namespace radvet
