//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_limiter.cpp
//! \brief vet_test = limiter: rhse's run, then the positivity limiters WbFct and
//! Time2FaceFct on lim_n draws of random face energy fluxes.  Every cell starts with
//! energy above its floor (0; t2_ffct_emin E^n) without the fluxes, so it must end
//! there.  Printed per limiter: the cells that end below it and the limited ones, each
//! at the fine and the coarse side of the 1:2 x1 interfaces and elsewhere, the energy
//! the limiter made over the energy it moved, and the sum of the bits of all E (the
//! same on any number of ranks). Needs a layered mesh, periodic in x2 and x3.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "coordinates/coordinates.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "pgen/pgen.hpp"

namespace {
//! uniform in [0, 1) from the draw, the kind of number and a global index
Real Draw(const int s, const int q, const int i, const int j, const int k) {
  uint64_t h = 1469598103934665603ULL;
  for (const int v : {s, q, i, j, k}) {
    h = (h ^ static_cast<uint64_t>(v + 7919))*1099511628211ULL;
    h = (h ^ (h >> 29))*0xbf58476d1ce4e5b9ULL;
    h ^= h >> 32;
  }
  return static_cast<Real>(h >> 11)/9007199254740992.0;
}
} // namespace

void RadVetLimiterTest(ParameterInput *pin, Mesh *pm) {
  using namespace radvet;  // NOLINT(build/namespaces)
  MeshBlockPack *pp = pm->pmb_pack;
  RadiationVet *pv = pp->pradvet;
  auto &id = pm->mb_indcs;
  auto &ms = pm->mesh_size;
  auto &mi = pm->mesh_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pp->nmb_thispack - 1;
  const Real emin = pv->t2_ffct_emin;
  SolveArgs x = pv->MakeArgs();
  const SolveArgs *px = pv->DevArgs(x, 0);
  auto p1 = pv->t2pf1, inc = pv->t2inc, u0 = pv->u0, un = pv->u1;
  DvceArray5D<Real> fp("lim_fp", nmb1 + 1, 4, p1.extent_int(2), p1.extent_int(3),
                       p1.extent_int(4)), pf("lim_pf", nmb1 + 1, 3, p1.extent_int(2),
                       p1.extent_int(3), p1.extent_int(4));
  DvceArray5D<Real> e("lim_e", nmb1 + 1, 3, p1.extent_int(2), p1.extent_int(3),
                      p1.extent_int(4));   // E less its floor before, after; the volume
  auto hf = Kokkos::create_mirror_view(fp);
  auto he = Kokkos::create_mirror_view(e);
  auto ro = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pm->play->Roles());
  for (int t = 0; t < 2; ++t) {   // WbFct, Time2FaceFct
    double n[6] = {0.0}, s[2] = {0.0}, dmax = 0.0;
    uint64_t bits = 0;
    for (int q = 0; q < pin->GetOrAddInteger("problem", "lim_n", 50); ++q) {
      for (int m = 0; m <= nmb1; ++m) {
        const LogicalLocation &l = pm->lloc_eachmb[pp->gids + m];
        const int f = pm->LayF(l.lx1), n2 = mi.nx2/f, n3 = mi.nx3/f;
        const Real dx[3] = {(ms.x1max - ms.x1min)/mi.nx1, (ms.x2max - ms.x2min)/n2,
                            (ms.x3max - ms.x3min)/n3};
        for (int k = ks; k <= ke + 1; ++k) {
          for (int j = js; j <= je + 1; ++j) {
            for (int i = is; i <= ie + 1; ++i) {
              const int i1 = l.lx1*id.nx1 + i - is, i2 = (l.lx2*id.nx2 + j - js) % n2;
              const int i3 = (l.lx3*id.nx3 + k - ks) % n3;   // (periodic)
              for (int d = 0; d < 3; ++d) {   // half the faces, up to 3 E dx/h
                const bool w = (d == 0 && (i1 == 0 || i1 == mi.nx1));   // (closed)
                const Real r = Draw(q, 8*f + d, i1, i2, i3);
                hf(m,d,k,j,i) = (w || Draw(q, 8*f + d + 4, i1, i2, i3) < 0.5) ? 0.0 :
                                3.0*(2.0*r - 1.0)*dx[d]/(t ? 1.0 : x.h);
              }
              const Real r = Draw(q, 8*f + 3, i1, i2, i3);
              hf(m,3,k,j,i) = (r < 0.3) ? 1.0e-9 : r;
            }
          }
        }
      }
      Kokkos::deep_copy(fp, hf);
      pm->play->FixFlux(fp, 0, 1);
      auto set = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                               const int c) {
        const SolveArgs &x = *px;
        Real dv = 0.0;   // div of the fluxes
        for (int d = 0; d < x.nf; ++d) {
          dv += DivF(x, d, m, k, j, i, fp(m,d,k,j,i),
                     fp(m,d,k+(d == 2),j+(d == 1),i+(d == 0)));
        }
        if (c == 0) {
          x.w(m,CLW_Q,k,j,i) = x.h*dv;
          un(m,VET_E,k,j,i) = 1.0;
          if (t == 1) {
            u0(m,VET_E,k,j,i) = 1.0;
            inc(m,VET_T2_E,k,j,i) = emin + fp(m,3,k,j,i) - dv - 1.0;
          }
        }
        e(m,c,k,j,i) = (t == 0) ? fp(m,3,k,j,i) - x.w(m,CLW_Q,k,j,i) :
                       u0(m,VET_E,k,j,i) + inc(m,VET_T2_E,k,j,i) - emin;
        e(m,2,k,j,i) = CellVolume(x, m, k, j, i);
      };
      for (int c = 0; c < 2; ++c) {
        par_for("lim_set", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
        KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
          set(m, k, j, i, c);
        });
        if (c == 1) break;
        if (t == 0) {
          pv->WbFct(x, px, fp, false, pf);
        } else {
          par_for("lim_p1", DevExeSpace(), 0, nmb1, 0, 2, ks, ke+1, js, je+1, is, ie+1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j, const int i) {
            p1(m,d,k,j,i) = fp(m,d,k,j,i);
          });
          pv->t2pf1_ok = true;
          pv->Time2FaceFct(1, 1.0, 0.0);
        }
      }
      Kokkos::deep_copy(he, e);
      auto iw = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pv->iw);
      for (int m = 0; m <= nmb1; ++m) {
        for (int k = ks; k <= ke; ++k) {
          for (int j = js; j <= je; ++j) {
            for (int i = is; i <= ie; ++i) {
              const int r = (i == is) ? ro(2*m,0) : ((i == ie) ? ro(2*m + 1,0) : 0);
              const double en = he(m,1,k,j,i), de = (en - he(m,0,k,j,i))*he(m,2,k,j,i);
              if (!(en > -1.0e-12)) n[r] += 1.0;
              if (fabs(iw(m,pv->Time2FctSlot(0),k,j,i)) < 1.0) n[3+r] += 1.0;
              dmax = std::max(dmax, -en);
              s[0] += de;
              s[1] += fabs(de);
              uint64_t b;
              std::memcpy(&b, &en, sizeof(b));
              bits += b;
            }
          }
        }
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, n, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, s, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &dmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &bits, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::printf("LIMITER %s below %.0f %.0f %.0f limited %.0f %.0f %.0f lowest %.3e "
                  "made %.3e bits %016llx\n", t ? "Time2FaceFct" : "WbFct", n[1], n[2],
                  n[0], n[4], n[5], n[3], -dmax, s[0]/std::max(s[1], 1.0e-300),
                  static_cast<unsigned long long>(bits));  // NOLINT(runtime/int)
    }
  }
}
