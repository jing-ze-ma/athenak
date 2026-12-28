//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_restart.cpp
//! \brief the light in flight in the restart file: line by line, for any number of ranks
//!
//!  called from: rays/lc_lag.cpp, outputs/restart.cpp (LcLagWrite)
//!  calls into: rays/lc_ends.cpp (LcEnds), rays/lc_lag.cpp, rays/lc_ranks.cpp (LcDeal),
//!  rays/lc_stretch.cpp (LcHold)

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <array>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "outputs/io_wrapper.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

namespace radvet {

namespace {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcLagWrite, LcLagRead
//! \brief the light's lag in the restart file, behind all MeshBlocks' records: a header,
//! then the lag of I^n and of I^{n-1} (none of a settled light) by global point, way and
//! lane, every rank its own lines' run: any number of ranks and any MeshBlocks read it
//! back

constexpr int kLcHd = 512;                    // the header's bytes

constexpr int64_t kLcIo = int64_t{1} << 26;   // values at a time through the host

// (l: 1 the lag of I^n is there, 2 that of I^{n-1}; 4, 8 their LcEnds, behind both)
void LcLagHead(const LcData &D, const int *set, const int64_t l, const bool dim,
               int64_t *h) {
  const int64_t v[] = {0x4b52545941524d56,
                       13,
                       l,
                       D.pt.m,
                       D.pt.na,
                       D.i0,
                       D.n1,
                       D.nct,
                       D.n3,
                       static_cast<int64_t>(D.nsg),
                       set[0],
                       set[1],
                       dim,
                       set[2],
                       1,
                       D.nru,
                       D.ng,
                       D.nh,
                       D.pt.k};
  std::fill(h, h + kLcHd/8, 0);
  std::copy(std::begin(v), std::end(v), h);
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcRstLoad
//! \brief the cells' chi and S of I^n (q = 0) or I^{n-1} from a restart's channels
//! (HrTdRst)

void RadiationVet::LcRstLoad(const RayArr5D &x, const int q) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto h = Kokkos::create_mirror_view(x);
  auto f = vgd_tdrh;
  const int np = LcNpast();
  for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
    for (int i = 0; i < id.nx1; ++i) {
      for (int j = 0; j < id.nx2; ++j) {
        for (int k = 0; k < id.nx3; ++k) {
          for (int d = 0; d < np; ++d) {
            h(m,i,j,k,d) = static_cast<RayReal>(f(m,np*q+d,k+id.ks,j+id.js,i+id.is));
          }
        }
      }
    }
  }
  Kokkos::deep_copy(x, h);
}

void RadiationVet::LcLagWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one) {
  if (lcs == nullptr || lc_old == 0 || !vgd_tds.is_allocated()) {return;}
  LcData &D = *lcs;
  DvceArray1D<float> e[2] = {LcLag(vgd_tds, false), DvceArray1D<float>()};
  if (vgd_tdook) {e[1] = LcLag(vgd_tdo, false);}
  int has = (e[0].size() > 0 ? 1 : 0) + (e[1].size() > 0 ? 2 : 0);
  const DvceArray1D<Real> ex[2] = {
      LcEnds(vgd_tds, false), vgd_tdook ? LcEnds(vgd_tdo, false) : DvceArray1D<Real>()};
  for (int q = 0; q < 2; ++q) {has += (ex[q].size() > 0) ? 4 << q : 0;}
  const int64_t w = D.pt.Row()*D.nh;
  int64_t n = w*D.pt.n, nm = n;
  // (a rank without lines; packed files: as many flushes everywhere)
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &has, 1, MPI_INT, MPI_BOR, MPI_COMM_WORLD);
  if (!one) {MPI_Allreduce(MPI_IN_PLACE, &nm, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);}
#endif
  int64_t h[kLcHd/8];
  LcLagHead(D, lc_set, has, lc_dim, h);
  auto put = [&](const void *p, const IOWrapperSizeT m, const IOWrapperSizeT o) {
    if (f.Write_any_type_at(p, m, o, "byte", one) != m) {
      LcFatal("the light's lag was not written to the restart file");
    }
    f.PackFlush();   // (p is used again)
  };
  if (D.me == 0 || one) {put(h, kLcHd, at);} else {f.PackFlush();}
  const IOWrapperSizeT z = sizeof(float);
  const int64_t nt = one ? n : w*D.pt.na, s0 = one ? 0 : w*D.pt.a0;
  const int64_t io = kLcIo/w*w;   // (whole rows)
  auto pq = D.pt.q;
  DvceArray1D<float> d("lc_iod", (has & 3) ? std::min(n, io) : 0);
  HostArray1D<float> b("lc_io", (has & 3) ? std::min(n, io) : 0);
  int64_t o = at + kLcHd;
  for (int q = 0; q < 2; ++q) {
    if (!(has & (q + 1))) {continue;}
    for (int64_t c = 0; c < nm; c += io) {
      const int64_t m = std::min(io, n - c);
      if (m <= 0) {f.PackFlush(); continue;}
      const auto u = e[q];
      const int nr = u.size()/w;
      Kokkos::parallel_for("lc_io", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, m),
      KOKKOS_LAMBDA(const int64_t t) {   // (by line; not held: 0)
        const int p = pq((c + t)/w).p;
        d(t) = (p < nr) ? u(p*w + t % w) : 0.0f;
      });
      Kokkos::deep_copy(b, d);
      if (f.Packed()) {
        f.PackAdd(b.data(), z, D.nh, 1, m/D.nh, o + (s0 + c)*z);
        f.PackFlush();
      } else {
        put(b.data(), m*z, o + (s0 + c)*z);
      }
    }
    o += nt*z;
  }
  for (const auto &x : ex) {   // (every rank holds all lines' ends)
    const auto u = Kokkos::create_mirror_view_and_copy(HostMemSpace(), x);
    const int64_t nx = u.size();
    for (int64_t c = 0; c < nx; c += kLcIo) {
      const int64_t m = std::min(kLcIo, nx - c);
      if (D.me != 0 && !one) {f.PackFlush(); continue;}
      if (f.Packed()) {
        f.PackAdd(u.data() + c, sizeof(Real), m, 1, 1, o + c*sizeof(Real));
        f.PackFlush();
      } else {
        put(u.data() + c, m*sizeof(Real), o + c*sizeof(Real));
      }
    }
    o += nx*sizeof(Real);
  }
}

void RadiationVet::LcLagRead() {
  if (lc_rstf.empty()) {return;}
  LcData &D = *lcs;
  int64_t h[kLcHd/8], g[kLcHd/8] = {0};
  IOWrapper f;
  f.Open(lc_rstf.c_str(), IOWrapper::FileMode::read, lc_rst1);
  bool ok = f.Read_bytes_at(g, 1, kLcHd, lc_rsta, lc_rst1) == kLcHd && g[1] == 13 &&
            g[3] >= 0 && g[3] <= 4*30;
  if (ok) {   // (the file's choice of points)
    if (g[3] != D.pt.m) {LcHold(D, g[3]);}
    LcLagHead(D, lc_set, g[2], g[12] != 0, h);
    if (lc_rst1) {h[4] = g[4];}
    h[18] = g[18];   // (LcPts::k, below)
    // (below)
    if (!lc_rst1 && g[16] > 0 && g[16] <= g[9]) {h[15] = g[15]; h[16] = g[16];}
    ok = std::equal(h, h + kLcHd/8, g);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_CXX_BOOL, MPI_LAND, MPI_COMM_WORLD);
#endif
  if (!ok && D.me == 0) {
    std::printf(
        "<rad_vet> NOTE ray_lc: no stored light at this step's start: the restart file "
        "has no lag of the light on these lines, it starts settled\n");
  }
  // (written without the light before I^n beside its lag: this file's first step walks
  // both)
  const int kf = ok ? static_cast<int>(g[18]) : D.pt.k;
  if (kf != D.pt.k) {
    if (kf != 0) {
      LcFatal("the restart file holds the light before the last in " +
              std::to_string(kf) + " parts a stretch: <rad_vet>/ray_lc_past must be " +
              std::to_string(kf));
    }
    lc_np = vgd_tds.data();
  }
  lc_dim = ok && g[12] != 0;
  const int64_t wn = D.pt.Row()*D.nh, w = (4 + 2*kf)*static_cast<int64_t>(D.nh),
                n = w*D.pt.n;
  const int64_t nt = lc_rst1 ? n : w*D.pt.na, s0 = lc_rst1 ? 0 : w*D.pt.a0;
  const IOWrapperSizeT z = sizeof(float);
  const int64_t io = kLcIo/w*w;
  // the own points' runs: the first here, the first in the file, how many.  Where the
  // file's lines were dealt to another number of leaves, line by line
  std::vector<std::array<int64_t, 3>> run = {{0, s0/w, D.pt.n}};
  if (ok && (g[15] != D.nru || g[16] != D.ng)) {
    const int nlg = D.lns.size();
    std::vector<int> od, lf, np(nlg, 0);
    ok = g[16] <= nlg &&
         LcDeal(D.lns, D.nsg, D.n3, static_cast<int>(g[16]), od, lf) == g[15];
    if (!ok) {LcFatal("the restart file's light lies in another order of lines");}
    auto p0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), D.pt.p0);
    for (int l = 0; l < D.nl; ++l) {np[D.lid[l]] = p0(l+1) - p0(l);}
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, np.data(), nlg, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    std::vector<int64_t> at(nlg, 0);
    int64_t t = 0;
    for (int l : od) {at[l] = t; t += np[l];}
    run.clear();
    for (int l = 0; l < D.nl; ++l) {
      const int64_t a = at[D.lid[l]], m = p0(l+1) - p0(l);
      if (!run.empty() && run.back()[1] + run.back()[2] == a) {
        run.back()[2] += m;
      } else {
        run.push_back({p0(l), a, m});
      }
    }
    if (D.me == 0) {
      std::printf(
          "<rad_vet> ray_lc: the restart file's light is of %d leaves, here are %d: "
          "read line by line\n",
          static_cast<int>(g[16]), D.ng);
    }
  }
  auto pq = D.pt.q;
  HostArray1D<float> b("lc_io", (ok && (g[2] & 3)) ? std::min(n, io) : 0);
  DvceArray1D<float> d("lc_iod", b.size());
  int64_t o = lc_rsta + kLcHd;
  for (int q = 0; q < 2 && ok; ++q) {
    if (!(g[2] & (q + 1))) {continue;}
    const RayArr5D &x = q ? vgd_tdo : vgd_tds;
    if (n > 0 && x.is_allocated()) {
      DvceArray1D<float> e = LcLagMem(wn*D.pt.n);
      for (const auto &r : run) {
        for (int64_t y = 0; y < r[2]*w; y += io) {
          const int64_t m = std::min(io, r[2]*w - y), c = r[0]*w + y;
          if (f.Read_bytes_at(b.data(), 1, m*z, o + (r[1]*w + y)*z, lc_rst1) != m*z) {
            LcFatal("the light's lag in the restart file is not complete");
          }
          Kokkos::deep_copy(d, b);
          Kokkos::parallel_for("lc_io", Kokkos::RangePolicy<DevExeSpace,
                               Kokkos::IndexType<int64_t>>(0, m),
          KOKKOS_LAMBDA(const int64_t t) {e(pq((c + t)/w).p*wn + t % w) = d(t);});
        }
      }
      lc_lags.push_back({x, e, D.pt.m});   // (all rows)
    }
    o += nt*z;
  }
  for (int q = 0; q < 2 && ok; ++q) {
    if (!(g[2] & (4 << q))) {continue;}
    const auto x = LcEnds(q ? vgd_tdo : vgd_tds, true);
    const auto u = Kokkos::create_mirror_view(x);
    const int64_t nx = u.size();
    for (int64_t c = 0; c < nx; c += kLcIo) {
      const IOWrapperSizeT m = std::min(kLcIo, nx - c)*sizeof(Real);
      if (f.Read_bytes_at(u.data() + c, 1, m, o + c*sizeof(Real), lc_rst1) != m) {
        LcFatal("the light at the x1 ends in the restart file is not complete");
      }
    }
    Kokkos::deep_copy(x, u);
    o += nx*sizeof(Real);
  }
  f.Close(lc_rst1);
}

}  // namespace radvet
