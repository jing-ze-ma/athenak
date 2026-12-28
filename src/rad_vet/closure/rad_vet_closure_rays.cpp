//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_rays.cpp
//! \brief the closure of a cell (D, h+-, k+, C1) from the moments of the ray sweeps;
//! the ray cut below which the closure is the diffusion limit.
//!
//!  called from: rad_vet_closure.cpp (HrShapes), rays/ray_source.cpp,
//!  rays/lc_closure.cpp (HrShapes)
//!  calls into: rad_vet_closure.cpp (PredictState), rays/ray_source.cpp (VetRaySource),
//!  rad_vet_init.cpp (DevArgs)

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCut
//! \brief clean_ray_cut: first swept shell vray_icut, below the lowest one with a share
//! of the rays (RayShares); below it the closure is the diffusion limit (ThickI, error
//! O(R^2), R = |grad S|/(chi S)).  Both follow the state in every build: a rule that
//! counts builds or shells would make the closure depend on dt.  Never below the setup's
//! bound cln_rcut_lo (RayHeadCut)

void RadiationVet::RayCut() {
  vray_icut = 0;
  if (!cln_rcut_on || !cln_init) return;
  int want = std::min(RayShares(), pmy_pack->pmesh->mesh_indcs.nx1 - 2);
  if (want < cln_rcut_lo) {
    if (global_variable::my_rank == 0 && !cln_rcut_lw) {
      std::cout << "### WARNING <rad_vet> ray cut cycle " << pmy_pack->pmesh->ncycle
                << ": shell " << want << " wanted, held at " << cln_rcut_lo
                << " (ray_cut_floor: no ray band below it)" << std::endl;
    }
    cln_rcut_lw = true;
    want = cln_rcut_lo;
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && cln_rcut != want) {
    std::cout << "CLEAN ray cut cycle " << pmy_pack->pmesh->ncycle << " shell "
              << cln_rcut << " -> " << want << " (rays alone from " << vray_iall << ")"
              << std::endl;
  }
  cln_rcut = want;
  pin_rcut_->SetInteger("rad_vet", "ray_cut_now", cln_rcut);
  vray_icut = cln_rcut;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::RayShares
//! \brief the rays' share s of every shell of the mesh (vray_shr), the rest is the
//! diffusion limit's; vray_iall: s = 1 from there up.  Returns the first shell to sweep:
//! 10 optical depths below the lowest one with s > 0, at least two shells (the first
//! swept one takes another foot, and the light entering there is the diffusion limit's:
//! where the start moves neither may reach a shell with a share).
//! A shell that changed over at once left an error of first order in time.
//! Of all columns: R the largest (1 - t/ray_cut_thick) |grad S|/(chi S) of the shell (0
//! for t >= ray_cut_thick: the thick cell keeps the thick flux), t the smallest optical
//! depth of a cell.  E: R of the shell or what reaches it from the others, R e^-tau; the
//! open top, and an open bottom, count as R = 1 (uniform gas too shines out there).
//! s = q^2, q = (1 - (r/E)^2)/(1 - r^2) in [0, 1], r^2 = ray_cut_r^2/2: no kink where a
//! shell begins to take rays, the part left out (1 - s) E^2 <= ray_cut_r^2 everywhere,
//! the rays alone for E >= 1.  Maxima over cells: the same in every layout
//! ray_cut_err = e > 0: one cell does not hold the whole star's cut down (some
//! hundred cells of evacuated plumes among millions, deep in opaque gas).  The limit's
//! error in K/J is .2 R^2 at most, R^2 of the slope of S (R .002 to .5 in single cells of
//! an evolved star; ray_lc's own error there is 4e-4 and more), its curvature and the
//! gas' motion (cell below).  R of the shell is the area mean <R^4>^(1/4), R^2 <= 10/3
//! (K/J from 1/3 to 1), t = - ln <e^-t>, the light that passes the shell.  The part left
//! out is .2 R^2 (1 - s) < .4 r^2: r^2 = e/.4 keeps the shell's rms error below e

int RadiationVet::RayShares() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1;
  const int nk = indcs.nx3, nj = indcs.nx2, nmb = pmy_pack->nmb_thispack;
  const int nf = pm->three_d ? 3 : (pm->multi_d ? 2 : 1), nx1 = pm->mesh_indcs.nx1;
  SolveArgs x = MakeArgs();
  auto cs_ = vray_cs;
  const Real thk = cln_rcut_thick;
  const bool err = (cln_rcut_err > 0.0), mov = err && cs_.extent_int(1) > 4;
  auto x3v = pmy_pack->pcoord->x3v;
  // a cell's optical depth along r, its chi and (|grad S|/S)^2; err: chi^2 R^2, R^2 the
  // largest of |grad S|^2/(chi S)^2 and 2/3 |q_ab|, q the traceless part of
  //   M = S''/(chi^2 S) + 10 b b - 5/2 (b g + g b) - 2 (b' + b'^T)/chi, g = S'/(chi S),
  // b = v/c: the light to second order in the free path and v/c, K/J - 1/3 = 2/15 q
  // (S'' along the three axes; the time derivative comes in at third order)
  auto cell = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &tc,
                            Real &chi) {
    chi = exp(cs_(m,0,k,j,i));
    tc = chi*(x.x1f(m,i+1) - x.x1f(m,i));
    Real r2 = 0.0, q[3][3] = {}, g[3] = {}, b[3] = {}, e[3][3];
    if (mov) {
      ThickFrame(x, x3v, m, k, j, i, e);
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {b[a] += e[a][c]*cs_(m,2+c,k,j,i);}
      }
    }
    for (int dir = 0; dir < nf; ++dir) {
      const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
      Real gm = 0.0, h[2] = {}, u[2] = {};
      for (int up = 0; up < 2; ++up) {
        const int s = up ? 1 : -1, kn = k + s*dk, jn = j + s*dj, in = i + s*di;
        if (IsBoundaryFace(x, dir, m, k + up*dk, j + up*dj, i + up*di)) continue;
        h[up] = x.dxf[dir](m,k+up*dk,j+up*dj,i+up*di);
        const Real d = cs_(m,1,kn,jn,in) - cs_(m,1,k,j,i);
        gm = fmax(gm, fabs(d)/h[up]);
        // (over chi's geometric mean at the face)
        if (err) {u[up] = s*d/h[up]*exp(0.5*(cs_(m,0,k,j,i) - cs_(m,0,kn,jn,in)));}
      }
      r2 += gm*gm;
      if (!err || !(h[0] > 0.0 && h[1] > 0.0)) continue;
      g[dir] = 0.5*(u[0] + u[1]);
      q[dir][dir] += 2.0*(u[1] - u[0])/(h[0] + h[1]) + SQR(g[dir]);
      for (int a = 0; mov && a < 3; ++a) {
        Real d = 0.0;
        for (int c = 0; c < 3; ++c) {
          d += e[a][c]*(cs_(m,2+c,k+dk,j+dj,i+di) - cs_(m,2+c,k-dk,j-dj,i-di));
        }
        d *= 2.0*chi/(h[0] + h[1]);
        q[dir][a] -= d;
        q[a][dir] -= d;
      }
    }
    if (!err) return r2;
    for (int a = 0; a < 3; ++a) {
      for (int c = 0; c < 3; ++c) {
        q[a][c] += 10.0*SQR(chi)*b[a]*b[c] - 2.5*chi*(b[a]*g[c] + g[a]*b[c]);
      }
    }
    const Real tr = (q[0][0] + q[1][1] + q[2][2])/3.0;
    for (int a = 0; a < 3; ++a) {
      for (int c = 0; c < 3; ++c) {
        r2 = fmax(r2, 2.0/3.0*fabs(q[a][c] - ((a == c) ? tr : 0.0)));
      }
    }
    return r2;
  };
  // a: R and - t of every shell of the mesh
  std::vector<Real> a(2*nx1, -std::numeric_limits<Real>::max());
  if (cln_rcut_err > 0.0) {
    DvceArray1D<int> x0("cln_shr_x0", nmb);
    auto x0h = Kokkos::create_mirror_view(x0);
    for (int m = 0; m < nmb; ++m) {
      x0h(m) = n1*static_cast<int>(pm->lloc_eachmb[pmy_pack->gids + m].lx1);
    }
    Kokkos::deep_copy(x0, x0h);
    auto area = x.area[0];
    std::vector<Real> v;
    repro::ShellSums("cln_shr_s", 3, nx1, nmb, ks, indcs.ke, js, indcs.je, 0, nx1 - 1,
    KOKKOS_LAMBDA(const int n, const int m, const int k, const int j, const int l) {
      const int i = is + l - x0(m);
      if (i < is || i >= is + n1) return static_cast<Real>(0.0);
      const Real w = area(m,k,j,i);
      if (n == 2) return w;
      Real tc, chi;
      const Real g2 = cell(m, k, j, i, tc, chi), r2 = g2/SQR(chi);
      return w*((n == 0) ? SQR(fmin(r2, 10.0/3.0)) : exp(-tc));
    }, v, true);
    for (int l = 0; l < nx1; ++l) {
      a[2*l] = std::sqrt(std::sqrt(v[l]/v[2*nx1 + l]));
      a[2*l + 1] = std::max(std::log(v[nx1 + l]/v[2*nx1 + l]), static_cast<Real>(-700.0));
    }
  } else {
    DvceArray2D<Real> q(Kokkos::view_alloc("cln_shr_q", Kokkos::WithoutInitializing),
                        nmb*n1, 2);
    Kokkos::parallel_for("cln_shr_r", Kokkos::TeamPolicy<>(DevExeSpace(), nmb*n1,
                                                           Kokkos::AUTO),
    KOKKOS_LAMBDA(TeamMember_t tm) {
      const int b = tm.league_rank(), m = b/n1, i = is + b % n1;
      Real r = 0.0, t = 0.0;
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(tm, nk*nj),
      [&](const int c, Real &rm, Real &tn) {
        Real tc, chi;
        const Real r2 = cell(m, ks + c/nj, js + c % nj, i, tc, chi);
        const Real w = (thk > 0.0) ? fmax(1.0 - tc/thk, 0.0) : 1.0;
        rm = fmax(rm, w*sqrt(r2)/chi);
        tn = fmin(tn, tc);
      }, Kokkos::Max<Real>(r), Kokkos::Min<Real>(t));
      q(b,0) = r;
      q(b,1) = -t;
    });
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), q);
    for (int m = 0; m < nmb; ++m) {
      const int l0 = n1*static_cast<int>(pm->lloc_eachmb[pmy_pack->gids + m].lx1);
      for (int i = 0; i < n1; ++i) {
        for (int v = 0; v < 2; ++v) {
          a[2*(l0 + i) + v] = std::max(a[2*(l0 + i) + v], h(m*n1 + i,v));
        }
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, a.data(), 2*nx1, MPI_ATHENA_REAL, MPI_MAX,
                  MPI_COMM_WORLD);
#endif
  }
  // the top is open, or a wall the light of before the step may come back from (S does not
  // tell): a step of S there, R >= 1
  // (ray_cut_err: the largest error, K/J 1 for 1/3, as the cells' bound above; with R = 1
  // every thin shell below the top kept a part 1 - s ~ 1e-9 ... 1e-5 of the limit)
  const Real rtop = (cln_rcut_err > 0.0) ? std::sqrt(10.0/3.0) : 1.0;
  a[2*nx1 - 2] = std::max(a[2*nx1 - 2], rtop);
  // an open bottom (a bath, or nothing, comes in) is such a step too: the limit's half
  // range takes the middle of the end cell for the wall and loses its half depth
  if (VetBcEmit()) {a[0] = std::max(a[0], rtop);}
  // (between two shells' centres half of each depth; a holds - t)
  auto hop = [&](const int l) {return std::exp(0.5*(a[2*l + 1] + a[2*l + 3]));};
  for (int l = nx1 - 2; l >= 0; --l) {a[2*l] = std::max(a[2*l], a[2*l + 2]*hop(l));}
  for (int l = 1; l < nx1; ++l) {a[2*l] = std::max(a[2*l], a[2*l - 2]*hop(l - 1));}
  const Real r2 = (cln_rcut_err > 0.0) ? 2.5*cln_rcut_err : 0.5*SQR(cln_rcut_r);
  HostArray1D<Real> hs("vray_shr", nx1);
  int lo = nx1, all = 0;
  for (int l = 0; l < nx1; ++l) {
    const Real e2 = SQR(a[2*l]);
    const Real u = (e2 > r2) ? std::min((1.0 - r2/e2)/(1.0 - r2), 1.0) : 0.0;
    hs(l) = u*u;
    if (hs(l) > 0.0) {lo = std::min(lo, l);}
    if (hs(l) < 1.0) {all = l + 1;}
  }
  if (vray_shr.extent_int(0) != nx1) {vray_shr = DvceArray1D<Real>("vray_shr", nx1);}
  Kokkos::deep_copy(vray_shr, hs);
  vray_iall = all;
  int l = lo;
  for (Real d = 0.0; l > 0 && (d < 10.0 || lo - l < 2); --l) {d -= a[2*l - 1];}
  return l;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayHeadCut
//! \brief before the rays' band and tables are sized (RaySetup): with a geometric head
//! (mesh/x1_head_*) the cut's lower bound cln_rcut_lo = its cells + ray_cut_pad, if every
//! shell below it takes no rays (RayShares) in the current state and a restart file's cut
//! is not below it; else 0 (every shell sized) and a warning.  A restart takes its file's
//! bound

void RadiationVet::RayHeadCut() {
  Mesh *pm = pmy_pack->pmesh;
  cln_rcut_lo = 0;
  const int nh = pm->X1HeadCells();
  if (nh <= 0 || !cln_rcut_on || !cln_init) return;
  const int lo = nh + cln_rcut_pad;
  const bool rst = (cln_rcut_lo_rst == lo);
  int stop = -1;
  if (!rst) {
    // the state's source in the build's work arrays, put back after
    auto kp = [](const DvceArray5D<Real> &a) {
      DvceArray5D<Real> b(Kokkos::view_alloc("cln_rcut_sv", Kokkos::WithoutInitializing),
                          a.layout());
      Kokkos::deep_copy(b, a);
      return b;
    };
    const DvceArray5D<Real> siw = kp(iw), sop = kp(opac), sob = kp(cln_opb);
    const bool it = cln_iwiter, os = cln_opsaved;
    PredictState();
    auto iw_ = iw;
    auto op_ = opac;
    auto &id = pm->mb_indcs;
    par_for("cln_headcut", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      iw_(m,VET_IW_KT,k,j,i) = op_(m,VET_OP_T,k,j,i);
    });
    // (before the first build vray_cs is a shape only, MemArenaTail: its own memory here)
    const DvceArray5D<Real> cs = vray_cs;
    if (cs.data() == nullptr) {
      vray_cs = DvceArray5D<Real>("vray_cs", cs.extent(0), cs.extent(1), cs.extent(2),
                                  cs.extent(3), cs.extent(4));
    }
    VetRaySource(false);
    stop = RayShares();
    vray_cs = cs;
    Kokkos::deep_copy(iw, siw);
    Kokkos::deep_copy(opac, sop);
    if (sob.size() == cln_opb.size()) {Kokkos::deep_copy(cln_opb, sob);}
    cln_iwiter = it;
    cln_opsaved = os;
  }
  if (rst || (stop >= lo && (cln_rcut < 0 || cln_rcut >= lo))) {
    cln_rcut_lo = lo;
    pin_rcut_->SetInteger("rad_vet", "ray_cut_floor", lo);
  }
  if (global_variable::my_rank != 0) return;
  if (cln_rcut_lo > 0) {
    std::cout << "<rad_vet> ray cut: no ray band or tables below shell " << lo
              << " (head " << nh << " + ray_cut_pad " << cln_rcut_pad << "; "
              << (rst ? std::string("the restart file's") :
                        "the state's lowest shell with rays " + std::to_string(stop))
              << ")" << std::endl;
  } else {
    std::cout << "### WARNING <rad_vet> ray cut: the head's " << nh
              << " cells keep their ray band: the state's lowest shell with rays " << stop
              << " or the file's cut " << cln_rcut << " lies below shell " << lo
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrShapes
//! \brief the cells' half-range sums per face family into cln_fray (cubed sphere:
//! the rays' flux factor about the families in the frame of y, RayFlux)

void RadiationVet::HrShapes() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  {
    const bool cub = pmy_pack->pmesh->use_cubed_sphere;
    RV_REALLOC(cln_fray, nmb, 3, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
    auto g_ = cln_fray;
    auto cs = cln_s;
    if (cub) {
      const SolveArgs *px = DevArgs(MakeArgs(), 5);
      par_for("cln_hr_gdcs", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je,
              id.is, id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real s[3], h[3], q[3][3];
        for (int c = 0; c < 3; ++c) s[c] = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
        RayFlux(*px, m, k, j, i, s, h);
        CsFrame(*px, m, k, j, i, q);
        for (int c = 0; c < 3; ++c) {
          g_(m,c,k,j,i) = q[c][0]*h[0] + q[c][1]*h[1] + q[c][2]*h[2];
        }
      });
      return;
    }
    par_for("cln_hr_gd", DevExeSpace(), 0, nmb - 1, 0, 2, id.ks, id.ke, id.js, id.je,
            id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int c, const int k, const int j, const int i) {
      g_(m,c,k,j,i) = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
    });
    return;
  }
}

}  // namespace radvet
