//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_rays.cpp
//! \brief the closure of a cell (D, h+-, k+, C1) from the moments of the ray sweeps;
//! the ray cut below which the closure is the diffusion limit.

#include <algorithm>
#include <cstdio>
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
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_book_sph.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCut
//! \brief clean_ray_cut: first swept shell vray_icut, below the lowest one with a share
//! of the rays (RayShares); below it the closure is the diffusion limit (ThickI, error
//! O(R^2), R = |grad S|/(chi S)).  Both follow the state in every build: a rule that
//! counts builds or shells would make the closure depend on dt.  Never below the setup's
//! bound cln_rcut_lo (ScHeadCut)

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
//! open top counts as R = 1 (uniform gas too shines out there).
//! s = q^2, q = (1 - (r/E)^2)/(1 - r^2) in [0, 1], r^2 = ray_cut_r^2/2: no kink where a
//! shell begins to take rays, the part left out (1 - s) E^2 <= ray_cut_r^2 everywhere,
//! the rays alone for E >= 1.  Maxima over cells: the same in every layout
//! ray_cut_err = e > 0: one cell does not hold the whole star's cut down (t9: 305 cells of
//! evacuated plumes among 5e6, 1e4 optical depths deep).  The limit's error in K/J is .2
//! R^2 at most, R^2 of the slope of S (dense rays through single cells of an evolved t9,
//! R .002 to .5; ray_trk's own error there is 4e-4 and more), its curvature and the gas'
//! motion (cell below).  R of the shell is the area mean <R^4>^(1/4), R^2 <= 10/3 (K/J
//! from 1/3 to 1), t = - ln <e^-t>, the light that passes the shell.  The part left out
//! is .2 R^2 (1 - s) < .4 r^2: r^2 = e/.4 keeps the shell's rms error below e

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
  // the top is open (no ray cut with a reflecting one): a step of S there, R >= 1
  // (ray_cut_err: the largest error, K/J 1 for 1/3, as the cells' bound above; with R = 1
  // every thin shell below the top kept a part 1 - s ~ 1e-9 ... 1e-5 of the limit)
  const Real rtop = (cln_rcut_err > 0.0) ? std::sqrt(10.0/3.0) : 1.0;
  a[2*nx1 - 2] = std::max(a[2*nx1 - 2], rtop);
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
//! \fn void RadiationVet::RayCutShare
//! \brief for the closure (ClosureFromSc): the rays of a swept shell with a share s < 1
//! (RayShares) become s I + (1 - s) ThickI of their own J and H: the share takes the
//! shape alone.  With the state's F the light held its own past: at a face weight w = 1
//! the cell F is c E times the last closure's H/J, so (1 - s) of the flux followed it a
//! step late (order_time_w, w1: first order in time).  The stored light (HrTdKeep) is the
//! swept one

void RadiationVet::RayCutShare() {
  if (!vgd_on || !cln_rcut_on || vray_icut >= vray_iall) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1, n = vgd_n;
  const int og = vgd_w - indcs.ng, ok = vgd_w - ks, cut = vray_icut;
  const int nj = indcs.nx2, nk = indcs.nx3;
  const bool lev = (vgd_nb1 > 1);
  const int i0 = lev ? 0 : cut, ni = (lev ? n1 : std::min(vray_iall, n1)) - i0;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  // ray_local: sp (locf 1) the directions' own components; cs (2) each cell's frame
  const bool loc = (vgd_locf == 1), lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  auto x3v = pmy_pack->pcoord->x3v;
  auto xf_ = vgd_x1f;
  auto s_ = vray_shr;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 5);
  // (one team per cell, as cln_gd_thk)
  const int tsz =
      std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace> ? 1 : 32;
  Kokkos::parallel_for("cln_gd_shr", Kokkos::TeamPolicy<>(DevExeSpace(),
                       pmy_pack->nmb_thispack*nk*nj*ni, tsz),
  KOKKOS_LAMBDA(TeamMember_t tm) {
    const int t = tm.league_rank(), i = is + i0 + t % ni, j = js + (t/ni) % nj;
    const int k = ks + (t/(ni*nj)) % nk, m = t/(ni*nj*nk);
    const int l = (lev ? (xf_(m) >> 3)*n1 : 0) + i - is;
    const Real s = s_(l);
    if (l < cut || !(s < 1.0)) return;
    Real e[3][3];
    ThickFrame(*px, x3v, m, k, j, i, e);
    // (ray_local: the directions' own components, the frame the identity)
    for (int b = 0; b < 3 && loc; ++b) {
      for (int c = 0; c < 3; ++c) {e[b][c] = (b == c) ? 1.0 : 0.0;}
    }
    const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
    Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    if (lcs) {ScLocCsCell(cr_, lp_, m, k+ok, j+og, ec);}
    Real jr = 0.0, h1 = 0.0, h2 = 0.0, h3 = 0.0;   // (the rays' J and H, dir_'s frame)
    Kokkos::parallel_reduce(Kokkos::TeamThreadRange(tm, n),
    [&](const int d, Real &sj, Real &s1, Real &s2, Real &s3) {
      const Real a = dir_(d,3)*r.p[d*r.s];
      sj += a;
      s1 += a*dir_(d,0);
      s2 += a*dir_(d,1);
      s3 += a*dir_(d,2);
    }, jr, h1, h2, h3);
    Real hv[3] = {h1, h2, h3}, f[3];
    if (lcs) {ScLocToCart(h1, h2, h3, ec, hv);}
    for (int b = 0; b < 3; ++b) {f[b] = e[b][0]*hv[0] + e[b][1]*hv[1] + e[b][2]*hv[2];}
    Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n), [&](const int d) {
      Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
      if (lcs) {ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nv);}
      r.p[d*r.s] = s*r.p[d*r.s] + (1.0 - s)*ThickI(e, f, jr, 1.0, nv);
    });
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScHeadCut
//! \brief before the rays' band and tables are sized (ScInit): with a geometric head
//! (mesh/x1_head_*) the cut's lower bound cln_rcut_lo = its cells + ray_cut_pad, if every
//! shell below it takes no rays (RayShares) in the current state and a restart file's cut
//! is not below it; else 0 (every shell sized) and a warning.  A restart takes its file's
//! bound

void RadiationVet::ScHeadCut() {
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
//! \fn void RadiationVet::ClosureFromSc
//! \brief closure from the ray intensities, mu_b = n . e_b in the cell's basis:
//! J = <I>, K_bc = <I mu_b mu_c>, H+-_b = <I mu_b> over mu_b >< 0, K+^d_b = <I mu_b mu_d>
//! over mu_d > 0, C1 = <|I - S|>/J. Cubed sphere: Cartesian D, half ranges about the
//! family normals

void RadiationVet::ClosureFromSc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int n = vgd_n, og = vgd_w - indcs.ng, ok = vgd_w - ks;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  // ray_local: dir_ holds the cell's own components; sp (locf 1) in (e_r, e_theta,
  // e_phi), cs (2) in the cell's panel frame (rays/sc_loc_frame.hpp)
  const bool loc = (vgd_locf == 1), lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  auto cw_ = vgd_cs;
  auto x2v = pmy_pack->pcoord->x2v;
  auto bv_ = vray_bf;   // (the gas's beta: ScGam)
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  auto x3v = pmy_pack->pcoord->x3v;
  auto iw_ = iw;
  auto cs = cln_s;
  auto valid = cln_v;
  Real ray_min = cln_raymin;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  const bool kp = cs.extent_int(1) > kb + 8;   // k+
  // Cartesian slab: the raw moments J, K, H also into vet_cell (outputs)
  const bool slb = (vgd_slab == 1);
  // (ray_fvc, the slab, sp and cs alike: the walk booked the face sums into cs; kept)
  const bool wfs = slb || vgd_fvc;
  // (ray_local_jout: the same raw moments of the local rays, output only)
  const bool jo = vgd_loc_jo;
  if (jo && vet_cell.extent_int(0) < pmy_pack->nmb_thispack) {
    vet_cell = DvceArray5D<Real>("vet_cell", pmy_pack->nmb_thispack, VETRAY_NC,
                                 indcs.nx3 + 2*indcs.ng, indcs.nx2 + 2*indcs.ng,
                                 indcs.nx1 + 2*indcs.ng);
  }
  const bool bok = cln_book;
  // dbg_fvc_wire: what this closure leaves for the replaced path to fill (the face slots
  // RayFaceSums would write; on the slab with ray_book the book sweep's cell moments) is
  // NaN, so a row that reads it fails (the walk's books are taken from cs below)
  const bool wpn = fvc_wire;
  const Real wnan = std::numeric_limits<Real>::quiet_NaN();
  const int bjc = (cln_book && vgd_bks != nullptr) ? 2 : 0;
  DvceArray2D<Real> bcv;
  DvceArray3D<Real> bvf;
  DvceArray1D<int> bvk, bved;
  int bnc = 1, bc2 = 1, bwb = 0;
  if (bjc == 2) {
    bcv = vgd_bks->cov;
    bvf = vgd_bks->vf;
    bvk = vgd_bks->vk;
    bved = vgd_bks->ved;
    bwb = vgd_w;
    bc2 = indcs.nx2 + 2*vgd_w;
    bnc = (indcs.nx3 + 2*vgd_w)*bc2;
  }
  auto vc_ = vet_cell;
  const bool vcw = (vc_.extent_int(0) > 0);   // (unmade: no output reads it)
  SolveArgs x = MakeArgs();
  ScSlabArgs(x);
  // args in device memory, as RayFaceSums
  cln_gdx = DevArgs(x, 3);
  const SolveArgs *px = cln_gdx;
  // clean_ray_cut: below the cut vgd_i holds the diffusion limit
  if (vgd_on && vray_icut > 0) {
    const Real ic = 1.0/c_light;
    // one team per cell, lanes along the directions: contiguous stores;
    // several levels: each block its own cut cells (ScCutSet)
    const bool lev = (vgd_nb1 > 1);
    auto lcv_ = vgd_lcv;
    const int nc = lev ? indcs.nx1 : vray_icut, nj = je - js + 1, nk = ke - ks + 1;
    const int tsz =
        std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace> ? 1 : 32;
    Kokkos::parallel_for("cln_gd_thk",
                         Kokkos::TeamPolicy<>(DevExeSpace(), (nmb1 + 1)*nk*nj*nc, tsz),
    KOKKOS_LAMBDA(TeamMember_t tm) {
      const int t = tm.league_rank(), i = is + t % nc, j = js + (t/nc) % nj;
      const int k = ks + (t/(nc*nj)) % nk, m = t/(nc*nj*nk);
      if (lev && i - is >= lcv_(m)) return;
      const SolveArgs &x = *px;
      Real e[3][3];   // the cell's frame, F and E once, not per direction
      ThickFrame(x, x3v, m, k, j, i, e);
      for (int b = 0; b < 3 && loc; ++b) {
        for (int c = 0; c < 3; ++c) {e[b][c] = (b == c) ? 1.0 : 0.0;}
      }
      const Real f[3] = {iw_(m,VET_IW_F1,k,j,i), iw_(m,VET_IW_F2,k,j,i),
                         iw_(m,VET_IW_F3,k,j,i)}, en = iw_(m,VET_IW_EN,k,j,i);
      const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
      Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
      if (lcs) {ScLocCsCell(cr_, lp_, m, k+ok, j+og, ec);}
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n), [&](const int d) {
        Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        if (lcs) {ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nv);}
        r.p[d*r.s] = ThickI(e, f, en, ic, nv);
      });
    });
  }
  RayCutShare();
  auto gdl = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    // spherical polar only: other meshes hold no angle arrays
    const Real st = x.sph ? sin(x2v(m,j)) : 0.0, ct = x.sph ? cos(x2v(m,j)) : 0.0;
    const Real sp = x.sph ? sin(x3v(m,k)) : 0.0, cp = x.sph ? cos(x3v(m,k)) : 0.0;
    const Real s0 = exp(cw_(m,1,k+ok,j+og,i));
    // cubed sphere: Cartesian D, half ranges about the families n_d
    Real nd[3][3];
    if (x.cub) CsFamily(x, m, k, j, i, nd);
    Real q[CLN_N] = {0.0}, hp[3] = {0.0}, hm[3] = {0.0};   // q in registers
    Real hs[3] = {0.0, 0.0, 0.0};   // (cs: the set's half moments about the families)
    Real qm[9] = {0.0};   // cs: k- (CLN_KMC)
    const DirRow r = ScDirRow(vi_, m, k+ok, j+og, i);
    Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    if (lcs) {ScLocCsCell(cr_, lp_, m, k+ok, j+og, ec);}
    for (int d = 0; d < ((bok && slb) ? 0 : n); ++d) {
      Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
      if (loc) {ScLocCart(dir_(d,0), dir_(d,1), dir_(d,2), st, ct, sp, cp, nx, ny, nz);}
      if (lcs) {
        Real nc[3];
        ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nc);
        nx = nc[0];
        ny = nc[1];
        nz = nc[2];
      }
      Real mu[3] = {nx*st*cp + ny*st*sp + nz*ct, nx*ct*cp + ny*ct*sp - nz*st,
                    -nx*sp + ny*cp}, nu[3];
      for (int b = 0; b < 3 && loc; ++b) {mu[b] = dir_(d,b);}
      for (int b = 0; b < 3; ++b) {
        if (!x.sph) mu[b] = lcs ? ((b == 0) ? nx : ((b == 1) ? ny : nz)) : dir_(d,b);
        nu[b] = x.cub ? nx*nd[b][0] + ny*nd[b][1] + nz*nd[b][2] : mu[b];
      }
      const Real nv[3] = {nx, ny, nz};
      const Real iv = r[d];
      const Real a = dir_(d,3)*iv;
      const Real ao = a;   // x1: I_o
      q[CLN_J] += a;
      for (int b = 0; b < 3; ++b) {
        q[CLN_D11+b] += a*mu[b]*mu[b];
        const Real ab = (b == 0) ? ao : a;
        if (!(nu[b] > 0.0)) {
          hm[b] += ab*nu[b];
          for (int c = 0; c < 3 && x.cub; ++c) qm[3*b+c] += ab*mu[c]*nu[b];
          continue;
        }
        hp[b] += ab*nu[b];
        hs[b] += dir_(d,3)*nu[b];
        for (int c = 0; c < 3 && kp; ++c) q[kb+3*b+c] += ab*mu[c]*nu[b];
      }
      for (int c = 0; c < 3 && !x.cub && !(nu[0] > 0.0); ++c) {
        q[CLN_KMX+c] += ao*mu[c]*nu[0];
      }
      q[CLN_D11+3] += a*mu[0]*mu[1];
      q[CLN_D11+4] += a*mu[0]*mu[2];
      q[CLN_D11+5] += a*mu[1]*mu[2];
      // (a moving gas: the direction's own S Gamma^-4)
      q[CLN_C1] += dir_(d,3)*fabs(iv - s0*ScGam4(bv_, dop_, m, k, j, i, nx, ny, nz));
    }
    // (cubed sphere: each cell's half ranges about its own family vector hold the
    // isotropic half moment 1/4: the set is not symmetric about a family vector (a cell's
    // isotropic half range 0.2488 .. 0.2544, varying cell to cell), so two cells' halves
    // across a face did not cancel for an isotropic field (geo_exact_cs uniform_w).  The
    // correction moves the set's own isotropic residue only, H+- += -+ I_m (1/4 - u),
    // u = sum_+ w nu (= -sum_- w nu), I_m = (H+ - H-)/(2 u) the halves' mean light:
    // H+ + H-, the rays' net flux (a moving gas's Doppler anisotropy, thin_share_moving),
    // is kept exactly; scaling both halves by 1/(4 u) scaled it too (cs df 3.1e-4 ->
    // 1.4e-3).  Port of 0a0aa9938's arithmetic, cs scope kept)
    for (int b = 0; b < 3; ++b) {
      // (lateral families only: the r family's half ranges meet the rays' own x1 boundary
      // fluxes, which hold the set's own half moment)
      const Real dh = (x.cub && b > 0 && hs[b] > 0.0) ?
                      0.5*(hp[b] - hm[b])/hs[b]*(0.25 - hs[b]) : 0.0;
      q[CLN_HP+b] = hp[b] + dh;
      q[CLN_HM+b] = hm[b] - dh;
    }
    if (bok && x.sph) {
      // the books' J (CLN_JR) and one-sided face fluxes; the tensor, the cell's half
      // ranges and C1 stay those of the light at the centre, over its own J.  Below the
      // cut, where no ray goes: the centre's all
      const int f0 = FiSlot(false);
      // (a thin cell: the light at its centre, which the books' track lengths only
      // estimate, direction by direction unevenly; a thick one: the books, whose J holds
      // E = J = S at a steady state; between, by the cell's depth across x1)
      const Real tau = exp(cw_(m,0,k+ok,j+og,i))*(x.x1f(m,i+1) - x.x1f(m,i));
      const Real gt = (bjc == 1) ? -expm1(-tau) : 1.0;
      Real jb = (cs(m,CLN_JR,k,j,i) > 0.0) ?
                gt*cs(m,CLN_JR,k,j,i) + (1.0 - gt)*q[CLN_J] : 0.0;
      // (2: the books' own error on the light at the centre, taken out)
      if (bjc == 2 && jb > 0.0 && bved(i) == 0) {
        const int kq = bvk(i), cb = m*bnc + (k - ks + bwb)*bc2 + j - js + bwb;
        const Real vf = bvf(kq,m,(k - ks + bwb)*bc2 + j - js + bwb);
        Real e = 0.0;
        for (int d = 0; d < n; ++d) {e += dir_(d,3)*r[d]*(bcv(kq*n + d, cb)/vf - 1.0);}
        jb = fmax(jb - e, 0.0);
      }
      const bool on = (jb > 0.0 && q[CLN_J] > 0.0);
      const Real f = on ? jb/q[CLN_J] : 1.0;
      for (int c = 0; c < f0; ++c) {
        if (CellMoment(c, kb)) {q[c] *= f;}
      }
      for (int b = 0; b < 3; ++b) {
        hp[b] *= f;
        hm[b] *= f;
        q[f0+2*b] = on ? cs(m,f0+2*b,k,j,i) : hm[b];
        q[f0+2*b+1] = on ? cs(m,f0+2*b+1,k,j,i) : hp[b];
      }
      q[f0+CLN_NFI] = on ? cs(m,f0+CLN_NFI,k,j,i) : 0.0;   // (the books' source)
    }
    if (bok && slb) {   // (the sweep has added them up, ScBookSweep)
      const int f0 = FiSlot(false);
      for (int c = 0; c < f0; ++c) {q[c] = CellMoment(c, kb) ? cs(m,c,k,j,i) : 0.0;}
      for (int c = 0; c < CLN_NFI; ++c) {q[f0+c] = cs(m,f0+c,k,j,i);}
      for (int b = 0; b < 3; ++b) {hp[b] = q[CLN_HP+b], hm[b] = q[CLN_HM+b];}
    }
    if (wpn) {   // (dbg_fvc_wire)
      for (int c = CLN_F2; c < KmSlot(kb); ++c) {
        if (c != CLN_JR) {q[c] = wnan;}
      }
      if (bok && slb) {   // (the book sweep did not run: its cell moments)
        for (int c = 0; c < CLN_F2; ++c) {q[c] = wnan;}
      }
    }
    q[CLN_JR] = q[CLN_J];
    // Cartesian slab: the face sums the sweep made (ScSlabFaceSum); ray_fvc: the walk's
    for (int c = 0; c < 4 && wfs; ++c) {
      q[CLN_F2+c] = cs(m,CLN_F2+c,k,j,i);
      q[CLN_FX+c] = cs(m,CLN_FX+c,k,j,i);
      q[CLN_F3+c] = cs(m,CLN_F3+c,k,j,i);
    }
    // (cs: StoreMoments writes CLN_F2 .. CLN_KP back; ray_fvc's high faces in CLN_FH
    // (seams, a MeshBlock's last cell) are the rows' too, kept with CLN_F1)
    for (int c = CLN_FH; c < CLN_KP && wfs && kb == CLN_KP; ++c) {
      if (c < cs.extent_int(1)) {q[c] = cs(m,c,k,j,i);}
    }
    for (int c = 0; c < 10 && (slb || jo) && vcw; ++c) {
      vc_(m,VETRAY_J+c,k,j,i) = (c == 0) ? q[CLN_J] : ((c < 7) ? q[CLN_D11+c-1]
                                                              : hp[c-7] + hm[c-7]);
    }
    // cells the rays leave dark take the fill's closure (a smooth share, StoreMoments)
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, iw_(m,VET_IW_EN,k,j,i), ray_min);
    for (int a = 0; a < 9 && x.cub; ++a) {   // k-, as StoreMoments' k+
      cs(m,CLN_KMC+a,k,j,i) = (cs(m,CLN_J,k,j,i) > 0.0) ? qm[a]/q[CLN_J] :
                              ((a%4 == 0) ? 1.0/6.0 : 0.0);
    }
  };
  SolveForK("cln_gd", nmb1, ks, ke, js, je, is, ie, gdl);
  HrShapes();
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
