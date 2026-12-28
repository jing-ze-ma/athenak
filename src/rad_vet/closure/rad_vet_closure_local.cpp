//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_local.cpp
//! \brief the closures that need no rays, for comparison with them.
//!
//! closure = m1 (Levermore 1984; Gonzalez, Audit & Huynh 2007; Skinner & Ostriker 2013):
//! the rows of E and F as with the rays, the light of a cell isotropic in the frame that
//! its own F/(c E) = f of the lab frame implies:
//!   D = (1 - x)/2 I + (3 x - 1)/2 n n,  x = (3 + 4 f^2)/(5 + 2 sqrt(4 - 3 f^2)),
//! a relation of the tensor T alone, so the same in the lab's and the gas's frame.  The
//! streaming share of a face takes the half ranges h+-, k+- of that light (M1Half, h+ +
//! h- = f, k+ + k- = D); it is turned on by |f_0| of the gas frame, and in a thin cell by
//! e^-tau (ThinG).  The lines' own measure, <|I - S|>, has no counterpart here.
//!
//! closure = fld: flux-limited diffusion.  In the frame of the gas
//!   F_0 = -c lambda grad E_0/chi,  lambda = L(R)/R,  L = coth R - 1/R,
//!   R = |grad E_0|/(chi E_0)                          (Levermore & Pomraning 1981),
//!   P_0/E_0 = (1 - x)/2 I + (3 x - 1)/2 n n,  x = lambda + (lambda R)^2,
//!   n = grad E_0/|grad E_0|
//! (dropped: dF_0/dt/c^2 and the acceleration of the frame).  The tensor D = P/E of the
//! lab frame, which the rest of the solve reads, is P_0's by the Lorentz transform, and
//! E_0/E with it.  The faces' diffusive flux is the central difference of E_0 with the
//! limiter of the face's own gradient; the gas carries v E + v.P by its mass flux
//! (FaceAdvect, FaceCross), and the cell's F is a E plus the mean of its faces' F_0.
//!
//! What the two do not claim: docs/vet_clean/SCHEME.md.
//!
//!  called from: rad_vet_closure.cpp (StageClosure), rad_vet_passes.cpp (PassClosure),
//!  rad_vet_facecoef.cpp, rad_vet_flux.cpp, rad_vet_params_closure.cpp
//!  calls into: rad_vet_bvals.cpp (GhostFill), rad_vet_facecoef.cpp, rad_vet_seam.cpp

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure_local.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadLocalClosure
//! \brief <rad_vet>/closure = vet (default; sc, its older name) | m1 | fld.  The keys of
//! the rays mean nothing without them: refused where the deck or the command line names
//! one, left aside with a note where a restart file does

void RadiationVet::ReadLocalClosure(ParameterInput *pin) {
  cln_loc = 0;
  if (!pin->DoesParameterExist("rad_vet", "closure")) return;
  const std::string s = pin->GetString("rad_vet", "closure");
  if (s == "vet" || s == "sc") return;
  if (s != "m1" && s != "fld") {
    std::cout << "### FATAL ERROR <rad_vet>/closure = '" << s << "': name vet, m1 or fld"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  cln_loc = (s == "m1") ? CLN_M1 : CLN_FLD;
  cln_cssc = pmy_pack->pmesh->use_cubed_sphere;
  const char *keys[] = {"ray_lc_ang", "ray_lc_nc", "ray_lc_npsi", "ray_lc_nta",
                        "ray_lc_old", "ray_lc_hold", "ray_lc_hold_r", "ray_lc_past",
                        "ray_lc_leaves", "ray_lc_shell", "ray_lc_rim_now", "ray_lc_store",
                        "ray_cut_err", "ray_cut_floor", "ray_cut_now", "ray_cut_pad",
                        "ray_cut_r", "ray_cut_thick", "ray_td_base", "rays_td_init",
                        "hrflux_rays_td_init", "closure_ray_min", "closure_redo_min",
                        "closure_w_c0", "closure_w_c1"};
  for (const char *k : keys) {
    // (m1 has the faces' streaming share too, by the same two numbers)
    if (cln_loc == CLN_M1 && std::string(k).find("closure_w_") == 0) continue;
    const int o = pin->ParameterOrigin("rad_vet", k);
    if (o < 0 || o == ParameterInput::kOriginCode) continue;
    if (o != ParameterInput::kOriginRestart) {
      std::cout << "### FATAL ERROR <rad_vet>/" << k << " has no meaning with closure = "
                << s << ": remove it" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    pin->DoesParameterExist("rad_vet", k);   // (counts as read)
    if (global_variable::my_rank == 0) {
      std::cout << "### NOTE <rad_vet>/" << k << " of the restart file: no effect with "
                << "closure = " << s << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LocalArrays
//! \brief the arrays of closure = m1 | fld, and of fld the longest free path 1/chi that
//! its diffusion takes, the mesh's longest side: no light flies farther in it, and the
//! flux of clear gas depends neither on the step nor on the cells

void RadiationVet::LocalArrays() {
  const int nmb = pmy_pack->nmb_thispack, n3 = u0.extent_int(2), n2 = u0.extent_int(3);
  const int n1 = u0.extent_int(4);
  const bool m1 = (cln_loc == CLN_M1);
  if (loc_e.extent_int(0) != nmb) RV_REALLOC(loc_e, nmb, m1 ? 1 : 5, n3, n2, n1);
  if (m1 && cln_fray.extent_int(0) != nmb) RV_REALLOC(cln_fray, nmb, 3, n3, n2, n1);
  const int nv = m1 ? 3 : 1;
  if (loc_g.extent_int(0) != nmb) {
    RV_REALLOC(loc_g, nmb, m1 ? 4 : 1, n3, n2, n1);   // (m1: M1FaceLight's too)
    RV_REALLOC(loc_h, nmb, 2*nv*(kLocMix + 1), n3, n2, n1);
    if (!m1) RV_REALLOC(loc_x, nmb, nv, n3, n2, n1);
  }
  if (m1 && loc_p.extent_int(0) != nmb) RV_REALLOC(loc_p, nmb, 24, n3, n2, n1);
  if (m1) loc_x = cln_fray;
  Mesh *pm = pmy_pack->pmesh;
  if (!m1 && pm->use_cubed_sphere && loc_p.extent_int(0) != nmb) {
    RV_REALLOC(loc_p, nmb, 6, n3, n2, n1);
  }
  if (vgd_hin.extent_int(0) != nmb) {   // (isotropic light from an x1 end)
    RV_REALLOC(vgd_hin, nmb, n3, n2, 8);
    Kokkos::deep_copy(vgd_hin, 0.0);
    for (int s = 0; s < 2; ++s) {
      Kokkos::deep_copy(Kokkos::subview(vgd_hin, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                        4*s), 0.25);
    }
  }
  const auto &ms = pm->mesh_size;
  loc_len = ms.x1max - ms.x1min;
  if (!sph_geom) {
    if (pm->multi_d) loc_len = fmax(loc_len, ms.x2max - ms.x2min);
    if (pm->three_d) loc_len = fmax(loc_len, ms.x3max - ms.x3min);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LimiterGradient
//! \brief the cells' grad E_0 (loc_e 1-3 of loc_e 0, whose ghosts are filled), then its
//! ghosts: the mean of the two faces' differences, on the cubed sphere (Cartesian) the
//! sum of E_0 over the closed faces.  At an open end the inner face stands for the outer
//! one, at a wall the difference is 0

void RadiationVet::LimiterGradient() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto g = loc_e;
  par_for("cln_locg", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real u[3] = {0.0, 0.0, 0.0};
    const Real e0 = g(m,0,k,j,i);
    for (int d = 0; d < x.nf; ++d) {
      // per side: its difference to this cell (cs: E_f - E_c), and what stands there
      Real t[2];
      int kind[2];   // 0 inner face, 1 open, 2 wall
      for (int s = 0; s < 2; ++s) {
        const int o = 2*s - 1, ko = k + o*(d == 2), jo = j + o*(d == 1);
        const int io = i + o*(d == 0);
        const int kf = k + s*(d == 2), jf = j + s*(d == 1), f = i + s*(d == 0);
        kind[s] = !IsBoundaryFace(x, d, m, kf, jf, f) ? 0 :
                  ((FaceBc(x, m, 2*d + s) == VET_IBC_REFLECT) ? 2 : 1);
        t[s] = 0.0;
        if (kind[s] != 0) continue;
        if (x.cub) {
          const Real ml = (d == 0) ? FaceMeanL(x.x1f, x.x1w, m, f) : 0.5;
          auto at = [&](const int tk, const int tj) {   // (E of the face by its two)
            const Real el = g(m,0,kf-(d == 2)+tk,jf-(d == 1)+tj,f-(d == 0));
            return ml*el + (1.0 - ml)*g(m,0,kf+tk,jf+tj,f);
          };
          int tk, tj;
          const Real lam = SeamShare(x, d, m, kf, jf, f, tk, tj);
          t[s] = (1.0 - lam)*at(0, 0) - e0;
          if (lam > 0.0) t[s] += lam*at(tk, tj);
        } else {
          t[s] = o*(g(m,0,ko,jo,io) - e0)*
                 (x.geo ? 1.0/x.dxf[d](m,kf,jf,f) : InvDx(x, d, m));
        }
      }
      for (int s = 0; s < 2; ++s) {
        if (kind[s] == 1 && kind[1-s] == 0) t[s] = x.cub ? -t[1-s] : t[1-s];
      }
      if (!x.cub) {
        u[d] = 0.5*(t[0] + t[1]);
        continue;
      }
      for (int s = 0; s < 2; ++s) {
        Real sv[3], sa;
        CsFaceS(x, d, m, k, j, i, s, sv, sa);
        for (int c = 0; c < 3; ++c) {
          u[c] += (2*s - 1)*t[s]*sv[c]/x.g(m,CLG_F+3,k,j,i);
        }
      }
    }
    for (int c = 0; c < 3; ++c) g(m,1+c,k,j,i) = u[c];
  });
  GhostFill(loc_e, 1, 3);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LocalClosure
//! \brief the closure of the cells' own light, at a stage's start of the state's, else
//! (it) of the iterate's, and its ghosts

void RadiationVet::LocalClosure(const bool it) {
  if (cln_loc == CLN_M1) {
    M1Closure(it);
  } else {
    LimiterClosure(it);
  }
  cln_ysl = -1;   // (a new D)
  cln_havec = false;
  cln_sout = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LimiterClosure
//! \brief LocalClosure of fld, of the cells' own E: at a stage's start of the state's,
//! else (it) of the iterate's E and velocity.  E_0/E = 1/(gamma^2 (1 + 2 b.f_0 +
//! b.D_0.b)) and the limiter need each other: from isotropic light three rounds at a
//! stage's start (a restart has the same ones), one more in every pass from the last
//! one's

void RadiationVet::LimiterClosure(const bool it) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto cs = cln_s;
  auto g = loc_e;
  auto u0_ = u0;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  const bool gas = cln_feedback;
  const Real ci = 1.0/c_light, xmin = 1.0/loc_len;
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  auto inc = t2inc;
  auto beta = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            Real b[3]) {
    b[0] = b[1] = b[2] = 0.0;
    if (!gas) return;
    FaceFrameGasMomentum(*px, uh, m, k, j, i, b);
    for (int c = 0; c < 3; ++c) {
      b[c] = (b[c] + (it ? px->w(m,CLW_DM+c,k,j,i) : 0.0))/uh(m,IDN,k,j,i)*ci;
    }
  };
  if (!it) {
    Kokkos::deep_copy(DevExeSpace(), cs, 0.0);
    par_for("cln_loc0", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real b[3];
      beta(m, k, j, i, b);
      const Real b2 = fmin(b[0]*b[0] + b[1]*b[1] + b[2]*b[2], 0.99);
      cs(m,CLN_C1,k,j,i) = (1.0 - b2)/(1.0 + b2/3.0);
    });
  }
  // (the E that the limiter reads: the iterate's, mixed)
  const Real tiny = std::numeric_limits<float>::min();
  auto xe = loc_x, ge = loc_g;
  par_for("cln_locx0", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real e = it ? px->w(m,CLW_EK,k,j,i) : u0_(m,VET_E,k,j,i);
    ge(m,0,k,j,i) = log(fmax(e, tiny));
    if (!it) xe(m,0,k,j,i) = ge(m,0,k,j,i);
  });
  loc_nh = it ? loc_nh : 0;
  if (it) LocalMix();
  auto energy = [&]() {   // E_0 and its gradient
    par_for("cln_loce", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      g(m,0,k,j,i) = exp(xe(m,0,k,j,i))*cs(m,CLN_C1,k,j,i);
    });
    GhostFill(loc_e, 0, 1);
    LimiterGradient();
    if (!gas) return;
    // gamma^2 (d/dt + v.grad) E_0/c: along v the gas frame's gradient is grad E_0 + beta
    // times it (LimiterDir).  The rate is the solve's own: none yet at a stage's start
    par_for("cln_loct", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real b[3], q = 0.0;
      beta(m, k, j, i, b);
      if (it) {
        const Real eo = u0_(m,VET_E,k,j,i) + (stg ? inc(m,VET_T2_E,k,j,i) : 0.0);
        q = (exp(xe(m,0,k,j,i)) - eo)*cs(m,CLN_C1,k,j,i)*ci/px->h;
      }
      for (int c = 0; c < 3; ++c) q += b[c]*g(m,1+c,k,j,i);
      g(m,4,k,j,i) = it ? q/(1.0 - fmin(b[0]*b[0] + b[1]*b[1] + b[2]*b[2], 0.99)) : 0.0;
    });
    GhostFill(loc_e, 4, 1);
  };
  const int nr = (it || !gas) ? 1 : 3;
  for (int r = 0; r < nr; ++r) {
    energy();
    par_for("cln_locd", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const Real q = 1.0/(fmax(g(m,0,k,j,i), tiny)*fmax(x.op(m,VET_OP_T,k,j,i), xmin));
      Real n[3], f[3], d[6], fo[3], dt[6], b[3], rr = 0.0;
      for (int c = 0; c < 3; ++c) {
        n[c] = g(m,1+c,k,j,i)*q;
        rr += n[c]*n[c];
      }
      rr = sqrt(rr);
      const Real l = LimiterL(rr), lr = (rr > 0.0) ? l/rr : 1.0/3.0;
      for (int c = 0; c < 3; ++c) {
        f[c] = -lr*n[c];
        n[c] = (rr > 0.0) ? n[c]/rr : ((c == 0) ? 1.0 : 0.0);
      }
      PressureTensor(lr + l*l, n, d);
      beta(m, k, j, i, b);
      const Real e = 1.0/BoostMoments(b, f, d, fo, dt);
      for (int c = 0; c < 6; ++c) cs(m,CLN_D11+c,k,j,i) = dt[c];
      cs(m,CLN_C1,k,j,i) = e;
      cs(m,CLN_F2,k,j,i) = lr*e;   // (EndLight: no ray, no face flux here)
      // the half ranges of the diffusive light along the cell's face normals, per E: of
      // a gradient along that normal alone (an open end's outflow), with what the gas
      // carries: the lab frame's, as the lines' and m1's
      Real y[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
      if (x.cub) CsFamily(x, m, k, j, i, y);
      for (int a = 0; a < 3; ++a) {
        const Real ra = -rr*(y[a][0]*n[0] + y[a][1]*n[1] + y[a][2]*n[2]);
        const Real ba = y[a][0]*b[0] + y[a][1]*b[1] + y[a][2]*b[2];
        cs(m,CLN_HP+a,k,j,i) = e*fmax(LimiterH(ra) + ba*LimiterCarry(ra), 0.0);
        cs(m,CLN_HM+a,k,j,i) = -e*fmax(LimiterH(-ra) - ba*LimiterCarry(-ra), 0.0);
      }
    });
  }
  energy();   // (of the last E_0/E: the faces')
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  if (loc_p.extent_int(0) > 0) {   // (E_0 as an isotropic P: CsLateralStress)
    auto p = loc_p;
    par_for("cln_locp", DevExeSpace(), 0, nmb1, 0, 5, 0, p.extent_int(2) - 1, 0,
            p.extent_int(3) - 1, 0, p.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int c, const int k, const int j, const int i) {
      p(m,c,k,j,i) = (c < 3) ? cs(m,CLN_C1,k,j,i) : 0.0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LocalMix
//! \brief what the next pass's closure is of.  A pass maps the closure's variable x (m1:
//! f; fld: ln E) to G(x) of its own E and F, in clear gas a cell or so along the light
//! a pass.  The next x is the combination of the last passes whose residual G(x) - x is
//! the least in the mean square (Anderson's mixing, as star_ic_equil's rounds): the same
//! solution in fewer passes.  A residual larger than the last one drops the older passes
//! and keeps the last two.  (Not G(x) alone: where a cell's G falls faster than x rises,
//! as with a face's streaming share S(|f_0|), G(x) alone would swing about the solution
//! for ever.)  loc_x: x, on return the next one; loc_g: G(x)

void RadiationVet::LocalMix() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nv = loc_x.extent_int(1);
  auto x = loc_x, g = loc_g, h = loc_h;
  const Real r2 = GlobalSums(pmy_pack, "cln_locn", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s, Real &) {
    for (int c = 0; c < nv; ++c) s += SQR(g(m,c,k,j,i) - x(m,c,k,j,i));
  })[0];
  if (loc_nh > 0 && !(r2 < loc_r2)) loc_nh = 1;
  loc_r2 = r2;
  // slots of h: the last residual and G, then the pairs of their differences
  constexpr int nm = kLocMix;
  const int q = (loc_nh + nm - 1)%nm, z = 2*nv*(q + 1);
  const bool d = loc_nh > 0;
  par_for("cln_loch", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int c = 0; c < nv; ++c) {
      const Real gn = g(m,c,k,j,i), rn = gn - x(m,c,k,j,i);
      if (d) {
        h(m,z+c,k,j,i) = rn - h(m,c,k,j,i);
        h(m,z+nv+c,k,j,i) = gn - h(m,nv+c,k,j,i);
      }
      h(m,c,k,j,i) = rn;
      h(m,nv+c,k,j,i) = gn;
      x(m,c,k,j,i) = gn;
    }
  });
  const int nh = std::min(loc_nh, nm);
  ++loc_nh;
  if (nh == 0) return;
  Real a[nm][nm], b[nm];
  for (int u = 0; u < nh; ++u) {
    const int y = 2*nv*(u + 1);
    const auto s = GlobalSums(pmy_pack, "cln_locs", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      for (int c = 0; c < nv; ++c) {
        s0 += h(m,y+c,k,j,i)*h(m,z+c,k,j,i);
        s1 += h(m,y+c,k,j,i)*h(m,c,k,j,i);
      }
    });
    loc_m[u][q] = loc_m[q][u] = s[0];
    b[u] = s[1];
  }
  for (int u = 0; u < nh; ++u) {
    for (int v = 0; v < nh; ++v) a[u][v] = loc_m[u][v];
    a[u][u] *= 1.0 + 1.0e-12;
  }
  Kokkos::Array<Real, nm> w;
  Real a0[nm];
  for (int p = 0; p < nh; ++p) a0[p] = a[p][p];
  for (int p = 0; p < nh; ++p) {   // (symmetric, positive: no pivoting)
    if (!(a[p][p] > 1.0e-14*a0[p])) {   // (a difference the others hold: left out)
      for (int v = 0; v < nh; ++v) a[p][v] = a[v][p] = 0.0;
      a[p][p] = 1.0;
      b[p] = 0.0;
      continue;
    }
    for (int u = p + 1; u < nh; ++u) {
      const Real t = a[u][p]/a[p][p];
      for (int v = p; v < nh; ++v) a[u][v] -= t*a[p][v];
      b[u] -= t*b[p];
    }
  }
  for (int p = nh - 1; p >= 0; --p) {
    w[p] = b[p];
    for (int v = p + 1; v < nh; ++v) w[p] -= a[p][v]*w[v];
    w[p] /= a[p][p];
  }
  par_for("cln_locx", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int c = 0; c < nv; ++c) {
      for (int u = 0; u < nh; ++u) x(m,c,k,j,i) -= w[u]*h(m,2*nv*(u+1)+nv+c,k,j,i);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::M1Closure
//! \brief LocalClosure of m1: D, h+- and k+- of each cell's own F/(c E) = f, all of the
//! lab frame; f itself (cln_fray, M1Rates) and |f_0| in the frame of the gas (loc_e, the
//! faces' streaming share)

void RadiationVet::M1Closure(const bool it) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (it && !cln_feedback) {   // (with gas: VelocityUpdate's, of the same E)
    GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
    CsLateralStress(CLW_EK);
    HrCellFlux(CLW_EK, false);
  }
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto cs = cln_s;
  auto g = loc_e;
  auto fr = cln_fray;
  auto u0_ = u0;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  const bool gas = cln_feedback;
  const Real ci = 1.0/c_light;
  if (!it) Kokkos::deep_copy(DevExeSpace(), cs, 0.0);
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  auto fn = loc_g;
  Real df = 0.0;
  Kokkos::parallel_reduce("cln_m1f", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int t, Real &dmax) {
    const SolveArgs &x = *px;
    const int i = is + t%nx1, j = js + (t/nx1)%nx2, k = ks + (t/(nx1*nx2))%nx3;
    const int m = t/(nx1*nx2*nx3);
    const Real e = it ? x.w(m,CLW_EK,k,j,i) : u0_(m,VET_E,k,j,i);
    Real f[3], fa = 0.0;
    for (int c = 0; c < 3; ++c) {
      f[c] = (e > 0.0) ? (it ? x.fcell(m,c,k,j,i) : u0_(m,VET_F1+c,k,j,i))*ci/e : 0.0;
      fa += f[c]*f[c];
    }
    if (!it) ToHydroFrame(x, m, k, j, i, f, true);   // (cs: Cartesian)
    fa = sqrt(fa);
    for (int c = 0; c < 3 && fa > 1.0; ++c) f[c] /= fa;
    ToHydroFrame(x, m, k, j, i, f);
    for (int c = 0; c < 3; ++c) {
      if (it) dmax = fmax(dmax, fabs(f[c] - fr(m,c,k,j,i)));
      fn(m,c,k,j,i) = f[c];
      if (!it) fr(m,c,k,j,i) = f[c];
    }
  }, Kokkos::Max<Real>(df));
  loc_df = it ? GlobalReduce(df, true) : 0.0;
  loc_nh = it ? loc_nh : 0;
  if (it) {
    M1Carry();
    LocalMix();
  }
  par_for("cln_m1", DevExeSpace(), 0, nmb1, ks, id.ke, js, id.je, is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real f[3], n[3], d[6], u[3], b, fa = 0.0;
    for (int c = 0; c < 3; ++c) f[c] = fr(m,c,k,j,i);
    ToHydroFrame(x, m, k, j, i, f, true);
    for (int c = 0; c < 3; ++c) fa += f[c]*f[c];
    fa = sqrt(fa);
    if (fa > 1.0) {   // (the mixed one)
      for (int c = 0; c < 3; ++c) f[c] /= fa;
      fa = 1.0;
    }
    for (int c = 0; c < 3; ++c) n[c] = (fa > 0.0) ? f[c]/fa : ((c == 0) ? 1.0 : 0.0);
    PressureTensor((3.0 + 4.0*fa*fa)/(5.0 + 2.0*sqrt(4.0 - 3.0*fa*fa)), n, d);
    for (int c = 0; c < 6; ++c) cs(m,CLN_D11+c,k,j,i) = d[c];
    // the light in the frame of the gas
    Real bt[3] = {0.0, 0.0, 0.0}, fo[3], dt[6];
    if (gas) {
      FaceFrameGasMomentum(x, uh, m, k, j, i, bt);
      for (int c = 0; c < 3; ++c) {
        bt[c] = -(bt[c] + (it ? x.w(m,CLW_DM+c,k,j,i) : 0.0))/uh(m,IDN,k,j,i)*ci;
      }
    }
    BoostMoments(bt, f, d, fo, dt);
    cs(m,CLN_C1,k,j,i) = 1.5;   // (ThinG: e^-tau_d, the cell's own depth)
    g(m,0,k,j,i) = sqrt(fo[0]*fo[0] + fo[1]*fo[1] + fo[2]*fo[2]);
    // the half ranges about the cell's face normals
    M1Frame(f, u, b);
    Real y[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (x.cub) CsFamily(x, m, k, j, i, y);
    const int kb = KpSlot(x.cub);
    for (int a = 0; a < 3; ++a) {
      Real h, kp[3];
      M1Half(u, y[a], h, kp);
      cs(m,CLN_HP+a,k,j,i) = h;
      for (int c = 0; c < 3; ++c) cs(m,kb+3*a+c,k,j,i) = kp[c];
      const Real r[3] = {-y[a][0], -y[a][1], -y[a][2]};
      M1Half(u, r, h, kp);
      cs(m,CLN_HM+a,k,j,i) = -h;
      for (int c = 0; c < 3 && x.cub; ++c) cs(m,CLN_KMC+3*a+c,k,j,i) = -kp[c];
      for (int c = 0; c < 3 && !x.cub && a == 0; ++c) cs(m,CLN_KMX+c,k,j,i) = -kp[c];
    }
  });
  if (cln_verbose > 0 && it && global_variable::my_rank == 0) {
    std::printf("M1 cycle %d t2s %d: |f| of a cell moved by at most %.3e\n",
                pmy_pack->pmesh->ncycle, t2_solve, loc_df);
  }
  GhostFill(loc_e, 0, 1);
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  if (!it || loc_ren) {
    M1FaceLight(it);
    loc_nr = it ? loc_nr + 1 : 0;
    loc_nh = 0;
    loc_n0 = 0;
  }
  loc_ren = false;
  ++loc_n0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::M1Carry
//! \brief the change of f that a pass has found, carried along the light.  A cell's F row
//! reads its neighbours' f of the last pass, so in clear gas a change goes one cell a
//! pass, and a solve takes passes in proportion to the cells.  What it does to the next
//! cells is known: of cell i's f the share
//!   t_ij = (A/V)_f w_f |f_j| h_j E_j/(c E_i (1/(c^2 h) + chi/c + L))
//! is the momentum that comes in from j through face f, h_j its half range there, L the
//! rate of M1Rates.  (|f_j|: the share of j's light that streams.  Of the even rest E
//! alone, which the linear solve has, drives f.)  So d = r + T d, r the pass's own
//! change, solved here by its series, a small kernel and one exchange of ghosts a term.
//! At the solution r = 0 and d = 0: the same solution, in fewer passes

void RadiationVet::M1Carry() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto g = loc_g, fr = cln_fray;
  const int n3 = u0.extent_int(2), n2 = u0.extent_int(3), n1 = u0.extent_int(4);
  auto t = ScratchView<DvceArray5D<Real>>("cln_m1t", nmb1 + 1, 6, n3, n2, n1);
  auto d = ScratchView<DvceArray5D<Real>>("cln_m1d", nmb1 + 1, 6, n3, n2, n1);
  const int nf = MakeArgs().nf;
  // |f| of the cells, its ghosts too; r (cs: Cartesian) as the series' first term
  par_for("cln_m1a", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real v[3], r[3];
    for (int c = 0; c < 3; ++c) {
      v[c] = fr(m,c,k,j,i);
      r[c] = g(m,c,k,j,i) - v[c];
    }
    ToHydroFrame(*px, m, k, j, i, v, true);
    ToHydroFrame(*px, m, k, j, i, r, true);
    d(m,3,k,j,i) = fmin(sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]), 1.0);
    for (int c = 0; c < 3; ++c) d(m,c,k,j,i) = g(m,c,k,j,i) = r[c];
  });
  GhostFill(d, 0, 4);
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  Real tm = 0.0;
  Kokkos::parallel_reduce("cln_m1t", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int n, Real &smax) {
    const SolveArgs &x = *px;
    const int i = is + n%nx1, j = js + (n/nx1)%nx2, k = ks + (n/(nx1*nx2))%nx3;
    const int m = n/(nx1*nx2*nx3);
    Real sx, s = 0.0;
    CellThinW(x, m, k, j, i, sx);
    const Real r = x.c*x.w(m,CLW_EK,k,j,i)*
                   (1.0/(x.c*x.c*x.h) + x.op(m,VET_OP_T,k,j,i)/x.c + sx);
    for (int a = 0; a < 3; ++a) {
      for (int p = 0; p < 2; ++p) {
        const int o = 2*p - 1, kj = k + o*(a == 2), jj = j + o*(a == 1);
        const int ij = i + o*(a == 0), kf = k + p*(a == 2), jf = j + p*(a == 1);
        const int f = i + p*(a == 0);
        Real y = 0.0;
        if (a < nf && r > 0.0 && !IsBoundaryFace(x, a, m, kf, jf, f)) {
          const Real h = p ? -CellHalf(x, a, m, kf, jf, f, kj, jj, ij, false) :
                             CellHalf(x, a, m, kf, jf, f, kj, jj, ij, true);
          y = DivW(x, a, m, k, j, i, p)*x.fc[a](m,CLF_W,kf,jf,f)*fmax(h, 0.0)*
              fmax(x.w(m,CLW_EK,kj,jj,ij), 0.0)*d(m,3,kj,jj,ij)/r;
        }
        t(m,2*a+p,k,j,i) = y;
        s += y;
      }
    }
    for (int q = 0; q < 6 && s > 1.0; ++q) t(m,q,k,j,i) /= s;   // (|T| <= 1)
    smax = fmax(smax, fmin(s, 1.0));
  }, Kokkos::Max<Real>(tm));
  tm = GlobalReduce(tm, true);
  // (terms of the series: to a tenth of what is left, at most across the mesh)
  const auto &ig = pmy_pack->pmesh->mesh_indcs;
  const int nc = std::max(ig.nx1, std::max(ig.nx2, ig.nx3));
  const Real nt = (tm < 1.0) ? std::log(0.1)/std::log(std::max(tm, 0.1)) : nc;
  const int nit = static_cast<int>(std::min(std::ceil(nt), static_cast<Real>(nc)));
  for (int n = 0; n < nit; ++n) {
    const int o = 3*(n%2), w = 3 - o;
    if (n > 0) GhostFill(d, o, 3);
    par_for("cln_m1c", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int c = 0; c < 3; ++c) {
        Real y = g(m,c,k,j,i);
        for (int a = 0; a < nf; ++a) {
          const int dk = (a == 2), dj = (a == 1), di = (a == 0);
          y += t(m,2*a,k,j,i)*d(m,o+c,k-dk,j-dj,i-di) +
               t(m,2*a+1,k,j,i)*d(m,o+c,k+dk,j+dj,i+di);
        }
        d(m,w+c,k,j,i) = y;
      }
    });
  }
  const int o = 3*(nit%2);
  par_for("cln_m1k", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real f[3], fa = 0.0;
    for (int c = 0; c < 3; ++c) f[c] = fr(m,c,k,j,i);
    ToHydroFrame(*px, m, k, j, i, f, true);
    for (int c = 0; c < 3; ++c) {
      f[c] += d(m,o+c,k,j,i);
      fa += f[c]*f[c];
    }
    fa = fmax(sqrt(fa), 1.0);   // (|f| <= 1)
    for (int c = 0; c < 3; ++c) f[c] /= fa;
    ToHydroFrame(*px, m, k, j, i, f);
    for (int c = 0; c < 3; ++c) g(m,c,k,j,i) = f[c];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::M1FaceLight
//! \brief the upwind light of a face is that of E and F there, not at the cell's centre:
//! E and F go linearly through a cell along each of its axes, by van Albada's mean of the
//! two sides' differences (flat at an extremum and beside a boundary).  With the centre's
//! the faces would diffuse E by c dx/4 and F as fast, first order in the cell size: more
//! than the light's own diffusion in E, and in thin gas more than its drag in F.  Held
//! (loc_p): the half ranges of the face's light less the cell's, per E of the cell, 8 per
//! axis: h and k (3) of the high side, then of the low one.
//! Made at a stage's start and twice from its iterate (PassSettled): renewed in every
//! pass they would take back the upwind diffusion by which the light finds its way through
//! the mesh in a few passes

void RadiationVet::M1FaceLight(const bool it) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto e = loc_g;   // (free after LocalMix)
  auto s = loc_p;
  auto fr = cln_fray;
  auto u0_ = u0;
  par_for("cln_m1e", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real ec = fmax(it ? px->w(m,CLW_EK,k,j,i) : u0_(m,VET_E,k,j,i), 0.0);
    Real f[3] = {fr(m,0,k,j,i), fr(m,1,k,j,i), fr(m,2,k,j,i)};
    ToHydroFrame(*px, m, k, j, i, f, true);
    e(m,0,k,j,i) = ec;
    for (int c = 0; c < 3; ++c) e(m,1+c,k,j,i) = ec*f[c];
  });
  GhostFill(e, 0, 4);
  par_for("cln_m1s", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real y[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (x.cub) CsFamily(x, m, k, j, i, y);
    const Real ec = e(m,0,k,j,i);
    // the half range about n of light E = q0, F/c = q, per ec
    auto half = [&](const Real q[4], const Real n[3], Real h[4]) {
      Real f[3], u[3], b;
      const Real fa = sqrt(q[1]*q[1] + q[2]*q[2] + q[3]*q[3]), l = fmax(q[0], fa);
      for (int c = 0; c < 3; ++c) f[c] = q[1+c]/l;
      M1Frame(f, u, b);
      M1Half(u, n, h[0], h + 1);
      for (int c = 0; c < 4; ++c) h[c] *= q[0]/ec;
    };
    for (int d = 0; d < 3; ++d) {
      const int dk = (d == 2), dj = (d == 1), di = (d == 0);
      for (int c = 0; c < 8; ++c) s(m,8*d+c,k,j,i) = 0.0;
      if (d >= x.nf || !(ec > 0.0) || IsBoundaryFace(x, d, m, k, j, i) ||
          IsBoundaryFace(x, d, m, k+dk, j+dj, i+di)) continue;
      Real q0[4], a[4];
      for (int c = 0; c < 4; ++c) {
        q0[c] = e(m,c,k,j,i);
        const Real l = q0[c] - e(m,c,k-dk,j-dj,i-di), r = e(m,c,k+dk,j+dj,i+di) - q0[c];
        a[c] = (l*r > 0.0) ? 0.5*l*r*(l + r)/(l*l + r*r) : 0.0;
      }
      for (int p = 0; p < 2; ++p) {
        const Real g = 1.0 - 2.0*p, n[3] = {g*y[d][0], g*y[d][1], g*y[d][2]};
        Real q[4], h[4], hc[4];
        for (int c = 0; c < 4; ++c) q[c] = q0[c] + g*a[c];
        half(q, n, h);
        half(q0, n, hc);
        for (int c = 0; c < 4; ++c) s(m,8*d+4*p+c,k,j,i) = g*(h[c] - hc[c]);
      }
    }
  });
  GhostFill(s, 0, 24);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::M1Rates
//! \brief the rate L at which a cell's own streaming light leaves its row of F.  The
//! upwind faces take w (k+ - k-) E of the cell out of it, along f and as large as
//! kappa F/c, kappa_n = v.f/f^2, v = k+.n - k-.n: with the last pass's E and f that loss,
//! c dt/dx times F, grows from pass to pass.  So the row takes it by the present F,
//!   F (1/(c^2 h) + chi/c + L) = (the row's right side) + L c E f,
//! L = sum over the faces of A/(2 V c) w kappa_n; at F = c E f it is the row itself, any
//! L.  Where |f| is large the loss grows faster than f: with its secant kappa_n alone a
//! cell at |f| = 1, whose slope is 2 kappa_n, would swing about its f for ever.  So
//! kappa_n is the larger of the secant and the slope along f.  In ThinBlend's form: the
//! share 1/2 at the rate L.  The gas takes the stress whole (CLW_GS = 1)

void RadiationVet::M1Rates() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  par_for("cln_m1r", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real f[3], u[3], b, l = 0.0;
    for (int c = 0; c < 3; ++c) f[c] = x.fray(m,c,k,j,i);
    ToHydroFrame(x, m, k, j, i, f, true);
    const Real fa = sqrt(f[0]*f[0] + f[1]*f[1] + f[2]*f[2]);
    // (kappa has a limit at f = 0: of an f of 1e-4 there)
    if (fa < 1.0e-4) {
      for (int c = 0; c < 3; ++c) {
        f[c] = (fa > 0.0) ? f[c]*(1.0e-4/fa) : ((c == 0) ? 1.0e-4 : 0.0);
      }
    }
    M1Frame(f, u, b);
    constexpr Real dl = 1.0e-3;   // (the slope: from |f| (1 - dl) to |f|)
    Real f1[3], u1[3];
    for (int c = 0; c < 3; ++c) f1[c] = f[c]*(1.0 - dl);
    M1Frame(f1, u1, b);
    const Real f2 = f[0]*f[0] + f[1]*f[1] + f[2]*f[2];
    Real y[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (x.cub) CsFamily(x, m, k, j, i, y);
    for (int a = 0; a < x.nf; ++a) {
      Real wa = 0.0;   // (an open end: all of its light streams; a wall: none)
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*(a == 2), jf = j + s*(a == 1), l1 = i + s*(a == 0);
        wa += 0.5*DivW(x, a, m, k, j, i, s)*
              (!IsBoundaryFace(x, a, m, kf, jf, l1) ? x.fc[a](m,CLF_W,kf,jf,l1) :
               (IsOpenFace(x, m, 2*a + s) ? 1.0 : 0.0));
      }
      if (!(wa > 0.0)) continue;
      const Real r[3] = {-y[a][0], -y[a][1], -y[a][2]};
      auto loss = [&](const Real v[3]) {
        Real h, kp[3], km[3], q = 0.0;
        M1Half(v, y[a], h, kp);
        M1Half(v, r, h, km);
        for (int c = 0; c < 3; ++c) q += (kp[c] + km[c])*f[c];
        return q/f2;
      };
      const Real q = loss(u);
      l += wa*fmax(fmax(q, (q - loss(u1))/dl), 0.0);
    }
    x.w(m,CLW_TW,k,j,i) = 0.5;
    x.w(m,CLW_TW+1,k,j,i) = l/x.c;
  });
  const auto w = MakeArgs().w;
  par_for("cln_m1g", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
          u0.extent_int(2) - 1, 0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    w(m,CLW_GS,k,j,i) = 1.0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void LimiterDir
//! \brief LimiterFaces' faces normal to n: theta with h c^2 theta = c lambda/chi (what
//! DiffusionWeights and FaceCross read), chi by the two half depths (HcTauW), R by the
//! face's whole gradient: along the line of the two centres their difference, across it
//! the mean of the cells'.  In moving gas the gradient is the gas frame's, grad E_0 +
//! beta q (LimiterClosure); the flux of its second part, solved for the normal's as
//! SideDrag does, is a source (CLF_GL).  No blend, no memory

template <int n>
static void LimiterDir(const SolveArgs *px, const FaceGrid &g,
                       const DvceArray5D<Real> &e_, const Real xmin) {
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  auto e = e_;
  const Real tiny = std::numeric_limits<float>::min();
  SolveFor("cln_locf", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    const auto &fc = x.fc[n];
    const int kl = k - dk, jl = j - dj, il = i - di;
    fc(m,CLF_W,k,j,i) = fc(m,CLF_G,k,j,i) = fc(m,CLF_TH,k,j,i) = 0.0;
    fc(m,CLF_N+2,k,j,i) = fc(m,CLF_N+3,k,j,i) = fc(m,CLF_GL,k,j,i) = 0.0;
    fc(m,CLF_HP,k,j,i) = CellHalf(x, n, m, k, j, i, kl, jl, il, true);
    fc(m,CLF_HM,k,j,i) = CellHalf(x, n, m, k, j, i, k, j, i, false);
    if (IsBoundaryFace(x, n, m, k, j, i)) return;
    Real wl, wr, tg[4], hw[2];
    HcTauW(x, n, m, k, j, i, wl, wr, tg, hw);
    const Real chi = fmax((tg[0] + tg[1])/(hw[0] + hw[1]), xmin);
    const Real el = e(m,0,kl,jl,il), er = e(m,0,k,j,i);
    Real u[3], v[3] = {0.0, 0.0, 0.0}, ud = 0.0, dd = 0.0, gg = 0.0;
    for (int c = 0; c < 3; ++c) u[c] = 0.5*(e(m,1+c,kl,jl,il) + e(m,1+c,k,j,i));
    if (x.cub) {
      for (int c = 0; c < 3; ++c) {
        v[c] = CsG<CLG_X>(x, m,c,k,j,i) - CsG<CLG_X>(x, m,c,kl,jl,il);
        ud += u[c]*v[c];
        dd += v[c]*v[c];
      }
      for (int c = 0; c < 3; ++c) u[c] += (er - el - ud)/dd*v[c];
    } else {
      u[n] = (er - el)*(x.geo ? 1.0/x.dxf[n](m,k,j,i) : InvDx(x, n, m));
    }
    Real tn = 0.0;   // (beta_n q/(1 + g_t^2))
    if (x.feedback) {
      const Real q = 0.5*(e(m,4,kl,jl,il) + e(m,4,k,j,i));
      Real b2 = 0.0, bn = 0.0;
      for (int c = 0; c < 3; ++c) {
        const Real b = 0.5*(x.w(m,CLW_BT+c,kl,jl,il) + x.w(m,CLW_BT+c,k,j,i));
        u[c] += b*q;
        b2 += b*b;
        bn += b*(x.cub ? CsG<CLG_N>(x, m,3*n+c,k,j,i) : ((c == n) ? 1.0 : 0.0));
      }
      tn = bn*q/(1.0 + 2.0/fmax(1.0 - b2, 0.25)*(b2 - bn*bn));
    }
    for (int c = 0; c < 3; ++c) gg += u[c]*u[c];
    gg = sqrt(gg)/fmax(0.5*(el + er), tiny);
    const Real r = gg/chi;   // (lambda/chi = L/|grad ln E_0|)
    fc(m,CLF_TH,k,j,i) = ((r < 1.0e-2) ? (1.0 - r*r/15.0*(1.0 - r*r*2.0/21.0))/(3.0*chi)
                                       : LimiterL(r)/gg)/(x.h*x.c);
    fc(m,CLF_GL,k,j,i) = -fc(m,CLF_TH,k,j,i)*x.h*x.c*x.c*tn;
    });
}

//----------------------------------------------------------------------------------------
//! \fn void LimiterWeights
//! \brief DiffusionWeights' stress of E_L, E_R (CLF_DW) for the gas frame's flux: E_0/E
//! times the face's metric in place of n.D.n and the curvature terms of FaceStressTable

template <int n>
static void LimiterWeights(const SolveArgs *px, const FaceGrid &g) {
  const int di = (n == 0), dj = (n == 1), dk = (n == 2);
  SolveFor("cln_locw", g.nmb1, g.ks, g.ke+dk, g.js, g.je+dj, g.is, g.ie+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    if (IsBoundaryFace(x, n, m, k, j, i)) return;
    Real dl = x.cs(m,CLN_C1,k-dk,j-dj,i-di), dr = x.cs(m,CLN_C1,k,j,i);
    GroupWidth(x, n, m, i, dl, dr);
    const FaceMet f = FaceMetric(x, n, m, k, j, i);
    const Real a = x.cub ? f.a/f.v : (x.geo ? 1.0/x.dxf[n](m,k,j,i) : InvDx(x, n, m));
    x.fc[n](m,CLF_DW,k,j,i) = a*dl;
    x.fc[n](m,CLF_DW+1,k,j,i) = a*dr;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LimiterFaces
//! \brief FaceCoefficients of closure = fld: the opacities' ghosts are filled

void RadiationVet::LimiterFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  PressShares(px, x.nf);
  const FaceGrid g{pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
  const Real xmin = 1.0/loc_len;
  LimiterDir<0>(px, g, loc_e, xmin);
  if (x.nf > 1) LimiterDir<1>(px, g, loc_e, xmin);
  if (x.nf > 2) LimiterDir<2>(px, g, loc_e, xmin);
  StressTables(x, px);
  LimiterWeights<0>(px, g);
  if (x.nf > 1) LimiterWeights<1>(px, g);
  if (x.nf > 2) LimiterWeights<2>(px, g);
  StressShares(x, px);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LocalEnds
//! \brief FaceBracket without rays: an open x1 face's outflow per E by its end cell's own
//! half range; no light of the faces' own

void RadiationVet::LocalEnds() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, is = id.is, ie = id.ie;
  const SolveArgs x0 = MakeArgs();
  const SolveArgs *px = DevArgs(x0, 0);
  const bool fld = (cln_loc == CLN_FLD);
  for (int d = 0; d < x0.nf; ++d) {
    auto f = x0.fc[d];
    par_for("cln_locc", DevExeSpace(), 0, nmb1, id.ks, id.ke + (d == 2), id.js,
            id.je + (d == 1), is, ie + (d == 0),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      f(m,CLF_GC,k,j,i) = 0.0;
      if (!fld) f(m,CLF_GL,k,j,i) = 0.0;   // (fld: LimiterDir's)
    });
  }
  par_for("cln_loco", DevExeSpace(), 0, nmb1, 0, 1, id.ks, id.ke, id.js, id.je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    const SolveArgs &x = *px;
    const int i = s ? ie + 1 : is;
    if (!IsBoundaryFace(x, 0, m, k, j, i) || !IsOpenFace(x, m, s)) return;
    x.fc[0](m,CLF_HP,k,j,i) = s ? fmax(x.cs(m,CLN_HP,k,j,ie), 0.0) : 0.0;
    x.fc[0](m,CLF_HM,k,j,i) = s ? 0.0 : fmin(x.cs(m,CLN_HM,k,j,is), 0.0);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LimiterFlux
//! \brief HrCellFlux of closure = fld: the cells' F = a E + F_0 of E = work vector e, F_0
//! the mean of the faces' diffusive fluxes (by area where the mesh is curved), the same
//! numbers the E row takes, but at an open end that of the inner face; the stage slope
//! K = (F - F^n)/h is a record, no term of an equation

void RadiationVet::LimiterFlux(const int e) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  if (pmy_pack->pmesh->use_cubed_sphere) CsLateralStress(e);
  SolveArgs x0 = MakeArgs();
  const SolveArgs *pg = DevArgs(x0, 1);
  x0.feedback = false;   // (what the gas carries is in a E)
  x0.xq = -1;            // (the central cross flux)
  const int nf = x0.nf;
  const SolveArgs *px = DevArgs(x0, 0);
  auto q = ScratchView<DvceArray5D<Real>>("cln_locq", nmb1 + 1, 3, u0.extent_int(2),
                                          u0.extent_int(3), u0.extent_int(4));
  for (int d = 0; d < nf; ++d) {
    par_for("cln_locq", DevExeSpace(), 0, nmb1, ks, ke + (d == 2), js, je + (d == 1), is,
            ie + (d == 0),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      q(m,d,k,j,i) = FaceFlux(*px, e, d, m, k, j, i, true);
      // (the sideways drag, FaceCross's: the cell's drag, CellDrag, has it too)
      if (pg->feedback && nf > 1 && !IsBoundaryFace(*pg, d, m, k, j, i)) {
        q(m,d,k,j,i) += 3.0*HrDiffusion(*pg, d, m, k, j, i)*
                        SideDrag(*pg, e, d, m, k, j, i);
      }
      // (a wall's imposed flux is the lab's: less what the gas carries through it)
      for (int s = 0; s < 2 && pg->feedback; ++s) {
        if (s ? !(d == 0 ? i == ie + 1 : d == 1 ? j == je + 1 : k == ke + 1) :
                !(d == 0 ? i == is : d == 1 ? j == js : k == ks)) continue;
        if (!IsBoundaryFace(*pg, d, m, k, j, i) ||
            FaceBc(*pg, m, 2*d + s) != VET_IBC_FLUX) continue;
        const EndLight l(*pg, d, m, k, j, i, s);
        const Real o = s ? 1.0 : -1.0, t = q(m,d,k,j,i);
        const Real ef = l.b*pg->w(m,e,k-s*(d == 2),j-s*(d == 1),i-s*(d == 0)) -
                        o*l.t*t/pg->c;
        q(m,d,k,j,i) = t - o*l.a*pg->c*ef;
      }
    });
  }
  // (a coarse interface face: the mean of its finer faces, as the E row's)
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(q, 0, 1);
  const bool gas = cln_feedback;
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool slopes = (t2_solve != VET_T2S_NONE);
  auto u0_ = u0;
  auto inc = t2inc;
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  par_for("cln_locr", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real c[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, f[3];
    for (int d = 0; d < nf; ++d) {
      for (int s = 0; s < 2; ++s) {
        c[2*d+s] = q(m,d,k+s*(d == 2),j+s*(d == 1),i+s*(d == 0));
      }
      // (an open end: the inner face stands for the outer one, as in LimiterGradient; what
      // crosses the end is absorbed in a skin that the cell does not resolve)
      const bool bl = IsBoundaryFace(x, d, m, k, j, i) && IsOpenFace(x, m, 2*d);
      const bool br = IsBoundaryFace(x, d, m, k+(d == 2), j+(d == 1), i+(d == 0)) &&
                      IsOpenFace(x, m, 2*d + 1);
      if (bl && !br) c[2*d] = c[2*d+1];
      if (br && !bl) c[2*d+1] = c[2*d];
    }
    if (x.geo && !x.cub) {
      for (int d = 0; d < 3; ++d) {
        const Real a = x.area[d](m,k,j,i), b = x.area[d](m,k+(d == 2),j+(d == 1),
                                                       i+(d == 0));
        f[d] = (a + b > 0.0) ? (a*c[2*d] + b*c[2*d+1])/(a + b) : 0.0;
      }
    } else {
      CellVector(x, m, k, j, i, c, f);
    }
    for (int b = 0; b < 3; ++b) {
      if (gas) f[b] += x.w(m,CLW_A1+b,k,j,i)*x.w(m,e,k,j,i);
      x.fcell(m,b,k,j,i) = f[b];
    }
    if (!slopes) return;
    ToHydroFrame(x, m, k, j, i, f);
    for (int b = 0; b < 3; ++b) {
      const Real fn = u0_(m,VET_F1+b,k,j,i) + (stg ? inc(m,VET_T2_F1+b,k,j,i) : 0.0);
      kk(m,VET_T2_F1+b,k,j,i) = (f[b] - fn)/x.h;
    }
  });
}

}  // namespace radvet
