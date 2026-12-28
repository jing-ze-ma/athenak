//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_closure.cpp
//! \brief the closure of the MeshBlocks' cells and the light through their faces, from
//! the lines' sums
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
//! mean is S_c to the crossings' mean place in the cell).  Its small steps at the faces
//! of opaque cells would spoil the lines' face flux there; those faces are the diffusion
//! branch's (their thin share, LC_C1, is 0) and take only P = J/3 from the lines
//! The tallied moments and face stresses are taken exact for isotropic light: P = P(I -
//! m) + m P_iso, m the mean light of the cell or face (the sampled set's own second
//! moments are 1/3 to a per cent only), and the cells' H for light J + 3 n.H
//! (LcLevelFlux); the faces' energy fluxes are the lines' own, by which the balance
//! above is exact.
//!
//!  called from: rad_vet_closure_trace.cpp (LcClosure), rays/lc_pass.cpp,
//!  rad_vet_facecoef.cpp (LcFaceLevel)
//!  calls into: rad_vet_layers.cpp, rad_vet_closure_rays.cpp (HrShapes),
//!  rays/lc_memory.cpp (LcSpent), rays/lc_setup.cpp (LcSetup) and others

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

namespace {

// a cell's stored moments, per its J (Realizable)
struct CellSet {
  DvceArray5D<Real> cs;
  int m, k, j, i;
  KOKKOS_INLINE_FUNCTION
  Real operator[](const int c) const {return (c == CLN_J) ? 1.0 : cs(m,c,k,j,i);}
};

//----------------------------------------------------------------------------------------
//! \fn void LcThick
//! \brief the moments q of a cell's light to s q + (1 - s) those of J + 3 n . H (|H| at
//! most J/3: no light below 0) with its own J and H.  kp, km: K+ of each family in the
//! family's own axes, K- of the first; h: H along the families' normals, e_r, e_1,
//! n0 e_1 + n1 e_2, the third family's axes e_r, n1 e_1 - n0 e_2 and its normal
//! (LcClosure: cs; else n0 = 0)

KOKKOS_INLINE_FUNCTION
void LcThick(Real *q, Real *kp, Real km[3], const Real h[3], const Real n0, const Real n1,
             const Real s) {
  const Real J = q[CLN_J], t = 1.0 - s, h2 = (h[2] - n0*h[1])/n1;   // (h2: along e_2)
  const Real v = sqrt(h[0]*h[0] + h[1]*h[1] + h2*h2), f = (3.0*v > J) ? J/(3.0*v) : 1.0;
  const Real a[3][3] = {{f*h[0], f*h[1], f*h2}, {f*h[0], f*h[1], f*h2},
                        {f*h[0], f*(n1*h[1] - n0*h2), f*h[2]}};
  for (int d = 0; d < 3; ++d) {
    q[CLN_D11+d] = s*q[CLN_D11+d] + t*J/3.0;
    q[CLN_D11+3+d] *= s;
    q[CLN_HP+d] = s*q[CLN_HP+d] + t*(0.25*J + 0.5*a[d][d]);
    q[CLN_HM+d] = s*q[CLN_HM+d] + t*(-0.25*J + 0.5*a[d][d]);
    for (int b = 0; b < 3; ++b) {
      kp[3*d+b] = s*kp[3*d+b] + t*((b == d) ? J/6.0 + 0.375*a[d][d] : 0.1875*a[d][b]);
    }
    km[d] = s*km[d] + t*((d == 0) ? J/6.0 - 0.375*a[0][0] : -0.1875*a[0][d]);
  }
  q[CLN_C1] *= s;
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcClosure
//! \brief ClosureFromSc's cell moments from the tallies

void RadiationVet::LcClosure() {
  LcPhase("ph:lc_closure");
  LcData &D = *lcs;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n3 = D.n3;
  const LcCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso, aim = D.aim;
  const LcMap mp = D.mp;
  auto cs = cln_s;
  auto sc = D.cs;
  auto ar = D.ar;
  const int n1 = D.n1, ic = D.ic, i00 = D.i0;
  const Real w4 = D.w/(4.0*M_PI);
  auto valid = cln_v;
  auto iw_ = iw;
  const Real ray_min = cln_raymin;
  const bool kn = (D.mn != nullptr);
  auto kt = D.ks;
  auto ke = D.kt, kh = D.kb;   // (the mean star's own exits)
  auto kc_ = kn ? D.mn->cs : D.cs;
  auto bu = D.bus[0], bis = D.biso;
  const Real a0 = D.end[0], a1 = D.end[1], b0 = D.end[2], b1 = D.end[3];
  const bool cub = (ce.g == LC_CS);
  auto la = D.la, fr = D.fr;
  auto ne = D.ne;
  auto gn = cln_gn;
  const int kb = KpSlot(cub);
  const bool per = D.per;
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX && !per);
  // (vet_vsc's J, K, H: as the slab sweep's)
  auto vc = vet_cell;
  const bool jo = (ce.g == LC_CART && vc.extent_int(0) >= pmy_pack->nmb_thispack);
  const int sfs = cs.extent_int(1) - CLN_NSF;
  auto fz = lc_fz;
  auto bv = vray_bf;
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  if (cln_verbose > 0) {
    // (cells; minus their last shell, their first)
    Real nj = 0.0, sj[2] = {1.0e9, 1.0e9};
    Kokkos::parallel_reduce("lc_nj", Kokkos::RangePolicy<DevExeSpace>(D.hs[D.ic].c0*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a, Real &hi, Real &lo) {
      const LcPos p = ce.Mesh(t);
      if (ce.Off(p)) {return;}
      const int i = p.i, j = p.j, k = p.k;
      const int g = mp.Gid(i, j, k);
      if (g < mp.g0 || g >= mp.g1) {return;}
      const int64_t q = mp.At(LC_N, g, i, j, k), n = mp.Num(g);
      if (!(u(q + LC_J*n)/iso(LC_J,t/n3) > u(q + LC_X*n)/sc(t).chi)) {
        a += 1.0;
        hi = fmin(hi, -1.0*(i + i00));
        lo = fmin(lo, 1.0*(i + i00));
      }
    }, Kokkos::Sum<Real>(nj), Kokkos::Min<Real>(sj[0]), Kokkos::Min<Real>(sj[1]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nj, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, sj, 2, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
    if (nj > 0.0 && D.me == 0) {
      std::printf(
          "RAYLC cycle %d q %.3e: told J <= 0 in %.0f cells of shells %.0f .. %.0f\n",
          pmy_pack->pmesh->ncycle, vgd_tdq, nj, sj[1], -sj[0]);
    }
  }
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto x3v = pmy_pack->pcoord->x3v;
  const Real ic_ = 1.0/c_light;
  // the lines' share of every shell (RayShares): 0 at the ray cut, 1 high up; none:
  // no cut
  auto shr = vray_shr;
  const bool cut = cln_rcut_on && shr.extent_int(0) > 0;
  par_for("lc_closure", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int gi = org(m,0) + i - id.is, gj = org(m,1) + j - id.js;
    Real q[CLN_N] = {0.0}, km[3] = {0.0, 0.0, 0.0};   // (km: k- of the r family)
    for (int a = CLN_FH; a < CLN_KP && cub && a < cs.extent_int(1); ++a) {
      q[a] = cs(m,a,k,j,i);
    }
    for (int a = 0; a < 4; ++a) {
      q[CLN_F2+a] = cs(m,CLN_F2+a,k,j,i);
      q[CLN_FX+a] = cs(m,CLN_FX+a,k,j,i);
      q[CLN_F3+a] = cs(m,CLN_F3+a,k,j,i);
    }
    const Real en = iw_(m,VET_IW_EN,k,j,i);
    // (the sweep's S and E over its J, beta, dS/dE for the faces, FaceLight)
    auto face = [&]() {
      const Real jr = cs(m,CLN_J,k,j,i);
      for (int a = 0; a < 2; ++a) {
        cs(m,sfs+a,k,j,i) = (jr > 0.0) ? fz(m,a,k,j,i)/jr : 1.0;
      }
      // (sph: beta along the cell's own axes, which a ghost beyond a periodic end of a
      // phi wedge shares with its cell; the Cartesian parts turn by the wedge)
      Real e[3][3];
      if (px->sph) {LocalBasis(px->x2v(m,j), x3v(m,k), e);}
      for (int a = 0; a < 3; ++a) {
        cs(m,sfs+2+a,k,j,i) = !dop ? 0.0 : !px->sph ? bv(m,a,k,j,i) :
            e[a][0]*bv(m,0,k,j,i) + e[a][1]*bv(m,1,k,j,i) + e[a][2]*bv(m,2,k,j,i);
      }
      cs(m,sfs+5,k,j,i) = fz(m,5,k,j,i);
    };
    const int gk = org(m,2) + k - id.ks, gm = m + mp.g0;
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      // (I = J + 3 n . H of the cell's E and F.  With H = 0 the light of moving gas,
      // 4/3 beta J, would look like a flux against the gas and give the faces a thin
      // share.  H at most J/3: no light below 0)
      Real e[3][3], h[3] = {0.0, 0.0, 0.0}, kc[9], v2 = 0.0;
      ThickFrame(*px, x3v, m, k, j, i, e);
      for (int b = 0; b < 3; ++b) {
        const Real y = ic_*iw_(m,VET_IW_F1+b,k,j,i);
        v2 += y*y;
        if (cub) {
          for (int c = 0; c < 3; ++c) {h[c] += y*e[b][c];}
        } else {
          h[b] = y;
        }
      }
      if (9.0*v2 > en*en) {
        for (int b = 0; b < 3; ++b) {h[b] *= en/(3.0*sqrt(v2));}
      }
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        if (cub) {continue;}
        q[CLN_HP+a] = 0.25*en + 0.5*h[a];
        q[CLN_HM+a] = -0.25*en + 0.5*h[a];
        for (int b = 0; b < 3; ++b) {
          q[kb+3*a+b] = (a == b) ? en/6.0 + 0.375*h[a] : 0.1875*h[b];
        }
        q[CLN_KMX+a] = (a == 0) ? en/6.0 - 0.375*h[0] : -0.1875*h[a];
      }
      if (cub) {   // (half ranges about the face families' normals, CsFamily's)
        for (int f = 0; f < 3; ++f) {
          Real n[3], w = 0.0, hn = 0.0;
          for (int c = 0; c < 3; ++c) {
            n[c] = (f == 0)
                       ? gn.At<CLG_R>(m,c,k,j,i)
                       : gn.At<CLG_N>(m,3*f+c,k,j,i) +
                             gn.At<CLG_N>(m,3*f+c,k+(f == 2),j+(f == 1),i);
            w += n[c]*n[c];
          }
          for (int c = 0; c < 3; ++c) {n[c] /= sqrt(w); hn += h[c]*n[c];}
          q[CLN_HP+f] = 0.25*en + 0.5*hn;
          q[CLN_HM+f] = -0.25*en + 0.5*hn;
          for (int c = 0; c < 3; ++c) {
            const Real y = 0.1875*(hn*n[c] + h[c]);
            q[kb+3*f+c] = en/6.0*n[c] + y;
            kc[3*f+c] = en/6.0*n[c] - y;
          }
        }
        StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
        const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
        for (int a = 0; a < 9; ++a) {
          cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/en : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
        }
        face();
        return;
      }
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      face();
      return;
    }
    const int64_t t = ce.Num(gi, gj, gk);
    const int c = t/n3;
    // cs: the cell's axes in the mesh's Cartesian frame: r, the lane's xi normal, r x
    // this
    Real ax[3][3] = {{0.0}}, n3_[2] = {0.0, 1.0};
    const LcPos at = ce.At(gi, gj, gk);
    auto csput = [&]() {   // (q: in those axes, the half ranges about the lane's normals)
      Real K[3][3], P[3][3], M[3][3], N[3][3], V[3][3];
      const int s[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          K[a][b] = 0.0;
          for (int c = 0; c < 3; ++c) {
            for (int d = 0; d < 3; ++d) {K[a][b] += ax[c][a]*q[CLN_D11+s[c][d]]*ax[d][b];}
          }
        }
      }
      // (the third family's own axes: r, the direction level with r and the normal, it)
      for (int c = 0; c < 3; ++c) {
        N[0][c] = ax[0][c]; N[1][c] = ax[1][c];
        N[2][c] = n3_[0]*ax[1][c] + n3_[1]*ax[2][c];
        V[0][c] = ax[0][c]; V[2][c] = N[2][c];
        V[1][c] = n3_[1]*ax[1][c] - n3_[0]*ax[2][c];
      }
      for (int f = 0; f < 3; ++f) {
        for (int c = 0; c < 3; ++c) {
          P[f][c] = M[f][c] = 0.0;
          for (int a = 0; a < 3; ++a) {
            P[f][c] += q[kb+3*f+a]*((f == 2) ? V[a][c] : ax[a][c]);
            M[f][c] += (f == 0) ? km[a]*ax[a][c] : N[f][a]*K[a][c];
          }
          if (f > 0) {M[f][c] -= P[f][c];}
        }
      }
      q[CLN_D11] = K[0][0]; q[CLN_D11+1] = K[1][1]; q[CLN_D11+2] = K[2][2];
      q[CLN_D11+3] = K[0][1]; q[CLN_D11+4] = K[0][2]; q[CLN_D11+5] = K[1][2];
      Real hp[3], hm[3], kc[9];
      for (int f = 0; f < 3; ++f) {   // the mesh's families: a quarter's may be turned
        const int l = ce.OfMesh(2*f + 1, at.a), e = l/2;
        const bool up = (l & 1);
        hp[f] = up ? q[CLN_HP+e] : -q[CLN_HM+e];
        hm[f] = up ? q[CLN_HM+e] : -q[CLN_HP+e];
        for (int c = 0; c < 3; ++c) {
          q[kb+3*f+c] = up ? P[e][c] : -M[e][c];
          kc[3*f+c] = up ? M[e][c] : -P[e][c];
        }
      }
      for (int f = 0; f < 3; ++f) {q[CLN_HP+f] = hp[f]; q[CLN_HM+f] = hm[f];}
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
      for (int a = 0; a < 9; ++a) {   // (k-, as rad_vet_closure_rays.cpp)
        cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/q[CLN_J] : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
      }
    };
    if (cub) {
      const int o = ce.sl(c).o;
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {
          for (int b = 0; b < 3; ++b) {ax[a][c] += la(at.a,3*c+b)*fr(3*a+b,o);}
        }
      }
      n3_[0] = ne(0,o); n3_[1] = ne(1,o);
    }
    const LcArea A = ar(ce.sl(c).r);
    const int64_t ua = mp.At(LC_N, gm, gi, gj, gk), un = mp.Num(gm);
    auto ut = [&](const int s) {return u(ua + s*un);};
    const Real jm = ut(LC_J)/iso(LC_J,c);   // (the shares' float sum taken out)
    // (a moment: the sampled one of I - J, J's exact)
    // (ray_lc_shell: less what the lines add to the shell-mean light's)
    // (out- and inward light take off the share of the round star's error that each holds
    // of that star's light, LcCommon.  One share for both, the darkest half range's,
    // fell from .04 to .004 in the clear cells above a star, where next to no light comes
    // back in, with any small change of that: J 12 % off with the lines' own light right.
    // The sideways half ranges cut the same light otherwise: they have the two shares'
    // mean by the star's light, no shares of their own.  With those (a spotted star's
    // disc) J lost another light than K_rr and H_r did, by 1e-3 J, as much as K_rr -
    // H_r^2/J of a star's narrow light: below 0 in 38900 clear cells.  The error's J'
    // part by the same shares.  The shares are of the light with J' off, as it stays in
    // the moments: of the light before, a dark half range kept the difference of the two
    // J', K below 0 by 1e-9 to 1e-6 J) (J': file head; what it takes out of J, the
    // isotropic share of K and H+- loses too, so that D's trace is 1 and the flux in
    // thick gas is S's own difference)
    const Real xj = ut(LC_X)/static_cast<Real>(sc(t).chi);
    // (up, down; K's part; J's share)
    Real sh_[3][2] = {}, ck[3] = {0.0, 0.0, 0.0}, b = 0.0;
    const Real xh = kn ? static_cast<Real>(kt(LC_X,c)) : 0.0;
    // (its lines' J')
    const Real xe = kn ? ke(LC_X,c)/static_cast<Real>(kc_(c).chi) : 0.0;
    if (kn && LcCommon(ut(LC_J), ke(LC_J,c)) > 0.0) {
      const Real gp = ke(LC_KP,c), gm_ = ke(LC_KM,c);
      sh_[0][0] = fmax(LcCommon(ut(LC_KP) - xj/6.0, gp - xe/6.0), 0.0);
      sh_[0][1] = fmax(LcCommon(ut(LC_KM) - xj/6.0, gm_ - xe/6.0), 0.0);
      b = (gp + gm_ > 0.0) ? (sh_[0][0]*gp + sh_[0][1]*gm_)/(gp + gm_) : 0.0;
      ck[0] = sh_[0][0]*(kt(LC_KP,c) - xh/6.0) + sh_[0][1]*(kt(LC_KM,c) - xh/6.0);
      for (int a = 1; a < 3; ++a) {
        sh_[a][0] = sh_[a][1] = b;
        ck[a] = b*(kt(LC_K+a-1,c) - xh/3.0);
      }
    }
    // (what a moment loses of the star's error)
    auto off = [&](const int s) {
      if (s == LC_K || s == LC_K + 1) {return ck[s-LC_K+1];}
      Real f = b;
      if (s >= LC_HP && s < LC_HP + 3) {f = sh_[s-LC_HP][0];}
      if (s >= LC_HM && s < LC_HM + 3) {f = sh_[s-LC_HM][1];}
      if (s >= LC_KP && s < LC_KP + 9) {f = sh_[(s-LC_KP)/3][0];}
      if (s >= LC_KM && s < LC_KM + 3) {f = sh_[0][1];}
      return f*(kt(s,c) - xh*LcEven(s));
    };
    const Real ju = LcUniform(ut, [&](const int s) {return iso(s,c);}, jm);
    auto mo = [&](const int s) {
      const Real y = ut(s) + ju*(LcEven(s) - iso(s,c)) - xj*LcEven(s);
      return kn ? y - off(s) : y;
    };
    q[CLN_J] = q[CLN_JR] = jm - xj - (kn ? ck[0] + ck[1] + ck[2] : 0.0);
    for (int a = 0; a < 6; ++a) {q[CLN_D11+a] = LcKat(mo, a);}
    // (of the flux beyond the shell-mean star's, whose own moments are exact already: ke
    // - kt, by the half range's own share as in off: by the mean one a cell whose two
    // half ranges hold unequal shares had some of the star's flux mended a second time.
    // Less the star's level light, js, which has no flux: in moving gas the out- and
    // inward shares differ by that of v, and that difference of level light passed for
    // flux of the star, so .4 of the error of the flux 4 beta.K_1 J stayed.  The sideways
    // pairs have one share: none of it there)
    const Real je = kn ? ke(LC_J,c)/iso(LC_J,c) : 0.0;
    const Real js = !(je > 0.0) ? 0.0
                                : LcUniform([&](const int s) {return ke(s,c);},
                                            [&](const int s) {return iso(s,c);}, je);
    Real hp_[3], hm_[3], ep_[3], em_[3], dp_[3], dm_[3];
    for (int a = 0; a < 3; ++a) {
      const int s = LC_HP + a, r = LC_HM + a;
      hp_[a] = mo(s);
      hm_[a] = mo(r);
      ep_[a] = kn ? hp_[a] - sh_[a][0]*(ke(s,c) - kt(s,c) - (a ? 0.0 : js*iso(s,c))) :
                    hp_[a];
      em_[a] = kn ? hm_[a] - sh_[a][1]*(ke(r,c) - kt(r,c) - (a ? 0.0 : js*iso(r,c))) :
                    hm_[a];
    }
    LcLevelFlux([&](const int s, const int b) {return aim(6*b+s,c);},
                (jm > 0.0) ? ju/jm : 0.0, n3_[0], n3_[1], ep_, em_, dp_, dm_);
    for (int a = 0; a < 3; ++a) {
      q[CLN_HP+a] = hp_[a] + dp_[a];
      q[CLN_HM+a] = hm_[a] + dm_[a];
      km[a] = mo(LC_KM+a);
      for (int b = 0; b < 3; ++b) {q[kb+3*a+b] = mo(LC_KP+3*a+b);}
    }
    // (K- of a sideways family is read as K - K+: K_ra loses the star's error by the out-
    // and inward shares, K+_ar by their mean, so K- alone had all that these differ by,
    // up to 2e-3 of K+: light mirrored in that axis had other halves.  Each takes half)
    if (kn) {
      Real d[3] = {0.0, 0.0, 0.0};
      for (int a = 1; a < 3; ++a) {
        const int s = LC_KM + a, r = LC_KP + a;
        d[a] = 0.5*(b*(kt(s,c) + kt(r,c)) - off(s) - off(r));
      }
      q[kb+3] += d[1];
      q[kb+6] += n3_[0]*d[1] + n3_[1]*d[2];
    }
    // (the lines' flux, of the axes that hold the half ranges)
    const Real h_[3] = {q[CLN_HP] + q[CLN_HM], q[CLN_HP+1] + q[CLN_HM+1],
                        q[CLN_HP+2] + q[CLN_HM+2]};
    // the end cells' outward half ranges: the light the lines take out through the mesh's
    // x1 face (read by that face only; the face slots beyond the top are x1 ghosts)
    // Their momentum likewise (HrPi: div Pi, the flux that pushes the gas): the cell's
    // mean holds less of its outward light the thicker it is.  By the lines' own sum for
    // uniform light, so that this one is exact: 1/6 along r, 0 across
    // (LcLevelFlux's change of H lies in both half ranges: none to the other alone)
    if (gi == 0 && opn && i00 == 0) {
      q[CLN_HP] = hp_[0];
      q[CLN_HM] = -w4*ut(LC_F+1)/A.r0;
      const Real g = ut(LC_F+2)/iso(LC_F+2,c);
      for (int a = 0; a < 3; ++a) {
        km[a] = (a == 0) ? g/6.0 : w4*(ut(LC_F+2+a) - g*iso(LC_F+2+a,c))/A.r0;
      }
      const Real v = kn ? ke(LC_F+2,c)/iso(LC_F+2,c) : 0.0;
      if (v > 0.0) {
        q[CLN_HM] += sh_[0][1]*w4*(ke(LC_F+1,c)/A.r0 - a0);
        for (int a = 0; a < 3; ++a) {
          km[a] -= sh_[0][1]*((a == 0) ? (v - b0)/6.0 :
                             w4*(ke(LC_F+2+a,c) - v*iso(LC_F+2+a,c))/A.r0);
        }
      }
    }
    if (gi == n1 - 1 && !per) {
      const int y = ce.sh(gi).hr + c - ce.sh(gi).c0, z = y*n3 + t % n3;
      q[CLN_HM] = hm_[0];
      q[CLN_HP] = w4*bu(1,z)/A.r1;
      const Real g = bu(2,z)/bis(2,y);
      for (int a = 0; a < 3; ++a) {
        q[kb+a] = (a == 0) ? g/6.0 : w4*(bu(2+a,z) - g*bis(2+a,y))/A.r1;
      }
      const Real v = kn ? kh(2,y)/bis(2,y) : 0.0;
      if (v > 0.0) {
        q[CLN_HP] -= sh_[0][0]*w4*(kh(1,y)/A.r1 - a1);
        for (int a = 0; a < 3; ++a) {
          q[kb+a] -= sh_[0][0]*((a == 0) ? (v - b1)/6.0 :
                        w4*(kh(2+a,y) - v*bis(2+a,y))/A.r1);
        }
      }
    }
    q[CLN_C1] = ut(LC_C1) - (kn ? b*kt(LC_C1,c) : 0.0);
    // a shell with a share s < 1: s of the lines' light and 1 - s of the diffusion
    // limit's, J + 3 n . H of the lines' own J and H (as below the cut, where s = 0): the
    // shape alone changes.  So the closure moves with the state, not at once where the
    // cut does (a cell that the lines leave dark, J <= 0 at a start, has no such state:
    // StoreMoments)
    if (cut && shr(gi + i00) < 1.0 && q[CLN_J] > 0.0) {
      LcThick(q, &q[kb], km, h_, cub ? n3_[0] : 0.0, cub ? n3_[1] : 1.0, shr(gi + i00));
    }
    if (cub) {csput(); face(); return;}
    if (jo) {
      vc(m,VETRAY_J,k,j,i) = q[CLN_J];
      for (int a = 0; a < 6; ++a) {vc(m,VETRAY_J+1+a,k,j,i) = q[CLN_D11+a];}
      for (int a = 0; a < 3; ++a) {vc(m,VETRAY_J+7+a,k,j,i) = q[CLN_HP+a] + q[CLN_HM+a];}
    }
    for (int a = 0; a < 3; ++a) {q[CLN_KMX+a] = km[a];}
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
    face();
  });
  LcSpent(D.us[0]);
  HrShapes();
  LcPhase(nullptr);
  lc_inb = false;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::LcFaceLevel
//! \brief the light of moving gas, 4 beta.n S, through the faces: the few lines that
//! cross one give it the flux 4 beta.K_1 S, K_1 uniform light's momentum flux by the same
//! lines, 1/3 of the face's normal to some % (LcLevelFlux: the same error of the cells'
//! own flux).  What they miss, 4 beta.(n/3 - K_1) S, the mean of the two cells beside the
//! face, to slot CLF_GL for the face law, which takes the part emitted there
//! (SbracketDir).  Of the closure alone: once per build and solve (lc_lvl).  false: gas
//! at rest.  Each cell emits by its own beta, (10 (beta.n)^2 - 2 beta^2) S to second
//! order, the same both ways: through half the directions Q S, Q = 5/8 beta_N^2 + 1/8
//! beta^2. Between opaque cells of one S the face so had the flux (Q_l - Q_r) S, first
//! order in the cells' size and without dt (rotating gas: 2 to 4 % of its light's radial
//! flux, 18 % after a short step), where one beta at the face, as S is one there, has
//! none.  And P v goes through the face with the gas's mass, as E v does there
//! (FaceAdvect) and P v in the diffusion share (FaceCross): by the cells' mean beta.N
//! plus the face's slip.  The cells' own beta.N is not 0 where the gas moves along the
//! face: a cubed sphere's cell has its v about its centre's direction, its x1 face the
//! area's mean normal

bool RadiationVet::LcFaceLevel() {
  if (!RayDop()) {return false;}
  // (a restart's first solve; none before the lines' ends are known: LcHin)
  if (lcs == nullptr) {
    if ((cln_rcut_on && cln_rcut < 0) || LcNoRim()) {return false;}
    LcSetup();
  }
  LcData &D = *lcs;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const LcCells ce = D.ce;
  auto org = D.org;
  auto cs = cln_s;
  auto la = D.la, fr = D.fr;
  auto gn = cln_gn;
  const int n1 = D.n1, n3 = D.n3, ic = D.ic, sf = cs.extent_int(1) - CLN_NSF;
  const Real w4 = D.w/(4.0*M_PI);
  const bool slp = cln_slip.size() > 0;
  auto sl = cln_slip;
  const Real cl = c_light;
  const bool per = D.per, cub = (ce.g == LC_CS), flat = ce.flat;
  const LcEdges eg = {ce, D.ar, n1, D.nct, D.mir[0] && !per, D.mir[1] && !per};
  const LcSide si = {eg, D.iso, D.biso};
  for (int dir = 0; dir < (flat ? 2 : 3); ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for(
        "lc_facelevel", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3 - 1 + dk, 0,
        nx2 - 1 + dj, 0, nx1 - 1 + di,
        KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
          const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k,
                    n2 = org(m,3);
          const int c = ks + k, b = js + j, a = is + i;
          Real &y = fc(m,CLF_GL,c,b,a);
          y = 0.0;
          const int hi = di*(i == nx1) + dj*(j == nx2) + dk*(k == nx3);
          LcFaceAt at(ce, n1, n2, per, dir, hi, gi, gj, gk);
          // (none below the ray cut and through the mesh's own ends; between layers the
          // finer cells' faces: LcFaces)
          if (gi < ic || (dir == 0 && !at.in && !per) ||
              (at.in && ce.sh(at.io == gi ? gi - 1 : gi).n2 != n2)) {
            return;
          }
          at.Frame(ce);
          Real o[5], K[3], N[3] = {0.0, 0.0, 0.0};
          si.Sum(at.lf, at.tc, 1.0, si, o);
          const Real s = eg.Area(at.lf, at.tc/n3), wa = (s > 0.0) ? w4/s : 0.0;
          for (int e = 0; e < 3; ++e) {K[e] = wa*o[2+e];}
          N[dir] = 1.0;
          if (cub) {   // (to Cartesian, as LcFaces' momentum flux)
            const int f = at.lf, g = at.tc % n3, q = ce.sl(at.tc/n3).o;
            const int a0 = (f > 1) ? 9*(f - 1) : 0;
            const Real sg = ((f ^ at.f_) & 1) ? -1.0 : 1.0;
            Real w[3] = {0.0, 0.0, 0.0}, x2 = 0.0;
            for (int d = 0; d < 3; ++d) {
              for (int e = 0; e < 3; ++e) {w[e] += fr(a0+3*d+e,q)*K[d];}
            }
            for (int e = 0; e < 3; ++e) {
              K[e] = sg*(la(g,3*e)*w[0] + la(g,3*e+1)*w[1] +
                         la(g,3*e+2)*w[2]);
              N[e] = gn.At<CLG_N>(m,3*dir+e,c,b,a);
              x2 += N[e]*N[e];
            }
            for (int e = 0; e < 3; ++e) {N[e] /= sqrt(x2);}
          }
          Real l = 0.0, r = 0.0, nl = 0.0, nr = 0.0, bl = 0.0, br = 0.0;
          for (int e = 0; e < 3; ++e) {
            const Real u = cs(m,sf+2+e,c-dk,b-dj,a-di),
                       v = cs(m,sf+2+e,c,b,a);
            l += u*(N[e]/3.0 - K[e]);
            r += v*(N[e]/3.0 - K[e]);
            nl += u*N[e];
            nr += v*N[e];
            bl += u*u;
            br += v*v;
          }
          const Real Sl = fmax(
              cs(m,sf,c-dk,b-dj,a-di)*cs(m,CLN_JR,c-dk,b-dj,a-di),
              0.0);
          const Real Sr = fmax(cs(m,sf,c,b,a)*cs(m,CLN_JR,c,b,a), 0.0);
          y = 2.0*(l*Sl + r*Sr) +
              0.0625*(Sl + Sr)*(5.0*(nr*nr - nl*nl) + (br - bl));
          if (slp) {y += sl(m,dir,c,b,a)/(3.0*cl)*0.5*(Sl + Sr);}
        });
  }
  LayerMatch(cln_fc1, CLF_GL);   // (a coarser cell's face: its sub-faces' mean)
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcLayOwn
//! \brief dbg_lay_book: the energy through the faces between a coarse and a finer shell,
//! summed by the coarse cell from the lines' own segments in it (own(2 t + side), t its
//! slot and lane, + along r), both ways of every line of batch ib: apart from the
//! solver's tallies, which sort the same light by the fine cells

void RadiationVet::LcLayOwn(const int ib, const DvceArray1D<Real> &own) {
  LcData &D = *lcs;
  const int n3 = D.n3;
  const LcRange R = D.rg[ib];
  const int p0 = R.p0;
  const unsigned eb = R.e0;
  auto pc = D.pc;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto lw = D.lw;
  const LcStore q = {D.q, n3};
  const LcCells ce = D.ce;
  const DvceArray1D<Real> o = own;
  Kokkos::parallel_for("lc_layown", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    const LcPiece P = pc(p0 + t/n3);
    const int a = t % n3, d = P.f & 1, st = d ? -1 : 1, e1 = d ? s0(P.l) - 1 : s0(P.l+1);
    // (with the crossing below the ray cut, whose exit the walk made)
    for (int j = (P.f >> 1) == 2 ? -1 : 0; j < P.n; ++j) {
      const int s = P.s + st*j;
      if (s + st == e1) {continue;}
      const LcSeg g = sg(s), h = sg(s+st);
      const int ig = ce.sl(g.c).i, ih = ce.sl(h.c).i;
      if (ig == ih || ce.sh(ig).n2 == ce.sh(ih).n2) {continue;}
      const bool gc = ce.sh(ig).n2 < ce.sh(ih).n2;   // (g is the coarse one)
      const LcSeg c = gc ? g : h;
      const int side = (gc ? ih > ig : ig > ih) ? 1 : 0;
      const Real up = (ih > ig) ? 1.0 : -1.0;
      const Real f = q.X((d ? g.e1 : g.e0) - eb, ce.Lane(a, g.dk)).d;
      const int64_t z = static_cast<int64_t>(c.c)*n3 + ce.Lane(a, c.dk);
      Kokkos::atomic_add(&o(2*z + side), up*lw(P.l)*f);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcLayBook
//! \brief dbg_lay_book: LcLayOwn's sums, all ranks', per area to LayerBook, with the
//! fine faces' own sums raw(m,k,j,side): the lines' light on both sides, before the fine
//! faces are cleared of the shell-mean star's error (lc_shell.cpp; the coarse face
//! then takes their mean, FixFlux, so the rows have one flux: LAYROW)

void RadiationVet::LcLayBook(const DvceArray1D<Real> &sum,
                             const DvceArray4D<Real> &raw) {
  LcData &D = *lcs;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sum);
    MPI_Allreduce(MPI_IN_PLACE, h.data(), static_cast<int>(h.size()), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
    Kokkos::deep_copy(sum, h);
  }
#endif
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic;
  const Real w4 = D.w/(4.0*M_PI);
  const LcCells ce = D.ce;
  auto org = D.org;
  auto ar = D.ar;
  auto cl = cln_s;
  auto ro = pmy_pack->pmesh->play->Roles();
  DvceArray5D<Real> own("lay_own", pmy_pack->nmb_thispack, 1, cl.extent_int(2),
                        cl.extent_int(3), cl.extent_int(4));
  par_for("lc_laybook", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 1, 0, nx3 - 1,
          0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    const int i = s ? nx1 : 0, gi = org(m,0) + (s ? nx1 - 1 : 0);
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    Real &y = own(m,0,ks+k,js+j,is+i);
    if (ro(2*m + s,0) != 2) {
      y = raw(m,k,j,s);
    } else if (gi + s < ic || gi < 0) {
      y = NAN;
    } else {
      const int64_t t = ce.Num(gi, gj, gk);
      const LcArea A = ar(ce.sl(t/ce.n).r);
      y = w4*sum(2*t + s)/(s ? A.r1 : A.r0);
    }
  });
  LayerBook(own);
}

}  // namespace radvet
