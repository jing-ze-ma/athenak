//========================================================================================
// Athena++ (Kokkos version) astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_face.cpp
//! \brief TEST ray_trk_sf: a cell's S up to the places it shares with others (TrkNodes):
//!   S_n = S + s (E_n - E) >= 0, s = dS/dE of gas in balance with its light (1; T held: the
//!   scattered part), E_n the one value of E at a face, an edge, a corner of all cells that
//!   touch there, by 1/delta (at a face: the line in tau between the two centres).  The
//!   faces' rises added up at an edge gave each cell its own value there: a cell above its
//!   neighbours fell below them at its corners and took light from them, and cell-to-cell
//!   differences in thick gas grew x 1.5 a step
//! TrkFaceLight, TrkFaceLine (TEST TRK_JF: S_f = J_f): numbers only, not read by the lines
//! r is the light found at the face by the last sweep over that line (TrkFaceLight: a36f's
//! FzFaceLight, ac165dbab, the same law as today's rays' FZ_S5 = 5), so S_f follows the
//! new E at once and only the shape r lags

#include <cmath>
#include <cstdlib>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkFaceLight
//! \brief r of every face of a cell (trk_fz 6 + 2 dir + side) from the sweep just made, whose
//! S (0), E (1), beta (2-4) and s (5) VetRaySource left there.  From either centre I = J + 3
//! mu H (>= 0, of the cell's J) goes on to the face, the half cell adds S linear to its S_f:
//!   J_f = light + (a_L + a_R)/2 E_f,  a = s (1 - b), b = int phi(t/mu) dmu,
//!   E_f' = (J_f - a_L a_R E_f)/(1 - a_L a_R):
//! the light both opaque sides hold of their own is not asked for again.  Both cells of a
//! face make the same value

Real RadiationVet::TrkFaceLight() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  auto fz = trk_fz;
  auto cs_ = cln_s;
  auto bv_ = vray_bf;
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  auto cv = vray_cs;
  auto iw_ = iw;
  const Real efl = e_floor;
  // (S and E over the sweep's J: the shapes; 12: the moments are the laboratory's, the
  // source's E comoving: J0 = J E0/E, H0 = H - 4/3 beta J)
  par_for("trk_fz", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real jr = cs_(m,CLN_JR,k,j,i);
    fz(m,12,k,j,i) = exp(cv(m,5,k,j,i))/
                     fmax(iw_(m,VET_IW_EN,k,j,i), fmax(efl, 1.0e-300));
    for (int n = 0; n < 2; ++n) {fz(m,n,k,j,i) = (jr > 0.0) ? fz(m,n,k,j,i)/jr : 1.0;}
    for (int c = 0; c < 3; ++c) {fz(m,2+c,k,j,i) = dop ? bv_(m,c,k,j,i) : 0.0;}
  });
  GhostFill(trk_fz, 0, 6);
  GhostFill(trk_fz, 12, 1);
  GhostFill(cln_s, CLN_HP, 6);
  GhostFill(cln_s, CLN_JR, 1);
  SolveArgs x = MakeArgs();
  auto x3v = pmy_pack->pcoord->x3v;
  for (auto &a : trk_fr) {
    if (!a.is_allocated()) {
      a = DvceArray5D<Real>("trk_fr", fz.extent(0), 6, fz.extent(2), fz.extent(3), fz.extent(4));
    }
  }
  if (trk_frt[2] > trk_frt[1]) {   // (a sweep at the last one's time again, or before it
    std::swap(trk_fr[0], trk_fr[1]);   // after a retry: in its place)
    trk_frt[0] = trk_frt[1];
  }
  trk_frt[1] = trk_frt[2];
  if (trk_frt[0] >= trk_frt[1]) {trk_frt[0] = -1.0e300;}
  auto r1 = trk_fr[1];
  Real dm = 0.0;
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  Kokkos::parallel_reduce("trk_jf", Kokkos::RangePolicy<DevExeSpace>(0, (nmb1 + 1)*nk*nj*ni),
  KOKKOS_LAMBDA(const int id, Real &dx) {
    const int i = id%ni + is, j = (id/ni)%nj + js, k = (id/(ni*nj))%nk + ks;
    const int m = id/(ni*nj*nk);
    const Real mu[4] = {0.06943184420297371, 0.33000947820757187,
                        0.6699905217924281, 0.9305681557970263};
    const Real wm[4] = {0.17392742256872692, 0.32607257743127307,
                        0.32607257743127307, 0.17392742256872692};
    for (int f = 0; f < 2*x.nf; ++f) {
      const int dir = f/2, up = f%2, di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
      const int kf = k + up*dk, jf = j + up*dj, fi = i + up*di;
      Real rn = 1.0;
      if (!IsBoundaryFace(x, dir, m, kf, jf, fi)) {
        Real wl, wr, tg[4], hw[2];
        HcTauW(x, dir, m, kf, jf, fi, wl, wr, tg, hw);
        Real lt = 0.0, b[2] = {0.0, 0.0}, t[2], e[2], s[2], g[2], q[2];
        Real w[2][4], a[2][4], y[2][2][4];   // (e^-t, phi, the centres' light up and down)
        for (int z = 0; z < 2; ++z) {
          const int kc = kf - (1 - z)*dk, jc = jf - (1 - z)*dj, ic = fi - (1 - z)*di;
          const Real jr = fmax(x.cs(m,CLN_JR,kc,jc,ic), 0.0);
          t[z] = hw[z]*exp(cv(m,0,kc,jc,ic));
          e[z] = fz(m,1,kc,jc,ic)*jr;
          q[z] = jr;
          s[z] = fz(m,0,kc,jc,ic)*jr;
          g[z] = fz(m,5,kc,jc,ic);
          Real bn = 0.0;   // (beta along the face's normal)
          if (x.cub) {
            for (int c = 0; c < 3; ++c) {
              bn += CsG<CLG_N>(x, m,3*dir+c,kf,jf,fi)*fz(m,2+c,kc,jc,ic);
            }
          } else if (x.sph) {
            Real fr[3][3];
            LocalBasis(x.x2v(m,jc), x3v(m,kc), fr);
            for (int c = 0; c < 3; ++c) {bn += fr[dir][c]*fz(m,2+c,kc,jc,ic);}
          } else {
            bn = fz(m,2+dir,kc,jc,ic);
          }
          const Real j0 = jr*fz(m,12,kc,jc,ic);
          const Real h0 = (CellHalf(x, dir, m, kf, jf, fi, kc, jc, ic, true) +
                           CellHalf(x, dir, m, kf, jf, fi, kc, jc, ic, false) -
                           4.0/3.0*bn)*jr;
          Real u = 0.0;
          for (int n = 0; n < 4; ++n) {
            const Real h = t[z]/mu[n], c = 0.5*wm[n];
            w[z][n] = exp(-h);
            a[z][n] = (h > 1.0e-6) ? -expm1(-h)/h : 1.0 - 0.5*h;
            for (int d = 0; d < 2; ++d) {
              y[z][d][n] = fmax(j0 + (d ? -3.0 : 3.0)*mu[n]*h0, 0.0);
              u += c*y[z][d][n];
            }
            b[z] += 2.0*c*a[z][n];
          }
          // (its J the sweep's: where I >= 0 cuts J + 3 mu H, streaming light, it has 4/3 J)
          for (int n = 0; n < 4; ++n) {
            for (int d = 0; d < 2; ++d) {y[z][d][n] *= (u > 0.0) ? j0/u : 1.0;}
          }
        }
        const Real tt = t[0] + t[1];
        const Real el = (tt > 0.0) ? (e[0]*t[1] + e[1]*t[0])/tt : 0.5*(e[0] + e[1]);
        const Real jl = (tt > 0.0) ? (q[0]*t[1] + q[1]*t[0])/tt : 0.5*(q[0] + q[1]);
        const Real eo = fz(m,6+f,k,j,i)*el;
        Real c[2], o[2];   // 1 - a; S_f of the sweep
        for (int z = 0; z < 2; ++z) {
          // (the side's own light: s E_f with the shares below, the rest of its S here)
          lt += 0.5*(1.0 - b[z])*fmax(s[z] - g[z]*e[z], -g[z]*eo);
          o[z] = fmax(s[z] + g[z]*(eo - e[z]), 0.0);
          c[z] = 1.0 - g[z]*(1.0 - b[z]);
        }
        // up (d 0) from centre 0, down from centre 1, to the face; what the other centre has
        // beyond the light that goes on to it came between the two, by the space alone: half
        // of it before the face
        for (int d = 0; d < 2; ++d) {
          const int z = d, v = 1 - d;
          for (int n = 0; n < 4; ++n) {
            const Real f0 = w[z][n]*y[z][d][n] + (a[z][n] - w[z][n])*s[z];
            const Real f1 = f0 + (1.0 - a[z][n])*o[z];
            const Real p = w[v][n]*f1 + (a[v][n] - w[v][n])*o[v] + (1.0 - a[v][n])*s[v];
            lt += 0.5*wm[n]*(f0 + 0.5*w[z][n]*w[v][n]*(y[v][d][n] - p));
          }
        }
        const Real de = c[0] + c[1] - c[0]*c[1];   // 1 - a_L a_R
        const Real en = (de > 0.0) ? (lt + (0.5*(c[0] + c[1]) - c[0]*c[1])*eo)/de : eo;
        rn = (jl > 0.0) ? en/jl : 1.0;   // (over the sweep's own J: a number of the rays)
      }
      r1(m,f,k,j,i) = rn;
      dx = fmax(dx, fabs(rn - fz(m,6+f,k,j,i))/fmax(rn, 1.0e-3));
    }
  }, Kokkos::Max<Real>(dm));
  return GlobalReduce(dm, true);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkFaceLine
//! \brief r for the sweep to come (trk_fz 6 on): on the line in time through the last two
//! sweeps, not below 0 (the last one's alone lags by a step: first order), 1 before any

void RadiationVet::TrkFaceLine() {
  if (!(trk_frt[1] > -1.0e299)) {return;}
  const Real w = (trk_frt[0] > -1.0e299 && trk_frt[2] > trk_frt[1]) ?
                 (trk_frt[2] - trk_frt[1])/(trk_frt[1] - trk_frt[0]) : 0.0;
  auto fz = trk_fz, a = trk_fr[0], b = trk_fr[1];
  auto &id = pmy_pack->pmesh->mb_indcs;
  par_for("trk_fline", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 5, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int i) {
    const Real y = b(m,n,k,j,i);
    fz(m,6+n,k,j,i) = (w == 0.0) ? y : fmax(y + w*(y - a(m,n,k,j,i)), 0.0);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkFaceRise
//! \brief E and dS/dE of the own cells (D.eg) of the state in vray_cs, for TrkNodes

void RadiationVet::TrkFaceRise(TrkData &D) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int64_t n2 = 2*static_cast<int64_t>(D.nc)*D.n3;
  if (static_cast<int64_t>(D.eg.size()) != n2) {
    D.eg = DvceArray1D<Real>();
    D.eg = DvceArray1D<Real>("trk_eg", n2);
  }
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto eg = D.eg;
  auto v = vray_cs;
  par_for("trk_rise", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    eg(2*t) = exp(v(m,5,k,j,i));
    eg(2*t+1) = v(m,6,k,j,i);
  });
}

}  // namespace radvet
