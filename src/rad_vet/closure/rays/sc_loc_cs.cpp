//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_cs.cpp
//! \brief rad_vet/ray_local = true on the cubed sphere (prototype, default off): the
//! directions fixed in each cell's own frame (e_r, e_a, e_b) of its panel
//! (rays/sc_loc_frame.hpp), the light moved between them semi-Lagrangian as on sp
//! (rays/sc_loc_sweep.cpp): the ray of local direction d at a cell is the straight line
//! along n = E^T l_d; its foot, chord and own-cell part are the cs sweep's (ScRayChord,
//! ScCsStencil: bilinear in a panel, linear across a seam strip, barycentric at a cube
//! vertex); at each stencil cell the cell's light is read in angle (ScLocGrid::At) at
//! the line's direction in that cell's panel frame AT THE FOOT, so the in-panel turn
//! and the seam's turn are one angle read (no wall or seam direction map).  Inward and
//! turned rays read inward directions only (mu only grows along a line): every value
//! read is final, no iteration.  The segment (ScSegFinish), top inflow, inner face and
//! the time-dependent step are the shared ones.  Band: the cs dense band, all
//! directions, per shell (ScCsHalo; on-rank owners read directly).  No overlap-table
//! foot (its tables hold global directions): the point foot, as sp's ray_local.

#include <math.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

namespace radvet {

namespace {

constexpr int kCsLocCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // (ScLocSet's rings)

// the ring grid of ScLocSet's set d (as sc_loc_sweep.cpp's)
ScLocGrid CsLocGrid(const int ord, const std::vector<double> &d) {
  ScLocGrid g;
  g.ord = ord;
  int o = 0;
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    g.off[r] = o;
    g.nr[r] = kCsLocCnt[h];
    g.al[r] = std::acos(std::min(std::max(d[4*o], -1.0), 1.0));
    o += kCsLocCnt[h];
  }
  g.off[ScLocGrid::kR] = o;
  g.al[0] = 0.0;
  g.al[ScLocGrid::kR - 1] = M_PI;
  return g;
}

// one shell's readers of the pass: c -> (m, k, j, d0 + dd)
struct ScLocCsSolve {
  bool inw, emi, tbh, dop, kl;
  int wk, lv;
  int i, l, n1, is, ie, wb, nx2, nx3, c2, c3, n, d0, nd, spe, bko, bjo, nc;
  Real iemit, itop;
  ScLocGrid g;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_csr) cr;
  decltype(RadiationVet::vgd_lcp) lp;
  decltype(RadiationVet::vgd_csblk) bl;
  decltype(RadiationVet::vgd_cscm) cm;
  decltype(RadiationVet::vgd_csnb) nb;
  decltype(RadiationVet::vgd_csown) ow;
  DvceArray2D<Real> x1v, x1f;
  decltype(RadiationVet::vgd_cs) cs;
  decltype(RadiationVet::vray_bf) bv;
  decltype(RadiationVet::vray_cnt) cnt;
  decltype(RadiationVet::vgd_x1f) xf;
  decltype(RadiationVet::vgd_lcv) lcv;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    // (ray_local_map = k: lanes along k, then j, direction, block; else direction fastest)
    int d, j, k, m;
    if (kl) {
      int t = c;
      k = wb + t % nx3;
      t /= nx3;
      j = wb + t % nx2;
      t /= nx2;
      d = d0 + t % nd;
      m = t/nd;
    } else {
      d = d0 + c % nd;
      int t = c/nd;
      j = wb + t % nx2;
      t /= nx2;
      k = wb + t % nx3;
      m = t/nx3;
    }
    if ((xf(m) >> 3) != lv) {return;}   // (several MeshBlocks along x1: this level's)
    const int lcb = lcv(m);   // (the block's first swept shell, ScCutSet)
    const Real mu = dir(d,0);
    const Real rh[3] = {cr(m,k,j,0), cr(m,k,j,1), cr(m,k,j,2)};
    Real ec[3][3];
    ScLocCsFrame(lp(m,k,j), rh, ec);
    Real nv[3];
    ScLocToCart(mu, dir(d,1), dir(d,2), ec, nv);
    const Real nx = nv[0], ny = nv[1], nz = nv[2];
    const Real r = x1v(m,i), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    Real iv, dst;
    if (inw && l == n1 - 1 && (xf(m) & 2)) {
      // top face: extrapolated S (vacuum) or the bath, attenuated (as the body kernel)
      const Real rtop = x1f(m,ie+1);
      const Real ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
      const Real sbl = exp(ScLab(cs, dop, 1, m, k, j, i-1, nx, ny, nz));
      iv = ScTopInflow(ch0, ds, s0, sbl, tbh, itop);
      dst = ds;
    } else {
      int typ, iu;
      Real ds, dso;
      ScRayChord(inw, l, lcb, m, i, zr, p2, x1v, x1f, true, typ, iu, ds, dso);
      dst = (typ == 2) ? 0.0 : ds;
      // the foot (Cartesian, unit) and its cs stencil
      Real xh[3] = {r*rh[0] - ds*nx, r*rh[1] - ds*ny, r*rh[2] - ds*nz};
      const Real iru = 1.0/sqrt(xh[0]*xh[0] + xh[1]*xh[1] + xh[2]*xh[2]);
      for (int q = 0; q < 3; ++q) {xh[q] *= iru;}
      const int lf = bl(m,3), ncm = nc >> lf;
      ScCsSt st;
      const bool sok = ScCsStencil(xh, bl(m,0), bl(m,1), bl(m,2), wb, c2, c3, ncm,
                                   0.5*M_PI/ncm, cm, nb, st, lf);
      if (!sok) {Kokkos::atomic_add(&cnt(0), 1.0);}
      if (st.n == 0) {   // nothing in the band (counted): own column
        st.n = 1;
        st.k[0] = k;
        st.j[0] = j;
        st.w[0] = 1.0;
      }
      const ScCsA acc{st};
      ScLabMemo lab;
      auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
      };
      if (typ == 2) {
        // the inner face: emission, or the diffusion intensity (as the body kernel)
        iv = ScInnerFace(acc, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ch0,
                         ds, s0, -1.0, 0.0, nullptr, emi ? nullptr : &cnt(3));
      } else {
        // each stencil cell's light at the line's direction there, in the cell's panel
        // frame at the foot (the seam's turn included)
        const bool ino = inw || (typ == 3);
        Real iq[4] = {0.0, 0.0, 0.0, 0.0};
        for (int e = 0; e < st.n; ++e) {
          const int kk = st.k[e], jj = st.j[e];
          Real ef[3][3], al, ps;
          ScLocCsFrame(lp(m,kk,jj), xh, ef);
          ScLocTurn(nv, ef, al, ps);
          const int om = ow(m,kk,jj,0), ok = ow(m,kk,jj,1), oj = ow(m,kk,jj,2);
          iq[e] = g.At(al, ps, ino, [&](const int q) -> Real {
            return vi(om,q,ok,oj,iu);
          });
        }
        auto fI = [&](const int kk, const int jj) -> Real {
          for (int e = 0; e < st.n; ++e) {
            if (st.k[e] == kk && st.j[e] == jj) {return iq[e];}
          }
          return 0.0;
        };
        Real ivu = 0.0;
        for (int e = 0; e < st.n; ++e) {ivu += st.w[e]*iq[e];}
        auto lin = [&](const int v) {
          Real s = 0.0;
          for (int e = 0; e < st.n; ++e) {s += st.w[e]*fC(v, st.k[e], st.j[e], iu);}
          return exp(s);
        };
        const Real chu = lin(0), su = lin(1);
        const bool okv[4] = {true, true, true, true};
        const int iu2 = 2*iu - i;
        const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
        const int id2 = 2*i - iu;
        const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
        // (ray_slope: the own cell's step of S toward the next shell, as sp's)
        const Real dv = (spe == 4 && typ == 1) ?
                        ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
        iv = ScSegFinish(acc, fI, fI, fC, okv, iu, k, j, i, ivu, ivu, chu, su, ch0, s0,
                         ds, dso, true, spe, typ, l, lcb, p2, x1f(m,i), zr, 3, iuu, idd,
                         nullptr, sok ? wk : 0, dv);
      }
    }
    vi(m,d,k,j,i) = tdk.Step(iv, ch0, dst, s0, m, d, k, j, i);
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocCsInit
//! \brief ray_local on the cubed sphere (from ScInit, after ScCsInit): the owner panel
//! of every band position, the panel whose face normal is nearest its unit vector
//! (a cell centre is never on a cube edge); 0 where no cell

void RadiationVet::ScLocCsInit() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*vgd_w, c3 = indcs.nx3 + 2*vgd_w;
  Kokkos::realloc(vgd_lcp, nmb, c3, c2);
  auto h = Kokkos::create_mirror_view(vgd_lcp);
  for (int m = 0; m < nmb; ++m) {
    for (int k = 0; k < c3; ++k) {
      for (int j = 0; j < c2; ++j) {
        const double *rh = &vgd_csr_h[((static_cast<size_t>(m)*c3 + k)*c2 + j)*3];
        int best = 0;
        double bv = -2.0;
        for (int p = 0; p < 6; ++p) {
          Real a[3], b[3], nn[3];
          cubed_sphere::PanelFrame(p, a, b, nn);
          const double v = rh[0]*nn[0] + rh[1]*nn[1] + rh[2]*nn[2];
          if (v > bv) {bv = v; best = p;}
        }
        h(m,k,j) = best;
      }
    }
  }
  Kokkos::deep_copy(vgd_lcp, h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsSweepLoc
//! \brief one sweep of ray_local on the cubed sphere: inward pass top-down, outward
//! bottom-up, each shell's dense band exchanged after it (every direction)

void RadiationVet::ScCsSweepLoc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, lcut = vgd_scut, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int n = vgd_n;
  if (n != 126) {ScCsFatal("ray_local: the set is not its own 126 directions");}
  vgd_hsweep += 1;
  ScLocCsSolve s;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  s.kl = vgd_loc_kl;
  s.wk = (vgd_loc_wk >= 2) ? vgd_loc_wk : (cln_walk ? 1 : 0);
  s.n1 = n1;
  s.is = is;
  s.ie = indcs.ie;
  s.wb = wb;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*wb;
  s.c3 = nx3 + 2*wb;
  s.n = n;
  s.nd = 63;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - wb;
  s.bjo = indcs.js - wb;
  s.nc = vgd_csn;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  s.g = CsLocGrid(vgd_loc_ord, vgd_base);
  s.dir = vgd_dir;
  s.cr = vgd_csr;
  s.lp = vgd_lcp;
  s.bl = vgd_csblk;
  s.cm = vgd_cscm;
  s.nb = vgd_csnb;
  s.ow = vgd_csown;
  s.x1v = pmy_pack->pcoord->x1v;
  s.x1f = pmy_pack->pcoord->xx1f;
  s.cs = vgd_cs;
  s.bv = vray_bf;
  s.cnt = vray_cnt;
  s.xf = vgd_x1f;
  s.lcv = vgd_lcv;
  s.vi = vgd_i;
  s.tdk = ScTd();
  // several MeshBlocks along x1 (no layer_f): the levels in turn, as ScCsSweep, each
  // from its own cut; a level's first shell reads the x1 ghost shell (ScX1Hand)
  const int nst = vgd_nb1;
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    s.inw = inw;
    s.d0 = inw ? 63 : 0;   // (outward 0 .. 62, inward 63 .. 125)
    std::vector<std::array<int, 3>> qs;   // (level, shell, the level's cut)
    for (int t = 0; t < nst; ++t) {
      const int lv = inw ? (nst - 1 - t) : t, lc = (nst > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1];
      const int q = inw ? (n1 - 1 - l) : (l - qs[qq][2]);
      vgd_hlv = lv;
      if (nst > 1 && q == 0 && qq > 0) {ScX1Hand(!inw);}
      const int i = is + l;
      s.lv = lv;
      s.i = i;
      s.l = l;
      Kokkos::parallel_for("vet_loc_cs_shell", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                           nmb*nx3*nx2*s.nd), s);
      Kokkos::Timer th;
      ScCsHalo(vgd_i, n, i, i, false);   // (remote band only; on-rank owners read direct)
      vgd_thalo += th.seconds();
    }
  }
  Kokkos::fence();
}

}  // namespace radvet
