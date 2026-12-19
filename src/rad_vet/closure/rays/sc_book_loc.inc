//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_loc.inc
//! \brief rad_vet/ray_book_local (read only when named, false; with ray_local, ray_book):
//! the books in ray_local's frame (included by sc_loc_sweep.cpp for ScLocSolve).
//!
//! A reader (cell, local direction d) takes its light at its foot as ray_local does: the
//! foot's four corner cells' light at the line's angle (ScLocSolve::Corners), bilinear.
//! Each corner's share is what the reader takes of that cell's light, booked as the
//! remap's source there (BKS_S, + taken; the giver books - its light, ScBkLocGive), then
//! carried to the foot's cell across the sides between (ray_book_local_way).  The line
//! is then walked from its foot to the reader's centre through every cell it crosses
//! (ScBkLWalk, sc_book_loc.hpp), and that walk's light is the reader's (with the time
//! step).  Turned rays (own shell), the top's inflow and the inner face start the same
//! way at their own start.  A ray's weight in the books: w_d |mu_d| sin(theta) (the flux
//! measure r^2 |mu| dmu of ray_local_mu); the volume factors from one unit-light pass of
//! the same walks.  The books' sums, folds and close are sc_book_sph.cpp's.

namespace radvet {
namespace {

//! ray_book_local's kernel launch: lb blocks of 256 per SM (CUDA, HIP), 0 none
template <class F>
void BkLFor(const char *nm, const DevExeSpace &ex, const int n, const int lb, const F &f) {
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  if (lb == 4) {
    Kokkos::parallel_for(nm, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 4>>(
                             ex, 0, n), f);
    return;
  }
  if (lb == 2) {
    Kokkos::parallel_for(nm, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 2>>(
                             ex, 0, n), f);
    return;
  }
#else
  (void) lb;
#endif
  Kokkos::parallel_for(nm, Kokkos::RangePolicy<>(ex, 0, n), f);
}

//! the two shells of a pass's lines at reader (m, k) of shell i (lo: i inward, i - 1
//! outward); a shell not in work (below the cut, beyond the mesh) has o = -1
//! (the same from the views alone: the walk kernel, without ScLocSolve)
struct ScBkLGeoV {
  DvceArray2D<Real> x1v, x1f;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  int is, ie, lcb, wb, c2, c3;
  // several MeshBlocks along x1: each block's first swept shell lcv(m) (-1: it reads
  // the x1 ghost shell below), xf(m) its ends (1 innermost, 2 outermost); a line's piece
  // in an x1 ghost shell is booked in the ghost plane (rows 2 np + m nc), ScBkX1Fold
  bool lev = false;
  DvceArray1D<int> lcv, xf;
};

// (S: ScBkLGeoV, or ScLocSolve itself, whose members of those names are the same: no copy
// of its views into a ScBkLGeoV, which the give and the feet built in local memory)
template <class S>
KOKKOS_INLINE_FUNCTION
ScBkLCells BkLCellsV(const S &s, const int m, const int k, const int i,
                     const int lo, const int np, const int nc, const ScBkIx &ix) {
  ScBkLCells C;
  C.ix = ix;
  const Real r = s.x1v(m,i);
  C.lo = lo;
  C.c2 = s.c2;
  C.c3 = s.c3;
  C.k = k;
  // (the band's global rows when it is on, else the block's own)
  if (s.lg.on) {
    C.x2a = s.lg.x2a;
    C.jo = s.lg.o(m,0) - s.wb;
  } else {
    C.x2a = s.sz.d_view(m).x2min;
    C.jo = -s.wb;
  }
  C.dx2 = s.lg.Dx2(s.sz, m);
  C.dx3 = s.lg.Dx3(s.sz, m);
  const int lc = s.lev ? s.lcv(m) : s.lcb;
  for (int e = 0; e < 2; ++e) {
    const int ii = lo + e;
    // (an x1 ghost shell: below, where the block reads it, lc -1; above, but at the top)
    const bool gh = s.lev && ((ii == s.is - 1 && lc < 0) ||
                              (ii == s.ie + 1 && !(s.xf(m) & 2)));
    const bool on = gh || (ii >= s.is + ((lc < 0) ? 0 : lc) && ii <= s.ie);
    const int iq = on ? ii : i;
    const Real rl = s.x1f(m,iq)/r, rh = s.x1f(m,iq+1)/r, rc = s.x1v(m,iq)/r;
    const int o = gh ? (2*np + m*nc) : (on ? ((ii % 2)*np + m*nc) : -1);
    if (e == 0) {
      C.rl0 = rl, C.rh0 = rh, C.rc0 = rc, C.fu0 = 1.0/SQR(rc), C.dr0 = rh - rl, C.o0 = o;
    } else {
      C.rl1 = rl, C.rh1 = rh, C.rc1 = rc, C.fu1 = 1.0/SQR(rc), C.dr1 = rh - rl, C.o1 = o;
    }
  }
  return C;
}

KOKKOS_INLINE_FUNCTION
ScBkLCells BkLCells(const ScLocSolve &s, const int m, const int k, const int i,
                    const int lo, const int np, const int nc, const ScBkIx &ix) {
  return BkLCellsV(s, m, k, i, lo, np, nc, ix);
}

//! the readers of shell i in this pass (c: k fastest, then the pass's direction, then j,
//! then the block: a warp's lanes share one line's geometry)
// ray_book_local_cshare: the foot corners of the plain rays (the reader's own line, typ
// 1) once per (block, row, direction, column t = k0 - dk - wb, t in 0 .. nx3): the
// readers k = wb + t and k - 1 share column t; the corners as ScLocSolve::Corners
struct ScBkLocC {
  ScLocSolve s;
  DvceArray1D<Real> cv;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {GoC<false>(c);}
  template <bool CS>
  KOKKOS_INLINE_FUNCTION
  void GoC(const int c) const {
    const int nx2 = s.nx2, nx3 = s.nx3, nd = s.nd, wb = s.wb, nq = nx3 + 1;
    const int t = c % nq;
    int u = c/nq;
    const int d = s.d0 + u % nd;
    u /= nd;
    const int j = wb + u % nx2;
    const int m = s.lev ? s.mo(s.mo0 + u/nx2) : u/nx2;
    const int i = s.si, l = s.sl;
    if (s.inw && l == s.n1 - 1 && (s.xf(m) & 2)) {return;}   // (the top: no foot)
    ScLocG g;
    s.Foot(m, j, d, i, l, g);
    if (g.typ != 1) {return;}
    int j0 = j + g.dj;
    Real uj = g.uj;
    if (j0 < 0) {j0 = 0; uj = 0.0;}
    if (j0 > s.c2 - 2) {j0 = s.c2 - 2; uj = 1.0;}
    const int kc = wb + t + g.dk;
    if (kc < 0 || kc > s.c3 - 1) {return;}
    int rr = 0;
    while (rr < ScLocGrid::kR - 1 && s.g.off[rr + 1] <= d) {++rr;}
    const ScSt4 st4{kc, kc, j0, j0 + 1, uj, 0.0};
    Real iq[4];
    s.template Corners<false, CS>(g, false, rr, m, i, st4, iq, 2);
    const int64_t cb = ((static_cast<int64_t>(m)*nx2 + (j - wb))*nd + (d - s.d0))*nq + t;
    cv(2*cb) = iq[0];
    cv(2*cb + 1) = iq[1];
  }
};

struct ScBkLocR {
  ScLocSolve s;
  ScBkAdd add;
  ScBkLGas gs;
  int np, nc, lo;
  ScBkIx ix;   // (the band cells' numbering)
  bool unit, way;
  Real tlv;   // the top's inflow: the bath's light (or 0)
  bool cs = false;          // (ray_book_local_cshare: corners from cv)
  DvceArray1D<Real> cv;
  bool jo = false;          // (ray_book_local_jown)
  Kokkos::View<int, DevMemSpace> wf;
  int vd0 = -1;             // (the unit pass by labels: its first label)
  DvceArray4D<Real> vdf;    // (ray_book_vd: the factors, ScBkLVd; empty: off)
  ScBkLDirs dirs;           // (the labels' rings)
  // ray_book_local_table: 0 off; 1, 2 record the walks' pieces (count, fill: k = wb
  // only, nothing booked); 3 walk them from the table.  Entry t = ((m nx2 + j - wb) nd
  // + d - d0) 2 + part: pieces toff(t) .. toff(t + 1) - 1 of tu, tw; tcnt the count
  int tmode = 0;
  // (ray_book_local_split: tmode 2 also records each part's geometry, gU, gw, gd (te, 3),
  // gst packed (shell 0/1, the start cell's offsets + 512, in band, valid), per ray
  // gdst, gnp; tmode 4 = the feet kernel: each part's start light into fa(te nx3 + k - wb),
  // no walk, no step)
  DvceArray1D<Real> gU, gw, gdst, fa;
  DvceArray2D<Real> gd;
  DvceArray1D<int> gst, gnp;
  DvceArray1D<int> toff, tcnt;
  Kokkos::View<double*, DevMemSpace> tu;
  Kokkos::View<int8_t*, DevMemSpace> tw;
  Kokkos::View<int8_t*, DevMemSpace> tl;   // (ray_book_local_tlab: empty off)
  // ray_book_local_diag: (2 t, 2 t + 1) min, max of the light at the start by kind t (0
  // top, 1 typ 1, 2 inner face, 3 turned) and (8, 9) of the reader's light at the end
  bool dbg = false;
  Kokkos::View<Real[10], DevMemSpace> dv;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {Go<false, false>(c);}
  template <bool CS>
  KOKKOS_INLINE_FUNCTION
  void GoC(const int c) const {Go<false, CS>(c);}

  // FEET (ray_book_local_split's feet kernel, ScBkLocFeet): the walk and the step not
  // compiled at all (a kernel without the walker's registers and stack); CS:
  // ray_local_cons (its own instantiation: the key's off kernels are the code before it)
  template <bool FEET, bool CS = false>
  KOKKOS_INLINE_FUNCTION
  void Go(const int c) const {
    const int wb = s.wb, nx2 = s.nx2, nx3 = s.nx3, nd = s.nd, c2 = s.c2, c3 = s.c3;
    // (recording: one column, k = wb)
    const bool trec = (tmode == 1 || tmode == 2);
    const int k = trec ? wb : (wb + c % nx3);
    int t = trec ? c : c/nx3;
    const int d = s.d0 + t % nd;
    t /= nd;
    const int j = wb + t % nx2;
    const int m = s.lev ? s.mo(s.mo0 + t/nx2) : t/nx2;
    const int i = s.si, l = s.sl;
    // (ray_local_layout = kt: the phi-fastest copy)
    const bool kt = s.kt;
    const Real st = kt ? s.tgk(m,j-wb,0,k-wb) : s.tg(m,k-wb,j-wb,0);
    const Real ct = kt ? s.tgk(m,j-wb,1,k-wb) : s.tg(m,k-wb,j-wb,1);
    const Real sp = kt ? s.tgk(m,j-wb,2,k-wb) : s.tg(m,k-wb,j-wb,2);
    const Real cp = kt ? s.tgk(m,j-wb,3,k-wb) : s.tg(m,k-wb,j-wb,3);
    const Real r = s.x1v(m,i);
    const ScBkLCells C = BkLCells(s, m, k, i, lo, np, nc, ix);
    const Real mu = s.dir(d,0), mtd = s.dir(d,1), mpd = s.dir(d,2);
    const Real ap = s.dir(d,3)*fabs(mu)*st;
    int rr = 0;   // (the ring of d)
    while (rr < ScLocGrid::kR - 1 && s.g.off[rr + 1] <= d) {++rr;}
    // the parts of the ray (ray_local's: a straddling ring's turned part, the inner
    // face's cone ring), each along its own line, by its share
    const bool top = s.inw && l == s.n1 - 1 && (s.xf(m) & 2);
    // (the parts as named scalars, no arrays: registers, not the stack)
    ScLocG G0, G1;
    Real W0 = 1.0, W1 = 0.0;
    Real D00 = mu, D01 = mtd, D02 = mpd, D10 = mu, D11 = mtd, D12 = mpd;
    const bool tm0 = false;
    bool tm1 = false;
    int npt = 1;
    bool alt = false;   // (G0 not the node's own foot: no cshare pre-pass value)
    if (!top) {
      s.Foot(m, j, d, i, l, G0);
      const int row = s.mni*(s.xf(m) >> 3) + i;
      const Real sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
      if (s.mf == 3 && G0.typ == 1 && !s.inw && s.mfv(row,rr) < 1.0) {
        const Real fv0 = s.mfv(row,rr), mr = s.mfv(row,ScLocGrid::kR + rr);
        const Real sn = sqrt(fmax(1.0 - mr*mr, 0.0))/sr;
        ScLocG g2;
        s.GeomV(s.inw, i, l, s.Lc(m), m, j, mr, mtd*sn, mpd*sn, g2);
        if (g2.typ == 3) {
          W0 = fv0;
          G1 = g2;
          W1 = 1.0 - fv0;
          tm1 = true;
          D10 = mr, D11 = mtd*sn, D12 = mpd*sn;
          npt = 2;
        }
      }
      // (ray_local_cons, ray_local_cons_t3 > 0: a turned ray whose ring's mu cell straddles
      // the turning mu takes the cell's part above it, the image of the foot's near-tangent
      // outward light (ScLocMuTable's lit weights, share mfv), from the foot along its own
      // line at the part's |mu|-weighted centre, and the turned part (t3 2: along the
      // reader's own line; 1: at its centre).  The books carry the cells' means (their light
      // is booked per cell of |mu| dmu), so the reader takes its whole cell's light; without
      // it that light is never read.  Plain ray_local does not (ScLocSolve::Body: a point
      // value per node, along the node's line))
      if (CS && s.ct3 > 0 && s.mf == 3 && G0.typ == 3 && !s.inw && l != s.Lc(m) && s.mfv(row,rr) < 1.0) {
        const Real fv0 = s.mfv(row,rr), mr = s.mfv(row,ScLocGrid::kR + rr);
        const Real ru = s.x1v(m,i-1)/r;
        const Real mtu = sqrt(fmax(1.0 - ru*ru, 0.0)), eb = s.me[rr];
        const Real Fb = 0.5*eb*fabs(eb), Ft = 0.5*mtu*fabs(mtu);
        const Real ml = (eb*eb*fabs(eb) - mtu*mtu*fabs(mtu))/(3.0*(Fb - Ft));
        ScLocG gl, g2;
        const Real sl = sqrt(fmax(1.0 - ml*ml, 0.0))/sr;
        s.GeomV(s.inw, i, l, s.Lc(m), m, j, ml, mtd*sl, mpd*sl, gl);
        const Real sn = sqrt(fmax(1.0 - mr*mr, 0.0))/sr;
        s.GeomV(s.inw, i, l, s.Lc(m), m, j, mr, mtd*sn, mpd*sn, g2);
        const bool own = (s.ct3 == 2);   // (the turned part along the reader's line)
        if (own) {g2 = G0;}
        if (gl.typ == 1 && g2.typ == 3) {
          G0 = gl;
          W0 = fv0;
          D00 = ml, D01 = mtd*sl, D02 = mpd*sl;
          G1 = g2;
          W1 = 1.0 - fv0;
          tm1 = true;
          D10 = own ? mu : mr, D11 = own ? mtd : mtd*sn, D12 = own ? mpd : mpd*sn;
          npt = 2;
          alt = true;
        }
      }
      if (s.mf > 0 && !s.inw && l == s.Lc(m) && (G0.typ == 2 || G0.typ == 3)) {
        const Real rc = s.x1f(m,i)/r;
        const Real muc = sqrt(fmax(1.0 - rc*rc, 0.0));
        const Real ea = s.me[rr+1], eb = s.me[rr];
        if (rr < ScLocGrid::kIn && ea < muc && muc < eb) {
          auto F = [](const Real x) {return 0.5*x*fabs(x);};
          auto Gm = [](const Real x) {return x*x*fabs(x)/3.0;};
          const Real fl = (F(eb) - F(muc))/(F(eb) - F(ea));
          const Real ml = (Gm(eb) - Gm(muc))/(F(eb) - F(muc));
          const Real mt0 = (Gm(muc) - Gm(ea))/(F(muc) - F(ea));
          ScLocG gl, gt;
          const Real sl = sqrt(fmax(1.0 - ml*ml, 0.0))/sr;
          s.GeomV(s.inw, i, l, s.Lc(m), m, j, ml, mtd*sl, mpd*sl, gl);
          const Real stt = sqrt(fmax(1.0 - mt0*mt0, 0.0))/sr;
          s.GeomV(s.inw, i, l, s.Lc(m), m, j, mt0, mtd*stt, mpd*stt, gt);
          if (gl.typ == 2 && gt.typ == 3) {
            G0 = gl;
            W0 = fl;
            D00 = ml, D01 = mtd*sl, D02 = mpd*sl;
            G1 = gt;
            W1 = 1.0 - fl;
            D10 = mt0, D11 = mtd*stt, D12 = mpd*stt;
            npt = 2;
          }
        }
      }
    }
    // (one part of the ray along its own line: a lambda called with constant indices, so
    // that the parts' numbers stay in registers)
    Real dst = 0.0;
    // (ray_book_local_jown: the parts' mean length, ScBkLVd::jw)
    const Real um = (npt == 2 && !top) ? (W0*G0.ds + W1*G1.ds)/r : 0.0;
    auto part = [&](const ScLocG &gp, const Real wpt, const Real a0, const Real a1,
                    const Real a2, const bool tmp, const bool first) -> Real {
      // (a0, a1, a2: the part's local direction)
      // (the line's n with the reader's column at phi = 0; Cartesian, for the Doppler)
      const Real nr[3] = {a0*st + a1*ct, a2, a0*ct - a1*st};
      Real gx, gy, gz;
      ScLocCart(a0, a1, a2, st, ct, sp, cp, gx, gy, gz);
      ScBkLGas gas = gs;
      gas.n0 = gx, gas.n1 = gy, gas.n2 = gz;
      const Real wap = ap*wpt;
      Real U, a = 0.0;
      int ii = i, kk = k, jj = j;
      if (top) {
        const Real rt = s.x1f(m,s.ie+1)/r, az = fabs(a0);
        U = sqrt(fmax(rt*rt - (1.0 - az*az), 0.0)) - az;
        dst = U*r;
        a = unit ? 1.0 : tlv;
      } else {
        const ScLocG &g = gp;
        U = g.ds/r;
        if (first) {dst = (g.typ == 2) ? 0.0 : g.ds;}
        ii = (g.typ == 2) ? i : g.iu;
      }
      const Real p0[3] = {st - U*nr[0], -U*nr[1], ct - U*nr[2]};
      ScBkLPlace(C, p0, kk, jj);
      const int su = ii - lo;
      if (su < 0 || su > 1 || C.O(su) < 0) {Kokkos::atomic_add(&wf(), 1); return 0.0;}
      // (a start beyond the band, as ray_local's clamped stencil: the light as ray_local
      // takes it, carried to the centre through the reader's own gas, nothing booked;
      // counted)
      const bool inb = (kk >= 0 && kk < c3 && jj >= 0 && jj < c2);
      const int ou = C.O(su);
      if (top) {
        if (!unit && inb) {add(ou + ix(kk, jj), BKS_I, wap);}
      } else {
        const ScLocG &g = gp;
        int j0 = j + g.dj, k0 = k + g.dk;
        Real uj = g.uj, uk = g.uk;
        if (j0 < 0) {j0 = 0; uj = 0.0;}
        if (j0 > c2 - 2) {j0 = c2 - 2; uj = 1.0;}
        if (k0 < 0) {k0 = 0; uk = 0.0;}
        if (k0 > c3 - 2) {k0 = c3 - 2; uk = 1.0;}
        const ScSt4 st4{k0, k0 + 1, j0, j0 + 1, uj, uk};
        if (g.typ == 2) {
          // the inner face's light (emission or the diffusion intensity, ray_local's)
          if (unit) {
            a = 1.0;
          } else {
            // (ScLab itself: ScLabMemo's same expression, without its arrays)
            auto fC = [&](const int v, const int k4, const int j4, const int i4) -> Real {
              return ScLab(s.cs, s.dop, v, m, k4, j4, i4, gx, gy, gz);
            };
            Real ifc = 0.0;
            ScInnerFace(st4, fC, i, s.emi, s.iemit, s.x1f(m,i), s.x1v(m,i), s.x1v(m,i+1),
                        r*r*(1.0 - a0*a0), 0.0, 0.0, 0.0, -1.0, 0.0, &ifc, nullptr);
            a = ifc;
          }
          if (!unit && inb && s.emi && s.iemit >= 0.0) {add(ou + ix(kk, jj), BKS_I, wap);}
        } else {
          Real iq[4] = {1.0, 1.0, 1.0, 1.0};
          // (ray_book_local_cshare: a plain ray's corners from the columns' pre-pass,
          // where neither its column nor the next is clamped: the same values)
          const int tq = k - wb, nq = nx3 + 1;
          if (!unit && cs && first && !tmp && !alt && g.typ == 1 && k + g.dk >= 0 &&
              k + g.dk <= c3 - 2 && j0 == j + g.dj) {
            const int64_t cb = ((static_cast<int64_t>(m)*nx2 + (j - wb))*nd + (d - s.d0))*nq;
            iq[0] = cv(2*(cb + tq));
            iq[1] = cv(2*(cb + tq) + 1);
            iq[2] = cv(2*(cb + tq + 1));
            iq[3] = cv(2*(cb + tq + 1) + 1);
          } else if (!unit) {
            s.template Corners<false, CS>(g, tmp, rr, m, i, st4, iq);
          }
          for (int e = 0; e < 4; ++e) {
            const Real y = st4.W(e)*iq[e];
            a += y;
            if (unit || !inb || y == 0.0) {continue;}
            const int kc = st4.K(e), jc = st4.J(e);
            const Real b = wap*C.Fu(su)*y;
            if (way) {
              add(ou + ix(kc, jc), BKS_S, b);
              ScBkLWay(add, ou, ix, kc, jc, kk, jj, b);
            } else {
              add(ou + ix(kk, jj), BKS_S, b);
            }
          }
        }
      }
      if (dbg && !unit) {
        const int tk = top ? 0 : ((gp.typ == 1) ? 1 : ((gp.typ == 2) ? 2 : 3));
        Kokkos::atomic_min(&dv(2*tk), a);
        Kokkos::atomic_max(&dv(2*tk+1), a);
      }
      ScBkLVd vd;
      vd.f = vdf, vd.dr = &dirs, vd.m = m, vd.d0 = vd0;
      vd.on = (!unit && vdf.extent_int(0) > 0);
      vd.js = jo ? (i - lo) : -1;
      if (jo && npt == 2 && U > 0.0) {vd.lab = d; vd.jw = um/U;}
      if (dbg && c == 0) {
        printf("BKLRD i %d l %d d %d typ %d iu %d U %g ap %g a %g ii %d kk %d jj %d lo %d "
               "o0 %d o1 %d fu %g %g dr %g %g rc %g %g\n", i, l, d, top ? -1 : gp.typ,
               top ? -1 : gp.iu, U, wap, a, ii, kk, jj, lo, C.o0, C.o1, C.fu0, C.fu1,
               C.dr0, C.dr1, C.rc0, C.rc1);
      }
      const int te = (((m*nx2 + j - wb)*nd + d - s.d0)*2 + (first ? 0 : 1));
      if (tmode == 2 && gU.extent_int(0) > 0) {
        gU(te) = U, gw(te) = wpt, gd(te,0) = a0, gd(te,1) = a1, gd(te,2) = a2;
        gst(te) = su | ((kk - k + 512) << 2) | ((jj - j + 512) << 12) | (inb ? (1 << 22) : 0) |
                  (1 << 23);
      }
      if constexpr (FEET) {
        fa(te*nx3 + k - wb) = a;
        return wpt*a;
      } else {
      if (tmode == 4) {
        fa(te*nx3 + k - wb) = a;
        return wpt*a;
      }
      if (!inb) {
        Kokkos::atomic_add(&wf(), 1);
        if (trec && tmode == 1) {return 0.0;}
        Real chi, sc, sl, sh;
        gas(C.O(i - lo) + ix(k, j), chi, sc, sl, sh);
        Real me, ex, w0;
        ScBkCell(chi*U, sc, sc, a, me, ex, w0);
        return wpt*a;
      }
      bool ok;
      if (trec) {
        ScBkLRec rc;
        if (tmode == 2) {
          rc.u = &tu(toff(te)); rc.w = &tw(toff(te));
          if (tl.extent(0) > 0) {rc.l = &tl(toff(te));}
        }
        ok = ScBkLWalk(add, gas, C, p0, nr, U, wap, ii, kk, jj, a, vd, &rc);
        if (tmode == 1) {tcnt(te) = rc.n;}
      } else if (tmode == 3) {
        ok = ScBkLWalkT(add, gas, C, p0, nr, wap, ii, kk, jj, a, vd, tu, tw, toff(te),
                        toff(te + 1), (tl.extent(0) > 0) ? tl.data() : nullptr);
      } else {
        ok = ScBkLWalk(add, gas, C, p0, nr, U, wap, ii, kk, jj, a, vd);
      }
      if (!ok || ii != i || kk != k || jj != j) {Kokkos::atomic_add(&wf(), 1);}
      return wpt*a;
      }
    };
    // (one call site, the part chosen by selects: the lambda inlined once, its captures
    // in registers)
    Real atot = 0.0;
    for (int pt = 0; pt < npt; ++pt) {
      const bool p0f = (pt == 0);
      atot += part(p0f ? G0 : G1, p0f ? W0 : W1, p0f ? D00 : D10, p0f ? D01 : D11,
                   p0f ? D02 : D12, p0f ? tm0 : tm1, p0f);
    }
    if (tmode == 2 && gU.extent_int(0) > 0) {
      const int tr = (m*nx2 + j - wb)*nd + d - s.d0;
      gdst(tr) = dst;
      gnp(tr) = npt;
    }
    if constexpr (FEET) {return;} else {
    if (unit || tmode == 4) {return;}
    // the time step at the centre, with the books' chi and S of the reader's cell
    Real gx, gy, gz;
    ScLocCart(mu, mtd, mpd, st, ct, sp, cp, gx, gy, gz);
    ScBkLGas gas = gs;
    gas.n0 = gx, gas.n1 = gy, gas.n2 = gz;
    Real chi, sc, sl, sh;
    gas(C.O(i - lo) + ix(k, j), chi, sc, sl, sh);
    if (dbg) {
      Kokkos::atomic_min(&dv(8), atot);
      Kokkos::atomic_max(&dv(9), atot);
    }
    s.vi(m,d,k,j,i) = s.tdk.Step(ScPos(atot), chi/r, dst, sc, m, d, k, j, i);
    }
  }
};

//! ray_book_local_split's feet kernel: ScBkLocR without the walk
struct ScBkLocFeet {
  ScBkLocR r;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {r.template Go<true>(c);}
  template <bool CS>
  KOKKOS_INLINE_FUNCTION void GoC(const int c) const {r.template Go<true, CS>(c);}
};

//! ray_local_cons: a kernel T's conservative instantiation (T::GoC<true>)
template <class T>
struct ScBkCs {
  T t;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {t.template GoC<true>(c);}
};

//! BkLFor of f, or of its conservative instantiation (cs: ray_local_cons)
template <class F>
void BkLForC(const char *nm, const DevExeSpace &ex, const int n, const int lb, const F &f,
             const bool cs) {
  if (cs) {
    BkLFor(nm, ex, n, lb, ScBkCs<F>{f});
  } else {
    BkLFor(nm, ex, n, lb, f);
  }
}

//! ray_book_local_split: the walk kernel.  After the feet kernel (ScBkLocR tmode 4: the
//! parts' start light in fa, the shares booked), each reader walks its parts from the
//! table (ScBkLWalkT) with the geometry the table recorded, and steps: no ScLocSolve, no
//! angle interpolation, no roots (a small kernel; the same bits as ScBkLocR tmode 3)
struct ScBkLocW {
  ScBkLGeoV g;
  ScBkIx ix;
  ScBkAdd add;
  ScBkLGas gs;
  DvceArray1D<Real> gU, gw, gdst, fa;
  DvceArray2D<Real> gd;
  DvceArray1D<int> gst, gnp, toff;
  Kokkos::View<double*, DevMemSpace> tu;
  Kokkos::View<int8_t*, DevMemSpace> tw;
  Kokkos::View<int8_t*, DevMemSpace> tl;   // (ray_book_local_tlab: empty off)
  DvceArray4D<Real> vdf;
  ScBkLDirs dirs;
  decltype(RadiationVet::vgd_trig) tg;
  DvceArray4D<Real> tgk;
  bool kt = false, unit = false, jo = false;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  decltype(RadiationVet::vgd_dir) dir;
  Kokkos::View<int, DevMemSpace> wf;
  int np, nc, lo, i, d0, nd, nx2, nx3, vd0;
  int mo0 = 0;            // (several MeshBlocks along x1: the launch's level, g.lev)
  DvceArray1D<int> mo;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int wb = g.wb;
    const int k = wb + c % nx3;
    int t = c/nx3;
    const int d = d0 + t % nd;
    t /= nd;
    const int j = wb + t % nx2;
    const int m = g.lev ? mo(mo0 + t/nx2) : t/nx2;
    const Real st = kt ? tgk(m,j-wb,0,k-wb) : tg(m,k-wb,j-wb,0);
    const Real ct = kt ? tgk(m,j-wb,1,k-wb) : tg(m,k-wb,j-wb,1);
    const Real sp = kt ? tgk(m,j-wb,2,k-wb) : tg(m,k-wb,j-wb,2);
    const Real cp = kt ? tgk(m,j-wb,3,k-wb) : tg(m,k-wb,j-wb,3);
    const Real r = g.x1v(m,i);
    const ScBkLCells C = BkLCellsV(g, m, k, i, lo, np, nc, ix);
    const Real mu = dir(d,0);
    const Real ap = dir(d,3)*fabs(mu)*st;
    const int tr = (m*nx2 + j - wb)*nd + d - d0;
    auto part = [&](const int pt) -> Real {
      const int te = 2*tr + pt, sq = gst(te);
      if (!((sq >> 23) & 1)) {return 0.0;}   // (the feet kernel counted it)
      const int su = sq & 3, dkk = ((sq >> 2) & 1023) - 512, djj = ((sq >> 12) & 1023) - 512;
      const Real a0 = gd(te,0), a1 = gd(te,1), a2 = gd(te,2), U = gU(te), wpt = gw(te);
      const Real nr[3] = {a0*st + a1*ct, a2, a0*ct - a1*st};
      Real gx, gy, gz;
      ScLocCart(a0, a1, a2, st, ct, sp, cp, gx, gy, gz);
      ScBkLGas gas = gs;
      gas.n0 = gx, gas.n1 = gy, gas.n2 = gz;
      Real a = fa(te*nx3 + k - wb);
      if (!((sq >> 22) & 1)) {   // (a start beyond the band: as ScBkLocR)
        Real chi, sc, sl, sh;
        gas(C.O(i - lo) + ix(k, j), chi, sc, sl, sh);
        Real me, ex, w0;
        ScBkCell(chi*U, sc, sc, a, me, ex, w0);
        return wpt*a;
      }
      int ii = lo + su, kk = k + dkk, jj = j + djj;
      const Real p0[3] = {st - U*nr[0], -U*nr[1], ct - U*nr[2]};
      ScBkLVd vd;
      vd.f = vdf, vd.dr = &dirs, vd.m = m, vd.d0 = vd0;
      vd.on = (!unit && vdf.extent_int(0) > 0);
      vd.js = jo ? (i - lo) : -1;
      if (jo && gnp(tr) == 2 && U > 0.0) {
        vd.lab = d;
        vd.jw = (gw(2*tr)*gU(2*tr) + gw(2*tr + 1)*gU(2*tr + 1))/U;
      }
      const bool ok = ScBkLWalkT(add, gas, C, p0, nr, ap*wpt, ii, kk, jj, a, vd, tu, tw,
                                 toff(te), toff(te + 1),
                                 (tl.extent(0) > 0) ? tl.data() : nullptr);
      if (!ok || ii != i || kk != k || jj != j) {Kokkos::atomic_add(&wf(), 1);}
      return wpt*a;
    };
    Real atot = part(0);
    if (gnp(tr) == 2) {atot += part(1);}
    if (unit) {return;}
    Real gx, gy, gz;
    ScLocCart(mu, dir(d,1), dir(d,2), st, ct, sp, cp, gx, gy, gz);
    ScBkLGas gas = gs;
    gas.n0 = gx, gas.n1 = gy, gas.n2 = gz;
    Real chi, sc, sl, sh;
    gas(C.O(i - lo) + ix(k, j), chi, sc, sl, sh);
    vi(m,d,k,j,i) = tdk.Step(ScPos(atot), chi/r, gdst(tr), sc, m, d, k, j, i);
  }
};

//! the light of shell i given in this pass: - its light at the centre into the cell's
//! BKS_S (its readers book what they take); the pass's last shell walks it to the mesh's
//! (the cut's) face and out through it (inward rays that turn before that face are read
//! by the outward pass's turned rays, as given)
struct ScBkLocG {
  ScLocSolve s;
  ScBkAdd add;
  ScBkLGas gs;
  int np, nc, lo;
  ScBkIx ix;   // (the band cells' numbering)
  bool unit, last;
  bool jo = false;   // (ray_book_local_jown)
  Kokkos::View<int, DevMemSpace> wf;
  int vd0 = -1;
  DvceArray4D<Real> vdf;
  ScBkLDirs dirs;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int wb = s.wb, nx2 = s.nx2, nx3 = s.nx3, nd = s.nd, c2 = s.c2;
    const int k = wb + c % nx3;
    int t = c/nx3;
    const int d = s.d0 + t % nd;
    t /= nd;
    const int j = wb + t % nx2;
    const int m = s.lev ? s.mo(s.mo0 + t/nx2) : t/nx2;
    const int i = s.si;
    // (ray_local_layout = kt: the phi-fastest copy)
    const bool kt = s.kt;
    const Real st = kt ? s.tgk(m,j-wb,0,k-wb) : s.tg(m,k-wb,j-wb,0);
    const Real ct = kt ? s.tgk(m,j-wb,1,k-wb) : s.tg(m,k-wb,j-wb,1);
    const Real sp = kt ? s.tgk(m,j-wb,2,k-wb) : s.tg(m,k-wb,j-wb,2);
    const Real cp = kt ? s.tgk(m,j-wb,3,k-wb) : s.tg(m,k-wb,j-wb,3);
    const Real r = s.x1v(m,i);
    const ScBkLCells C = BkLCells(s, m, k, i, lo, np, nc, ix);
    const Real mu = s.dir(d,0), mtd = s.dir(d,1), mpd = s.dir(d,2);
    const Real ap = s.dir(d,3)*fabs(mu)*st;
    const int si = i - lo, q0 = C.O(si) + ix(k, j);
    const Real a = unit ? 1.0 : s.vi(m,d,k,j,i);
    // the mesh's inner end (the inward pass's last shell): an inward ring whose mu cell
    // straddles the face's cone edge -mu_c gives the face its lit part (mu < -mu_c) by
    // its share fl of |mu| dmu, along its own line at the part's centre mu, and the rest
    // to its own shell's turned readers: the mirror of the outward readers' cone ring
    // (ScBkLocR, ScLocSolve::Body), so that a uniform field's books balance at that face
    Real fl = -1.0, ml = mu;
    if (last && s.inw && s.mf > 0) {
      int rr = 0;
      while (rr < ScLocGrid::kR - 1 && s.g.off[rr + 1] <= d) {++rr;}
      const Real rc = s.x1f(m,i)/r;
      const Real mc = -sqrt(fmax(1.0 - rc*rc, 0.0));
      const Real ea = s.me[rr+1], eb = s.me[rr];
      if (rr >= ScLocGrid::kIn && ea < mc && mc < eb) {
        auto F = [](const Real x) {return 0.5*x*fabs(x);};
        auto Gm = [](const Real x) {return x*x*fabs(x)/3.0;};
        fl = (F(mc) - F(ea))/(F(eb) - F(ea));
        ml = (Gm(mc) - Gm(ea))/(F(mc) - F(ea));
      }
    }
    Real U = -1.0, ul = mu, ut = mtd, up = mpd;
    if (last) {
      if (fl >= 0.0) {
        const Real sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
        const Real sn = sqrt(fmax(1.0 - ml*ml, 0.0))/sr;
        ul = ml, ut = mtd*sn, up = mpd*sn;
      }
      const Real rf = s.inw ? C.Rl(si) : C.Rh(si);
      const Real dq = ul*ul - (1.0 - rf*rf);
      if (dq >= 0.0) {U = s.inw ? (-ul - sqrt(dq)) : (-ul + sqrt(dq));}
    }
    // (the share that leaves through the face; the rest is given)
    const Real wo = (fl >= 0.0) ? fl : 1.0;
    if (!(U > 0.0) || wo < 1.0) {
      const Real wg = (U > 0.0) ? 1.0 - wo : 1.0;
      if (!unit) {
        add(q0, BKS_S, -ap*wg*a);
        add(q0, BKS_W, ap*wg*a);   // (what was given: ray_book_local_diag)
      }
      if (!(U > 0.0)) {return;}
    }
    Real gx, gy, gz;
    ScLocCart(ul, ut, up, st, ct, sp, cp, gx, gy, gz);
    ScBkLGas gas = gs;
    gas.n0 = gx, gas.n1 = gy, gas.n2 = gz;
    const Real nr[3] = {ul*st + ut*ct, up, ul*ct - ut*st};
    const Real p0[3] = {st, 0.0, ct};
    int ii = i, kk = k, jj = j;
    ScBkLVd vd;
    vd.f = vdf, vd.dr = &dirs, vd.m = m, vd.d0 = vd0;
    vd.on = (!unit && vdf.extent_int(0) > 0);
    vd.js = jo ? (i - lo) : -1;
    const Real apo = ap*wo;
    Real ao = a;
    const bool ok = ScBkLWalk(add, gas, C, p0, nr, U, apo, ii, kk, jj, ao, vd);
    if (!ok || ii != i) {
      Kokkos::atomic_add(&wf(), 1);
      return;
    }
    if (!unit) {add(C.O(si) + ix(kk, jj), BKS_X1 + (s.inw ? 0 : 1), apo*C.Fu(si)*ao);}
  }
};

// ray_book_local_fuse: a reader's read and give in one thread (the give reads only the
// reader's own new light and books only its own shell)
struct ScBkLocRG {
  ScBkLocR r;
  ScBkLocG g;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    r(c);
    g(c);
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::BkLNmb, BkLLast
//! \brief several MeshBlocks along x1: the blocks of the books' current level vgd_bklv
//! (all: one level); a pass's last shell, whose light leaves the mesh: inward the cut's
//! shell on the lowest swept level, outward the top shell of the top level

int RadiationVet::BkLNmb() const {
  const int lv = vgd_bklv;
  return (lv >= 0 && vgd_nb1 > 1) ? vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]
                                  : pmy_pack->nmb_thispack;
}

//! BkLAreaF: level lv's area factor f^2 (3-D) against the finest layer, 1 without layers
//! or when no level is named (lv < 0); a level is one x1 row of MeshBlocks, one layer
Real RadiationVet::BkLAreaF(const int lv) const {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered || lv < 0) {return 1.0;}   // (pm->layered: on every rank)
  const Real f = static_cast<Real>(pm->LayF(lv));
  return pm->three_d ? f*f : f;
}

bool RadiationVet::BkLLast(const bool inw, const int l) const {
  const int n1 = pmy_pack->pmesh->mb_indcs.nx1, lv = vgd_bklv;
  if (!(lv >= 0 && vgd_nb1 > 1)) {return inw ? (l == vgd_scut) : (l == n1 - 1);}
  if (!inw) {return lv == vgd_nb1 - 1 && l == n1 - 1;}
  int lc = 0;   // (the lowest swept level)
  while (lc < vgd_nb1 - 1 && vgd_lcl[lc] >= n1) {++lc;}
  return lv == lc && l == vgd_lcl[lc];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocBegin
//! \brief before a sweep: the books' arrays, the volume factors (a unit-light pass when
//! the set or the cut changed), the books' unit

void RadiationVet::ScBkLocBegin() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n1 = indcs.nx1, is = indcs.is, ie = indcs.ie;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3, ng = indcs.ng;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, np = nmb*c3*c2;
  if (vgd_pol || vgd_sth || vgd_thmir || vgd_thvac || nx3 == 1 || vgd_n != 126) {
    ScFatal("ray_book_local: 3-D wedges with periodic walls, uniform theta, ray_local's "
            "126 directions");
  }
  // several MeshBlocks along x1 (the levels, their x1 ghost shells' books folded to the
  // owner, ScBkX1Fold): MeshBlocks of an even nx1 (a level's pending last shell and the
  // next level's first are in the two planes); 2:1 layers across them (ScBkX1FoldLay)
  const bool lev = (vgd_nb1 > 1);
  if (lev && n1 % 2 != 0) {
    ScFatal("ray_book_local, several MeshBlocks along x1: an even meshblock/nx1");
  }
  if (vgd_loc_turn) {ScFatal("ray_book_local: not with ray_local_turned (the books' "
                             "readers do the turned rays)");}
  if (vgd_bks == nullptr) {vgd_bks = new ScBkSph;}
  ScBkSph &B = *vgd_bks;
  // (ray_book_local_kf: band cell (kk, jj) of a block at jj c3 + kk, phi fastest)
  B.ix.c2 = c2;
  B.ix.c3 = c3;
  B.ix.pk = vgd_bkkf;
  if (!vgd_bkwf.is_allocated()) {
    vgd_bkwf = Kokkos::View<int, DevMemSpace>("vet_bkl_wf");
  } else {
    int nw = 0;
    Kokkos::deep_copy(nw, vgd_bkwf);
    static int said = 0;
    if (nw > 0 && global_variable::my_rank == 0 && said < 5) {
      std::cout << "### WARNING <rad_vet> ray_book_local: " << nw << " walks of the sweep "
                << "before did not end at their reader's centre" << std::endl;
      ++said;
    }
    Kokkos::deep_copy(vgd_bkwf, 0);
  }
  if (B.bad.is_allocated()) {
    int nb = 0;
    Kokkos::deep_copy(nb, B.bad);
    if (nb > 0) {ScFatal("ray_book_local: light booked beyond the band's lists");}
  }
  const bool gfm = (cln_bkgeo & 8);
  // (the two planes of the shells in work; several MeshBlocks along x1: a third, the x1
  // ghost shell's, rows 2 np ..)
  const int npl = (lev ? 3 : 2)*np;
  if (B.gas.extent_int(gfm ? 1 : 0) != npl || B.gas.extent_int(gfm ? 0 : 1) != 8) {
    if (gfm) {
      RV_REALLOC(B.gas, 8, npl);
    } else {
      RV_REALLOC(B.gas, npl, 8);
    }
    B.add.b = DvceArray2D<int64_t>("vet_bk_b", npl, BKS_N);
  }
  B.wall = false;
  B.bal = false;
  B.ib = is + vgd_scut;
  vgd_bkib = is + vgd_scut;
  Kokkos::deep_copy(DevExeSpace(), B.add.b, 0);
  B.nsw += 1;
  auto cs = cln_s;
  const int f0 = FiSlot(false), kso = indcs.ks, jso = indcs.js;
  const bool on = !vgd_tdnm;
  par_for("vet_bkl_zero", DevExeSpace(), 0, on ? nmb - 1 : -1, kso, indcs.ke, jso,
          indcs.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    cs(m,CLN_JR,k,j,i) = 0.0;
    for (int c = 0; c < CLN_NFI + CLN_NBK; ++c) {cs(m,f0+c,k,j,i) = 0.0;}
  });
  // ray_book_local_vfcache: a (set, cut) pair seen before takes its stored volume factors
  // and coverage instead of the unit passes (the same values; what the passes set besides,
  // set as they do)
  bool vfh = false;
  if (cln_bkvfc > 0 && (B.alpha != g_vgd_tab_alpha || B.cut != vgd_scut)) {
    for (auto &e : vgd_bkvfc) {
      if (e.alpha != g_vgd_tab_alpha || e.cut != vgd_scut) {continue;}
      B.alpha = e.alpha;
      B.cut = e.cut;
      vgd_bkto.clear();   // (ray_book_local_table: the walks made again, as a miss)
      vgd_bkgeo.clear();
      vgd_bktu.clear();
      vgd_bktw.clear();
      vgd_bktl.clear();
      vgd_bktn = 0;
      RV_REALLOC(B.vk, n1 + 2*ng);
      auto vh = Kokkos::create_mirror_view(B.vk);
      for (int i = 0; i < n1 + 2*ng; ++i) {vh(i) = std::min(std::max(i - is, 0), n1 - 1);}
      // (several MeshBlocks along x1: the x1 ghost shells' factors, the owners', at n1
      // above and n1 + 1 below, ScBkX1Vf)
      if (lev) {vh(ie + 1) = n1, vh(is - 1) = n1 + 1;}
      Kokkos::deep_copy(B.vk, vh);
      B.vkh.assign(vh.data(), vh.data() + vh.extent(0));
      RV_REALLOC(B.vf, n1 + (lev ? 2 : 0), nmb, c3*c2);
      Kokkos::deep_copy(B.vf, e.vf);
      RV_REALLOC(B.ved, n1 + 2*ng);
      Kokkos::deep_copy(B.ved, 1);
      RV_REALLOC(B.cov, 1, 1);
      B.vd = ScBkVd();
      ScBkLists();
      vgd_bkvdf = e.vdf;
      B.ve = e.ve;
      if (lev) {ScBkX1Vf();}
      Kokkos::deep_copy(vgd_bkwf, 0);
      vfh = true;
      vgd_bkvfh += 1;
      if (global_variable::my_rank == 0 && cln_verbose > 0) {
        std::cout << "<rad_vet> ray_book_local_vfcache: cut " << e.cut << " restored ("
                  << vgd_bkvfh << " hits)" << std::endl;
      }
      break;
    }
  }
  if (!vfh && (B.alpha != g_vgd_tab_alpha || B.cut != vgd_scut)) {
    B.alpha = g_vgd_tab_alpha;
    B.cut = vgd_scut;
    vgd_bkto.clear();   // (ray_book_local_table: the walks made again)
    vgd_bkgeo.clear();
    vgd_bktu.clear();
    vgd_bktw.clear();
    vgd_bktl.clear();
    vgd_bktn = 0;
    // one kind of shell per shell: vf (shell - is, block, band cell)
    RV_REALLOC(B.vk, n1 + 2*ng);
    auto vh = Kokkos::create_mirror_view(B.vk);
    for (int i = 0; i < n1 + 2*ng; ++i) {vh(i) = std::min(std::max(i - is, 0), n1 - 1);}
      // (several MeshBlocks along x1: the x1 ghost shells' factors, the owners', at n1
      // above and n1 + 1 below, ScBkX1Vf)
      if (lev) {vh(ie + 1) = n1, vh(is - 1) = n1 + 1;}
    Kokkos::deep_copy(B.vk, vh);
    B.vkh.assign(vh.data(), vh.data() + vh.extent(0));
    RV_REALLOC(B.vf, n1 + (lev ? 2 : 0), nmb, c3*c2);
    Kokkos::deep_copy(B.vf, 1.0);
    B.ve.clear();
    RV_REALLOC(B.ved, n1 + 2*ng);
    Kokkos::deep_copy(B.ved, 1);   // (the closure's control variate off: no v_d here)
    RV_REALLOC(B.cov, 1, 1);
    B.vd = ScBkVd();
    ScBkLists();
    // the labels' rings (ScBkLDirs): ring r's mu cell from the rings' cumulative weights
    {
      auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
      const ScLocGrid gr = LocGrid(vgd_loc_ord, vgd_base);
      Real e = 1.0;
      vgd_bkme[0] = 1.0;
      for (int r = 0; r < ScLocGrid::kR; ++r) {
        vgd_bkoff[r] = gr.off[r];
        Real w = 0.0;
        for (int d = gr.off[r]; d < gr.off[r+1]; ++d) {w += dh(d,3);}
        e -= 2.0*w;
        vgd_bkme[r+1] = (r == ScLocGrid::kR - 1) ? -1.0 : e;
      }
      vgd_bkoff[ScLocGrid::kR] = gr.off[ScLocGrid::kR];
    }
    // the unit-light pass: the walks' lengths times weights over the cells' volumes
    Kokkos::deep_copy(DevExeSpace(), B.gas, 0.0);
    vgd_bkt5 = DvceArray5D<Real>();   // (the old one freed before the new is made)
    vgd_bkt5 = DvceArray5D<Real>("vet_bkl_t5", nmb, 2, c3, c2, n1 + 2*ng);
    const Real sc0 = B.add.sc;
    B.add.on = true;
    // (the unit of a light 1 in the sweep itself, 2^(50 - 1): a uniform field books the
    // same integers as its volume factors, so J = 1 to round-off)
    B.add.sc = std::ldexp(1.0, 49);
    Kokkos::fence();
    ScBkLocPasses(true);
    Kokkos::fence();
    B.add.sc = sc0;
    vgd_cur = DevExeSpace();
    // (every level's band: the unit passes left vgd_hlv at the last level swept, which
    // gates the halo's unpack to that level's blocks)
    vgd_hlv = -1;
    ScHaloCs(vgd_bkt5, is + vgd_scut, ie);
    auto vf = B.vf;
    auto t5 = vgd_bkt5;
    const ScBkIx ix = B.ix;
    const int icl = is + vgd_scut, ni = ie - icl + 1;
    Real lo = 1.0, hi = 1.0;
    // (several MeshBlocks along x1: each block from its own cut; a level not swept, lcv
    // nx1, none)
    auto lcv_ = vgd_lcv;
    const int sct = vgd_scut;
    Kokkos::parallel_reduce("vet_bkl_vcp", Kokkos::RangePolicy<>(DevExeSpace(), 0, ni*np),
    KOKKOS_LAMBDA(const int t, Real &a, Real &z) {
      const int c = t % np, q = t/np, m = c/(c3*c2);
      if (lev && icl + q < is + ((lcv_(m) < 0) ? 0 : lcv_(m))) {return;}
      (void) sct;
      int k, j;
      ix.KJ(c % (c3*c2), k, j);
      const Real v = t5(m,0,k,j,icl+q);
      vf(icl+q-is,m,ix(k, j)) = v;
      a = fmin(a, v);
      z = fmax(z, v);
    }, Kokkos::Min<Real>(lo), Kokkos::Max<Real>(hi));
    lo = -GlobalReduce(-lo, true);
    hi = GlobalReduce(hi, true);
    if (!(lo > 0.3 && hi < 3.0)) {
      int nw = 0;
      Kokkos::deep_copy(nw, vgd_bkwf);
      Real ts = 0.0;
      Kokkos::parallel_reduce("vet_bkl_vsm", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ni*np), KOKKOS_LAMBDA(const int t, Real &a) {
        const int c = t % np, q = t/np, m = c/(c3*c2), k = (c/c2) % c3, j = c % c2;
        a += t5(m,0,k,j,icl+q);
      }, ts);
      std::cout << "ray_book_local: rank " << global_variable::my_rank << " failed walks "
                << nw << ", the coverage's sum " << ts << " over " << ni*np << " cells, nmb "
                << nmb << " c2 " << c2 << " c3 " << c3 << " cut " << vgd_scut << std::endl;
      ScFatal("ray_book_local: the rays fill " + std::to_string(lo) + " to " +
              std::to_string(hi) + " of a cell's volume");
    }
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> ray_book_local: the rays fill " << lo << " to " << hi
                << " of a cell's volume" << std::endl;
      if (vgd_bktab) {
        std::cout << "<rad_vet> ray_book_local_table: " << vgd_bktn << " pieces (rank 0, "
                  << 9.0e-9*vgd_bktn << " GB)" << std::endl;
      }
    }
    // ray_book_vd (2, the default; 0: one volume factor a cell): each direction's own
    // coverage v_d (its walks' lengths times weights over the volume, per unit of its
    // weight), phi-free per (block, shell, band row), by unit passes of BKS_N directions
    vgd_bkvdf = DvceArray4D<Real>();
    B.ve.clear();
    if (cln_bkvd != 0) {
      const int n = vgd_n;
      DvceArray4D<Real> cov("vet_bkl_cov", nmb, n1 + 2*ng, c2, n);
      for (int d0 = 0; d0 < n; d0 += BKS_N) {
        vgd_bkt5 = DvceArray5D<Real>();
        vgd_bkt5 = DvceArray5D<Real>("vet_bkl_t5", nmb, BKS_N, c3, c2, n1 + 2*ng);
        vgd_bkvd0 = d0;
        B.add.sc = std::ldexp(1.0, 49);
        B.add.on = true;
        Kokkos::fence();
        ScBkLocPasses(true);
        Kokkos::fence();
        vgd_bkvd0 = -1;
        vgd_cur = DevExeSpace();
        // (every slot: ScHaloCs sends only 2 fields without a moving gas)
        {
          const int nv = BKS_N, per = std::max(nx2, nx3)*vgd_w*nv;
          const int nch = std::max(1, (per > 0) ? vgd_maxcnt/per : 1);
          for (int c0 = is + vgd_scut; c0 <= ie; c0 += nch) {
            vgd_hlv = -1;   // (every level's band, as above)
            ScHalo(vgd_bkt5, nv, c0, std::min(c0 + nch - 1, ie), vgd_w, false);
          }
        }
        Kokkos::fence();
        auto t5 = vgd_bkt5;
        auto dir = vgd_dir;
        par_for("vet_bkl_cov", DevExeSpace(), 0, nmb - 1, is + vgd_scut, ie, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int i, const int j) {
          for (int v = 0; v < BKS_N && d0 + v < n; ++v) {
            cov(m,i,j,d0+v) = t5(m,v,wb,j,i)/dir(d0+v,3);
          }
        });
      }
      // (a direction that reaches a cell for less than 1e-3 of its volume: not counted;
      // the others' weights made whole)
      vgd_bkvdf = DvceArray4D<Real>("vet_bkl_vdf", nmb, n1 + 2*ng, c2, n);
      auto f = vgd_bkvdf;
      auto dir = vgd_dir;
      Real clo = 1.0, chi = 1.0;
      // (no member in the device lambda: vgd_scut read through this on the host)
      const int i0 = is + vgd_scut, nsh = ie - i0 + 1;
      Kokkos::parallel_reduce("vet_bkl_vdf", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              nmb*nsh*c2),
      KOKKOS_LAMBDA(const int t, Real &a, Real &z) {
        const int j = t % c2, i = i0 + (t/c2) % nsh;
        const int m = t/(c2*nsh);
        Real w = 0.0;
        for (int d = 0; d < n; ++d) {
          if (cov(m,i,j,d) > 1.0e-3) {w += dir(d,3);}
        }
        for (int d = 0; d < n; ++d) {
          const Real v = cov(m,i,j,d);
          f(m,i,j,d) = (v > 1.0e-3 && w > 0.0) ? 1.0/(w*v) : 0.0;
          if (j >= wb && j < c2 - wb && v > 1.0e-3) {a = fmin(a, v); z = fmax(z, v);}
        }
      }, Kokkos::Min<Real>(clo), Kokkos::Max<Real>(chi));
      clo = -GlobalReduce(-clo, true);
      chi = GlobalReduce(chi, true);
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> ray_book_local: each direction's coverage " << clo << " to "
                  << chi << std::endl;
      }
      B.ve.assign(n1 + 2*ng, 0);   // (ScBkClose: J whole by direction, no vf)
      B.add.sc = sc0;
    }
    vgd_bkt5 = DvceArray5D<Real>();   // (only the unit passes use it: freed until the next)
    Kokkos::deep_copy(vgd_bkwf, 0);
    // (several MeshBlocks along x1: the x1 ghost shells' factors from their owners)
    if (lev) {ScBkX1Vf();}
    if (cln_bkvfc > 0) {   // (kept: a copy of vf, the coverage's own new array)
      ScBkVfC e;
      e.alpha = B.alpha;
      e.cut = B.cut;
      e.vf = DvceArray3D<Real>("vet_bkl_vfc", B.vf.extent(0), B.vf.extent(1),
                               B.vf.extent(2));
      Kokkos::deep_copy(e.vf, B.vf);
      e.vdf = vgd_bkvdf;
      e.ve = B.ve;
      vgd_bkvfc.push_back(e);
      if (static_cast<int>(vgd_bkvfc.size()) > cln_bkvfc) {
        vgd_bkvfc.erase(vgd_bkvfc.begin());
      }
    }
  }
  B.add.on = on;
  // the books' unit: a power of two, the sum of a cell's light far below 2^63
  Real mx = 0.0;
  auto cw = vgd_cs;
  auto iw_ = iw;
  const int icl = is + vgd_scut, ni = ie - icl + 1;
  auto lcvm = vgd_lcv;
  Kokkos::parallel_reduce("vet_bkl_max", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                               nmb*nkj*ni),
  KOKKOS_LAMBDA(const int t, Real &a) {
    const int i = icl + t % ni, j = (t/ni) % nx2, k = (t/(ni*nx2)) % nx3;
    const int m = t/(ni*nkj);
    // (several MeshBlocks along x1: each block from its own cut, as one block's)
    if (lev && i < is + ((lcvm(m) < 0) ? 0 : lcvm(m))) {return;}
    a = fmax(a, fmax(exp(cw(m,1,k+wb,j+wb,i)), iw_(m,VET_IW_EN,k+kso,j+jso,i)));
  }, Kokkos::Max<Real>(mx));
  mx = std::max({mx, iebath_x1max, VetBathLo()});
  mx = GlobalReduce(mx, true);
  if (!(mx > 0.0) || !std::isfinite(mx)) {mx = 1.0;}
  int e;
  std::frexp(mx, &e);
  // (2^50 / the largest light: a walk's piece over its shell's width reaches ~100 near
  // the tangent, and a cell sums some hundred of them)
  B.add.sc = std::ldexp(1.0, 50 - e);
  Kokkos::fence();   // (the zeroed books before the sweep's own stream)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocLoad
//! \brief shell i's gas and empty books (unit: the books only, the gas stays 0)

void RadiationVet::ScBkLocLoad(const int i, const bool unit) {
  if (!unit) {
    ScBkShell(i);
    return;
  }
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = (i % 2)*nmb*nc;
  auto b = B.add.b;
  Kokkos::parallel_for("vet_bkl_load", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    for (int v = 0; v < BKS_N; ++v) {b(o+c,v) = 0;}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocGhost
//! \brief several MeshBlocks along x1, a level's first shell: the x1 ghost shell (above
//! inward, below outward) as the ghost plane's gas, with the owners' volume factors
//! (B.vf at n1, n1 + 1, ScBkX1Vf), and its books empty (unit: the books only)

void RadiationVet::ScBkLocGhost(const bool inw, const bool unit) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  if (!unit) {
    ScBkShell(inw ? indcs.ie + 1 : indcs.is - 1, 2);
    return;
  }
  ScBkSph &B = *vgd_bks;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = 2*nmb*nc;
  auto b = B.add.b;
  Kokkos::parallel_for("vet_bkl_ghz", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    for (int v = 0; v < BKS_N; ++v) {b(o+c,v) = 0;}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocRead
//! \brief the readers of shell i in this pass: their light from their feet (top, inner
//! face, turned rays: their own starts), the lines walked and booked, the time step

void RadiationVet::ScBkLocRead(const bool inw, const int i, const int l, const bool unit) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, wb = vgd_w;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2;
  ScBkLocR R;
  // (several MeshBlocks along x1: this launch takes level vgd_bklv's blocks, nml)
  const int lv = vgd_bklv, nml = BkLNmb();
  ScLocShell(inw, i, l, 0, &R.s, lv);
  R.s.tsel = 0;
  R.add = B.add;
  // (2:1 layers: a reader of a layer of lateral factor f stands for f^2 of the finest
  // layer's rays; the books in that one area unit, ScBkClose's and the fold's)
  R.add.sc *= BkLAreaF(lv);
  R.gs.g = B.gas;
  R.gs.fm = (cln_bkgeo & 8) != 0;
  R.gs.dop = ScDop() && !unit;   // (the unit pass's gas is all 0, its beta too)
  R.np = nmb*nc;
  R.ix = B.ix;
  R.nc = nc;
  R.lo = inw ? i : i - 1;
  R.unit = unit;
  R.way = vgd_bkway;
  R.tlv = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  R.wf = vgd_bkwf;
  R.vd0 = vgd_bkvd0;
  R.vdf = vgd_bkvdf;
  R.dirs.me = vgd_bkme;
  R.dirs.off = vgd_bkoff;
  R.cs = vgd_bkcs && !unit;
  R.jo = vgd_bkjo;
  if (R.cs) {
    const int64_t ncv = 2*static_cast<int64_t>(nmb)*indcs.nx2*R.s.nd*(indcs.nx3 + 1);
    if (vgd_bkcv.extent(0) < static_cast<size_t>(ncv)) {
      vgd_bkcv = DvceArray1D<Real>("vet_bkl_cv", ncv);
    }
    R.cv = vgd_bkcv;
    ScBkLocC P{R.s, vgd_bkcv};
    BkLForC("vet_bkl_cpre", vgd_cur, static_cast<int>((ncv/2/nmb)*nml), vgd_bklbc, P,
            R.s.cons);
  }
  R.dbg = vgd_bkdiag || (std::getenv("BKL_DEBUG") != nullptr);
  if (R.dbg) {
    if (!vgd_bkdv.is_allocated()) {
      vgd_bkdv = Kokkos::View<Real[10], DevMemSpace>("vet_bkl_dv");
      auto h = Kokkos::create_mirror_view(vgd_bkdv);
      for (int q = 0; q < 10; ++q) {h(q) = (q % 2) ? -1.0e300 : 1.0e300;}
      Kokkos::deep_copy(vgd_bkdv, h);
    }
    R.dv = vgd_bkdv;
  }
  const int nt = nml*indcs.nx3*indcs.nx2*R.s.nd;
  if (vgd_bktab) {
    // ray_book_local_table: this pass's walks of shell i recorded once (per set and cut;
    // several MeshBlocks along x1: per level)
    const int q = 2*i + (inw ? 0 : 1) +
                  ((lv >= 0) ? 2*(indcs.nx1 + 2*indcs.ng)*(lv + 1) : 0);
    if (static_cast<int>(vgd_bkto.size()) <= q) {
      vgd_bkto.resize(q + 1);
      vgd_bktu.resize(q + 1);
      vgd_bktw.resize(q + 1);
      vgd_bktl.resize(q + 1);
    }
    if (!vgd_bkto[q].is_allocated()) {
      const int ne = nmb*indcs.nx2*R.s.nd*2, nr = nmb*indcs.nx2*R.s.nd;
      const int nrl = nml*indcs.nx2*R.s.nd;   // (the launch: the level's rays)
      ScBkLocR Q = R;
      Q.unit = true;
      Q.add.on = false;
      Q.vd0 = -1;
      Q.vdf = DvceArray4D<Real>();
      Q.dbg = false;
      Q.tcnt = DvceArray1D<int>("vet_bkl_tcnt", ne + 1);
      Q.tmode = 1;
      BkLForC("vet_bkl_tcount", vgd_cur, nrl, 0, Q, Q.s.cons);
      DvceArray1D<int> off("vet_bkl_toff", ne + 1);
      auto cn = Q.tcnt;
      int tot = 0;
      Kokkos::parallel_scan("vet_bkl_tscan", Kokkos::RangePolicy<>(vgd_cur, 0, ne + 1),
      KOKKOS_LAMBDA(const int e, int &u, const bool fin) {
        if (fin) {off(e) = u;}
        if (e < ne) {u += cn(e);}
      }, tot);
      Q.toff = off;
      Q.tu = Kokkos::View<double*, DevMemSpace>("vet_bkl_tu", std::max(tot, 1));
      Q.tw = Kokkos::View<int8_t*, DevMemSpace>("vet_bkl_tw", std::max(tot, 1));
      if (vgd_bktlab) {   // (ray_book_local_tlab: each piece's label, recorded)
        if (vgd_n > 127) {ScFatal("ray_book_local_tlab: at most 127 directions");}
        Q.tl = Kokkos::View<int8_t*, DevMemSpace>("vet_bkl_tl", std::max(tot, 1));
      }
      if (vgd_bksplit) {   // (and each part's geometry for the walk kernel)
        Q.gU = DvceArray1D<Real>("vet_bkl_gU", ne);
        Q.gw = DvceArray1D<Real>("vet_bkl_gw", ne);
        Q.gd = DvceArray2D<Real>("vet_bkl_gd", ne, 3);
        Q.gst = DvceArray1D<int>("vet_bkl_gst", ne);
        Q.gdst = DvceArray1D<Real>("vet_bkl_gdst", nr);
        Q.gnp = DvceArray1D<int>("vet_bkl_gnp", nr);
      }
      Q.tmode = 2;
      BkLForC("vet_bkl_tfill", vgd_cur, nrl, 0, Q, Q.s.cons);
      vgd_bkto[q] = off;
      vgd_bktu[q] = Q.tu;
      vgd_bktw[q] = Q.tw;
      vgd_bktl[q] = Q.tl;
      vgd_bktn += tot;
      if (vgd_bksplit) {
        if (static_cast<int>(vgd_bkgeo.size()) <= q) {vgd_bkgeo.resize(q + 1);}
        ScBkLGeoT &gt = vgd_bkgeo[q];
        gt.gU = Q.gU, gt.gw = Q.gw, gt.gd = Q.gd, gt.gst = Q.gst, gt.gdst = Q.gdst;
        gt.gnp = Q.gnp;
      }
    }
    R.tmode = 3;
    R.toff = vgd_bkto[q];
    R.tu = vgd_bktu[q];
    R.tw = vgd_bktw[q];
    R.tl = vgd_bktl[q];
    if (vgd_bksplit) {
      // ray_book_local_split: the feet kernel (shares booked, the parts' start light in
      // fa), then the walk kernel (ScBkLocW)
      const int ne = nmb*indcs.nx2*R.s.nd*2;
      if (vgd_bkfa.extent_int(0) < ne*indcs.nx3) {
        vgd_bkfa = DvceArray1D<Real>("vet_bkl_fa", ne*indcs.nx3);
      }
      R.fa = vgd_bkfa;
      R.tmode = 4;
      BkLForC("vet_bkl_feet", vgd_cur, nt, vgd_bklb, ScBkLocFeet{R}, R.s.cons);
      const ScBkLGeoT &gt = vgd_bkgeo[q];
      ScBkLocW W;
      W.g = ScBkLGeoV{R.s.x1v, R.s.x1f, R.s.sz, R.s.lg, R.s.is, R.s.ie, R.s.lcb, R.s.wb,
                      R.s.c2, R.s.c3};
      W.g.lev = R.s.lev, W.g.lcv = R.s.lcv, W.g.xf = R.s.xf;
      W.mo0 = R.s.mo0, W.mo = R.s.mo;
      W.ix = R.ix;
      W.add = R.add;
      W.gs = R.gs;
      W.gU = gt.gU, W.gw = gt.gw, W.gd = gt.gd, W.gst = gt.gst, W.gdst = gt.gdst;
      W.gnp = gt.gnp;
      W.fa = vgd_bkfa;
      W.jo = vgd_bkjo;
      W.toff = R.toff, W.tu = R.tu, W.tw = R.tw, W.tl = R.tl;
      W.vdf = R.vdf;
      W.dirs = R.dirs;
      W.tg = R.s.tg;
      W.tgk = R.s.tgk;
      W.kt = R.s.kt;
      W.unit = unit;
      W.vi = R.s.vi;
      W.tdk = R.s.tdk;
      W.dir = R.s.dir;
      W.wf = R.wf;
      W.np = R.np, W.nc = R.nc, W.lo = R.lo, W.i = i, W.d0 = R.s.d0, W.nd = R.s.nd;
      W.nx2 = indcs.nx2, W.nx3 = indcs.nx3, W.vd0 = R.vd0;
      BkLFor("vet_bkl_walk", vgd_cur, nt, vgd_bklbw, W);
      return;
    }
  }
  if (vgd_bkfu && !unit) {   // (ray_book_local_fuse: each reader gives after its read)
    if (R.s.cons) {ScFatal("ray_book_local_fuse: not with ray_local_cons");}
    ScBkLocRG F;
    F.r = R;
    ScBkLocGiveSet(inw, i, l, unit, &F.g);
    BkLFor("vet_bkl_rg", vgd_cur, nt, vgd_bklb, F);
    return;
  }
  BkLForC("vet_bkl_read", vgd_cur, nt, vgd_bklb, R, R.s.cons);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocGive
//! \brief shell i's light of this pass given to its readers (ScBkLocG)

void RadiationVet::ScBkLocGive(const bool inw, const int i, const int l, const bool unit) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const bool last = BkLLast(inw, l);
  if (unit && !last) {return;}
  if (vgd_bkfu && !unit) {return;}   // (ray_book_local_fuse: given in ScBkLocRead)
  ScBkLocG G;
  ScBkLocGiveSet(inw, i, l, unit, &G);
  const int nt = BkLNmb()*indcs.nx3*indcs.nx2*G.s.nd;
  BkLFor("vet_bkl_give", vgd_cur, nt, vgd_bklb, G);
}

//! ScBkLocGiveSet: the give's functor (ScBkLocG) of shell i into g
void RadiationVet::ScBkLocGiveSet(const bool inw, const int i, const int l,
                                  const bool unit, void *gv) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, wb = vgd_w;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2;
  const bool last = BkLLast(inw, l);
  ScBkLocG &G = *static_cast<ScBkLocG *>(gv);
  ScLocShell(inw, i, l, 0, &G.s, vgd_bklv);
  G.s.tsel = 0;
  G.add = B.add;
  G.add.sc *= BkLAreaF(vgd_bklv);
  G.gs.g = B.gas;
  G.gs.fm = (cln_bkgeo & 8) != 0;
  G.gs.dop = ScDop() && !unit;
  G.np = nmb*nc;
  G.ix = B.ix;
  G.nc = nc;
  G.lo = inw ? i : i - 1;
  G.unit = unit;
  G.last = last;
  G.jo = vgd_bkjo;
  G.wf = vgd_bkwf;
  G.vd0 = vgd_bkvd0;
  G.vdf = vgd_bkvdf;
  G.dirs.me = vgd_bkme;
  G.dirs.off = vgd_bkoff;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocClose
//! \brief shell i's books are whole: into the cells (ScBkClose), or (unit) its J into
//! the volume factors' sums

void RadiationVet::ScBkLocClose(const bool inw, const int i, const bool unit,
                                const bool post) {
  if (!unit) {
    ScBkClose(inw, i, post);
    return;
  }
  ScBkSph &B = *vgd_bks;
  const bool bd = (vgd_bkvd0 >= 0);   // (by directions: every slot one direction's J)
  ScBkFold(i % 2, bd ? 0 : BKS_J, bd ? BKS_N : BKS_J + 1, ScBkDepth(i));
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = (i % 2)*nmb*nc;
  const int ks = indcs.ks, js = indcs.js;
  auto b = B.add.b;
  const ScBkIx ix = B.ix;
  auto t5 = vgd_bkt5;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  const SolveArgs x = MakeArgs();
  auto vol = x.vol;
  const Real isc = vgd_lg.dx2*vgd_lg.dx3/B.add.sc;
  if (std::getenv("BKL_DEBUG") != nullptr && global_variable::my_rank == 0) {
    Kokkos::fence();
    auto bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), b);
    std::cout << "BKLDBG unit close shell " << i << " inw " << inw << " slot sums/nonzero:";
    for (int v = 0; v < BKS_N; ++v) {
      double sv = 0.0;
      int nz = 0;
      for (int c = 0; c < nmb*nc; ++c) {
        sv += static_cast<double>(bh(o+c,v));
        nz += (bh(o+c,v) != 0);
      }
      std::cout << " " << v << ":" << sv << "/" << nz;
    }
    std::cout << " o " << o << " extent " << b.extent(0) << std::endl;
  }
  // (by labels: the coverage is taken phi-free from one column, so over the cell's volume
  // from its global row and the mesh's phi width, the same bits in every column and on
  // every layout; the cells' own volumes differ along phi in their last bits)
  const ScLG lg_ = vgd_lg;
  auto sz = pmy_pack->pmb->mb_size;
  par_for("vet_bkl_vsum", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int kb = k - ks + wb, jb = j - js + wb, c = o + m*nc + ix(kb, jb);
    Real vr = vol(m,k,j,i);
    if (bd) {
      const Real d2 = lg_.Dx2(sz, m), tc = lg_.Th(sz, m, jb, wb);
      vr = (x1f(m,i+1)*x1f(m,i+1)*x1f(m,i+1) - x1f(m,i)*x1f(m,i)*x1f(m,i))/3.0*
           (cos(tc - 0.5*d2) - cos(tc + 0.5*d2))*lg_.Dx3(sz, m);
    }
    const Real u = isc*SQR(x1v(m,i))*(x1f(m,i+1) - x1f(m,i))/vr;
    if (bd) {
      for (int v = 0; v < BKS_N; ++v) {t5(m,v,kb,jb,i) += u*b(c,v);}
    } else {
      t5(m,0,kb,jb,i) += u*b(c,BKS_J);
      t5(m,1,kb,jb,i) = t5(m,0,kb,jb,i);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocDiag
//! \brief ray_book_local_diag: shell i's closed books' BKS_S and given light (BKS_W) added
//! to the sweep's sums; fin: the sweep's end, per shell max |S|/given and its largest
//! spread along phi (max - min over a theta row) printed, the sums zeroed

void RadiationVet::ScBkLocDiag(const int i, const bool fin) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int n1 = indcs.nx1, is = indcs.is;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, o = (i % 2)*nmb*nc;
  if (vgd_bkdg.extent_int(0) != nmb || vgd_bkdg.extent_int(2) != nx3*nx2*n1) {
    vgd_bkdg = DvceArray3D<Real>("vet_bkl_dg", nmb, 2, nx3*nx2*n1);
  }
  auto dg = vgd_bkdg;
  auto b = B.add.b;
  const ScBkIx ix = B.ix;
  const Real isc = 1.0/B.add.sc;
  par_for("vet_bkl_dg", vgd_cur, 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int c = o + m*nc + ix(k + wb, j + wb), q = ((i - is)*nx3 + k)*nx2 + j;
    dg(m,0,q) += isc*b(c,BKS_S);
    dg(m,1,q) += isc*b(c,BKS_W);
  });
  if (!fin) {return;}
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dg);
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_book_local_diag (rank 0): shell, max |S|/given, max phi "
              << "spread of S/given, theta rows' S/given (block 0, k 0)" << std::endl;
    for (int l = vgd_scut; l < n1; ++l) {
      Real mx = 0.0, sp = 0.0;
      for (int m = 0; m < nmb; ++m) {
        for (int j = 0; j < nx2; ++j) {
          Real lo = 1.0e300, hi = -1.0e300;
          for (int k = 0; k < nx3; ++k) {
            const int q = (l*nx3 + k)*nx2 + j;
            const Real g = h(m,1,q), x = (g > 0.0) ? h(m,0,q)/g : 0.0;
            mx = std::max(mx, std::fabs(x));
            lo = std::min(lo, x);
            hi = std::max(hi, x);
          }
          sp = std::max(sp, hi - lo);
        }
      }
      std::cout << "BKLDIAG " << l << " " << mx << " " << sp << " :";
      for (int j = 0; j < nx2; ++j) {
        const int q = (l*nx3)*nx2 + j;
        std::cout << " " << ((h(0,1,q) > 0.0) ? h(0,0,q)/h(0,1,q) : 0.0);
      }
      std::cout << std::endl;
    }
  }
  Kokkos::deep_copy(vgd_bkdg, 0.0);
  if (vgd_bkdv.is_allocated()) {
    auto hv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_bkdv);
    if (global_variable::my_rank == 0) {
      std::cout << "BKLDV start light min max: top " << hv(0) << " " << hv(1) << " typ1 "
                << hv(2) << " " << hv(3) << " face " << hv(4) << " " << hv(5) << " turned "
                << hv(6) << " " << hv(7) << " end " << hv(8) << " " << hv(9) << std::endl;
    }
    for (int q = 0; q < 10; ++q) {hv(q) = (q % 2) ? -1.0e300 : 1.0e300;}
    Kokkos::deep_copy(vgd_bkdv, hv);
  }
}

}  // namespace radvet
