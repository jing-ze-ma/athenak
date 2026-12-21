//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_sweep_body.inc
//! \brief shell kernel body of RadiationVet::ScSweep, included twice:
//! VET_VGD_BODY_MIR 0 (default) and 1 (vet_gd_theta_wall = mirror), so the mirror read
//! costs the default kernel nothing. Needs VET_VGD_BODY_NAME and VET_VGD_BODY_MIR.
//! Returns true for an item deferred by dfr (bool or std::false_type): its stencil
//! reaches the band, which an exchange still in flight fills (interior / edge split,
//! RadiationVet::vgd_mid). With VET_VGD_SWEEP_SLAB (sc_sph_sweep_shell.inc) the
//! Cartesian slab's geometry, x1 ends and face scalars.

// ray_jiang_lean's code (jx_) only in the wall kernel bodym, which the sweep runs under
// the key (sc_sph_sweep_shell.inc): today's kernel body stays the code without it
// (VET_VGD_SWEEP_POL 1: ScSweepPol's instance, ray_jiang_lean on the full sphere)
#ifndef VET_VGD_SWEEP_POL
#define VET_VGD_SWEEP_POL 0
#endif
#if VET_VGD_BODY_MIR && !VET_VGD_SWEEP_SLAB
#define VET_VGD_BODY_JLX 1
#else
#define VET_VGD_BODY_JLX 0
#endif
// nvcc rejects generic __host__ __device__ lambdas: on CUDA the arguments are plain bools
#if defined(KOKKOS_ENABLE_CUDA) && defined(VET_VGD_BODY_GX0)
      auto VET_VGD_BODY_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                            const int d, const int i, const int l,
                                            const bool dfr) -> bool {
#else
#if defined(KOKKOS_ENABLE_CUDA)
#define VET_VGD_TT bool
#else
#define VET_VGD_TT auto
#endif
      auto VET_VGD_BODY_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                            const int d, const int i, const int l,
                                            const VET_VGD_TT dfr) -> bool {
#undef VET_VGD_TT
#endif
        // several MeshBlocks in x1: first shell / top face of the innermost / outermost
        const int lcb = lcv_(m);
#if VET_VGD_BODY_JLX
        Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
#else
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
#endif
#if VET_VGD_SWEEP_SLAB
        const Real mr = nx;   // slab: r_hat = x1_hat
#else
        // face midpoints (uniform in index space); stretched theta / full sphere: node
        const Real th = sth_ ? thn_(m,j)
                             : lg_.Th(mbsize, m, j, js);
        // vet_gd_band_global: phi from the global index
        const Real ph = gphb_ ? phcb_(m, gpwb_ + k - ks)
                              : lg_.Ph(mbsize, m, k, ks);
        // sin / cos of the cell's (theta, phi), from the per-cell table
        const Real st = tg_(m,k-ks,j-js,0), ct = tg_(m,k-ks,j-js,1);
        const Real sp = tg_(m,k-ks,j-js,2), cp = tg_(m,k-ks,j-js,3);
        // ray_jiang_lean: d is a LOCAL index (dir_ = (mu, mu_theta, mu_phi)); the pass by
        // mu's sign, the line's Cartesian n the cell's (ScJlx::N): chords, foot point,
        // top, theta cone and Gamma below all read this n
#if VET_VGD_BODY_JLX
        Real mr = jx_.on ? dir_(d,0) : (nx*st*cp + ny*st*sp + nz*ct);
        if (jx_.on) {jx_.N(m, k, j, d, nx, ny, nz);}
#else
        const Real mr = nx*st*cp + ny*st*sp + nz*ct;
#endif
#endif
        if (inw != ScInward(mr)) {return false;}
        bool dfd = false;
#if !VET_VGD_SWEEP_SLAB
        // ray_book_lite (sp, cs): this ray's light where its segment crosses the x1
        // face, less the upwind centre's light that the r face sums read (0: none)
        Real bxd = 0.0, bxf = -1.0, bxv = 0.0, bxu = 0.0;
#endif
#if VET_VGD_SWEEP_SLAB
        // the gd consistency tilt's sums: the ray's x1 face-sum scalars (entry, crossing,
        // exit; the x2 / x3 ones in ScSlabFaceSum), as the Cartesian sweep's
        Real gq[3] = {0.0, 0.0, 0.0};
#endif
#if VET_VGD_BODY_JLX
        // (ray_jiang_lean_limb, the first shell's limb ring: its parts' segments without
        // the time-dependent step, which the ring then takes once, with the parts' blended
        // chord: the ring's own memory I^n, consistent in time)
        bool nst_ = false;
        Real dst_o = 0.0, ch0_o = 0.0, s0_o = 0.0;
#endif
        // the ray of direction d through cell (k, j, i) on source csx, intensities vix
        auto solve = [&](const DvceArray5D<Real> &csx, const ScIView &vix) -> Real {
          auto rd0 = [&](int kk, const int jj, const int ii, int dq) -> Real {
            // axisymmetric (nx3 = 1): a phi band column is the own column with the
            // direction rotated by its phi offset
            if (!raw_ && nx3b == 1 && kk != wb) {
              dq = mp_(m,kk,wb,dq);
              kk = wb;
            }
            const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3b) ? 1 : 0);
            const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2b) ? 1 : 0);
            if (ek == 0 && ej == 0) {   // MIR kernel: a mirror row is shifted
              return vix(m,dq,kk,jj,ii);
            }
            const int oo = 3*(ek + 1) + (ej + 1);
            const int sl = 8*m + ((oo < 4) ? oo : (oo - 1));
            const int ow = raw_ ? own_(m,kk,jj,0) : 0;
            const int nl = raw_ ? ((ow < 0) ? m : ow) : hl_(sl);
            if (nl < 0) {
              // band copy (the unpack applied the wall map)
              return vix(m,dq,kk,jj,ii);
            }
            // an on-rank pole partner: its rows reversed about the pole
            const int jn = raw_ ? ((ow < 0) ? jj : own_(m,kk,jj,2))
                                : ((hp_(sl) != 0) ? ScPoleRow(jj, wb, nx2b)
                                                  : (jj - ej*nx2b));
            const int kn = raw_ ? ((ow < 0) ? kk : own_(m,kk,jj,1)) : (kk - ek*nx3b);
            if (wint && wl_(m,kk,jj) != 0) {
              Real v = 0.0;
              // (a wall that turns the set: outward light's factor, on each value as the
              // sender puts it there; sent values have it)
              const bool own = wS_.on && !(raw_ && ow < 0);
              const Real s = own ? wS_(m, kk, jj, dq, nl, kn, jn) : 1.0;
              for (int t = 0; t < m3_.nt; ++t) {
                v += w3_(m,kk,jj,dq,t)*(vix(nl,m3_(m,kk,jj,dq,t),kn,jn,ii)*s);
              }
              return v;
            }
            const int dd = (wl_(m,kk,jj) != 0) ? mp_(m,kk,jj,dq) : dq;
            return vix(nl,dd,kn,jn,ii);
          };
          // rdq: direction dq at a stencil cell; rd: the thread's own direction d
          auto rdq = [&](const int kk, const int jj, const int ii, const int dq) -> Real {
            // theta_wall = mirror (flag 2): a theta ghost reads its mirror row (no extra
            // capture: the closure stays below the launch limit)
#if VET_VGD_BODY_MIR
            // slab: beyond a vacuum face
            if (VET_VGD_SWEEP_SLAB && wl_(m,kk,jj) >= 8) {return 0.0;}
            if ((jj < wb || jj >= wb + nx2b) && wl_(m,kk,jj) >= 2) {
              const bool hi = (jj >= wb + nx2b);
              // vacuum (flag 3): zero
              if (wl_(m,kk,jj) == 3) {return 0.0;}
              const int g = hi ? (jj - wb - nx2b) : (wb - 1 - jj);
              const int jm = ScMirRow(g, hi, wb, nx2b);
              if (!wint) {return rd0(kk,jm,ii,mp_(m,kk,jj,dq));}
              Real v = 0.0;
              for (int t = 0; t < m3_.nt; ++t) {
                const Real wt = w3_(m,kk,jj,dq,t);
                if (t == 0 || wt != 0.0) {v += wt*rd0(kk,jm,ii,m3_(m,kk,jj,dq,t));}
              }
              return v;
            }
#endif
            return rd0(kk,jj,ii,dq);
          };
          auto rd = [&](const int kk, const int jj, const int ii) -> Real {
            return rdq(kk, jj, ii, d);
          };
          const Real r = cx1v(m,i);
          const Real zr = r*fabs(mr);
          const Real p2 = fmax(r*r - zr*zr, 0.0);
          // a moving gas: the cell's own Gamma on its chi, S (every other cell's: ScLab)
          const Real gc = ScGam(bv_, dop_, m, k + bko, j + bjo, i, nx, ny, nz);
          const Real gs = 1.0/SQR(SQR(gc));
          const Real ch0 = exp(csx(m,0,k,j,i))*gc;
          const Real s0 = exp(csx(m,1,k,j,i))*gs;
          Real iv, dst = 0.0;   // (dst: the segment's chord, ScTdK)
#if VET_VGD_SWEEP_SLAB
          // x1 periodic: the first pass enters with the face S (psrc), the later ones
          // from the periodic image of the other end (img)
          const bool psrc = (x1p_ == 1) && x1si_;
          const bool img = (x1p_ == 2) && (inw ? ((l == n1 - 1) && (x1f_(m) & 2))
                                               : (l == lcb));
          // the boundary beams entering the inner face in direction d (own cell)
          auto bmv = [&]() -> Real {
            Real b = 0.0;
            for (int q = 0; q < bmn_; ++q) {
              const int kb = (bmi_.extent_int(2) > 1) ? k - ks : 0;
              if (d == bmr_[q]) {b += bmi_(m,q,kb,j - js);}
            }
            return b;
          };
#else
          constexpr bool psrc = false, img = false;
#endif
          if (inw && l == n1 - 1 && (x1f_(m) & 2) && !img) {
            // top face: extrapolated S (vacuum), or the bath / mirrored (ScTopMirror)
            // inflow attenuated
            const Real rtop = cx1f(m,ie+1);
#if VET_VGD_SWEEP_SLAB
            const Real ds = (rtop - r)/fabs(mr);
#else
            const Real ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
#endif
            const bool rfl = (x1f_(m) & 4);
            const Real sbl = exp(ScLab(csx, dop_, 1, m, k, j, i-1, nx, ny, nz));
            const Real tin = rfl ? vix(m,d,k,j,i+1)
                                 : (psrc ? fmax(1.5*s0 - 0.5*sbl, 1.0e-300) : itop);
            iv = ScTopInflow(ch0, ds, s0, sbl, tbh || rfl || psrc, tin);
            dst = ds;
#if VET_VGD_SWEEP_SLAB
            // (a mirrored face carries no entry, as the Cartesian sweep)
            if (!rfl) {gq[0] = dir_(d,3)*nx*((tbh || psrc) ? tin : 0.0);}
#endif
          } else {
            // upwind shell, chord, own-cell part; typ 1 upwind, 2 inner face, 3 own shell
            int typ, iu;
            Real ds, dso;
#if VET_VGD_SWEEP_SLAB
            {
              // slab: the upwind cell-centre plane, or the inner face from the first
              // shell; chords dx1/|n_1|
              typ = (!inw && l == lcb) ? 2 : 1;
              iu = inw ? (i + 1) : ((typ == 2) ? i : (i - 1));
              const Real amr = fabs(mr);
              ds = fabs(((typ == 2) ? cx1f(m,i) : cx1v(m,iu)) - r)/amr;
              dso = (typ == 2) ? 0.5*ds
                               : fmin(fabs(cx1f(m,inw ? (i + 1) : i) - r)/amr, ds);
              if (img) {
                // the image of the other end's cell centre, one period away (several
                // MeshBlocks along x1: handed to the x1 ghost, ScSweepX1)
                typ = 1;
                iu = inw ? (x1m_ ? (ie + 1) : is) : (x1m_ ? (is - 1) : ie);
                dso = fabs(cx1f(m,inw ? (ie + 1) : is) - r)/amr;
                ds = dso + x1hw_(inw ? 0 : 1)/amr;
              }
            }
#else
            ScRayChord(inw, l, lcb, m, i, zr, p2, cx1v, cx1f, spl, typ, iu, ds, dso);
#endif
            // (a segment from the inner face starts at its boundary value: no TD memory,
            // as the steady sweep's (else the face's mirror choice accumulates in I^n)
            dst = (typ == 2) ? 0.0 : ds;
            // upwind point, its lateral cell and bilinear fractions (index space);
            // fractional upwind index at its global magnitude (sj_ = sk_ = 0 without
            // layout_invariant): stencil base and fractions are layout independent
            const int sj_ = lg_.Sj(m, js), sk_ = lg_.Sk(m, ks);
#if VET_VGD_BODY_JLX
            Real jcw = 0.0;   // (the chord's cot theta, ScJlx::Wrap)
#endif
#if VET_VGD_SWEEP_SLAB
            // slab: a constant offset per direction (2-D: none in x3); r_hat = x1_hat
            // (the inner-face mirror)
            const Real xu = 1.0, yu = 0.0, zu = 0.0, ru = 1.0;
            const Real fjg = (j + sj_) - ds*ny/lg_.Dx2(mbsize, m);
            const Real fkg = (k + sk_) - ((nx3b > 1) ? ds*nz/lg_.Dx3(mbsize, m) : 0.0);
#else
            Real xu, yu, zu, ru, thu, fjg, fkg;
            {
              xu = r*st*cp - ds*nx;
              yu = r*st*sp - ds*ny;
              zu = r*ct - ds*nz;
              ru = sqrt(xu*xu + yu*yu + zu*zu);
              thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
              Real wx = xu, wy = yu;
#if VET_VGD_BODY_JLX
              // (ray_jiang_lean: a chord across the theta wall: the image line's foot,
              // ScJlx::Wrap, as vet_foot_shell's)
              if (jx_.on) {
                Real wz = zu, sh = 0.0;
                jcw = ct/st;
                if (jx_.Wrap(r*st*cp, r*st*sp, r*ct, nx, ny, nz, ds, wx, wy, wz, sh, &jcw)) {
                  thu = acos(fmin(fmax(wz/sqrt(wx*wx + wy*wy + wz*wz), -1.0), 1.0)) + sh;
                }
              }
#endif
              Real dph = atan2(wy, wx) - ph;
              dph -= twopi*floor((dph + M_PI)/twopi);
              // behind the pole -> extended chart; fractional row from the node table
              ScPoleChart(pol_, th, thu, dph);
              fjg = sth_ ? ScThFj(thn_, m, j, thu, c2w_, sj_)
                         : (j + sj_) + (thu - th)/lg_.Dx2(mbsize, m);
              fkg = (k + sk_) + dph/lg_.Dx3(mbsize, m);
            }
            // ray_jiang_lean: Jiang's explicit angular mix at the foot (ScJlx::Mix, At),
            // the same factors as vet_foot_shell's (ScOvRay: ir = Lr/ds of the chord, cot
            // of the reader's cell); a turned ray (typ 3) reads the mirrors, no mu term
#if VET_VGD_BODY_JLX
            const bool jtr = (typ == 3);
            Real jCc = 0.0, jsc = 1.0, jir = 0.0, jcot = 0.0;
#if VET_VGD_SWEEP_POL
            Real jsm = 1.0;
#endif
            if (jx_.on && typ != 2) {
              jcot = jcw;
              const Real muf = (nx*xu + ny*yu + nz*zu)/ru;
              jir = ScJlx::ChordLr(r, mr, cx1v(m,iu), muf)/fmax(ds, 1.0e-300);
              // (the full sphere, ScSweepPol's instance: the mu and psi parts capped
              // apart where they clamp)
#if VET_VGD_SWEEP_POL
              jx_.MixP(d, jir, jcot, ds, jtr, jCc, jsc, jsm, (typ == 1) ? i : -1, m);
#else
              jx_.Mix(d, jir, jcot, ds, jtr, jCc, jsc, (typ == 1) ? i : -1, m);
#endif
            }
#endif
#endif
            const Real fj = fjg - sj_, fk = fkg - sk_;
            int j0 = static_cast<int>(floor(fjg)) - sj_;
            int k0 = static_cast<int>(floor(fkg)) - sk_;
            Real uj = fjg - floor(fjg), uk = fkg - floor(fkg);
            bool clp = false;
            // full sphere: reads stop at the shell's halo depth (clamped and counted)
            int jlo_ = jlo, jhi_ = jhi, klo_ = klo, khi_ = khi;
            if (pol_) {
              // filled halo depth: inward band of shell iu (inward pass, turned ray),
              // else outward band; on every side: decomposition independent
              const int wu = wsd_((inw || typ == 3) ? 0 : 1, iu);
              klo_ = wb - wu;
              khi_ = wb + nx3b + wu - 2;
              jlo_ = wb - wu;
              jhi_ = wb + nx2b + wu - 2;
              // vet_gd_band_global: the cell's window (layout independent; inside the
              // block's band since wb <= k, j < wb + nx)
              if (pol_ == 2) {
                klo_ = k - wu;
                khi_ = k + wu - 1;
                jlo_ = j - wu;
                jhi_ = j + wu - 1;
              }
            }
            if (j0 < jlo_) {j0 = jlo_; uj = 0.0; clp = true;}
            if (j0 > jhi_) {j0 = jhi_; uj = 1.0; clp = true;}
            if (k0 < klo_) {k0 = klo_; uk = 0.0; clp = true;}
            if (k0 > khi_) {k0 = khi_; uk = 1.0; clp = true;}
            if (clp) {Kokkos::atomic_add(&cnt_(0), 1.0);}
            int j1 = j0 + 1, k1 = (VET_VGD_SWEEP_SLAB && nx3b == 1) ? k0 : (k0 + 1);
            // interior launch: an item whose stencil reaches the band waits for it
            if (dfr && (k0 - xr_ < wb || k1 + xr_ >= wb + nx3b || j0 - xr_ < wb ||
                        j1 + xr_ >= wb + nx2b)) {
              dfd = true;
              return 0.0;
            }
            // stencil and field reads of the shared upwind core
            const ScSt4 st4{k0, k1, j0, j1, uj, uk};
            ScLabMemo lab;   // (each stencil cell's ln Gamma once)
            // (beyond a vacuum wall the band holds the mesh's edge cell's chi, S: ScVacCs)
            auto fC = [&](const int c, const int kk, const int jj,
                          const int ii) -> Real {
              return lab(csx, dop_, c, m, kk, jj, ii, nx, ny, nz);
            };
            // active stencil cells straight from shell iu's slab (the element rd reads)
            int uc3;
            const int64_t ub = vix.Base(m, iu, uc3);
#if VET_VGD_BODY_JLX
            // ray_jiang_lean: a corner's mixed light (1 - Cc) I_dr + G, the gain made once
            // per reader by lean_g's rule (rays/sc_jlx_kern.hpp, as vet_foot_shell): its
            // reads at the foot's nearest corner except the own ring's (the psi gain's upwind
            // node, the own index), the stencil's bilinear means (all of it inside fJ, which
            // only lean calls: today's kernel the same code)
            Real jgn = 0.0;
            bool jgd = false;
            auto fJ = [&](const int kk, const int jj) -> Real {
              auto fqat = [&](const int k2, const int j2, const int q) -> Real {
                const bool aq = (k2 >= wb && k2 < wb + nx3b && j2 >= wb && j2 < wb + nx2b);
                return aq ? vix.d(ub + q + static_cast<int64_t>(vix.n)*(k2 + uc3*j2))
                          : rdq(k2,j2,iu,q);
              };
              if (!jgd) {
                int kn, jn;
                ScJlxNearBil(st4.k0, st4.k1, st4.j0, st4.j1, uk, uj, kn, jn);
                const int us = jtr ? -1 : jx_.rec.up(ScJlxRec::S(jcot), d);
                const Real id = jtr ? 0.0 : st4.Interp([&](const int k2, const int j2) {
                  return fqat(k2, j2, d);
                });
                const Real ip = (us >= 0) ? st4.Interp([&](const int k2, const int j2) {
                  return fqat(k2, j2, us);
                }) : 0.0;
                auto fqq = [&](const int q) -> Real {
                  if (q >= ScJlx::kOwn) {return vix(m,q - ScJlx::kOwn,k,j,i);}
                  if (!jtr && q == d) {return id;}
                  if (q == us) {return ip;}
                  return fqat(kn, jn, q);
                };
                // (ray_jiang_lean_limb's instantiation only under the key; the full
                // sphere's MixP scales, PO)
#if VET_VGD_SWEEP_POL
                jgn = jx_.lk ? jx_.template G<true, true>(d, jir, jcot, ds, jtr, jsc, fqq,
                                                          (typ == 1) ? i : -1, m, jCc, jsm)
                             : jx_.template G<false, true>(d, jir, jcot, ds, jtr, jsc, fqq,
                                                           (typ == 1) ? i : -1, m, jCc, jsm);
#else
                jgn = jx_.lk ? jx_.template G<true>(d, jir, jcot, ds, jtr, jsc, fqq,
                                                    (typ == 1) ? i : -1, m, jCc)
                             : jx_.G(d, jir, jcot, ds, jtr, jsc, fqq, (typ == 1) ? i : -1, m,
                                     jCc);
#endif
                jgd = true;
              }
              return ScJlxMixG(jCc, fqat(kk, jj, jtr ? jx_.Mir(d) : d), jgn);
            };
#endif
#if VET_VGD_SWEEP_SLAB || VET_VGD_SHELL_PREFETCH != 1
            auto fIu = [&](const int kk, const int jj) -> Real {
#if VET_VGD_BODY_JLX
              if (jx_.on) {return fJ(kk, jj);}
#endif
              if (kk >= wb && kk < wb + nx3b && jj >= wb && jj < wb + nx2b) {
                return vix.d(ub + d + static_cast<int64_t>(vix.n)*(kk + uc3*jj));
              }
              return rd(kk,jj,iu);
            };
#endif
            // branch n . r_hat of a stencil cell
            auto mrq = [&](const int kk, const int jj) -> int {return mr_.c(m,kk,jj,d);};
            bool bdone = false;
#if VET_VGD_BODY_MIR && !VET_VGD_SWEEP_SLAB
            // theta_wall = vacuum, upwind point beyond the wall (flag 3): the ray
            // starts at its exact crossing of the cone theta = theta_wall with I = 0;
            // chi, S from the row next to the wall (linear in phi index and r)
            const bool vlo = (thu < mt0), vhi = (thu > mt0 + mtl);
            const int jrw = static_cast<int>(fmin(fmax(floor(fjg + 0.5) - sj_, Real(jlo)),
                                                  Real(jhi + 1)));
            if (typ != 2 && (vlo || vhi) && wl_(m,k,jrw) == 3) {
              const bool hi = vhi;
              const Real thw = hi ? (mt0 + mtl) : mt0;
              // band index of the row next to the wall
              const int jw = static_cast<int>(fmin(fmax(
                lg_.Jw(mbsize, m, js, thw)
                - (hi ? 1 : 0), Real(jlo)), Real(jhi + 1)));
              const Real cw = cos(thw), c2w = cw*cw;
              const Real x0 = r*st*cp, y0 = r*st*sp, z0 = r*ct;
              // |x0 - t n| on the cone: (z0 - t nz)^2 = c2w |x0 - t n|^2, nappe sign(cw)
              const Real xn = x0*nx + y0*ny + z0*nz;
              const Real qa = nz*nz - c2w, qb = 2.0*(c2w*xn - z0*nz);
              const Real qc = z0*z0 - c2w*r*r;
              Real tc = -1.0;
              auto tryt = [&](const Real t) {
                if (!(t > 0.0) || t > ds*(1.0 + 1.0e-9)) {return;}
                if (fabs(cw) > 1.0e-12 && (z0 - t*nz)*cw < 0.0) {return;}
                if (tc < 0.0 || t < tc) {tc = t;}
              };
              if (fabs(qa) > 1.0e-14) {
                const Real dsc = qb*qb - 4.0*qa*qc;
                if (dsc >= 0.0) {
                  const Real sq = sqrt(dsc);
                  const Real qq = -0.5*(qb + ((qb < 0.0) ? -sq : sq));
                  tryt(qq/qa);
                  if (qq != 0.0) {tryt(qc/qq);}
                }
              } else if (qb != 0.0) {
                tryt(-qc/qb);
              }
              if (tc < 0.0) {   // round-off: the index-linear estimate
                const Real fw = jw + (hi ? 0.5 : -0.5);
                tc = ds*fmin(fmax((fw - j)/(fj - j), 0.0), 1.0);
              }
              const Real dsx = fmin(tc, ds);
              const Real xx = x0 - dsx*nx, yx = y0 - dsx*ny, zx = z0 - dsx*nz;
              const Real rx = sqrt(xx*xx + yx*yx + zx*zx);
              Real dpx = atan2(yx, xx) - ph;
              dpx -= twopi*floor((dpx + M_PI)/twopi);
              const Real fkx = fmin(fmax(k + dpx/lg_.Dx3(mbsize, m), Real(klo)),
                                    Real(khi + 1));
              int kx0 = static_cast<int>(floor(fkx));
              kx0 = (kx0 > khi) ? khi : kx0;
              const Real ukx = fkx - kx0;
              const Real wr = (iu != i) ?
                              fmin(fmax((rx - r)/(cx1v(m,iu) - r), 0.0), 1.0) : 0.0;
              auto linw = [&](const int c, const int ii) {
                return ScLerp(fC(c,kx0,jw,ii), fC(c,kx0+1,jw,ii), ukx);
              };
              const Real chx = exp((1.0 - wr)*linw(0,i) + wr*linw(0,iu));
              const Real sx = exp((1.0 - wr)*linw(1,i) + wr*linw(1,iu));
              dst = dsx;   // (from the dark wall: memory over dsx)
              if (spl) {
                const Real dxo = fmin(dso, dsx);
                iv = ScPos(VetSegSplit(0.0, 0.0, sx, s0, chx*(dsx - dxo), ch0*dxo, spe));
              } else {
                Real ex, w0, wu;
                VetSegW(0.5*(chx + ch0)*dsx, ex, w0, wu);
                iv = ScPos(wu*sx + w0*s0);
              }
              bdone = true;
            }
#endif
            if (bdone) {
              // segment from the theta wall
            } else if (typ == 2 && (emi || psrc)) {
              // vet_gd_inner = emit: boundary emission at the inner-face point; x1
              // periodic first pass: the face S
#if VET_VGD_SWEEP_SLAB
              const Real ie0 = psrc ? ScPos(1.5*s0 - 0.5*exp(fC(1,k,j,i+1)))
                                    : iemit;
              Real fc = 0.0;
              iv = ScInnerFace(st4, fC, i, true, ie0 + bmv(), cx1f(m,i), cx1v(m,i),
                               cx1v(m,i+1), p2, ch0, ds, s0, -1.0, 0.0, &fc);
              gq[0] = dir_(d,3)*nx*fc;
#else
              iv = ScInnerFace(st4, fC, i, true, iemit, cx1f(m,i), cx1v(m,i),
                               cx1v(m,i+1), p2, ch0, ds, s0, -1.0, 0.0, nullptr);
#endif
            } else if (typ == 2 && imir) {
              // reflecting inner face: first-shell inward intensity in the nearest
              // specular direction (inward stencil cells) times the flux ratio
              // (ScInnerMirror)
              const Real ux = xu/ru, uy = yu/ru, uz = zu/ru;
              const Real mu = nx*ux + ny*uy + nz*uz;
              int dm = 0;
              Real best = -2.0;
#if VET_VGD_BODY_JLX
              // (ray_jiang_lean: the local mirror, mu -> -mu at the same psi)
              const bool jm = jx_.on;
              if (jm) {dm = jx_.Mir(d);}
              for (int q = 0; q < n && !jm; ++q) {   // nearest inward one, as the ratio
#else
              for (int q = 0; q < n; ++q) {   // nearest inward one, as the ratio
#endif
                const Real c = dir_(q,0)*(nx - 2.0*mu*ux) + dir_(q,1)*(ny - 2.0*mu*uy) +
                               dir_(q,2)*(nz - 2.0*mu*uz);
                const Real mq = dir_(q,0)*ux + dir_(q,1)*uy + dir_(q,2)*uz;
                if (ScInward(mq) && c > best + 1.0e-12) {best = c; dm = q;}
              }
              bool ok[4];
              bool all = true;
              for (int q = 0; q < 4; ++q) {
                ok[q] = (mr_.c(m,(q < 2) ? k0 : k1,(q % 2 == 0) ? j0 : j1,dm) == 0);
                all = all && ok[q];
              }
              const Real im = ScUpwindI(st4, [&](const int kk, const int jj) {
                return rdq(kk,jj,i,dm);
              }, ok, all);
              iv = ScInnerFace(st4, fC, i, true, (im < 0.0) ? s0 : isc_(m,k-ks,j-js)*im,
                               cx1f(m,i), cx1v(m,i), cx1v(m,i+1), p2, ch0, ds, s0, -1.0,
                               0.0, nullptr);
            } else if (typ == 2) {
              // diffusion intensity S + mu (-dS/dtau_r) at the inner face, the face S =
              // 1.5 S_a - 0.5 S_b (cell S is O(dtau_cell) low)
#if VET_VGD_SWEEP_SLAB
              Real fc = 0.0;
              iv = ScInnerFace(st4, fC, i, false, 0.0, cx1f(m,i), cx1v(m,i),
                               cx1v(m,i+1), p2, ch0, ds, s0, fabs(mr), bmv(),
                               &fc, &cnt_(3));
              gq[0] = dir_(d,3)*nx*fc;
#else
              iv = ScInnerFace(st4, fC, i, false, 0.0, cx1f(m,i), cx1v(m,i),
                               cx1v(m,i+1), p2, ch0, ds, s0, -1.0, 0.0,
                               nullptr, &cnt_(3));
#endif
            } else {
              // one intensity per (cell, direction), of the pass n_d . r_hat selects;
              // stencil cells of the other pass are dropped, weights renormalised
              const bool want_in = inw || (typ == 3);
              bool ok[4];
              bool all = true;
              // active stencil far enough from this cell's tangent: every corner's
              // branch is the cell's own (|n.r_hat' - n.r_hat| <= |dtheta| + |dphi| on
              // a uniform grid; the slab's n.r_hat is the same everywhere), so the
              // tests below would give exactly these values
              bool sure = false;
#if VET_VGD_BODY_JLX
              // ray_jiang_lean: every corner's index d (typ 3: its mirror) is on the read
              // pass by construction (the branch is the local mu)
              if (jx_.on) {
                sure = true;
                for (int q = 0; q < 4; ++q) {ok[q] = true;}
              } else
#endif
              if (!sth_ && !pol_ && k0 >= wb && k1 < wb + nx3b && j0 >= wb &&
                  j1 < wb + nx2b) {
                const Real mo = mr_.a(m,k - wb,j - wb,d);
                const int djm = (j1 - j > j - j0) ? (j1 - j) : (j - j0);
                const int dkm = (k1 - k > k - k0) ? (k1 - k) : (k - k0);
                const Real bd = VET_VGD_SWEEP_SLAB ? 0.0 : (fabs(djm*lg_.Dx2(mbsize, m)) +
                                              fabs(dkm*lg_.Dx3(mbsize, m)))*(1.0 + 1.0e-9)
                                             + 1.0e-12;
                sure = fabs(mo) > bd;
                if (sure) {
                  all = (want_in == ScInward(mo));
                  for (int q = 0; q < 4; ++q) {ok[q] = all;}
                }
              }
              for (int q = 0; !sure && q < 4; ++q) {
                const int kk = (q < 2) ? k0 : k1;
                const int jj = (q % 2 == 0) ? j0 : j1;
                const int mq = mrq(kk,jj);   // (0: inward)
                ok[q] = want_in ? (mq == 0) : (mq != 0);
                all = all && ok[q];
              }
              auto lin = [&](const int c) {
                return ScLerp(ScLerp(fC(c,k0,j0,iu), fC(c,k0,j1,iu), uj),
                              ScLerp(fC(c,k1,j0,iu), fC(c,k1,j1,iu), uj), uk);
              };
              const Real chu = exp(lin(0));
              const Real su = exp(lin(1));
#if !VET_VGD_SWEEP_SLAB
              // ray_foot = overlap: the table's foot; the corners only for the jump's
              // slope (thicker, hotter upwind cell) and the corner rule at an edge
#if VET_VGD_BODY_JLX
              const bool ovf = ovt_ && !jx_.on && (inw || l > lcb);   // (lean: no table)
#else
              const bool ovf = ovt_ && (inw || l > lcb);
#endif
              const bool crn = !ovf || vim == 2 ||
                               (spe >= 3 && chu*(ds - dso) > ch0*dso && su > s0) ||
                               ScEdgeShare(st4, fC, iu) > 0.0;
#endif
#if VET_VGD_SWEEP_SLAB
              // the slab's foot: the conservative PLM remap of the upwind plane on every
              // corner (sc_foot.hpp; its low-face flux is in ScSlabFaceSum, same reads)
              Real dvp = 0.0;
              // (the slab's n.r_hat is one sign everywhere: all holds on its typ 1 rays,
              // the rays ScSlabFaceSum sums; ScPlmIn is its window test too)
              if (all && !clp && typ == 1 &&
                  ScPlmIn(j0, k0, jlo_, jhi_, klo_, khi_, nx3b > 1) &&
                  ScFootPlain([&](const int dk, const int dj) {
                    const int w = wl_(m,k0 + dk,j0 + dj);
                    return w == 0 || w >= 8;
                  }, nx3b > 1)) {
                Real flp[2];
                dvp = ScPlmFoot([&](const int dk, const int dj) {
                  return fIu(k0 + dk, j0 + dj);
                }, uj, uk, nx3b > 1, flp);
              }
              auto &fI4 = fIu;
#elif VET_VGD_SHELL_PREFETCH == 0
              // (VET_VGD_SHELL_PREFETCH = 0 keeps the in-place reads)
              auto fI4 = fIu;
#else
              // the corners' upwind intensities, read once before the solve (the corners
              // ScUpwindI reads; ScSegFinish reads a subset of them): active cells
              // straight from the slab, band cells through one copy of the band read
              Real iq0 = 0.0, iq1 = 0.0, iq2 = 0.0, iq3 = 0.0;
              int qb = 0;   // (band corners still to read)
              auto pre = [&](const int q, Real &v) {
                const int kk = st4.K(q), jj = st4.J(q);
#if !VET_VGD_SWEEP_SLAB
                if (!crn) {return;}
#endif
                if (!(all || (ok[q] && st4.W(q) > 0.0))) {return;}
#if VET_VGD_BODY_JLX
                const bool jo = !jx_.on;   // (ray_jiang_lean: every corner mixed, fJ)
#else
                constexpr bool jo = true;
#endif
                if (jo && kk >= wb && kk < wb + nx3b && jj >= wb && jj < wb + nx2b) {
                  v = vix.d(ub + d + static_cast<int64_t>(vix.n)*(kk + uc3*jj));
                } else {
                  qb |= 1 << q;
                }
              };
              pre(0, iq0);
              pre(1, iq1);
              pre(2, iq2);
              pre(3, iq3);
#pragma unroll 1
              for (int q = 0; q < 4; ++q) {
                if (!((qb >> q) & 1)) {continue;}
#if VET_VGD_BODY_JLX
                const Real v = jx_.on ? fJ(st4.K(q), st4.J(q))
                                      : rd(st4.K(q), st4.J(q), iu);
#else
                const Real v = rd(st4.K(q), st4.J(q), iu);
#endif
                if (q == 0) {iq0 = v;} else if (q == 1) {iq1 = v;}
                else if (q == 2) {iq2 = v;} else {iq3 = v;}
              }
              // (a 2-D slab's k1 = k0: its corners 2, 3 are 0, 1)
              auto fI4 = [&](const int kk, const int jj) -> Real {
                return (kk == k0) ? ((jj == j0) ? iq0 : iq1) : ((jj == j0) ? iq2 : iq3);
              };
#endif
              // none (-1): start from the upwind source
              Real ivu = ScUpwindI(st4, fI4, ok, all);
              const Real ivg = ivu;
#if VET_VGD_SWEEP_SLAB
              // the corners moved to the foot's mean, as sp and cs: shifted up,
              // scaled down (>= 0, the same mean).  ivg and the slope S_u - I_u of an
              // opaque corner (VetSegFace: times its depth) keep the corners' own I: the
              // remap is no slope of I, there it would dim the emitting face
              Real rsp = 1.0;
              if (dvp < 0.0) {
                rsp = (ivu > 0.0) ? ScPos(ivu + dvp)/ivu : 0.0;
                ivu *= rsp;
              } else {
                ivu += dvp;
              }
              auto fIs = [&](const int kk, const int jj) -> Real {
                return (dvp < 0.0) ? fI4(kk, jj)*rsp : fI4(kk, jj) + dvp;
              };
#else
              // the corners moved to the foot's mean: shifted up, scaled down (>= 0 and
              // the same mean; a shift cut at zero would add light); no corner on the
              // ray's branch: the foot's mean at all four
              Real dvo = 0.0, rso = 1.0;
              const bool noc = ovf && ivu < 0.0;
              auto mvo = [&](const Real v) {
                return (dvo < 0.0) ? v*rso : ((noc ? 0.0 : v) + dvo);
              };
              if (ovf) {
                const int cq0 = ((m*nx3b + k - ks)*nx2b + j - js)*n + d;
                const Real xn = (fsw_ && !inw) ?
                                ovk_.FootSurf(cq0, m, i, ch0, s0, cx1v(m,i-1), ds) :
                                ovk_.Foot(cq0, m, i);
                dvo = xn - ScPos(ivu);
                if (dvo < 0.0) {rso = xn/ivu;}
                for (int q = 0; q < 4; ++q) {ok[q] = ok[q] || noc;}
                ivu = xn;
              }
#endif
              const Real rfi = cx1f(m,i);
              // closing segment; jump plateau test: the shell one further upwind
              const int iu2 = 2*iu - i;
              const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
              const int id2 = 2*i - iu;
              const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
              const Real d0 = (spe == 4 && ch0*dso > chu*(ds - dso) && s0 > su) ?
                              ScOwnD0(csx, cx1f, x1f_(m), typ, m, k, j, i, id2, is, ie,
                                      s0) : 0.0;
#if VET_VGD_SWEEP_SLAB
              Real fc = 0.0;
              iv = ScSegFinish(st4, fIs, fI4, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0,
                               s0, ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                               idd, &fc, clp ? 0 : (wk_ | bl8_), d0);
              // x1: the intensity where the segment crosses the face
              gq[1] = dir_(d,3)*nx*ScPos(fc);
#else
#if VET_VGD_SHELL_PREFETCH == 2
              auto &fIg = fIu;   // (only the upwind intensity reads the prefetch)
#else
              auto &fIg = fI4;
#endif
              auto fIs = [&](const int kk, const int jj) {return mvo(fIg(kk, jj));};
              Real fcx = -1.0e301;
              iv = ScSegFinish(st4, fIs, fIg, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0,
                               s0, ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                               idd, blx_ ? &fcx : nullptr, clp ? 0 : wk_, d0);
              // (ray_book_lite: an upwind-shell ray, its crossing of the shell's face
              // with the light the walk carries there; rd: the own column's upwind
              // centre, the value the r face sums read)
              if (VET_VGD_BODY_JLX && blx_ && typ == 1 && !clp && fcx > -1.0e300) {
                bxf = ScPos(fcx);
                bxv = iv;
                bxu = rd(k, j, iu);
#if VET_VGD_BODY_JLX
                // the face's light in its own frame: the angular mix of the foot -> face
                // share of the chord only (fJ mixes for foot -> reader): the face ->
                // reader share of the mix, carried to the face, taken off.  Uniform light:
                // no mix, nothing taken off
                if (jx_.on) {
                  // (the foot's mean as the reader's, ScUpwindI: mixed ivg, unmixed alike)
                  const Real mI = ScUpwindI(st4, [&](const int kk, const int jj) -> Real {
                    if (kk >= wb && kk < wb + nx3b && jj >= wb && jj < wb + nx2b) {
                      return vix.d(ub + d + static_cast<int64_t>(vix.n)*(kk + uc3*jj));
                    }
                    return rd(kk, jj, iu);
                  }, ok, all);
                  bxf -= (dso/fmax(ds, 1.0e-300))*exp(-chu*(ds - dso))*(ivg - mI);
                }
#endif
              }
#endif
            }
          }
          // (the time-dependent step, implicit upwind on the characteristic over the
          // segment's memory l = (1 - e^{-chi_0 ds})/chi_0, q = 1/(c dt):
          // I = (I_sc + q l g)/(1 + q l), g = I^n_d (S where the last accepted build did
          // not sweep the point). Its fixed point is the steady I_sc; thick:
          // (chi S + q g)/(chi + q); only this point's I^n read; q < 0: a build between
          // accepted steps, I = I^n itself)
#if VET_VGD_BODY_JLX
          if (nst_) {
            dst_o = dst;
            ch0_o = ch0;
            s0_o = s0;
            return iv;
          }
#endif
          iv = tdk_.Step(iv, ch0, dst, s0, m, d, k, j, i);
#if !VET_VGD_SWEEP_SLAB
          // (ray_book_lite: the face's light under the time-dependent step as the
          // reader's, its ratio stored / steady: the steady crossing at a steady state,
          // the memory I^n where the build keeps it (q < 0))
          if (bxf >= 0.0) {bxd = ((bxv > 0.0) ? bxf*(iv/bxv) : 0.0) - bxu;}
#endif
#if VET_VGD_SWEEP_SLAB
          // exit through an x1 boundary face (not periodic): the half cell at chi_0, S_0
          // (and from a fine side above a 1:2 x1 interface, ScX1Layer)
          if ((!x1pr_ && (inw ? (l == lcb) : ((x1f_(m) & 2) && l == n1 - 1))) ||
              (inw && (fi_(m) & 1) && l == 0)) {
            const Real ex = exp(-ch0*fabs(cx1f(m,inw ? i : (i + 1)) - r)/fabs(mr));
            gq[2] = dir_(d,3)*nx*(iv*ex + (1.0 - ex)*s0);
          }
#endif
          return iv;
        };
#if VET_VGD_BODY_JLX
        // ray_jiang_lean: a ring's value is its mu cell's mean.  In the first outward
        // shell over the inner face the face's limb (mu_c = sqrt(1 - r_f^2/r^2)) cuts one
        // ring's cell: the lit part (mu > mu_c, from the face) and the turned part, each
        // by its share of |mu| dmu (r^2 F kept) and each read along its own line at the
        // part's |mu|-weighted centre mu (ScJlxConeSplit, ray_local's 33fd97e95), not the
        // node's side alone (a staircase in J of up to a ring's weight)
        // (lcb = vgd_lcv: the column's first swept shell, on the cut level or level 0;
        // -1 on the levels above: one MeshBlock along x1 or several split alike; the
        // split, the parts and their blend are rays/sc_jlx_kern.hpp's, the cubed
        // sphere's too)
        const ScJlxConeParts cs2 = ScJlxCone(jx_, d, inw, l, lcb, cx1f(m,i)/cx1v(m,i));
        ScJlxBlend bl;
        const int np2 = cs2.on ? 2 : 1;
        nst_ = cs2.on;
#pragma unroll 1
        for (int t2 = 0; t2 < np2; ++t2) {
          if (cs2.on) {   // (this part's mu on the node's azimuth, in the cell's frame)
            Real mt2, mp2;
            ScJlxPart(cs2, t2, dir_(d,1), dir_(d,2), mr, mt2, mp2);
            ScLocCart(mr, mt2, mp2, st, ct, sp, cp, nx, ny, nz);
          }
          const Real vt = solve(cs_, vi_);
          if (dfd) {return true;}
          bl.Add(cs2, t2, vt, dst_o);
        }
        Real v = bl.v;
        if (cs2.on) {v = tdk_.Step(v, ch0_o, bl.dsb, s0_o, m, d, k, j, i);}
        if (cs2.on) {bxd = 0.0;}   // (the limb ring's parts: no one crossing)
#else
        const Real v = solve(cs_, vi_);
        if (dfd) {return true;}
#endif
        vi_(m,d,k,j,i) = v;
#if !VET_VGD_SWEEP_SLAB
        if (blx_) {bxr_((l & 1)*nmbt_ + m,d,k-ks,j-js) = bxd;}
#endif
#if VET_VGD_SWEEP_SLAB
        for (int q = 0; q < 3; ++q) {
          rgs_((l & 1)*nmbt_ + m,q*n + d,k-ks,j-js) = gq[q];
        }
#endif
        return false;
      };
#undef VET_VGD_BODY_JLX
