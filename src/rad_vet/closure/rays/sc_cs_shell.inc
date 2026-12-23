//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_shell.inc
//! \brief cs shell kernel body of RadiationVet::ScCsSweep, included as shell_; needs
//! VET_VGDCS_SHELL_NAME and VET_VGDCS_JLX (ray_jiang_lean's instantiations: 1 without,
//! 2 with the limb / turn tables (jx_.lk, sp's ScOvSolve<5 | 6> split); 0 today's kernel,
//! which holds none of lean's code).
#if VET_VGDCS_JLX
      // (the lean kernels: the shell i, l as arguments, so its closure is the pass's
      // and goes to device memory once (ScClosureToDevice); nvcc leaves this body out of
      // line, and through a kernel argument's address the whole functor went to the stack)
      auto VET_VGDCS_SHELL_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                               const int d, const bool cnt, const int i,
                                               const int l, const int wke_) {
#else
      auto VET_VGDCS_SHELL_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                               const int d, const bool cnt) {
#endif
#if VET_VGDCS_JLX
        // (ray_jiang_lean: dir_ local in the cell's panel frame; its Cartesian n, the
        // branch its own mu)
        if (inw != ScInward(dir_(d,0))) {return;}
        const int lp0 = lp_(m,k,j);
        Real ef[3][3];
        ScLocCsCell(cr_, lp_, m, k, j, ef);
        // ray_jiang_lean_limb: the first-shell split, its parts and their blend (the
        // time-dependent step once) are rays/sc_jlx_kern.hpp's, as sp's general kernel;
        // only the parts' frame is the cubed sphere's (lcv_: the column's first swept
        // shell; the plain lean instance has no split at all)
#if VET_VGDCS_JLX == 2
        const ScJlxConeParts cs2 = ScJlxCone<true>(jx_, d, inw, l, lcv_(m), cx1f(m,i)/cx1v(m,i));
#else
        const ScJlxConeParts cs2{false, 1.0, 0.0, 0.0};
#endif
        ScJlxBlend bl;
        Real ch0b = 0.0, s0b = 0.0;
        Real bxd = 0.0, bxf = -1.0, bxv = 0.0, bxu = 0.0;   // (ray_book_lite, as sp's)
        const int np2 = cs2.on ? 2 : 1;
#pragma unroll 1
        for (int t2 = 0; t2 < np2; ++t2) {
        Real mr = dir_(d,0), mt2 = dir_(d,1), mp2 = dir_(d,2);
        if (cs2.on) {ScJlxPart(cs2, t2, dir_(d,1), dir_(d,2), mr, mt2, mp2);}
        Real nv[3];
        ScLocToCart(mr, mt2, mp2, ef, nv);
        const Real nx = nv[0], ny = nv[1], nz = nv[2];
#else
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
        const Real mr = mr_(m,k,j,d);
        if (inw != ScInward(mr)) {return;}
#endif
        const Real rx = cr_(m,k,j,0), ry = cr_(m,k,j,1), rz = cr_(m,k,j,2);
        const Real r = cx1v(m,i);
        const Real zr = r*fabs(mr);
        const Real p2 = fmax(r*r - zr*zr, 0.0);
        // geometry (branch, upwind shell, chord, stencil) of the cell and direction, then
        // its value. top: the top shell's inflow
        const int lcb = lcv_(m);   // (the block's first swept shell, ScCutSet)
        const bool top = (inw && l == n1 - 1 && (xf_(m) & 2));
        int typ = 1;
        int iu = i + 1;
        Real ds = 0.0, dso = 0.0;
        ScCsSt st;
        bool sok = true;   // (the stencil is the foot's, all its cells in the band)
#if VET_VGDCS_JLX
        Real jmuf = 0.0;   // (the line's mu at the foot)
#endif
        if (top) {
          const Real rtop = cx1f(m,ie+1);
          ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
        } else {
          // upwind shell, chord and own-cell part
          ScRayChord(inw, l, lcb, m, i, zr, p2, cx1v, cx1f, spl, typ, iu, ds, dso);
          // upwind point (Cartesian), its direction and the cs stencil
          Real xu[3] = {r*rx - ds*nx, r*ry - ds*ny, r*rz - ds*nz};
          const Real ru = sqrt(xu[0]*xu[0] + xu[1]*xu[1] + xu[2]*xu[2]);
#if VET_VGDCS_JLX
          jmuf = (nx*xu[0] + ny*xu[1] + nz*xu[2])/ru;
#endif
          xu[0] /= ru;
          xu[1] /= ru;
          xu[2] /= ru;
          const int lf = bl_(m,3), ncm = nc >> lf;   // (the row's N, a layered mesh)
          sok = ScCsStencil(xu, bl_(m,0), bl_(m,1), bl_(m,2), wb, c2b, c3b,
                            ncm, 0.5*M_PI/ncm, cm_, nb_, st, lf);
          if (!sok && cnt) {Kokkos::atomic_add(&cnt_(0), 1.0);}
          if (st.n == 0) {   // nothing in the band (counted): own column
            st.n = 1;
            st.k[0] = k;
            st.j[0] = j;
            st.w[0] = 1.0;
          }
        }
        bool ok[4];
        bool all = true;
#if VET_VGDCS_JLX
        // ray_jiang_lean: Jiang's explicit angular mix at the foot (ScJlx::Mix, At) with
        // sp's factors (ir = Lr/ds of the chord) and the panel frame's coefficient in
        // place of cot theta; every corner's index d (typ 3: its mirror) is on the read
        // pass by construction
        const bool jtr = (typ == 3);
        Real jCc = 0.0, jsc = 1.0, jir = 0.0, jcot = 0.0;
        if (!top && typ != 2) {
          const Real rh0[3] = {rx, ry, rz};
          jcot = ScJlxCoefCs(lp0, rh0);
          jir = ScJlx::ChordLr(r, mr, cx1v(m,iu), jmuf)/fmax(ds, 1.0e-300);
          jx_.Mix(d, jir, jcot, ds, jtr, jCc, jsc, (typ == 1) ? i : -1, m);
        }
        for (int e = 0; e < 4; ++e) {ok[e] = true;}
        if (false) {
#else
        if (!top && typ != 2) {
#endif
          const bool want_in = inw || (typ == 3);
          for (int e = 0; e < st.n; ++e) {
            ok[e] = (want_in == ScInward(mr_(m,st.k[e],st.j[e],d)));
            all = all && ok[e];
          }
        }
        const DvceArray5D<Real> &cv = cs_;   // ln chi, ln S (shells beyond i, iu only)
        const ScIView &va = vi_;            // the intensities
        // (the shells' data by cell, ScPlanes, as sp's vet_foot_shell reads them)
        const int ao = (i % npl_)*npo_ + (m*nx3_ + k - wb)*nx2_ + j - wb;
        const Real gc = dop_ ? (1.0 - (nx*po_(ao,2) + ny*po_(ao,3) + nz*po_(ao,4)))/
                               po_(ao,5) : 1.0;
        const Real gs = 1.0/SQR(SQR(gc));   // (own Gamma, Gamma^-4; the others: lnG)
        const Real ch0 = po_(ao,0)*gc;
        const Real s0 = po_(ao,1)*gs;
        Real iv;
        // stencil and field reads of the shared upwind core
        const ScCsA acc{st};
        // (a moving gas: each stencil cell's ln Gamma once, in scalars)
        auto lnG = [&](const int q) {
          return ScLnGamL(nx, ny, nz, pp_(q,2), pp_(q,3), pp_(q,4), pp_(q,5));
        };
        const bool lgs = dop_ && !top && typ != 2;
        Real lg0 = 0.0, lg1 = 0.0, lg2 = 0.0, lg3 = 0.0;
        if (lgs) {
          const int qb = (iu % npl_)*npp_ + m*c3b*c2b;
          lg0 = lnG(qb + st.k[0]*c2b + st.j[0]);
          if (st.n > 1) {lg1 = lnG(qb + st.k[1]*c2b + st.j[1]);}
          if (st.n > 2) {lg2 = lnG(qb + st.k[2]*c2b + st.j[2]);}
          if (st.n > 3) {lg3 = lnG(qb + st.k[3]*c2b + st.j[3]);}
        }
        auto fC = [&](const int c, const int kk, const int jj, const int ii) -> Real {
          if (ii != i && (ii != iu || top || typ == 2)) {
            return ScLab(cv, dop_, c, m, kk, jj, ii, nx, ny, nz);
          }
          const int q = (ii % npl_)*npp_ + (m*c3b + kk)*c2b + jj;
          if (!dop_) {return pp_(q,c);}
          Real lg;
          if (lgs && ii == iu && kk == st.k[0] && jj == st.j[0]) {
            lg = lg0;
          } else if (lgs && ii == iu && st.n > 1 && kk == st.k[1] && jj == st.j[1]) {
            lg = lg1;
          } else if (lgs && ii == iu && st.n > 2 && kk == st.k[2] && jj == st.j[2]) {
            lg = lg2;
          } else if (lgs && ii == iu && st.n > 3 && kk == st.k[3] && jj == st.j[3]) {
            lg = lg3;
          } else {
            lg = lnG(q);
          }
          return pp_(q,c) + ((c == 0) ? lg : -4.0*lg);
        };
        if (top) {
          // (a reflecting top: the mirrored inflow ScTopMirror put above the top shell)
          const bool rfl = (xf_(m) & 4);
          iv = ScTopInflow(ch0, ds, s0, exp(fC(1,k,j,i-1)), tbh || rfl,
                           rfl ? va(m,d,k,j,ie+1) : itop);
        } else {
          if (typ == 2) {
            // (a reflecting inner face: the first shell's intensity of its own column in
            // the nearest inward specular direction times the flux ratio, ScInnerMirror)
            Real im = iemit;
            if (imir) {
              const Real mu = nx*rx + ny*ry + nz*rz;
              int dm = 0;
              Real best = -2.0;
              for (int dq = 0; dq < n; ++dq) {
                const Real c = dir_(dq,0)*(nx - 2.0*mu*rx) + dir_(dq,1)*(ny - 2.0*mu*ry) +
                               dir_(dq,2)*(nz - 2.0*mu*rz);
                if (ScInward(mr_(m,k,j,dq)) && c > best + 1.0e-12) {best = c; dm = dq;}
              }
              im = isc_(m,k-wb,j-wb)*va(m,dm,k,j,i);
            }
            iv = ScInnerFace(acc, fC, i, emi || imir, im, cx1f(m,i), cx1v(m,i),
                             cx1v(m,i+1), p2, ch0, ds, s0, -1.0, 0.0, nullptr, &cnt_(3));
          } else {
            // stencil-cell intensity: owner's interior if on this rank (shell iu done;
            // the other branch of shell i is masked), else the band copy
#if VET_VGDCS_JLX
            // ray_jiang_lean: a corner's mixed light (1 - Cc) I_d + sc ds Gain from that
            // cell's other indices; a corner of another panel read in the reader panel's
            // frame there (its light turned by beta about e_r: a psi shift on each ring)
            // (ray_jiang_lean_limb / _turn: the table's readers, G<true>, under either key;
            // the gain once, at the stencil's nearest corner, the light of index d still at
            // every corner: vet_foot_shell's rule)
            const int ti = (typ == 1) ? i : -1;
            // (the corner readers' views as local copies, not the functor's members by
            // reference: a reference into the kernel's functor from these nested readers put
            // the whole functor on the stack, 2.9 kB; the same values)
            const auto owl = ow_;
            const auto lpl = lp_;
            const auto crl = cr_;
            const ScIView val = vi_;
            auto ivd = [&](const int kk, const int jj) -> Real {
              const int m0 = owl(m,kk,jj,0), k0 = owl(m,kk,jj,1), j0 = owl(m,kk,jj,2);
              const int lq = lpl(m,kk,jj), dr = jtr ? jx_.Mir(d) : d;
              if (lq == lp0) {return val(m0,dr,k0,j0,iu);}
              const Real rc[3] = {crl(m,kk,jj,0), crl(m,kk,jj,1), crl(m,kk,jj,2)};
              const Real be = ScJlxTurnCs(lp0, lq, rc);
              int q0, q1;
              Real f;
              ScJlxRings::Shift(dr, ScJlxRings::Ring(dr), be, q0, q1, f);
              if (f == 0.0) {return val(m0,q0,k0,j0,iu);}
              return (1.0 - f)*val(m0,q0,k0,j0,iu) + f*val(m0,q1,k0,j0,iu);
            };
            // (lean_g, sc_jlx_kern.hpp's rule as vet_foot_shell's: one gain per reader, its
            // reads at the largest weight's cell except the own ring's (the psi gain's
            // upwind node, the own index): the stencil's means, made once; each cell read
            // in the reader panel's frame)
            auto rdx = [&](const int kk, const int jj, const int q) -> Real {
              const int m0 = owl(m,kk,jj,0), k0 = owl(m,kk,jj,1), j0 = owl(m,kk,jj,2);
              const int lq = lpl(m,kk,jj);
              if (lq == lp0) {return val(m0,q,k0,j0,iu);}
              const Real rc[3] = {crl(m,kk,jj,0), crl(m,kk,jj,1), crl(m,kk,jj,2)};
              const Real be = ScJlxTurnCs(lp0, lq, rc);
              int q0, q1;
              Real f;
              ScJlxRings::Shift(q, ScJlxRings::Ring(q), be, q0, q1, f);
              if (f == 0.0) {return val(m0,q0,k0,j0,iu);}
              return (1.0 - f)*val(m0,q0,k0,j0,iu) + f*val(m0,q1,k0,j0,iu);
            };
            auto mean = [&](const int q) -> Real {
              Real v = 0.0;
              for (int e = 0; e < st.n; ++e) {v += st.w[e]*rdx(st.k[e], st.j[e], q);}
              return v;
            };
            const int en = ScJlxNearMax(st.n, [&](const int e) {return st.w[e];});
            const int kn = st.k[en], jn = st.j[en];
            const int us6 = jtr ? -1 : jx_.rec.up(ScJlxRec::S(jcot), d);
            const Real id6 = jtr ? 0.0 : mean(d);
            const Real ip6 = (us6 >= 0) ? mean(us6) : 0.0;
            auto fq6 = [&](const int q) -> Real {
              if (!jtr && q == d) {return id6;}
              if (q == us6) {return ip6;}
              return rdx(kn, jn, q);
            };
            const Real gnv = jx_.template G<(VET_VGDCS_JLX == 2)>(d, jir, jcot, ds, jtr, jsc,
                                                                  fq6, ti, m, jCc);
            // each stencil cell's mixed light once, here (the readers below take it by its
            // position): the angular term and the seam turn inlined once, not at every
            // corner read of ScUpwindI / ScSegFinish (code size: the functor went to the
            // stack, 2.9 kB); the same values
            Real cv0 = 0.0, cv1 = 0.0, cv2 = 0.0, cv3 = 0.0;
#pragma unroll 1
            for (int e = 0; e < st.n; ++e) {
              const Real v = ScJlxMixG(jCc, ivd(st.k[e], st.j[e]), gnv);
              if (e == 0) {cv0 = v;} else if (e == 1) {cv1 = v;}
              else if (e == 2) {cv2 = v;} else {cv3 = v;}
            }
            auto rdi = [&](const int kk, const int jj) -> Real {
              if (kk == st.k[0] && jj == st.j[0]) {return cv0;}
              if (st.n > 1 && kk == st.k[1] && jj == st.j[1]) {return cv1;}
              if (st.n > 2 && kk == st.k[2] && jj == st.j[2]) {return cv2;}
              return cv3;
            };
#else
            auto rdi = [&](const int kk, const int jj) -> Real {
              // (the compact mask holds the block's own shells is .. ie: an x1 ghost shell
              // is - 1 or ie + 1, ScX1Hand / ScTopMirror's, is no entry of it)
              if (ccl && cnt && iu >= is && iu <= ie) {
                const int x = rx_(m,kk,jj);
                if (x >= 0) {
                  const int64_t t = static_cast<int64_t>(x)*per_ + d*n1 + (iu - is);
                  if (((msk_(t >> 4) >> (2*(t & 15))) & 3u) == 0) {
                    Kokkos::atomic_add(&miss_(0), 1);
                  }
                }
              }
              return va(ow_(m,kk,jj,0),d,ow_(m,kk,jj,1),ow_(m,kk,jj,2),iu);
            };
#endif
            // (the walk's band positions that hold a cell: vgd_csr 0 in the cube's
            // vertex squares, which no exchange fills; ScSegFinish keeps the segment)
            const auto crh = cr_;
            auto hcs = [&](const int kk, const int jj) -> bool {
              return crh(m,kk,jj,0)*crh(m,kk,jj,0) + crh(m,kk,jj,1)*crh(m,kk,jj,1) +
                     crh(m,kk,jj,2)*crh(m,kk,jj,2) > 0.0;
            };
            auto lin = [&](const int c, const int ii) {
              Real s = 0.0;
              for (int e = 0; e < st.n; ++e) {s += st.w[e]*fC(c,st.k[e],st.j[e],ii);}
              return s;
            };
            const Real chu = exp(lin(0, iu));
            const Real su = exp(lin(1, iu));
            // ray_foot = overlap: the table's foot; the stencil's intensities then only
            // for the jump's slope (thicker, hotter upwind cell: ivg, rdi) and the corner
            // rule at a material edge, there moved to the foot's mean (shifted up, scaled
            // down: >= 0); none on the ray's branch: the mean at all of them
#if VET_VGDCS_JLX
            constexpr bool ovf = false;   // (ray_jiang_lean: no table, the point foot)
#else
            const bool ovf = inw || l > lcb;
#endif
            const bool crn = !ovf || (spe >= 3 && chu*(ds - dso) > ch0*dso && su > s0) ||
                             ScEdgeShare(acc, fC, iu) > 0.0;
            Real ivu = crn ? ScUpwindI(acc, rdi, ok, all) : 0.0;
            const Real ivg = ivu;
            Real dvo = 0.0, rso = 1.0;
            const bool noc = ovf && ivu < 0.0;
            if (ovf) {
              const int nk = ke - ks + 1, nj = je - js + 1;
              const int cc0 = ((m*nk + k - ks)*nj + j - js)*n + d;
              const Real xn = (fsw_ && !inw) ?
                              ovk_.FootSurf(cc0, m, i, ch0, s0, cx1v(m,i-1), ds) :
                              ovk_.Foot(cc0, m, i);
              dvo = xn - ScPos(ivu);
              if (dvo < 0.0) {rso = xn/ivu;}
              for (int e = 0; e < st.n; ++e) {ok[e] = ok[e] || noc;}
              ivu = xn;
            }
            auto rdo = [&](const int kk, const int jj) -> Real {
              return (dvo < 0.0) ? rso*rdi(kk, jj) : ((noc ? 0.0 : rdi(kk, jj)) + dvo);
            };
            const Real rfi = cx1f(m,i);
            // closing segment; jump plateau test: the shell one further upwind (in block)
            const int iu2 = 2*iu - i;
            const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
            const int id2 = 2*i - iu;
            const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
            // (ray_slope: the own cell's step of S toward the next shell, ScPlanes)
            const Real d0 = (spe == 4 && typ == 1 && ch0*dso > chu*(ds - dso) && s0 > su) ?
                            s0*po_(ao,inw ? 6 : 7) : 0.0;
#if VET_VGDCS_JLX
            // (ray_jiang_lean_walk_sel: the walk only where the reader's own chi or S
            // differs from a foot corner's by more than the corner rule's ratio, as
            // vet_foot_shell's)
            int wkr = wke_;   // (sp's edge rule per shell, ScCsSweep)
            if (wks_ && wkr >= 2) {
              const Real l0 = fC(0, k, j, i), l1 = fC(1, k, j, i);
              Real dm = 0.0;
              for (int e = 0; e < st.n; ++e) {
                dm = fmax(dm, fmax(fabs(fC(0, st.k[e], st.j[e], iu) - l0),
                                   fabs(fC(1, st.k[e], st.j[e], iu) - l1)));
              }
              if (!(dm > log(kVetCornerRatio))) {wkr = wk0_;}
            }
            Real fcx = -1.0e301;
            iv = ScSegFinish(acc, rdo, rdi, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0,
                             s0, ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                             idd, blx_ ? &fcx : nullptr, sok ? wkr : 0, d0, hcs);
            // (ray_book_lite: the own column's upwind centre, the value the r face sums
            // read, sp's sc_sph_sweep_body.inc)
            if (blx_ && typ == 1 && fcx > -1.0e300) {
              bxf = ScPos(fcx);
              bxv = iv;
              bxu = ivd(k, j);
              // the face's light in its own frame: the angular mix of the foot -> face
              // share of the chord only (rdi mixes for foot -> reader), as sp's
              // (the foot's mean as the reader's, ScUpwindI: mixed ivg, unmixed alike)
              const Real mI = ScUpwindI(acc, ivd, ok, all);
              bxf -= (dso/fmax(ds, 1.0e-300))*exp(-chu*(ds - dso))*(ivg - mI);
            }
#else
            iv = ScSegFinish(acc, rdo, rdi, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0,
                             s0, ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                             idd, nullptr, wkb_ && sok, d0, hcs);
#endif
          }
        }
#if VET_VGDCS_JLX
        if (!cs2.on) {iv = tdk_.Step(iv, ch0, ds, s0, m, d, k, j, i);}   // (ScTdK)
        if (bxf >= 0.0) {bxd = ((bxv > 0.0) ? bxf*(iv/bxv) : 0.0) - bxu;}
        bl.Add(cs2, t2, iv, ds);
        ch0b = ch0;
        s0b = s0;
        }
        Real vsum = bl.v;
        if (cs2.on) {vsum = tdk_.Step(vsum, ch0b, bl.dsb, s0b, m, d, k, j, i);}
        vi_(m,d,k,j,i) = vsum;
        if (blx_) {bxr_((l & 1)*nmbt_ + m,d,k-ks,j-js) = cs2.on ? 0.0 : bxd;}
#else
        iv = tdk_.Step(iv, ch0, ds, s0, m, d, k, j, i);   // (the TD rays, ScTdK)
        va(m,d,k,j,i) = iv;
#endif
      };
