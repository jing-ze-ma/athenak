//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_shell.inc
//! \brief cs shell kernel body of RadiationVet::ScCsSweep, included as shell_; needs
//! VET_VGDCS_SHELL_NAME.
      auto VET_VGDCS_SHELL_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                               const int d, const bool cnt) {
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
        const Real mr = mr_(m,k,j,d);
        if (inw != ScInward(mr)) {return;}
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
        if (top) {
          const Real rtop = cx1f(m,ie+1);
          ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
        } else {
          // upwind shell, chord and own-cell part
          ScRayChord(inw, l, lcb, m, i, zr, p2, cx1v, cx1f, spl, typ, iu, ds, dso);
          // upwind point (Cartesian), its direction and the cs stencil
          Real xu[3] = {r*rx - ds*nx, r*ry - ds*ny, r*rz - ds*nz};
          const Real ru = sqrt(xu[0]*xu[0] + xu[1]*xu[1] + xu[2]*xu[2]);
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
        if (!top && typ != 2) {
          const bool want_in = inw || (typ == 3);
          for (int e = 0; e < st.n; ++e) {
            ok[e] = (want_in == ScInward(mr_(m,st.k[e],st.j[e],d)));
            all = all && ok[e];
          }
        }
        const DvceArray5D<Real> &cv = cs_;   // ln chi, ln S
        const ScIView &va = vi_;            // the intensities
        const Real gc = ScGam(bv_, dop_, m, k + bko, j + bjo, i, nx, ny, nz);
        const Real gs = 1.0/SQR(SQR(gc));   // (own Gamma, Gamma^-4; the others: ScLab)
        const Real ch0 = exp(cv(m,0,k,j,i))*gc;
        const Real s0 = exp(cv(m,1,k,j,i))*gs;
        Real iv;
        // stencil and field reads of the shared upwind core
        const ScCsA acc{st};
        ScLabMemo lab;   // (each stencil cell's ln Gamma once)
        auto fC = [&](const int c, const int kk, const int jj, const int ii) -> Real {
          return lab(cv, dop_, c, m, kk, jj, ii, nx, ny, nz);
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
            auto rdi = [&](const int kk, const int jj) -> Real {
              if (ccl && cnt) {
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
            const bool ovf = inw || l > lcb;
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
            const Real d0 = (spe == 4 && ch0*dso > chu*(ds - dso) && s0 > su) ?
                            ScOwnD0(cv, cx1f, xf_(m), typ, m, k, j, i, id2, is, ie, s0)
                            : 0.0;
            iv = ScSegFinish(acc, rdo, rdi, fC, ok, iu, k, j, i, ivu, ivg, chu, su, ch0,
                             s0, ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                             idd, nullptr, sok ? wk_ : 0, d0);
          }
        }
        iv = tdk_.Step(iv, ch0, ds, s0, m, d, k, j, i);   // (the TD rays, ScTdK)
        va(m,d,k,j,i) = iv;
      };
