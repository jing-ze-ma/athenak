//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_shell.inc
//! \brief cs shell kernel body of RadiationVet::ScCsSweep, included as shell_
//! (current set) and shellx_ (next set of a fused cross-fade); needs
//! VET_VGDCS_SHELL_NAME.  FS (ScCsSweepT): the ray's r-face intensity and exit into
//! rgs_ (rays/sc_sph_facesum.cpp).
      auto VET_VGDCS_SHELL_NAME = KOKKOS_LAMBDA(const int m, const int k, const int j,
                                               const int d, const bool cnt) {
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
        const Real mr = mr_(m,k,j,d);
        if (inw == (mr >= 0.0)) {return;}
        const Real rx = cr_(m,k,j,0), ry = cr_(m,k,j,1), rz = cr_(m,k,j,2);
        const Real r = cx1v(m,i);
        const Real zr = r*fabs(mr);
        const Real p2 = fmax(r*r - zr*zr, 0.0);
        // geometry (branch, upwind shell, chord, stencil) of the cell and direction, then
        // its value. br: 0 top-shell inflow, 1 radial ray at the outward turn, 2 upwind
        const int lcb = lcv_(m);   // (the block's first swept shell, ScCutSet)
        const CscK &csc_ = *pcs_;
        if (csc_.on) {   // <rad_vet>/csc (CscCell): the donors' P from the band
          const int p0 = bl_(m,0), j0 = bl_(m,1), k0 = bl_(m,2);
          bool dfd = false;
          vi_(m,d,k,j,i) = CscCell(csc_, nx, ny, nz, m, k, j, i, d, j0 + j - js,
                                   p0*nc + k0 + k - ks, k - ks, j - js, i - is,
                                   l == 0 && (csc_.x1f(m) & 1),
                                   inw && l == n1 - 1 && (xf_(m) & 2), dir_(d,3),
                                   cs_(m,0,k,j,i), cx1v, cx1f,
                                   [&](const int iu, const int J, const int K) -> Real {
            int jg, kg;
            ScCsUnfold(cm_, p0, p0, K/nc, J, K % nc, jg, kg);
            const int kk = kg - k0 + wb, jj = jg - j0 + wb;
            return vi_(ow_(m,kk,jj,0),d,ow_(m,kk,jj,1),ow_(m,kk,jj,2),iu);
          }, dfd);
          return;
        }
        const int br = (inw && l == n1 - 1 && (xf_(m) & 2)) ? 0
                       : ((!inw && zr < 1.0e-12*r) ? 1 : 2);
        int typ = 1;
        int iu = i + 1;
        Real ds = 0.0, dso = 0.0;
        ScCsSt st;
        if (br == 0) {
          const Real rtop = cx1f(m,ie+1);
          ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
        } else if (br == 2) {
          // upwind shell, chord and own-cell part
          ScRayChord(inw, l, lcb, m, i, zr, p2, cx1v, cx1f, spl, typ, iu, ds, dso);
          // upwind point (Cartesian), its direction and the cs stencil
          Real xu[3] = {r*rx - ds*nx, r*ry - ds*ny, r*rz - ds*nz};
          const Real ru = sqrt(xu[0]*xu[0] + xu[1]*xu[1] + xu[2]*xu[2]);
          xu[0] /= ru;
          xu[1] /= ru;
          xu[2] /= ru;
          const int lf = bl_(m,3), ncm = nc >> lf;   // (the row's N, a layered mesh)
          const bool sok = ScCsStencil(xu, bl_(m,0), bl_(m,1), bl_(m,2), wb, c2b, c3b,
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
        if (br == 2 && typ != 2) {
          const bool want_in = inw || (typ == 3);
          for (int e = 0; e < st.n; ++e) {
            const Real mq = mr_(m,st.k[e],st.j[e],d);
            ok[e] = want_in ? (mq < 0.0) : (mq >= 0.0);
            all = all && ok[e];
          }
        }
        const DvceArray5D<Real> &cv = cs_;   // ln chi, ln S
        const ScIView &va = vi_;            // the intensities
        const Real ch0 = exp(cv(m,0,k,j,i));
        const Real s0 = exp(cv(m,1,k,j,i));
        Real iv;
        Real xv = 0.0;   // (FS: the intensity through the ray's r face)
        // stencil and field reads of the shared upwind core
        const ScCsA acc{st};
        auto fC = [&](const int c, const int kk, const int jj, const int ii) -> Real {
          return cv(m,c,kk,jj,ii);
        };
        if (br == 0) {
          iv = ScTopInflow(ch0, ds, s0, exp(cv(m,1,k,j,i-1)), tbh, itop);
          xv = itop;
        } else if (br == 1) {
          iv = s0;
          if (FS) {xv = (l > lcb) ? va(m,d,k,j,i-1) : (emi ? iemit : s0);}
        } else {
          if (typ == 2) {
            iv = ScInnerFace(acc, fC, i, emi, iemit, bfc, cx1f(m,i), cx1v(m,i),
                             cx1v(m,i+1), p2, ch0, ds, s0, -1.0, 0.0,
                             FS ? &xv : nullptr);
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
            const Real ivu = ScUpwindI(acc, rdi, ok, all);
            auto lin = [&](const int c, const int ii) {
              Real s = 0.0;
              for (int e = 0; e < st.n; ++e) {s += st.w[e]*cv(m,c,st.k[e],st.j[e],ii);}
              return s;
            };
            const Real chu = exp(lin(0, iu));
            const Real su = exp(lin(1, iu));
            const Real rfi = cx1f(m,i);
            bool edge = false;
            if (vim == 3) {
              Real lmn = 1.0e300, lmx = -1.0e300;
              for (int e = 0; e < st.n; ++e) {
                if (!(st.w[e] > 0.0)) {continue;}
                const Real lc = cv(m,0,st.k[e],st.j[e],iu);
                lmn = fmin(lmn, lc);
                lmx = fmax(lmx, lc);
              }
              edge = (lmx - lmn) > lcr;
            }
            auto edgef = [&]() {return edge;};
            // closing segment; jump plateau test: the shell one further upwind (in block)
            const int iu2 = 2*iu - i;
            const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
            const int id2 = 2*i - iu;
            const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
            iv = ScSegFinish(acc, rdi, fC, edgef, ok, iu, k, j, i, ivu, chu, su, ch0, s0,
                             ds, dso, spl, spe, typ, l, lcb, p2, rfi, zr, vim, iuu,
                             idd, FS ? &xv : nullptr);
            // a turned ray crosses no r face of its own: the cell below
            if (FS && typ == 3) {
              xv = (l > lcb) ? va(m,d,k,j,i-1) : (emi ? iemit : s0);
            }
          }
        }
        iv = tdk_.Step(iv, ch0, ds, s0, m, d, k, j, i);   // (hrflux_rays_td, ScTdK)
        if (FS) {
          // its r face's intensity; leaving through the inner (not past its tangent,
          // else -1) or top face: the chord from the centre at chi_0, S_0
          const int b = (l & 1)*nmbt_ + m;
          rgs_(b,SPFS_XV*n + d,k-ks,j-js) = fmax(xv, 0.0);
          // (and on the finer side of a 1:2 x1 interface, ScSpFaceX1)
          if (inw ? (l == lcb || ((fi_(m) & 1) && l == 0))
                  : (((xf_(m) | fi_(m)) & 2) && l == n1 - 1)) {
            const Real rb = cx1f(m,inw ? i : (i + 1));
            Real xe = -1.0;
            if (!inw || p2 < rb*rb) {
              const Real t = inw ? (zr - sqrt(rb*rb - p2))
                                 : (sqrt(fmax(rb*rb - p2, 0.0)) - zr);
              const Real ex = exp(-ch0*fmax(t, 0.0));
              xe = iv*ex + (1.0 - ex)*s0;
            }
            rgs_(b,SPFS_XE*n + d,k-ks,j-js) = xe;
          }
        }
        va(m,d,k,j,i) = iv;
      };
