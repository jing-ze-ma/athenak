//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_loc_drv.inc
//! \brief ray_book_local's passes (included by sc_loc_sweep.cpp, after sc_book_loc.inc)

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLocPasses
//! \brief one sweep of ray_local with the books: inward pass top-down, outward bottom-up.
//! Per shell: its gas and empty books (Load), its readers (Read: light and books of the
//! lines from their feet), the shell the readers came from closed (its books are whole:
//! its own readers, these, its own giving), the shell's light given to the next one
//! (Give), its band exchanged.  unit: the volume factors' pass (no gas, unit light, J
//! only, into vgd_bkt5; no light written, no exchange)

void RadiationVet::ScBkLocPasses(const bool unit) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, ie = indcs.ie, lcut = vgd_scut;
  const int nmb = pmy_pack->nmb_thispack;
  // several MeshBlocks along x1 (as ScSweepLoc): the levels in the pass's order, each from
  // its own cut, a level's first shell from the x1 ghost shell (its light by ScX1Hand,
  // its gas in the ghost plane); the readers' books in that shell go to its owner
  // (ScBkX1Fold), whose last shell is closed after them, one step later
  const int nlv = vgd_nb1;
  if (nlv > 1 && (static_cast<int>(vgd_loc_lvo.size()) != nlv + 1 ||
                  vgd_loc_lvm.extent_int(0) != nmb)) {
    vgd_loc_lvo.assign(nlv + 1, 0);
    std::vector<int> ml;
    for (int lv = 0; lv < nlv; ++lv) {
      vgd_loc_lvo[lv] = static_cast<int>(ml.size());
      for (int m = 0; m < nmb; ++m) {
        if (vgd_x1lv[m] == lv) {ml.push_back(m);}
      }
    }
    vgd_loc_lvo[nlv] = static_cast<int>(ml.size());
    vgd_loc_lvm = DvceArray1D<int>("vet_loc_lvm", std::max(nmb, 1));
    auto mh = Kokkos::create_mirror_view(vgd_loc_lvm);
    for (int q = 0; q < static_cast<int>(ml.size()); ++q) {mh(q) = ml[q];}
    Kokkos::deep_copy(vgd_loc_lvm, mh);
  }
  if (!unit) {ScBkLocBegin();}
  // ray_local_ring (as ScSweepLoc): a shell lent a slot from its readers until the next
  // shell's have read it, the inward release saving what the outward pass reads of its
  // band (ScLocRingMarks), the outward lend restoring it; a level's x1 ghost shell lent
  // while its first shell reads it; record (shell, level); the unit pass reads no light
  const bool rg = vgd_ring && !unit;
  const int rgc = static_cast<int>(vgd_rg_state.size());
  auto rgr = [&](const int il, const int lvl) {return (nlv > 1) ? il + lvl*rgc : il;};
  if (rg) {
    ScLocRingMarks();
    ScRingSweepBegin();
  }
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    // (level, shell, the level's cut) in the pass's order; one level: lv -1
    std::vector<std::array<int, 3>> qs;
    for (int s = 0; s < std::max(nlv, 1); ++s) {
      const int lv = (nlv > 1) ? (inw ? (nlv - 1 - s) : s) : -1;
      const int lc = (nlv > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    int pend = -1, plv = -1;   // (the level swept before: its last shell, not closed)
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1], lc = qs[qq][2];
      const int i = is + l;
      const bool first = inw ? (l == n1 - 1) : (l == lc);
      vgd_bklv = lv;
      if (nlv > 1) {vgd_hlv = lv;}
      // (a level's first shell after another's: the x1 ghost shell's light and gas)
      const bool gst = (nlv > 1 && first && qq > 0);
      if (gst) {
        if (rg) {
          // (the ghost shell's slot, every block's interior; the level before's last
          // shell saved, inward, and back: ScX1Hand reads its interior there)
          const int ig = inw ? (is + n1) : (is - 1);
          ScRingAcquire(ig, -1, true, false);
          vgd_rg_lv[ig] = -1;
          vgd_rg_hd[ig] = -1;
          const int il = is + qs[qq - 1][1];
          if (vgd_rg_state[il] >= 0) {ScRingRelease(il, inw, rgr(il, qs[qq - 1][0]));}
          ScRingFlush();
        }
        if (!unit) {
          vgd_hinw = inw;
          ScX1Hand(!inw);
        }
        ScBkLocGhost(inw, unit);
      }
      if (rg) {   // (this shell's slot: its interior in, outward its saved band)
        if (vgd_rg_state[i] < 0) {
          ScRingAcquire(i, rgr(i, lv), true, !inw);
          vgd_rg_lv[i] = (nlv > 1) ? lv : -1;
          vgd_rg_hd[i] = inw ? 63 : 0;   // (the pass writes its own 63 directions)
        }
        ScRingFlush();
      }
      ScBkLocLoad(i, unit);
      ScBkLocRead(inw, i, l, unit);
      if (!first) {ScBkLocClose(inw, inw ? (i + 1) : (i - 1), unit, true);}
      if (gst) {
        // the readers' books in the ghost shell into its owner's last shell, then that
        // shell closed (the level before)
        auto &B = *vgd_bks;
        const int np = B.add.b.extent_int(0)/3;
        ScBkX1Fold(inw, lv, Kokkos::subview(B.add.b, std::make_pair(2*np, 3*np),
                                            Kokkos::ALL), unit);
        vgd_bklv = plv;
        ScBkLocClose(inw, pend, unit, false);
        if (!unit && vgd_bkdiag) {ScBkLocDiag(pend, false);}
        vgd_bklv = lv;
      }
      ScBkLocGive(inw, i, l, unit);
      if (rg) {   // (the shell before has been read: inward, its band saved; back)
        const int ip = inw ? (i + 1) : (i - 1);
        if (ip >= 0 && ip < rgc && vgd_rg_state[ip] >= 0) {
          ScRingRelease(ip, inw && !first, rgr(ip, lv));
        }
        ScRingFlush();
      }
      // (the last shell of a level before another: closed after the next one's readers)
      const bool lastl = inw ? (l == lc) : (l == n1 - 1);
      if (lastl) {pend = i, plv = lv;}
      if (unit) {continue;}
      ScBkCloseEnd();
      if (!first && vgd_bkdiag) {ScBkLocDiag(inw ? (i + 1) : (i - 1), false);}
      Kokkos::Timer th;
      vgd_hinw = inw;
      const int ws = inw ? vgd_wsi[i] : vgd_wso[i];
      // (as ScSweepLoc: ray_local_halo = half sends the pass's own directions)
      const bool hf = vgd_loc_half && !vgd_raw && !vgd_gband &&
                      (inw || vgd_wsi[i] >= vgd_wso[i]);
      vgd_hd0 = (hf && inw) ? 63 : 0;
      ScHalo(vgd_i, hf ? 63 : vgd_n, i, i, ws, true);
      vgd_hd0 = 0;
      vgd_thalo += th.seconds();
    }
    if (rg && !qs.empty()) {   // (the pass's last shell: inward saved, and back)
      const int il = is + qs.back()[1];
      if (vgd_rg_state[il] >= 0) {ScRingRelease(il, inw, rgr(il, qs.back()[0]));}
      ScRingFlush();
    }
    vgd_bklv = plv;
    ScBkLocClose(inw, pend, unit, false);
    if (!unit && vgd_bkdiag) {ScBkLocDiag(pend, !inw);}
    vgd_bklv = -1;
  }
  if (rg) {ScRingSweepEnd();}
  if (unit || !vgd_bkdiag) {return;}
  // ray_book_local_diag: each interior cell's balance from the closed books, out - in -
  // the remap's source, over out (in a uniform field, where S = J: round-off)
  {
    auto cs = cln_s;
    const SolveArgs x = MakeArgs();
    auto vol = x.vol, a1 = x.area[0], a2 = x.area[1], a3 = x.area[2];
    const int f0 = FiSlot(false), ks = indcs.ks, ke = indcs.ke, js = indcs.js, je = indcs.je;
    Real rmx = 0.0;
    const int nmb = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
    const int icl = is + lcut;
    Kokkos::parallel_reduce("vet_bkl_bal", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nx3*nx2*(ie - icl + 1)),
    KOKKOS_LAMBDA(const int t, Real &a) {
      const int i = icl + t % (ie - icl + 1), j = js + (t/(ie - icl + 1)) % nx2;
      const int k = ks + (t/((ie - icl + 1)*nx2)) % nx3, m = t/((ie - icl + 1)*nx2*nx3);
      if (i == icl || i == ie || j == js || j == je || k == ks || k == ke) {return;}
      const Real out = -cs(m,f0,k,j,i)*a1(m,k,j,i) + cs(m,f0+1,k,j,i)*a1(m,k,j,i+1)
                       - cs(m,f0+2,k,j,i)*a2(m,k,j,i) + cs(m,f0+3,k,j,i)*a2(m,k,j+1,i)
                       - cs(m,f0+4,k,j,i)*a3(m,k,j,i) + cs(m,f0+5,k,j,i)*a3(m,k+1,j,i);
      const Real in = cs(m,f0+1,k,j,i-1)*a1(m,k,j,i) - cs(m,f0,k,j,i+1)*a1(m,k,j,i+1)
                      + cs(m,f0+3,k,j-1,i)*a2(m,k,j,i) - cs(m,f0+2,k,j+1,i)*a2(m,k,j+1,i)
                      + cs(m,f0+5,k-1,j,i)*a3(m,k,j,i) - cs(m,f0+4,k+1,j,i)*a3(m,k+1,j,i);
      const Real src = cs(m,f0+CLN_NFI,k,j,i)*vol(m,k,j,i);
      a = fmax(a, fabs(out - in - src)/fmax(out, 1.0e-300));
    }, Kokkos::Max<Real>(rmx));
    if (global_variable::my_rank == 0) {
      std::cout << "BKLBAL max |out - in - src|/out (interior cells, S = J only) " << rmx
                << std::endl;
    }
  }
}

}  // namespace radvet
