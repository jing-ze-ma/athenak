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
  if (!unit) {ScBkLocBegin();}
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    for (int q = 0; q < n1 - lcut; ++q) {
      const int l = inw ? (n1 - 1 - q) : (lcut + q);
      const int i = is + l;
      ScBkLocLoad(i, unit);
      ScBkLocRead(inw, i, l, unit);
      const bool first = inw ? (l == n1 - 1) : (l == lcut);
      if (!first) {ScBkLocClose(inw, inw ? (i + 1) : (i - 1), unit, true);}
      ScBkLocGive(inw, i, l, unit);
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
    ScBkLocClose(inw, inw ? (is + lcut) : ie, unit, false);
    if (!unit && vgd_bkdiag) {ScBkLocDiag(inw ? (is + lcut) : ie, !inw);}
  }
}

}  // namespace radvet
