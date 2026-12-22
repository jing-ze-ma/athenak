// ray_trk: the old light of the time term, kept per cell in direction bins (no dependence on the rest but trk::Set).
// Every crossing (line segment, way) of a cell belongs to one bin: its line's p group (BC groups of core strata, BT of tangent strata) x its
// sense along r.  p is constant along a line, so a line meets the same group in every cell and the edge of the core's cone is never mixed.
//   store   (Book) : bin = sum over its crossings of (weight x mean light) / sum of weight, weight = the crossing's share of J
//   pick-up (Walk) : every crossing of the bin takes that value as its I_old
// The weights are the same both times, so what the lines pick up of a cell sums to what was stored: the energy balance is exact.
// Copies (each nrow*nL reals): backward Euler 2 (read I^n, write I^n+1; the pass may be repeated).  sdirk2 2: stage 1 reads I^n, writes Y1;
// OldStage2 turns the Y1 array into the stage-2 old light; stage 2 reads it and writes I^n+1 over I^n.  One more copy of I^n if a
// discarded step must be redone (either scheme).  One-build BDF2 stage 2 (I^n, I^n-1): 3.
#pragma once
#include <vector>
#include "trk_geo.hpp"
namespace trk {
struct Row { unsigned e0, tg; };      // the entries of one bin of a cell within a batch; tg = 2*bin row + (first batch that meets the bin)
struct OldBins { int nbt; std::vector<unsigned> ent, ro, bx; std::vector<Row> row; size_t nrow; };   // ent: crossings 2*seg + way in booking order;
                                                                                  // ro[batch*nc + cell]: its rows; bx[2*seg + way]: bin row
inline OldBins MakeOldBins(const Set &S, size_t nc, int nbatch, const std::vector<unsigned> &cell, const std::vector<unsigned char> &batch, int BC = 4, int BT = 6) {
  OldBins B; const size_t ns = S.sg.size(); const long nl = S.ln.size(), Nc = S.nc, Nt = nl - Nc; const int nbt = B.nbt = 2*(BC + BT); std::vector<unsigned char> grp(ns);
  for (long l = 0; l < nl; ++l) { const int g = l < Nc ? l*BC/Nc : BC + (l - Nc)*BT/Nt; for (int s = S.ln[l].s0; s < S.ln[l].s0 + S.ln[l].ns; ++s) grp[s] = g; }   // (lines are ordered by p stratum)
  std::vector<unsigned> cnt(nc*nbatch*nbt + 1, 0); auto key = [&](size_t s, int d) { const bool out = (S.sg[s].n[0] > 0) != (d == 1); return ((size_t)batch[s]*nc + cell[s])*nbt + 2*grp[s] + (out ? 0 : 1); };
  for (size_t s = 0; s < ns; ++s) for (int d = 0; d < 2; ++d) ++cnt[key(s, d) + 1];
  for (size_t k = 0; k < nc*nbatch*nbt; ++k) cnt[k+1] += cnt[k];
  std::vector<int> tgt(nc*nbt, -1); B.nrow = 0; B.ro.assign(nc*nbatch + 1, 0); B.bx.resize(2*ns); B.ent.resize(2*ns); auto at = cnt; std::vector<unsigned> kt(nc*nbatch*nbt);
  for (size_t cb = 0; cb < nc*nbatch; ++cb) { B.ro[cb] = B.row.size(); for (int b = 0; b < nbt; ++b) { const size_t k = cb*nbt + b; if (cnt[k+1] == cnt[k]) continue; int &t = tgt[(cb%nc)*nbt + b]; const bool first = t < 0; if (first) t = B.nrow++; B.row.push_back({cnt[k], 2u*t + first}); kt[k] = t; } }
  B.ro[nc*nbatch] = B.row.size(); B.row.push_back({(unsigned)(2*ns), 0});
  for (size_t s = 0; s < ns; ++s) for (int d = 0; d < 2; ++d) { const size_t k = key(s, d); B.ent[at[k]++] = 2*s + d; B.bx[2*s + d] = kt[k]; }
  return B; }
// sdirk2 (Alexander, g = 1 - 1/sqrt 2): both stages are a backward-Euler pass with q = 1/(c g dt); stage 2's old light is
// I^n + (1-g)/g (Y1 - I^n), made here in the Y1 array.  Linear, so the bins' sum rule holds for it as for J.
template <class V> void OldStage2(V y1, V in) { const double g = 1 - 1/sqrt(2.0); const typename V::non_const_value_type f = (1 - g)/g, f1 = 1 - (1 - g)/g;
  Kokkos::parallel_for("trk_old2", Kokkos::RangePolicy<typename V::execution_space, Kokkos::IndexType<long long>>(0, y1.extent(0)), KOKKOS_LAMBDA(const long long t) { y1(t) = f*y1(t) + f1*in(t); }); }
}  // namespace trk
