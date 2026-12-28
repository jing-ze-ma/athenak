#ifndef RAD_VET_CLOSURE_RAYS_LC_RANKS_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_RANKS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_ranks.hpp
//! \brief the lines over the ranks: who walks which, messages between ranks, sums over
//! them

#include <vector>

#include "athena.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"

namespace radvet {

// n bytes at x to or from rank r
struct LcMsg {
  char *x;
  int64_t n;
  int r;
  bool in;
};
int LcNode(const int nr, const int ask);
int LcDeal(const std::vector<int> &ns, const size_t nsg, const int n3, const int ng,
           std::vector<int> &od, std::vector<int> &lf);
int LcShare(LcData &D);
void LcWire(const std::vector<LcMsg> &q, const LcData &D);
void LcReduce(LcData &D);
void LcTreeHost(const LcData &D, const std::vector<DvceArray2D<Real>> &a);

void LcSumRanks(LcData &D, const std::vector<DvceArray2D<Real>> &a);

// every rank's run [o[r], o[r+1]) of a device array to all ranks, in place: to the
// partners on the other nodes, then all that this rank has to the ranks of its node
template <class T>
void LcAll(const DvceArray1D<T> &a, const std::vector<int64_t> &o, const LcData &D) {
  std::vector<LcMsg> q;
  const int nr = o.size() - 1, me = D.me, np = D.np;
  // r's run, from or to rank to
  auto run = [&](const int r, const int to, const bool in) {
    q.push_back({reinterpret_cast<char *>(a.data() + o[r]),
                 static_cast<int64_t>((o[r+1] - o[r])*sizeof(T)), to, in});
  };
  const int l = me % np, n0 = me - l;
  for (int r = l; r < nr; r += np) {if (r != me) {run(r, r, true);}}
  for (int r = l; r < nr; r += np) {if (r != me) {run(me, r, false);}}
  LcWire(q, D);
  q.clear();
  for (int p = 0; p < np; ++p) {
    for (int r = p; r < nr && p != l; r += np) {run(r, n0 + p, true);}
  }
  for (int p = 0; p < np; ++p) {
    for (int r = l; r < nr && p != l; r += np) {run(r, n0 + p, false);}
  }
  LcWire(q, D);
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_RANKS_HPP_
