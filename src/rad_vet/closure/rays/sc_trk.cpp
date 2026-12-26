//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk.cpp
//! \brief rad_vet/ray_trk: the rays as shared straight tracks through a spherical-polar
//! wedge (periodic phi, any MeshBlock layout, lines over ranks: sc_trk.hpp).
//!
//! The discrete E row with them (h: the stage's c dt; V, A: the true volumes and areas,
//! which a cell's crossings sample exactly; <> the mean over them; T the lines' source):
//!   V (E - E^n)/h + sum_f A_f g_f E_donor = V [kP a T^4 - kE E]
//! g_f = the lines' face flux F_f over the donor's told light J' (FaceBracket).  The
//! lines' own balance is sum_f A_f F_f = V <chi_l (T - I)> + V q (J^n - J), so with
//!   J' = <I> - <chi_l (T - S_c)>/chi_c
//! (S_c the cell's own source, the row's) E = J' solves the row: a crossing's source that
//! does not average to S_c is no exchange with the gas (of scattered light it was some
//! 1/kP of it), only ratios are told.  T is the cell's own linear S at every depth (its
//! mean is S_c to the crossings' mean place in the cell).  Its small steps at the faces of
//! opaque cells would spoil the lines' face flux there; those faces are the diffusion
//! branch's (their thin share, TRK_C1, is 0) and take only P = J/3 from the lines
//! The tallied moments and face stresses are taken exact for isotropic light: P = P(I -
//! m) + m P_iso, m the mean light of the cell or face (the sampled set's own second
//! moments are 1/3 to a per cent only), and the cells' H for light J + 3 n.H (TrkLevelFlux);
//! the faces' energy fluxes are the lines' own, by which the balance above is exact.
//!
//!  called from: rays/sc_build.cpp (ScBuild), rad_vet_closure.cpp (TraceRays),
//!    rad_vet_closure_td.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "outputs/io_wrapper.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/dt_retry.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"
#include "rad_vet/closure/rays/sc_trk_geo.hpp"
#include "rad_vet/closure/rays/sc_trk_box.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

namespace {
[[noreturn]] void TrkFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_trk: ", msg);
}
bool SameLight(const RayArr5D &a, const RayArr5D &b) {
  return a.is_allocated() && b.is_allocated() && a.data() == b.data();
}
template <class V>
void Put(V &d, const char *nm, const std::vector<typename V::non_const_value_type> &h) {
  d = V(std::string(nm), std::max<size_t>(h.size(), 1));
  auto m = Kokkos::create_mirror_view(d);
  for (size_t q = 0; q < h.size(); ++q) {m(q) = h[q];}
  Kokkos::deep_copy(d, m);
}

// a build's phases as Kokkos regions, one after the other (nothing without a tool)
void TrkPhase(const char *s) {
  static bool open = false;
  if (open) {Kokkos::Profiling::popRegion();}
  open = (s != nullptr);
  if (open) {Kokkos::Profiling::pushRegion(s);}
}

// the ranks of one node, np of them one after the other on every node (else all count as one
// node's: one step).  What crosses between nodes goes there once: rank r = np m + l deals with
// the ranks np m' + l of the other nodes, and with those of its own node
int TrkNode(const int nr, const int ask) {
  int np = nr;
#if MPI_PARALLEL_ENABLED
  if (nr > 1) {
    MPI_Comm c;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &c);
    int me, lo;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(c, &np);
    MPI_Allreduce(&me, &lo, 1, MPI_INT, MPI_MIN, c);
    MPI_Comm_free(&c);
    if (ask > 0) {np = ask; lo = me - me % np;}   // (dbg_trk_node)
    int x[3] = {np, -np, (lo != me - me % np || nr % np != 0) ? 1 : 0};
    MPI_Allreduce(MPI_IN_PLACE, x, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (x[0] != -x[1] || x[2] != 0) {np = nr;}
  }
#endif
  return np;
}

// the leaves' lines: runs of about equal numbers of segments (6 GB of light, the same ones
// on any number of ranks).  The lines come family by family and a family's crossings cost
// their own time, so the leaves take the runs in turn, up and down: each holds some of
// every kind.  ns: each line's segments, nsg of all; od: the lines leaf after leaf; lf: the
// leaves' first ones there.  Returns the number of runs
int TrkDeal(const std::vector<int> &ns, const size_t nsg, const int n3, const int ng,
            std::vector<int> &od, std::vector<int> &lf) {
  const int nlg = ns.size();
  const double b = 2.0*n3*sizeof(TrkLight)*nsg/ng;
  const int nbl = std::max(1, static_cast<int>(std::ceil(b/6.0e9)));
  std::vector<std::vector<int>> of(ng);   // (each leaf's lines)
  // (fewer lines than leaves: a line each)
  const int nru = std::min(nbl*ng, std::max(ng, nlg/ng*ng));
  std::vector<int> c = {0};   // (the runs' first lines)
  size_t s = 0;
  for (int l = 1; l < nlg; ++l) {
    s += ns[l-1];
    const int left = nru - static_cast<int>(c.size());
    if (left > 0 && (nlg - l <= left || static_cast<double>(s)*nru >=
                                        static_cast<double>(nsg)*c.size())) {
      c.push_back(l);
    }
  }
  c.resize(nru + 1, nlg);
  for (int r = 0; r < nru; ++r) {
    const int q = r/ng, f = (q % 2 == 0) ? r % ng : ng - 1 - r % ng;
    for (int l = c[r]; l < c[r+1]; ++l) {of[f].push_back(l);}
  }
  od.clear();
  lf.clear();
  for (const auto &l : of) {
    lf.push_back(od.size());
    od.insert(od.end(), l.begin(), l.end());
  }
  return nru;
}

// the leaves over the ranks and the branches of the tree that each rank's make: from its first
// leaf on the widest that begins there and ends inside.  Returns how many sums are open at once
int TrkShare(TrkData &D) {
  const int ng = D.ng, nr = D.nr;
  std::vector<std::array<int, 2>> q;   // (a branch: its first leaf, how many)
  D.lo = {0}; D.so = {0};
  for (int r = 0; r < nr; ++r) {
    D.lo.push_back(static_cast<int>(static_cast<int64_t>(r + 1)*ng/nr));
    for (int f = D.lo[r], w; f < D.lo[r+1]; f += w) {
      for (w = 1; f % (2*w) == 0 && f + 2*w <= D.lo[r+1]; ) {w *= 2;}
      q.push_back({f, w});
    }
    D.so.push_back(q.size());
  }
  D.ts.n = q.size();
  if (D.ts.n > kTrkRanks) {TrkFatal("ray_trk_leaves: more than 64 sums of the ranks");}
  std::vector<std::array<int, 3>> up;
  int k = 0;
  for (int i = 0; i < D.ts.n; ++i) {
    up.push_back({q[i][0], q[i][1], i});
    while (up.size() > 1) {   // (two halves of one branch)
      const auto y = up.back();
      auto &x = up[up.size()-2];
      if (x[1] != y[1] || x[0] % (2*x[1]) != 0) {break;}
      D.ts.a[k] = x[2]; D.ts.b[k++] = y[2];
      x[1] *= 2;
      up.pop_back();
    }
  }
  for (; up.size() > 1; up.pop_back()) {   // (a leaf a rank, no power of two: what is left)
    D.ts.a[k] = up[up.size()-2][2]; D.ts.b[k++] = up.back()[2];
  }
  int n = 0, open = 0;   // (this rank's stack, TrkLeaves)
  for (int f = D.lo[D.me]; f < D.lo[D.me+1]; ++f) {
    open = std::max(open, ++n);
    for (int g = f, w = 1; (g & 1) && f + 1 - 2*w >= D.lo[D.me]; g >>= 1, w *= 2) {--n;}
  }
  return open;
}

// n bytes at x to or from rank r
struct TrkMsg {
  char *x;
  int64_t n;
  int r;
  bool in;
};

// the messages of one exchange, in the order both ends name them.  MPI sees one piece of
// memory only, made once: what it has sent from stays mapped on the other ranks after it is
// freed, and lines made anew, or the arena they grow, would leave theirs behind each time.
// They go through its two halves by pieces: while one is under way the piece before is
// taken out and the next one put in
constexpr int64_t kTrkPiece = 1 << 24;   // (bytes of a piece)
int TrkWires(const TrkData &D) {   // (messages at once)
  const int nn = (D.nr + D.np - 1)/D.np;
  return 2*std::max({(D.np - 1)*nn, nn - 1, D.nr - 1});
}
DvceArray1D<Real> TrkWireMem(const TrkData &D) {
  return ScratchView<DvceArray1D<Real>>("trk_wire", 2*TrkWires(D)*kTrkPiece/sizeof(Real));
}

void TrkWire(const std::vector<TrkMsg> &q, const TrkData &D) {
#if MPI_PARALLEL_ENABLED
  if (q.empty()) {return;}
  const int64_t c = kTrkPiece;
  const int ns = TrkWires(D);
  auto w = TrkWireMem(D);
  std::vector<int> at(q.size());   // (one run to several ranks: once)
  int64_t mx = 0;
  int k = 0;
  for (size_t a = 0; a < q.size(); ++a) {
    size_t b = 0;
    while (b < a && (q[a].in || q[b].in || q[b].x != q[a].x || q[b].n != q[a].n)) {++b;}
    at[a] = (b < a) ? at[b] : k++;
    mx = std::max(mx, q[a].n);
  }
  if (k > ns) {TrkFatal("more messages at once than their memory holds");}
  const int64_t np = (mx + c - 1)/c;
  auto slot = [&](const int64_t p, const size_t a) {
    return reinterpret_cast<char *>(w.data()) + ((p % 2)*ns + at[a])*c;
  };
  auto num = [&](const int64_t p, const size_t a) {
    return static_cast<int>(std::max<int64_t>(std::min(c, q[a].n - p*c), 0));
  };
  using Raw = Kokkos::View<char *, DevMemSpace, Kokkos::MemoryUnmanaged>;
  auto copy = [&](const int64_t p, const bool in) {
    int d = -1;
    for (size_t a = 0; a < q.size() && p >= 0 && p < np; ++a) {
      const int n = num(p, a);
      if (q[a].in != in || n == 0 || at[a] <= d) {continue;}
      d = at[a];
      const Raw x(q[a].x + p*c, n), y(slot(p, a), n);
      if (in) {
        Kokkos::deep_copy(DevExeSpace(), x, y);
      } else {
        Kokkos::deep_copy(DevExeSpace(), y, x);
      }
    }
  };
  std::vector<MPI_Request> rq;
  copy(0, false);
  for (int64_t p = 0; p < np; ++p) {
    Kokkos::fence();
    rq.clear();
    for (const bool in : {true, false}) {
      for (size_t a = 0; a < q.size(); ++a) {
        const int n = num(p, a);
        if (q[a].in != in || n == 0) {continue;}
        rq.emplace_back();
        if (in) {
          MPI_Irecv(slot(p, a), n, MPI_BYTE, q[a].r, 7171, MPI_COMM_WORLD, &rq.back());
        } else {
          MPI_Isend(slot(p, a), n, MPI_BYTE, q[a].r, 7171, MPI_COMM_WORLD, &rq.back());
        }
      }
    }
    copy(p - 1, true);
    copy(p + 1, false);
    MPI_Waitall(rq.size(), rq.data(), MPI_STATUSES_IGNORE);
  }
  copy(np - 1, true);
  Kokkos::fence();
#endif
}

// every rank's run [o[r], o[r+1]) of a device array to all ranks, in place: to the partners
// on the other nodes, then all that this rank has to the ranks of its node
template <class T>
void TrkAll(const DvceArray1D<T> &a, const std::vector<int64_t> &o, const TrkData &D) {
  std::vector<TrkMsg> q;
  const int nr = o.size() - 1, me = D.me, np = D.np;
  auto run = [&](const int r, const int to, const bool in) {   // r's run, from or to rank to
    q.push_back({reinterpret_cast<char *>(a.data() + o[r]),
                 static_cast<int64_t>((o[r+1] - o[r])*sizeof(T)), to, in});
  };
  const int l = me % np, n0 = me - l;
  for (int r = l; r < nr; r += np) {if (r != me) {run(r, r, true);}}
  for (int r = l; r < nr; r += np) {if (r != me) {run(me, r, false);}}
  TrkWire(q, D);
  q.clear();
  for (int p = 0; p < np; ++p) {
    for (int r = p; r < nr && p != l; r += np) {run(r, n0 + p, true);}
  }
  for (int p = 0; p < np; ++p) {
    for (int r = l; r < nr && p != l; r += np) {run(r, n0 + p, false);}
  }
  TrkWire(q, D);
}

// the ranks' parts of the own cells' tallies, summed into us[0], in the leaves' tree order:
// this node's ranks sum the cells of rank r on their rank r mod np, then the nodes' sums go
// to rank r.  It goes by runs of D.rp Reals, so that the others' parts need little memory
void TrkReduce(TrkData &D) {
  if (D.nr == 1) {return;}
  const int nr = D.nr, me = D.me, np = D.np, l = me % np, n0 = me - l;
  auto u = D.us[0];
  auto v = D.rv;
  std::vector<TrkMsg> q;
  auto msg = [&](Real *x, const int64_t n, const int r, const bool in) {
    q.push_back({reinterpret_cast<char *>(x), static_cast<int64_t>(n*sizeof(Real)), r, in});
  };
  int64_t t0 = 0, mx = 0;
  int ms = 0;   // (the most sums of a rank)
  for (int r = 0; r < nr; ++r) {
    mx = std::max(mx, TRK_N*(D.rb[r+1] - D.rb[r]));
    ms = std::max(ms, D.so[r+1] - D.so[r]);
  }
  auto at = [&](const int r) {return TRK_N*D.rb[r] + t0;};
  auto num = [&](const int r) {
    return std::min(std::max<int64_t>(TRK_N*(D.rb[r+1] - D.rb[r]) - t0, 0), D.rp);
  };
  // u's run of rank r: the sum of nx ranks' parts, ix of them the own, the others in v from
  // o on, n apart
  auto sum = [&](const int r, const int nx, const int ix, const int64_t o) {
    const int64_t o0 = at(r), n = num(r);
    Kokkos::parallel_for("trk_reduce", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, n),
    KOKKOS_LAMBDA(const int64_t t) {
      Real x[kTrkRanks];
      for (int p = 0; p < nx; ++p) {
        x[p] = (p == ix) ? u(o0 + t) : v(o + (p - (p > ix))*n + t);
      }
      u(o0 + t) = TrkTree(x, nx);
    });
  };
  for (; t0 < mx; t0 += D.rp) {
    q.clear();
    if (np == nr) {   // in one step: all ranks' sums of the own cells
      const int s0 = D.so[me], s1 = D.so[me+1];
      const int64_t n = num(me), o0 = at(me);
      auto to = [&](const int s) {return (s < s0) ? s : s - (s1 - s0);};
      for (int j = 0; j < ms; ++j) {   // (a rank's sums one after the other)
        q.clear();
        for (int r = 0; r < nr; ++r) {
          if (r != me && D.so[r] + j < D.so[r+1]) {msg(v.data() + to(D.so[r] + j)*n, n, r, true);}
        }
        for (int r = 0; r < nr; ++r) {
          if (r != me && s0 + j < s1) {msg(D.us[D.at[j]].data() + at(r), num(r), r, false);}
        }
        TrkWire(q, D);
      }
      const TrkSums ts = D.ts;
      Kokkos::Array<Real *, kTrkOpen> own;
      for (int j = 0; j < s1 - s0; ++j) {own[j] = D.us[D.at[j]].data() + o0;}
      Kokkos::parallel_for("trk_reduce", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, n),
      KOKKOS_LAMBDA(const int64_t t) {
        Real x[kTrkRanks];
        for (int s = 0; s < ts.n; ++s) {
          x[s] = (s < s0) ? v(s*n + t) : (s < s1) ? own[s-s0][t] : v((s - (s1 - s0))*n + t);
        }
        u(o0 + t) = ts(x);
      });
      continue;
    }
    if (np > 1) {   // on the node (the ranks a power of two)
      int64_t o = 0;
      for (int r = l; r < nr; r += np) {
        for (int p = 0; p < np; ++p) {
          if (p != l) {msg(v.data() + o, num(r), n0 + p, true); o += num(r);}
        }
      }
      for (int r = 0; r < nr; ++r) {
        if (r % np != l) {msg(u.data() + at(r), num(r), n0 + r % np, false);}
      }
      TrkWire(q, D);
      q.clear();
      o = 0;
      for (int r = l; r < nr; r += np) {sum(r, np, l, o); o += (np - 1)*num(r);}
    }
    if (np < nr) {   // between the nodes
      int k = 0;
      for (int r = l; r < nr; r += np) {
        if (r != me) {msg(v.data() + (k++)*num(me), num(me), r, true);}
      }
      for (int r = l; r < nr; r += np) {
        if (r != me) {msg(u.data() + at(r), num(r), r, false);}
      }
      TrkWire(q, D);
      sum(me, nr/np, me/np, 0);
    }
  }
}

// a small array's parts of all ranks, summed on every rank
// (a: the own sums'; the whole one into the first)
void TrkTreeHost(const TrkData &D, const std::vector<DvceArray2D<Real>> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int n = a[0].size();
  std::vector<Real> g(static_cast<size_t>(n)*D.ts.n);
  auto h = Kokkos::create_mirror_view(a[0]);
  for (size_t j = 0; j < a.size(); ++j) {
    Kokkos::deep_copy(h, a[j]);
    std::copy(h.data(), h.data() + n, g.data() + static_cast<size_t>(D.so[D.me] + j)*n);
  }
  std::vector<int> num, at;
  for (int r = 0; r < D.nr; ++r) {
    num.push_back((D.so[r+1] - D.so[r])*n);
    at.push_back(D.so[r]*n);
  }
  MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, g.data(), num.data(), at.data(),
                 MPI_ATHENA_REAL, MPI_COMM_WORLD);
  for (int q = 0; q < n; ++q) {
    Real x[kTrkRanks];
    for (int s = 0; s < D.ts.n; ++s) {x[s] = g[static_cast<size_t>(s)*n + q];}
    h.data()[q] = D.ts(x);
  }
  Kokkos::deep_copy(a[0], h);
#endif
}

// x1 mirrors: a line enters with the light that left the same surface cell towards the
// mirrored direction ((mu, -t) beside its own (mu, t) outwards), here the mean of the
// three nearest exits.  Inner face: the line of the same p, psi + pi, exactly.  A periodic
// x1: with the light that left the other end in its own direction, as far across the box as
// that has come: the lines of a direction are a finest cell apart and it comes between
// them, so each feeds the (up to three) lines beside it by its place among them.  The light
// of a direction is kept and does not drift; to the nearest line alone it would run in rings
// that close after a few rounds and never meet a body beside them
void TrkMirrors(TrkData &D, const std::vector<trk::Line> &ln,
                const trk::MeshBox &Mb) {   // (all ranks' lines)
  if (!D.mir[0] && !D.mir[1]) {return;}
  const int nl = ln.size(), n3 = D.n3;
  D.eo = DvceArray2D<TrkReal>("trk_eo", 2*nl, 5*n3);
  D.ei = DvceArray2D<TrkReal>("trk_ei", 2*nl, 4*n3);
  D.en = DvceArray2D<TrkReal>("trk_en", 2*nl, 4*n3);
  D.mw = DvceArray2D<TrkReal>("trk_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("trk_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("trk_md", 2*nl, 3);
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  for (int e = 0; e < 2*nl && D.per; ++e) {
    // (a line's id: its direction, then its finest cell in the lane's.  The box's length is no
    // whole number c of cells across: it comes from c and c + 1 cells away, the split the same
    // for a direction and its mirror images)
    const int m[2] = {Mb.Coarse(0), Mb.Coarse(1)}, l = ln[e/2].id, per = m[0]*m[1];
    const int s[2] = {(l % per)/m[1], l % m[1]}, ring[2] = {Mb.Lanes(0), Mb.Lanes(1)};
    const double *u = ln[e/2].ue[1];
    int c[2], g[2];
    double f[2];
    for (int d = 0; d < 2; ++d) {
      const double z = (Mb.n[d] == 1) ? 0.0 :
                       (Mb.rf[Mb.n1] - Mb.rf[0])*u[1+d]/(u[0]*Mb.h[d]);
      c[d] = static_cast<int>(fabs(z)); f[d] = fabs(z) - c[d];
      g[d] = ((z < 0.0) == (e % 2 == 0)) ? 1 : -1;
    }
    const int b = (f[1] > f[0]);   // (the direction with the larger rest)
    const double w[3] = {1.0 - f[b], f[b] - f[1-b], f[1-b]};
    for (int a = 0; a < 3; ++a) {
      int q[2], t[2];
      for (int d = 0; d < 2; ++d) {
        const int x = s[d] + g[d]*(c[d] + ((a == 2 || (a == 1 && d == b)) ? 1 : 0));
        q[d] = ((x % m[d]) + m[d]) % m[d];
        t[d] = ((((x - q[d])/m[d]) % ring[d]) + ring[d]) % ring[d];
      }
      // (lanes: an upper end's are counted from its line's at the lower one)
      const int o = l - l % per + q[0]*m[1] + q[1], up = (e % 2 == 0) ? 1 : 0;
      mw(e,a) = w[a]; ms(e,a) = 2*o + up;
      md(e,a) = (t[0] << trk::kBoxBits) | t[1];
    }
  }
  std::vector<std::vector<int>> at(D.per ? 0 : D.nct + D.nc);   // (a surface cell's ends)
  for (int e = 0; e < 2*nl && !D.per; ++e) {
    const bool in = (e % 2 == 0 && ln[e/2].core);
    const int *c = ln[e/2].e[e % 2];
    at[(in ? 0 : D.nct) + D.hs[c[0]].c0 + c[1]].push_back(e);
  }
  for (size_t x = 0; x < at.size(); ++x) {
    // (the cells whose exits feed cell x's ends; way: the exit's lateral direction, turned)
    const auto &v = at[x];
    for (int e : v) {
      const double *u = ln[e/2].ue[e % 2];
      int b[3] = {e, e, e};
      double d[3] = {1.0e300, 1.0e300, 1.0e300};
      for (int o : v) {
        const double *w = ln[o/2].ue[o % 2];
        double q = SQR(w[0] - u[0]) + SQR(w[1] + u[1]) + SQR(w[2] + u[2]);
        int c = o;
        for (int a = 0; a < 3; ++a) {
          if (q < d[a]) {std::swap(q, d[a]); std::swap(c, b[a]);}
        }
      }
      double sw = 0.0, g[3];
      for (int a = 0; a < 3; ++a) {
        g[a] = (d[a] < 1.0e299) ? ln[b[a]/2].wd/(d[a] + 1.0e-14) : 0.0;
        sw += g[a];
      }
      for (int a = 0; a < 3; ++a) {
        mw(e,a) = g[a]/sw;
        ms(e,a) = b[a];
        const int x = ln[e/2].e[e % 2][2], y = ln[b[a]/2].e[b[a] % 2][2];
        if (D.ce.g == TRK_CART) {
          const int l3 = D.ce.l3, l2 = n3/l3, m = (1 << trk::kBoxBits) - 1;
          md(e,a) = ((((x >> trk::kBoxBits) - (y >> trk::kBoxBits) + l2) % l2) << trk::kBoxBits) |
                    (((x & m) - (y & m) + l3) % l3);
          continue;
        }
        md(e,a) = (D.ce.g == TRK_CS) ? trk::MeshCs::Lanes().div[x][y] : ((x - y) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

constexpr int kTrkRounds = 4096;   // (TrkTurn)

// The light x that enters at the x1 ends from the last pass's exits y; its largest change
// over the largest light.  A way lets out y + t (x' - x) for another entering light x', its
// share t known from a pass with p more light at every end (how 1: that pass): with it the
// rounds that light makes from end to end are summed here, without the lines, until they add
// nothing.  how 0: t not known, one round; 2: known.  tm: no more than this can come through
// (kTrkRounds of them do not end in a periodic box with next to nothing on the way: the light
// of a direction is then the same at all its ends but for what a round changes, d, and loses
// the share g of itself a round, so all the rounds that are left add d/g.  Taken only if the
// next round then changes the light less than it does without: not where light still swings
// from end to end.  g = 0: nothing decides that light, it stays what it is)
Real TrkTurn(TrkData &D, const bool td, const int how, const TrkReal tm, Real &p) {
  auto eo = D.eo, x = D.ei, en = D.en, mw = D.mw;
  auto ms = D.ms, md = D.md;
  const TrkCells ce = D.ce;
  const int n3 = D.n3, ne = D.eo.extent(0);
  const bool per = D.per;
  if (D.nr > 1) {   // (the ends of all lines)
    std::vector<int64_t> o;
    for (int l : D.lr) {o.push_back(static_cast<int64_t>(10*l)*n3);}
    TrkAll(DvceArray1D<TrkReal>(eo.data(), eo.size()), o, D);
  }
  // en: by the end a way enters at, its x and y, t, the next x
  const Kokkos::RangePolicy<DevExeSpace> all(0, ne*n3);
  const TrkReal pi = (how == 1) ? 1.0/p : 0.0;
  Real vm = 0.0;
  Kokkos::parallel_reduce("trk_share", all, KOKKOS_LAMBDA(const int q, Real &v) {
    const int e = q/n3, a = q % n3;
    const TrkReal y = td ? eo(e^1,4*n3 + a) : eo(e^1,a);   // (I, summed where it is known)
    if (how == 1) {
      en(e,2*n3 + a) = fmin(fmax((y - en(e,n3 + a))*pi, TrkReal(-1.0)), tm);
      x(e,a) = en(e,a);
    } else {
      en(e,a) = x(e,a);
      en(e,n3 + a) = y;
      if (how == 0) {en(e,2*n3 + a) = 0.0;}
    }
    // (the light is known to the round-off of its steady part, though it may be far below that)
    v = fmax(v, fmax(fabs(en(e,n3 + a)), fabs(eo(e^1,a))));
  }, Kokkos::Max<Real>(vm));
  const Real s = (vm > 0.0) ? 1.0/vm : 0.0;
  Real d0 = 0.0;
  int k = 0;
  for (; k < kTrkRounds; ++k) {
    Real dm = 0.0;
    Kokkos::parallel_for("trk_round", all, KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      TrkReal z = 0.0, z0 = 0.0;
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        const TrkReal y = en(f,n3 + l) + en(f,2*n3 + l)*(x(f,l) - en(f,l));
        if (per && b == 0) {z0 = y;}   // (as a change of the first: uniform light stays it)
        z += mw(e,b)*(y - z0);
      }
      z += z0;
      en(e,3*n3 + a) = z;
    });
    Kokkos::parallel_reduce("trk_roundx", all, KOKKOS_LAMBDA(const int q, Real &d) {
      const int e = q/n3, a = q % n3;
      d = fmax(d, fabs(en(e,3*n3 + a) - x(e,a)));
      x(e,a) = en(e,3*n3 + a);
    }, Kokkos::Max<Real>(dm));
    if (how == 0 || dm == 0.0 || (k > 1 && dm >= d0)) {break;}
    d0 = dm;
  }
  if (k == kTrkRounds && per) {
    Real dm = 0.0, dn = 0.0;   // (the largest change of a round, before and after the sum)
    Kokkos::parallel_reduce("trk_roundz", all, KOKKOS_LAMBDA(const int q, Real &v) {
      const int e = q/n3, a = q % n3;
      TrkReal d = 0.0;
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        d += mw(e,b)*(en(f,n3 + l) + en(f,2*n3 + l)*(x(f,l) - en(f,l)) - x(e,a));
      }
      en(e,3*n3 + a) = d;
      v = fmax(v, fabs(d));
    }, Kokkos::Max<Real>(dm));
    // g: what the rounds make of the share 1 - t that each way keeps, over what is left of 1
    DvceArray2D<Real> g("trk_loss", ne, 3*n3);
    for (k = 0; k <= kTrkRounds; ++k) {
      const bool first = (k == 0);
      Kokkos::parallel_for("trk_loss", all, KOKKOS_LAMBDA(const int q) {
        const int e = q/n3, a = q % n3;
        Real z = 0.0;
        for (int b = 0; b < 3; ++b) {
          const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
          z += mw(e,b)*(first ? 1.0 - en(f,2*n3 + l) : en(f,2*n3 + l)*g(f,l));
        }
        g(e,n3 + a) = z;
      });
      Kokkos::parallel_for("trk_lossx", all, KOKKOS_LAMBDA(const int q) {
        const int e = q/n3, a = q % n3;
        g(e,2*n3 + a) += g(e,a);
        g(e,a) = g(e,n3 + a);
      });
    }
    Kokkos::parallel_for("trk_sum", all, KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      const Real w = g(e,a)/(1.0 - g(e,2*n3 + a));
      g(e,n3 + a) = (w > std::numeric_limits<Real>::epsilon()) ? en(e,3*n3 + a)/w : 0.0;
    });
    Kokkos::parallel_reduce("trk_sumz", all, KOKKOS_LAMBDA(const int q, Real &v) {
      const int e = q/n3, a = q % n3;
      Real d = en(e,3*n3 + a);
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        d += mw(e,b)*(en(f,2*n3 + l)*g(f,n3 + l) - g(e,n3 + a));
      }
      v = fmax(v, fabs(d));
    }, Kokkos::Max<Real>(dn));
    if (dn < dm) {
      Kokkos::parallel_for("trk_sumx", all, KOKKOS_LAMBDA(const int q) {
        x(q/n3,q % n3) += g(q/n3,n3 + q % n3);
      });
    }
  }
  Real c = 0.0;
  Kokkos::parallel_reduce("trk_turn", all, KOKKOS_LAMBDA(const int q, Real &d) {
    d = fmax(d, fabs(x(q/n3,q % n3) - en(q/n3,q % n3)));
  }, Kokkos::Max<Real>(c));
  p = vm;
  return c*s;
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkSumRanks
//! \brief all ranks' sums a (the own ones), added as the leaves are, on every rank into a[0]

void TrkSumRanks(TrkData &D, const std::vector<DvceArray2D<Real>> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int nr = D.nr, n = a[0].size();
  auto v = D.rv;
  for (size_t j = 0; j < a.size(); ++j) {
    const int64_t o = static_cast<int64_t>(D.so[D.me] + j)*n;
    const DvceArray1D<Real> y(a[j].data(), n);
    Kokkos::parallel_for("trk_ts0", Kokkos::RangePolicy<DevExeSpace>(0, n),
    KOKKOS_LAMBDA(const int q) {v(o + q) = y(q);});
  }
  std::vector<int64_t> at(nr + 1);
  for (int r = 0; r <= nr; ++r) {at[r] = static_cast<int64_t>(D.so[r])*n;}
  TrkAll(v, at, D);
  const DvceArray1D<Real> z(a[0].data(), n);
  const TrkSums ts = D.ts;
  Kokkos::parallel_for("trk_ts1", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {
    Real x[kTrkRanks];
    for (int s = 0; s < ts.n; ++s) {x[s] = v(static_cast<int64_t>(s)*n + q);}
    z(q) = ts(x);
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBoxSet
//! \brief a Cartesian mesh's lines from the one angle: as far apart in azimuth as in mu

void RadiationVet::TrkBoxSet() {
  if (trk_ncn) {return;}
  trk_set[1] = 4*std::max(1, static_cast<int>(std::ceil(0.5*M_PI/trk_ang - 1.0e-9)));
  trk_set[0] = trk_set[1]/4;
}

// the beams (ImplBeamInit) on the lines of their directions: the light a line starts with,
// from the share of its own cell-wide strip of the bottom face inside the beam's x2 patch
void TrkBeams(TrkData &D, const std::vector<trk::Line> &ln, const Mesh *pm,
              const std::vector<std::array<Real, 5>> &bt, const int per) {   // (per: lines a direction)
  if (bt.empty()) {return;}
  const int nl = D.lr[D.me+1] - D.lr[D.me], n3 = D.n3, la = D.lr[D.me];
  const int f = pm->LayF(0);
  D.bm = DvceArray2D<TrkReal>("trk_bm", nl, n3);
  auto bm = D.bm;
  auto s0 = D.s0;
  auto sg = D.sg;
  const TrkCells ce = D.ce;
  const TrkStep<TRK_CART> st = TrkLaneStep<TRK_CART>(D);
  const int n2 = pm->mesh_indcs.nx2/f;
  const Real xa = pm->mesh_size.x2min, dx = (pm->mesh_size.x2max - xa)/n2;
  const bool wr = (pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic);
  for (const auto &b : bt) {
    std::vector<int> on(nl);
    for (int l = 0; l < nl; ++l) {on[l] = (ln[la+l].id/per == static_cast<int>(b[0]));}
    DvceArray1D<int> o;
    Put(o, "trk_bmo", on);
    const Real in = b[1], y0 = b[2] - xa, y1 = b[3] - xa, p = b[4];
    par_for("trk_beam", DevExeSpace(), 0, nl - 1, 0, n3 - 1,
    KOKKOS_LAMBDA(const int l, const int a) {
      if (!o(l)) {return;}
      const TrkSeg g = sg(s0(l));
      const int64_t t = static_cast<int64_t>(g.c)*n3 + st.To(a, g.dk);
      if (ce.Off(ce.Pos(t))) {return;}
      bm(l,a) += in*trk::BeamShare(ce.Mesh(t).j, n2, dx, wr, p, y0, y1);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::TrkColumn
//! \brief a sphere of one cell along x3: the width in phi of the column that the lines cross
//! (through its phi faces they go on in it): a whole part of the cell's, about as wide as
//! the cell is along theta.  In the whole width a line's direction, held in the frame of the
//! cell's centre, would turn against the radius by up to half of it

Real RadiationVet::TrkColumn() const {
  const auto &m = pmy_pack->pmesh->mesh_size;
  const Real w = m.x3max - m.x3min;
  const Real d = (m.x2max - m.x2min)/pmy_pack->pmesh->mesh_indcs.nx2;
  return w/std::max(1L, std::lround(w/d));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkSetup
//! \brief the lines of the global mesh from shell i0 up and the tables of the own ones.
//! i0: ray_cut_pad shells under the ray cut, so that it can move; none below it
//! is walked.  i0 < 0: the restart file's, else chosen here

void RadiationVet::TrkSetup(int i0) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const bool cub = pm->use_cubed_sphere, box = (vgd_slab == 1);
  const bool flat = !cub && !pm->three_d;   // (one cell along x3)
  if (!cub && !box &&
      (!pm->use_spherical_polar || !pm->multi_d || pm->use_grid_stretch_theta)) {
    TrkFatal("the cubed sphere, a spherical-polar wedge with uniform theta or a "
             "Cartesian mesh");
  }
  if (cub && pm->mesh_indcs.nx2 != pm->mesh_indcs.nx3) {TrkFatal("square panels only");}
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    if (cub || box || flat) {break;}   // (flat: a line through a phi face goes on in its cell)
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {TrkFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  int wt[2] = {0, 0};
  for (int e = 0; e < 2 && !cub && !box; ++e) {
    const auto f = pm->mesh_bcs[e ? BoundaryFace::outer_x2 : BoundaryFace::inner_x2];
    wt[e] = (f == BoundaryFlag::periodic) ? 0 : ((f == BoundaryFlag::reflect) ? 1 :
            ((f == BoundaryFlag::polar) ? 2 : -1));
    if (wt[e] < 0) {TrkFatal("periodic, reflecting or polar x2 only");}
    if (wt[e] == 2 && (pm->mesh_indcs.nx3 % 2 != 0 ||
        fabs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) > 1.0e-9)) {
      TrkFatal("a pole: an even number of cells over 2 pi in x3 only");
    }
  }
  if (ibm_n > 0 && !box) {TrkFatal("beams at the x1 faces of a Cartesian mesh only");}
  trk = std::make_shared<TrkData>();
  TrkData &D = *trk;
  auto &mi = pm->mesh_indcs;
  if (i0 < 0) {i0 = (vgd_tdb0_rst >= 0) ? vgd_tdb0_rst : TrkBase();}
  if (cln_rcut_on) {   // (a restart has the same lines)
    vgd_tdb0_rst = i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", i0);
  }
  D.i0 = trk_i0 = i0;
  if (trk_i00 < 0) {trk_i00 = i0;}
  const int nsh = pm->layered ? pm->lay_nrow*id.nx1 : mi.nx1;   // the mesh's shells
  const int n1 = nsh - i0, n2 = mi.nx2, n3f = mi.nx3*pm->npanels;   // (its finest cells)
  int fm = 1;   // the coarsest layer (of the whole mesh: the same lanes for any i0)
  for (int r = 0; r < nsh/id.nx1; ++r) {fm = std::max(fm, pm->LayF(r));}
  if (flat && !box && fm > 1) {TrkFatal("no layers on a sphere of one cell along x3");}
  // (Cartesian: the finest layer's cells, open sides)
  trk::MeshBox Mb;
  Mb.n1 = n1; Mb.n[0] = n2; Mb.n[1] = n3f; Mb.m = fm;
  Mb.open[0] = vet_x2open; Mb.open[1] = vet_x3open;
  Mb.ring = vet_x1per || (ibc_x1min == VET_IBC_REFLECT && ibc_x1max == VET_IBC_REFLECT);
  auto f3 = [&](const int f) {return flat ? 1 : f;};   // (x3 of one cell: no layers there)
  const int l3 = box ? Mb.Lanes(1) : 1;
  const int n3 = cub ? 24 : (box ? Mb.Lanes(0)*l3 : n3f/fm);   // (lanes)
  if (box && std::max(Mb.Lanes(0), l3) >= (1 << trk::kBoxBits)) {
    TrkFatal("fewer than 4096 cells of the coarsest layer along x2 and x3");
  }
  if (cub && (n2/fm) % 2 != 0) {TrkFatal("an even number of cells along a panel's edge");}
  D.n1 = n1; D.n3 = n3;
  D.nr = global_variable::nranks; D.me = global_variable::my_rank;
  const bool each = (trk_leaves == 0);   // (a leaf a rank: round-off between numbers of ranks)
  D.ng = each ? D.nr : trk_leaves;
  if (!each && (D.ng < 1 || (D.ng & (D.ng - 1)) != 0)) {
    TrkFatal("ray_trk_leaves a power of two, or 0: one a rank");
  }
  if (D.nr > D.ng) {   // (more ranks than leaves: as many as they need; a restart keeps them)
    while (D.ng < D.nr) {D.ng *= 2;}
    if (D.me == 0) {
      std::printf("### NOTE ray_trk: %d ranks need as many leaves: ray_trk_leaves = %d taken "
                  "in place of %d (the same bits on fewer ranks only where that is named; "
                  "against %d leaves the results change by round-off)\n", D.nr, D.ng,
                  trk_leaves, trk_leaves);
    }
    trk_leaves = D.ng;
    if (pin_rcut_ != nullptr) {pin_rcut_->SetInteger("rad_vet", "ray_trk_leaves", D.ng);}
  }
  static bool told = false;
  if (!told && !each && D.me == 0 && (D.nr & (D.nr - 1)) != 0) {
    std::printf("### NOTE ray_trk: %d ranks are no power of two: every rank sends its sums of "
                "the whole star to all others, and a step can take longer than on fewer GPUs "
                "(m35: .53 s on 8, .56 to .77 s on 12): take ray_trk_leaves = 0 (.40 s), or "
                "4, 8, 16 .. GPUs\n", D.nr);
  }
  told = true;
  const int nop = TrkShare(D);
  // (a node's ranks' sums are a branch of the tree where the ranks are a power of two; a leaf
  // a rank: any order)
  D.np = (each || (D.nr & (D.nr - 1)) == 0) ? TrkNode(D.nr, trk_node) : D.nr;
  D.ce.g = cub ? TRK_CS : (box ? TRK_CART : TRK_SP);
  D.ce.l3 = l3; D.ce.flat = flat;
  for (int d = 0; d < 2; ++d) {D.ce.op[d] = box && Mb.open[d];}
  D.ce.w[0] = wt[0]; D.ce.w[1] = wt[1];
  D.rf.assign(D.n1 + 1, 0.0);
  D.tf.assign(n2 + 1, 0.0);
  auto &ms = pm->mesh_size;
  // the MeshBlocks of all ranks: where their cells are
  TrkMap &P = D.mp;
  P.nx1 = id.nx1; P.nx2 = id.nx2; P.nx3 = id.nx3; P.i0 = i0;
  P.row = DvceArray2D<int>("trk_grow", nsh/id.nx1, 2);
  P.g0 = pmy_pack->gids; P.g1 = P.g0 + nmb;
  P.gid = DvceArray1D<int>("trk_gid", pm->nmb_total);
  P.org = DvceArray2D<int>("trk_gorg", pm->nmb_total, 4);
  P.base = DvceArray1D<int64_t>("trk_base", pm->nmb_total + 1);
  D.org = DvceArray2D<int>("trk_org", nmb, 5);
  {
    auto gh = Kokkos::create_mirror_view(P.gid);
    auto go = Kokkos::create_mirror_view(P.org);
    auto bh = Kokkos::create_mirror_view(P.base);
    auto oh = Kokkos::create_mirror_view(D.org);
    auto rh = Kokkos::create_mirror_view(P.row);
    for (int r = 0, a = 0; r < nsh/id.nx1; ++r) {
      const int f = pm->LayF(r);
      rh(r,0) = a;
      rh(r,1) = n2/f/id.nx2;
      a += rh(r,1)*(n3f/f3(f)/id.nx3);
    }
    Kokkos::deep_copy(P.row, rh);
    P.dv = DvceArray2D<int>("trk_gdv", 3, std::max({n1, n2, n3f}));
    auto dh = Kokkos::create_mirror_view(P.dv);
    for (int q = 0; q < static_cast<int>(dh.extent(1)); ++q) {
      dh(0,q) = std::min((q + i0)/id.nx1, nsh/id.nx1 - 1);
      dh(1,q) = q/id.nx2;
      dh(2,q) = q/id.nx3;
    }
    Kokkos::deep_copy(P.dv, dh);
    bh(0) = 0;
    for (int g = 0; g < pm->nmb_total; ++g) {
      auto &l = pm->lloc_eachmb[g];
      // (cs: the panels one after the other along x3)
      const int l3 = l.lx3 + (cub ? l.panel*(mi.nx3/pm->LayF(l.lx1)/id.nx3) : 0);
      gh(rh(l.lx1,0) + l3*rh(l.lx1,1) + l.lx2) = g;
      const int a = l.lx1*id.nx1 - i0;
      go(g,0) = std::max(a, 0);
      go(g,1) = l.lx2*id.nx2;
      go(g,2) = l3*id.nx3;
      go(g,3) = std::max(a + id.nx1 - go(g,0), 0);
      bh(g+1) = bh(g) + static_cast<int64_t>(go(g,3))*id.nx2*id.nx3;
      if (g >= P.g0 && g < P.g1) {
        oh(g-P.g0,0) = a; oh(g-P.g0,1) = go(g,1); oh(g-P.g0,2) = go(g,2);
        oh(g-P.g0,3) = n2/pm->LayF(l.lx1); oh(g-P.g0,4) = n3f/f3(pm->LayF(l.lx1));
      }
    }
    Kokkos::deep_copy(P.gid, gh); Kokkos::deep_copy(P.org, go);
    Kokkos::deep_copy(P.base, bh); Kokkos::deep_copy(D.org, oh);
    for (int r = 0; r < D.nr; ++r) {D.rb.push_back(bh(pm->gids_eachrank[r]));}
    D.rb.push_back(bh(pm->nmb_total));
  }
  // the radial faces of all shells (each from the one MeshBlock that names it first)
  std::vector<Real> rfa;
  {
    std::vector<Real> x(nsh + 1, -std::numeric_limits<Real>::max());
    auto xf = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                  box ? vgd_sx1f : pmy_pack->pcoord->xx1f);
    for (int m = 0; m < nmb; ++m) {
      const int a = pm->lloc_eachmb[P.g0 + m].lx1*id.nx1;
      for (int i = 0; i <= id.nx1; ++i) {
        x[a+i] = std::max(x[a+i], static_cast<Real>(xf(m, id.is + i)));
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, x.data(), nsh + 1, MPI_ATHENA_REAL, MPI_MAX,
                  MPI_COMM_WORLD);
#endif
    for (int i = 0; i <= D.n1; ++i) {D.rf[i] = x[i0 + i];}
    rfa.assign(x.begin(), x.end());
  }
  trk::Starts rg;
  if (!box) {   // the shells where a family of tangents starts (trk::Edges)
    trk_rfa = rfa;
    if (!trk_rimk) {TrkRimMove();}
    for (int i : trk_rim) {if (i > i0 && i < i0 + n1) {rg.edge.push_back(i - i0);}}
    D.rim = trk_rim;
    rg.wm = 0.5*SQR(trk_ang);
  }
  // under a ray cut the core lines hang on a face of a ladder above the base, so that a moved
  // base draws no line anew until it passes the next one (trk::Starts): the faces nearest to
  // r_top cos(ang)^(2 n), each between two shells of one layer.  It is the next one up and of
  // the base alone: lines that depended on where the base was before gave another answer at
  // the same base (4e-4 of E in dt_retry's cut_pad)
  if (!box && cln_rcut_on && trk_faces.empty()) {
    auto same = [&](const int i) {return pm->LayF((i - 1)/id.nx1) == pm->LayF(i/id.nx1);};
    for (int n = 1; ; ++n) {
      const Real r = rfa[nsh]*pow(cos(trk_ang), 2*n);
      if (r < rfa[0]) {break;}
      int i = std::lower_bound(rfa.begin(), rfa.end(), r) - rfa.begin();
      if (i > 0 && r - rfa[i-1] < rfa[i] - r) {--i;}
      while (i > 0 && i < nsh && !same(i)) {++i;}
      if (i > 0 && i < nsh && (trk_faces.empty() || i < trk_faces.front())) {
        trk_faces.insert(trk_faces.begin(), i);
      }
    }
  }
  if (cln_rcut_on) {
    const int nk = trk_faces.size();
    int q = 0;
    while (q < nk && trk_faces[q] < i0 + 2) {++q;}
    rg.hang = (q < nk) ? trk_faces[q] - i0 : 0;
  }
  trk::Mesh M;
  trk::MeshCs Mc;
  M.n1 = n1; M.n2 = n2; M.n3 = n3f; M.m = fm;
  for (int i = 0; i < n1 && pm->layered; ++i) {M.f.push_back(pm->LayF((i0 + i)/id.nx1));}
  Mc.n1 = n1; Mc.n2 = n2; Mc.n3 = n3f; Mc.f = M.f; Mc.rf = D.rf;
  Mc.N2 = n2/2; Mc.h = 0.5*M_PI/n2;
  for (int j = 0; j <= n2/2; ++j) {Mc.tn.push_back(j == n2/2 ? 1.0 : tan(0.25*M_PI*(2.0*j)/n2));}
  M.ta = ms.x2min;
  M.dt = (ms.x2max - ms.x2min)/n2;
  M.dp = (flat && !box) ? TrkColumn() : (ms.x3max - ms.x3min)/n3f;
  M.rf = D.rf;
  Mb.h[0] = M.dt; Mb.h[1] = M.dp;
  Mb.f = M.f; Mb.rf = D.rf;
  for (int j = 0; j <= n2; ++j) {
    D.tf[j] = ms.x2min + j*M.dt;
    M.cf.push_back(cos(D.tf[j]));
  }
  M.tf = D.tf;
  M.wt[0] = wt[0]; M.wt[1] = wt[1];
  if (box) {TrkBoxSet();}
  if (!box) {
    trk_set[2] = trk_nta;
    if (trk_nta == 0) {
      // As many azimuths that a line stands for the same solid angle in every mesh.  Seen from
      // a cell at the angle mu to the radius a family w = d ln r wide takes 2 pi w/mu: 4 azimuths
      // for the ladder's, more where shells are thicker than that, up to lines trk_ang apart
      const Real fd = SQR(trk_ang)/8.0;
      int nf = 1;
      for (int i = M.n1 - 1; i > 0; --i) {nf += trk::Step(M.rf, fd, i) ? 1 : 0;}
      const Real w = log(M.rf[M.n1]/M.rf[0])/nf;
      trk_set[2] = 4*static_cast<int>(lround(std::min(2.0*M_PI/trk_ang,
                                      std::max(4.0, 4.0*w/fd))/4.0));
    }
  }
  const int nth = std::min(std::max(1u, std::thread::hardware_concurrency()/D.nr), 16u);
  // Every rank makes its share of the lines to count their crossings and forgets them; a
  // line's record (trk::Line) is on every rank, its crossings on the one that walks it
  auto share = [&](std::vector<trk::Line> &v) {
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1) {   // (the records of the other ranks' lines are zeros)
      char *x = reinterpret_cast<char *>(v.data());
      const size_t n = v.size()*sizeof(trk::Line), mx = size_t{1} << 30;
      for (size_t a = 0; a < n; a += mx) {
        MPI_Allreduce(MPI_IN_PLACE, x + a, static_cast<int>(std::min(mx, n - a)), MPI_BYTE,
                      MPI_BOR, MPI_COMM_WORLD);
      }
    }
#else
    (void) v;
#endif
  };
  auto make = [&](const auto &m) {
    auto v = trk::Build(m, trk_set[0], trk_set[1], trk_set[2], nth, rg, D.me, D.nr);
    share(v);
    // (starts in the finer cells of a coarser shell: none)
    v.erase(std::remove_if(v.begin(), v.end(), [](const trk::Line &l) {return l.ns == 0;}),
            v.end());
    for (size_t l = 0; l < v.size(); ++l) {v[l].id = l;}
    return v;
  };
  std::vector<trk::Line> all;
  if (box) {
    all = trk::BoxLines(Mb, trk_set[0], trk_set[1], nth, nullptr, D.me, D.nr).ln;
    share(all);
  } else {
    all = cub ? make(Mc) : make(M);
  }
  // the slots, the rows (i, j) and the layers' face frames
  std::vector<TrkSlt> sl;
  std::vector<int> fr(2*fm, -1), lof;   // (ro's first column of a layer; its F)
  int nrw = 0, nro = 0;
  for (int i = 0; i <= n1; ++i) {
    TrkShell h = {static_cast<int>(sl.size()), nrw, 1, 0, 0, {-1, -1}, -1, -1};
    if (i < n1) {
      const int F = M.F(i);
      h.u = fm/F; h.n2 = n2/F; h.n3 = n3f/f3(F);
      // (cs: every slot its own areas and frames)
      // (Cartesian: u by u slots with one row of areas, frames)
      const int nj = cub ? h.n2/2 : (box ? h.u : h.n2), nk = cub ? nj : (flat ? 1 : h.u);
      const int no = cub ? nj*nk : (box ? 1 : nj);
      if (cub) {h.u = 1;}
      if (fr[F] < 0) {
        fr[F] = nro;
        nro += no;
        lof.push_back(F);
      }
      for (int j = 0; j < nj; ++j) {
        for (int k = 0; k < nk; ++k) {
          const int r = cub ? j*nk + k : (box ? 0 : j);
          sl.push_back({i, j, k, nrw + r, fr[F] + r});
        }
      }
      nrw += no;
      for (int f = 0; f < 2; ++f) {
        const int o = i + 2*f - 1;
        if (o >= 0 && o < n1 && M.F(o) > F) {
          h.ld[f] = D.nld;
          D.nld += nj*nk;
        }
      }
    }
    D.hs.push_back(h);
  }
  D.nct = D.hs[1].c0;
  D.nbu = D.nct + D.nld;
  std::vector<int> hc;
  for (int i = 0; i < n1; ++i) {
    TrkShell &h = D.hs[i];
    D.hz.push_back(hc.size());
    if (i == n1 - 1 || M.F(i+1) > M.F(i)) {
      h.hr = D.nbu + hc.size();
      for (int q = h.c0; q < D.hs[i+1].c0; ++q) {hc.push_back(q);}
    }
    if (cub) {   // (the last xi faces, the last eta faces)
      const int nh = h.n2/2, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < nh; ++k) {hc.push_back(nc + h.c0 + (nh - 1)*nh + k);}
      for (int j = 0; j < nh; ++j) {hc.push_back(2*nc + h.c0 + j*nh + nh - 1);}
    }
    if (box && (D.ce.op[0] || D.ce.op[1])) {   // (the last x2 faces, the last x3 faces)
      const int u = h.u, v = flat ? 1 : u, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < v && D.ce.op[0]; ++k) {hc.push_back(nc + h.c0 + (u - 1)*v + k);}
      for (int j = 0; j < u && D.ce.op[1]; ++j) {hc.push_back(2*nc + h.c0 + j*v + v - 1);}
    }
    if (wt[1] != 0) {
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < h.u; ++k) {hc.push_back(sl.size() + h.c0 + (h.n2 - 1)*h.u + k);}
    }
  }
  D.hz.push_back(hc.size());
  D.nbu += hc.size();
  Put(D.hc, "trk_hc", hc);
  D.ce.n = n3;
  Put(D.ce.sh, "trk_sh", D.hs); Put(D.ce.sl, "trk_sl", sl);
  if (cub) {
    const trk::CsLanes &G = trk::MeshCs::Lanes();
    std::vector<unsigned char> gr(1152);
    D.la = DvceArray2D<Real>("trk_la", 24, 9);
    auto la_h = Kokkos::create_mirror_view(D.la);
    for (int a = 0; a < 24; ++a) {
      for (int b = 0; b < 24; ++b) {gr[24*a+b] = G.mul[a][b]; gr[576+24*a+b] = G.div[a][b];}
      for (int b = 0; b < 9; ++b) {la_h(a,b) = G.L[a][b/3][b%3];}
    }
    Kokkos::deep_copy(D.la, la_h);
    Put(D.ce.gr, "trk_gr", gr);
    for (int f = 0; f < 4; ++f) {D.ce.ov[f] = G.over[f];}
  }
  auto cid = [&](const trk::Seg &g) {return D.hs[g.i].c0 + g.j;};
  auto lan = [&](const trk::Seg &g) {return g.dk;};
  size_t nsg = 0;
  for (auto &l : all) {l.s0 = nsg; nsg += l.ns;}
  D.nsg = nsg; D.nc = sl.size(); D.w = all[0].wd;
  const int nlg = all.size(), nc = D.nc;
  std::vector<int> lf, od;   // the leaves' first lines; the lines as they are dealt
  {
    if (nlg < D.ng) {TrkFatal("fewer lines than leaves");}
    D.lns.clear();
    for (const auto &l : all) {D.lns.push_back(l.ns);}
    D.nru = TrkDeal(D.lns, nsg, n3, D.ng, od, lf);
    std::vector<trk::Line> T;
    T.reserve(nlg);
    size_t n = 0;
    for (int l : od) {
      T.push_back(all[l]);
      T.back().s0 = n;
      n += all[l].ns;
    }
    std::swap(all, T);
  }
  lf.push_back(nlg);
  const int lf0 = D.lo[D.me], nlf = D.lo[D.me+1] - lf0;   // (the own leaves)
  for (int r = 0; r <= D.nr; ++r) {D.lr.push_back(lf[D.lo[r]]);}
  const int la = D.lr[D.me], nl = D.lr[D.me+1] - la;
  D.lid.assign(od.begin() + la, od.begin() + la + nl);
  const size_t s1 = all[la].s0, nw = all[la+nl-1].s0 + all[la+nl-1].ns - s1;
  const std::vector<trk::Line> mine(all.begin() + la, all.begin() + la + nl);
  // (the own lines, segments from 0 on)
  trk::Set S = box ? trk::BoxLines(Mb, trk_set[0], trk_set[1], nth, &mine) :
               cub ? trk::Segments(Mc, nth, mine) : trk::Segments(M, nth, mine);
  if (cub) {trk::BandPaths(Mc, S);} else if (!box) {trk::BandPaths(M, S);}
  // dbg_trk_edge: segments of no line before the own ones, so many that the held light's
  // place 2^32 is in the middle of the own ones (a small run then sees what a large one does)
  const int no = trk_edge ? static_cast<int>((int64_t{1} << 31)/n3 -
                                             static_cast<int64_t>(nw/2)) : 0;
  if (no < 0) {TrkFatal("dbg_trk_edge: the lines hold 2^32 numbers without it");}
  const size_t ns = nw + no;
  D.nl = nl; D.ns = ns; D.sa = s1; D.no = no;
  {   // what the kernels and tables count in 32 bits (all else in 64)
    const int64_t n_ = n3;
    const std::pair<const char *, int64_t> q[] = {
      {"crossings of this rank's lines, two ways", 2*static_cast<int64_t>(ns)},
      {"line ends x lanes", 2*static_cast<int64_t>(nlg)*n_},
      {"cells held x lanes", static_cast<int64_t>(sl.size())*n_},
      {"entering light's slots x lanes x 5", 5*static_cast<int64_t>(D.nbu)*n_}};
    for (auto &x : q) {
      if (x.second > std::numeric_limits<int>::max()) {
        TrkFatal(std::string(x.first) + ": " + std::to_string(x.second) + " is more than " +
                 "the 2^31 - 1 a 32-bit count holds; fewer lines (ray_trk_ang, ray_trk_n) "
                 "or, for this rank's, more ranks");
      }
    }
  }
  // the volume the lines sample, line by line in one order on any number of ranks: rank
  // after rank adds its own
  // TrkPlace's sums, leaf by leaf (each on its rank), then the leaves' in their order
  const size_t np = 4*TRK_PN*static_cast<size_t>(nc);
  std::vector<std::vector<double>> pf(nlf, std::vector<double>(np, 0.0));
  for (int f = 0; f < nlf; ++f) {
    for (int l = lf[lf0+f] - la; l < lf[lf0+f+1] - la; ++l) {
      for (int64_t s = S.ln[l].s0; s < S.ln[l].s0 + S.ln[l].ns; ++s) {
        const trk::Seg &g = S.sg[s];
        const double w = 2.0*S.ln[l].wd*S.wl[s];
        double x[3];   // (the middle, by the digits of the tallies' record)
        for (int a = 0; a < 3; ++a) {
          x[a] = 0.5*(static_cast<float>(g.xi[a]) + static_cast<float>(g.xi[3+a]));
        }
        double *q = &pf[f][4*TRK_PN*static_cast<size_t>(cid(g))];
        TrkProducts(g.n, TRK_PM, [&](const int e, const Real y, int, int, int) {
          const double z = w*y;
          q[4*e] += z;
          for (int a = 0; a < 3; ++a) {q[4*e+1+a] += z*x[a];}
        });
      }
    }
  }
  std::vector<double> vs(nc + np, 0.0), vt(nc);   // (the volumes, then those)
#if MPI_PARALLEL_ENABLED
  if (D.me > 0) {
    MPI_Recv(vs.data(), vs.size(), MPI_DOUBLE, D.me - 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  }
#endif
  for (auto &l : S.ln) {
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {vs[cid(S.sg[s])] += 2.0*l.wd*S.wl[s];}
  }
  for (auto &p : pf) {
    for (size_t i = 0; i < np; ++i) {vs[nc+i] += p[i];}
  }
#if MPI_PARALLEL_ENABLED
  if (D.me + 1 < D.nr) {
    MPI_Send(vs.data(), vs.size(), MPI_DOUBLE, D.me + 1, 0, MPI_COMM_WORLD);
  }
  if (D.nr > 1) {MPI_Bcast(vs.data(), vs.size(), MPI_DOUBLE, D.nr - 1, MPI_COMM_WORLD);}
#endif
  std::vector<TrkReal> hr(D.n1);
  std::vector<TrkReal> iv(nc);
  std::vector<TrkArea> ar(nrw);
  double r0 = 1.0e300, r1 = 0.0;
  // (cs: the arc of a cell's face t between its edges a and b)
  auto arc = [](const double t, const double a, const double b) {
    const double q = 1.0/sqrt(1.0 + t*t);
    return atan(b*q) - atan(a*q);
  };
  for (int i = 0; i < n1; ++i) {
    const double ra = D.rf[i], rb = D.rf[i+1], h = 0.5*(rb - ra)*(rb + ra);
    const int F = M.F(i);
    hr[i] = rb - ra;
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int j0 = sl[c].j*F, j1 = j0 + F;
      double dc, dp;   // (their product: the solid angle)
      if (cub) {
        const int k0 = sl[c].k*F, k1 = k0 + F;
        const double *x = Mc.tn.data();
        dc = Mc.Solid(j0, sl[c].k*F, F);
        dp = 1.0;
        ar[sl[c].r] = {SQR(ra)*dc, SQR(rb)*dc, h*arc(x[j0], x[k0], x[k1]), h*arc(x[j1], x[k0], x[k1]),
                       h*arc(x[k0], x[j0], x[j1]), h*arc(x[k1], x[j0], x[j1])};
      } else if (box) {
        dc = M.dt*F;
        dp = M.dp*f3(F);
        const double w = rb - ra;
        ar[sl[c].r] = {dc*dp, dc*dp, w*dp, w*dp, w*dc, w*dc};
      } else {
        dc = M.cf[j0] - M.cf[j1];
        dp = M.dp*F;
        ar[sl[c].r] = {SQR(D.rf[i])*dc*dp, SQR(D.rf[i+1])*dc*dp, h*sin(D.tf[j0])*dp,
                       h*sin(D.tf[j1])*dp, h*(M.dt*F), h*(M.dt*F)};
      }
      vt[c] = box ? 4.0*M_PI*dc*dp*(rb - ra) :
                    4.0*M_PI*dc*dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
      if (!(vs[c] > 0.0)) {TrkFatal("a cell without a line: a finer set (ray_trk_n)");}
      iv[c] = 1.0/vt[c];   // (the crossings' lengths are scaled to it, below)
      r0 = std::min(r0, vs[c]/vt[c]);
      r1 = std::max(r1, vs[c]/vt[c]);
    }
  }
  Put(D.iv, "trk_iv", iv); Put(D.hr, "trk_hr", hr);
  {
    D.pl.t = DvceArray2D<Real>("trk_pl", 4*TRK_PN, nc);
    auto h = Kokkos::create_mirror_view(D.pl.t);
    const double one[3] = {1.0, 1.0, 1.0};
    TrkProducts(one, TRK_PM, [&](const int e, const Real, int i, int j, int k) {
      const Real q = TrkFactor(i, j, k);
      for (int c = 0; c < nc; ++c) {
        for (int a = 0; a < 4; ++a) {
          h(4*e+a,c) = q*(vs[nc + 4*(TRK_PN*static_cast<size_t>(c) + e) + a]/vs[c]);
        }
      }
    });
    Kokkos::deep_copy(D.pl.t, h);
  }
  // a direction's components in the frame at the middle of a lateral face, from those at the
  // cell's centre
  D.ro = DvceArray2D<TrkReal>("trk_ro", 36, nro);
  auto ro = Kokkos::create_mirror_view(D.ro);
  if (cub) {
    D.fr = DvceArray2D<Real>("trk_fr", 45, nro);
    D.ne = DvceArray2D<TrkReal>("trk_nu", 2, nro);
  }
  auto frh = Kokkos::create_mirror_view(D.fr);
  // (TrkAtPlace: what r turns by, along the frame's two level axes, a half cell either way)
  D.tn = DvceArray2D<TrkReal>("trk_tn", 4, nro);
  auto tnh = Kokkos::create_mirror_view(D.tn);
  Kokkos::deep_copy(tnh, 0.0);
  auto nuh = Kokkos::create_mirror_view(D.ne);
  for (int i = 0; i < n1 && cub; ++i) {
    const int F = M.F(i);
    if (i > 0 && F == M.F(i-1)) {continue;}
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int o = sl[c].o;
      double e[6][3][3];   // (the cell's, -, faces 2 .. 5)
      for (int f : {0, 2, 3, 4, 5}) {
        Mc.Frame(f, sl[c].j, sl[c].k, F, e[f]);
        for (int a = 0; a < 9; ++a) {frh(9*(f ? f - 1 : 0) + a,o) = e[f][a/3][a%3];}
        for (int a = 0; a < 9 && f > 0; ++a) {
          const double *x = e[f][a/3], *y = e[0][a%3];
          ro(9*(f-2)+a,o) = x[0]*y[0] + x[1]*y[1] + x[2]*y[2];
        }
      }
      const double *z = e[0][0], at[2] = {atan2(z[0], z[2]), atan2(z[1], z[2])};
      for (int d = 0; d < 2; ++d) {
        double v[3] = {0.0, 0.0, 0.0};   // (d r/d xi, d r/d eta there)
        for (int y = -1; y < 2; y += 2) {
          const double t0 = tan(at[0] + (d == 0 ? y*1.0e-4 : 0.0));
          const double t1 = tan(at[1] + (d == 1 ? y*1.0e-4 : 0.0));
          const double w = y/(2.0e-4*sqrt(1.0 + t0*t0 + t1*t1));
          v[0] += w*t0; v[1] += w*t1; v[2] += w;
        }
        for (int a = 0; a < 2; ++a) {
          const double *y = e[0][1+a];
          tnh(2*d+a,o) = 0.5*Mc.h*F*(v[0]*y[0] + v[1]*y[1] + v[2]*y[2]);
        }
      }
      const double q = Mc.h*F*(sl[c].k + 0.5), n[3] = {0.0, cos(q), -sin(q)};
      for (int a = 0; a < 2; ++a) {
        const double *y = e[0][1+a];
        nuh(a,o) = y[1]*n[1] + y[2]*n[2];
      }
    }
  }
  if (cub) {Kokkos::deep_copy(D.fr, frh); Kokkos::deep_copy(D.ne, nuh);}
  for (int o = 0; o < nro && box; ++o) {   // (one frame)
    for (int q = 0; q < 36; ++q) {ro(q,o) = (q % 9 % 4 == 0) ? 1.0 : 0.0;}
  }
  for (int o = 0; o < nro && !cub && !box; ++o) {
    auto frame = [](const double t, const double p, double (&e)[3][3]) {
      const double st = sin(t), ct = cos(t), sp = sin(p), cp = cos(p);
      const double x[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
      for (int a = 0; a < 9; ++a) {e[a/3][a%3] = x[a/3][a%3];}
    };
    int F = 1;
    for (int q : lof) {if (o >= fr[q] && o < fr[q] + n2/q) {F = q;}}
    const double t0 = D.tf[(o - fr[F])*F], t1 = D.tf[(o - fr[F])*F + F], hp = 0.5*M.dp*F;
    const double tv = trk::ThetaV(t0, t1);
    const double at[4][2] = {{t0, 0.0}, {t1, 0.0}, {tv, -hp}, {tv, hp}};
    double e0[3][3], e1[3][3];
    frame(tv, 0.0, e0);
    tnh(0,o) = 0.5*(t1 - t0);
    tnh(3,o) = sin(tv)*hp;
    for (int f = 0; f < 4; ++f) {
      frame(at[f][0], at[f][1], e1);
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          ro(9*f+3*a+b,o) = e1[a][0]*e0[b][0] + e1[a][1]*e0[b][1] + e1[a][2]*e0[b][2];
        }
      }
    }
  }
  Kokkos::deep_copy(D.ro, ro);
  Kokkos::deep_copy(D.tn, tnh);
  Put(D.ar, "trk_ar", ar);
  for (int f = 0; f <= nlf; ++f) {D.lf.push_back(lf[lf0 + f] - la);}
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  if (box && vet_x1per) {
    D.per = D.mir[0] = D.mir[1] = true;
    if (M.F(0) != M.F(n1-1)) {TrkFatal("a periodic x1: both ends of one layer");}
  }
  TrkMirrors(D, all, Mb);
  // the lines' deepest shells, and the places of their crossings (TrkSeg)
  std::vector<int> tu(nl), tv(nl);
  for (int l = 0; l < nl; ++l) {
    const int a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
    auto sh = [&](const int s) {return S.sg[s-no].i;};
    int u = a, v = a;
    if (!S.ln[l].core) {
      for (int s = a; s < b; ++s) {u = (sh(s) < sh(u)) ? s : u;}
      for (v = u; v < b && sh(v) == sh(u); ) {++v;}
    }
    tu[l] = u; tv[l] = v;
    for (int s = a; s + 1 < b; ++s) {
      if ((s + 1 < v && s + 1 <= u) ? sh(s+1) > sh(s) : (s + 1 >= v && sh(s+1) < sh(s))) {
        TrkFatal("a line that turns twice");
      }
    }
  }
  Put(D.tu, "trk_tu", tu); Put(D.tv, "trk_tv", tv);
  std::vector<TrkSeg> sg(ns, TrkSeg{});
  std::vector<unsigned> off(12*static_cast<size_t>(nc)*nlf + 1, 0);
  // (a way's part and exit face)
  auto key = [&](const int f, const int l, const size_t s, const int d) {
    const trk::Seg &g = S.sg[s-no];
    const int go = d ? static_cast<int>(s) < tv[l] : static_cast<int>(s) >= tu[l];
    const int x = d ? g.xb : g.xf;
    if (x == (go ? 0 : 1)) {TrkFatal("light inwards through an r+ face, or outwards through "
                                     "an r- face");}
    return (static_cast<size_t>(nc)*(2*f + go) + cid(g))*6 + x;
  };
  for (int f = 0; f < nlf; ++f) {
    for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
      const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
      for (size_t s = a; s < b; ++s) {
        const trk::Seg &g = S.sg[s-no];
        TrkSeg &o = sg[s];
        for (int d = 0; d < 2; ++d) {++off[key(f, l, s, d)+1];}
        // (one scale per cell, so that its crossings sample its true volume)
        o.c = cid(g); o.len = S.wl[s-no]*(vt[cid(g)]/vs[cid(g)]);
        o.dk = lan(g);
        for (int c = 0; c < 3; ++c) {o.n[c] = g.n[c];}
        for (int c = 0; c < 6; ++c) {o.xi[c] = g.xi[c];}
      }
    }
  }
  for (size_t q = 1; q < off.size(); ++q) {off[q] += off[q-1];}
  const bool tab = cub ? TrkStep<TRK_CS>::rec : TrkStep<TRK_SP>::rec;   // (box: as sp)
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    std::vector<TrkRec> rc(tab ? 2*nw : 0);
    std::vector<TrkReal> rw(tab ? 2*nw : 0);
    std::vector<unsigned> sx(tab ? 0 : 2*nw);
    for (int f = 0; f < nlf; ++f) {
      for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
        const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
        for (size_t s = a; s < b; ++s) {
          TrkSeg &g = sg[s];
          for (int d = 0; d < 2; ++d) {
            const unsigned e = at[key(f, l, s, d)]++;
            (d ? g.e1 : g.e0) = e;
            if (!tab) {sx[e] = 2*s + d; continue;}
            TrkRec &r = rc[e];
            const float z = d ? -1.0f : 1.0f;
            rw[e] = static_cast<TrkReal>(S.ln[l].wd/D.w);
            r.wl = rw[e]*g.len;
            for (int c = 0; c < 3; ++c) {r.n[c] = z*g.n[c]; r.x[c] = g.xi[c] + g.xi[c+3];}
          }
        }
      }
    }
    Put(D.rc, "trk_rc", rc); Put(D.rw, "trk_rw", rw); Put(D.sx, "trk_sx", sx);
  }
  size_t mxs = 0;   // (places in two neighbour shells: the smallest store, TrkRanges)
  for (int f = 0; f < 2*nlf; ++f) {
    for (int i = 0; i <= n1; ++i) {
      D.pe.push_back(off[6*static_cast<size_t>(nc)*f + 6*static_cast<size_t>(D.hs[i].c0)]);
      if (i > 0) {
        const size_t q = D.pe.size() - 1;
        mxs = std::max(mxs, static_cast<size_t>(D.pe[q] - D.pe[i > 1 ? q - 2 : q - 1]));
      }
    }
  }
  if (D.nld > 0) {   // the exits that enter a finer cell, by the slot they land in
    std::vector<int> ldi(D.nld);
    for (int i = 0; i < n1; ++i) {
      for (int f = 0; f < 2; ++f) {
        for (int z = 0; z < D.hs[i+1].c0 - D.hs[i].c0 && D.hs[i].ld[f] >= 0; ++z) {
          ldi[D.hs[i].ld[f]+z] = 2*i + f;
        }
      }
    }
    std::vector<unsigned> lo(static_cast<size_t>(D.nld)*nlf + 1, 0);
    std::vector<std::array<size_t, 3>> x;   // (leaf and slot, exit, where it enters)
    for (int f = 0; f < nlf; ++f) {
      for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
        const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
        for (size_t s = a; s < b; ++s) {
          for (int d = 0; d < 2; ++d) {
            if (d ? s == a : s + 1 == b) {continue;}
            const trk::Seg &g = S.sg[s-no], &h = S.sg[s-no+1-2*d];
            if (M.F(h.i) >= M.F(g.i)) {continue;}
            const int z = D.hs[h.i].ld[h.i < g.i] + cid(h) - D.hs[h.i].c0;
            x.push_back({static_cast<size_t>(D.nld)*f + z, d ? sg[s].e1 : sg[s].e0,
                         2*(s + 1 - 2*d) + d});
          }
        }
      }
    }
    std::stable_sort(x.begin(), x.end(), [](const std::array<size_t, 3> &a,
                     const std::array<size_t, 3> &b) {return a[0] < b[0];});
    D.le = DvceArray2D<unsigned>("trk_le", std::max<size_t>(x.size(), 1), 2);
    auto le = Kokkos::create_mirror_view(D.le);
    for (size_t q = 0; q < x.size(); ++q) {
      ++lo[x[q][0]+1];
      le(q,0) = x[q][1];
      le(q,1) = x[q][2];
    }
    Kokkos::deep_copy(D.le, le);
    for (size_t q = 1; q < lo.size(); ++q) {lo[q] += lo[q-1];}
    Put(D.lof, "trk_lof", lo); Put(D.ldi, "trk_ldi", ldi);
  }
  const int nct = D.nct, nbu = D.nbu;
  std::vector<int> s0(nl + 1), bdk;
  std::vector<int> core(nl);   // (1 + its place in bent; 0: a tangent)
  std::vector<TrkReal> lw(nl);
  std::vector<unsigned> bo(nlf*nct + 1, 0), bent;
  std::vector<TrkReal> bwq;
  std::vector<std::vector<int>> bj(nlf*nct);
  for (int l = 0, f = 0; l < nl; ++l) {
    const trk::Line &q = S.ln[l];
    while (la + l >= lf[lf0 + f + 1]) {++f;}
    s0[l] = q.s0 + no; core[l] = (q.core == 1);
    lw[l] = q.wd/D.w;
    for (int s = 0; s < q.ns; ++s) {sg[s0[l]+s].l = l;}
    if (core[l]) {bj[f*nct + sg[s0[l]].c].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < nlf*nct; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
      core[l] = bent.size();
      bdk.push_back(sg[s0[l]].dk);
      bwq.push_back(S.ln[l].wd/D.w);
    }
    bo[j+1] = bent.size();
  }
  D.bf = DvceArray2D<TrkReal>("trk_bf", std::max<size_t>(bent.size(), 1), 3);
  auto bfh = Kokkos::create_mirror_view(D.bf);
  for (size_t e = 0; e < bent.size(); ++e) {
    for (int a = 0; a < 3; ++a) {bfh(e,a) = S.sg[s0[bent[e]]-no].fe[a];}
  }
  Kokkos::deep_copy(D.bf, bfh);
  if (D.ce.g == TRK_CART) {   // (its flattest line: TrkEmpty)
    D.mu = 1.0;
    for (const TrkSeg &g : sg) {D.mu = std::min(D.mu, std::fabs(static_cast<Real>(g.n[0])));}
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &D.mu, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
  }
  Put(D.sg, "trk_sg", sg); Put(D.off, "trk_off", off);
  Put(D.lw, "trk_lw", lw);
  Put(D.s0, "trk_s0", s0);
  Put(D.core, "trk_core", core); Put(D.boff, "trk_boff", bo);
  Put(D.bent, "trk_bent", bent); Put(D.bdk, "trk_bdk", bdk); Put(D.bwq, "trk_bwq", bwq);
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.nq = (std::max(std::min(static_cast<int64_t>(trk_store*1.0e9),
                            2*static_cast<int64_t>(nw)*n3*static_cast<int64_t>(sizeof(TrkLight))),
                   static_cast<int64_t>(mxs*n3*sizeof(TrkLight))) + sizeof(Real) - 1)/sizeof(Real);
  D.win = (trk_old != 0);
  if (D.win) {   // (room for a batch of the fewest shells with the shared values of its cells)
    int64_t c4 = 0;
    for (int i = 0; i < n1; ++i) {c4 = std::max<int64_t>(c4, D.hs[std::min(i + 4, n1)].c0 - D.hs[i].c0);}
    D.nq = std::max(D.nq, static_cast<int64_t>((mxs*sizeof(TrkLight) + c4*TRK_NTD*sizeof(float))*n3/
                                               sizeof(Real) + 1));
  }
  // a length's units: a power of two, twice the longest line below 2^30 of them
  D.xu = std::pow(2.0, 30 - std::ceil(std::log2(4.1*D.rf[n1])));
  D.hor = trk_holdr;
  D.kp = trk_past;
  if (trk_old != 0) {TrkHold(D, TrkHoldNow());}
  // (leaf after leaf the sums of a tree's open branches)
  for (int q = nop; q > 0; --q) {
    D.us.push_back(DvceArray1D<Real>());
    D.bus.push_back(DvceArray2D<Real>("trk_bu", 5, nbu*n3));
  }
  for (int s = D.so[D.me], f = 0; s < D.so[D.me+1]; ++s) {   // (the own sums' places)
    D.at.push_back(s - D.so[D.me]);
    int w = 1;
    while ((lf0 + f) % (2*w) == 0 && f + 2*w <= nlf) {w *= 2;}
    f += w;
  }
  if (D.at.size() > static_cast<size_t>(kTrkOpen)) {TrkFatal("too many open sums");}
  D.nu = TRK_N*nt;
  if (D.nr > 1) {
    const int nf = std::max(id.nx2*id.nx3, id.nx1*std::max(id.nx2, id.nx3));
    // (TrkReduce: the parts of the node's ranks, then of the nodes, by runs that fit into
    // what is free then: the second tally or a batch's light; whole messages of TrkWire)
    const int64_t w = 1 << 21, nn = (D.nr + D.np - 1)/D.np;
    int64_t sp = (D.us.size() > 1 && D.at.size() == 1) ? std::max(D.nq, D.nu) : D.nq;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &sp, 1, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
#endif
    int64_t in = std::max<int64_t>((D.np - 1)*nn, nn - 1);   // (the most parts that come in)
    if (D.np == D.nr) {
      in = 0;
      for (int r = 0; r < D.nr; ++r) {in = std::max<int64_t>(in, D.ts.n - (D.so[r+1] - D.so[r]));}
    }
    D.rp = std::max(sp/in/w*w, w);
    auto num = [&](const int r) {return std::min(TRK_N*(D.rb[r+1] - D.rb[r]), D.rp);};
    int64_t nv = 0;
    for (int r = D.me % D.np; r < D.nr; r += D.np) {nv += (D.np - 1)*num(r);}
    nv = std::max(nv, (D.nr/D.np - 1)*num(D.me));
    if (D.np == D.nr) {nv = (D.ts.n - (D.so[D.me+1] - D.so[D.me]))*num(D.me);}
    // (what else crosses lies there too, a thing at a time: TrkData::rv)
    D.nsd = cub ? 5 : 3;
    D.nfb = static_cast<int64_t>(pm->nmb_total)*5*D.nsd*nf;
    const int64_t nbb = static_cast<int64_t>(D.ts.n)*5*nbu*n3;
    const int64_t nhv = static_cast<int64_t>(D.ts.n)*std::max(TRK_N*nc, 5*nbu);
    D.nv = std::max({nv, D.nfb + nbb, nhv});
  }
  TrkScratch();
  TrkRanges(D);
  RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
  D.ev = std::max(1.0 - r0, r1 - 1.0);
  if (D.me == 0 && trk_old == 0) {
    std::printf("<rad_vet> ray_trk: STATIC lines (ray_trk_old = 0): light crosses the grid "
                "at once in the closure, the moments keep dE/dt and dF/dt; no rate "
                "of change; for light fronts (shock breakout) take ray_trk_old = 3\n");
  }
  if (D.me == 0) {
    int nfm = box ? 0 : trk::Bands(D.rf, 0, rg.wm);
    for (int i : rg.edge) {nfm += trk::Bands(D.rf, i, rg.wm);}
    std::printf("<rad_vet> ray_trk: %d x %d lines from the base, %d azimuths a family of "
                "tangents (%d families), from shell %d up, "
                "%d lines, %zu segments x %d lanes, %d leaves on %d ranks (%d a node); rank 0: %zu "
                "segments, %d batches (%.2f GB light), %zu open tallies of %.2f GB, "
                "sampled/true volume %.4f .. %.4f; shell-mean light %s\n", trk_set[0],
                trk_set[1], trk_set[2], nfm, i0, nlg,
                nsg, n3, D.ng, D.nr, D.np, ns, D.nb,
                D.nq*sizeof(Real)/1.0e9, D.us.size(),
                D.nu*sizeof(Real)/1.0e9, r0, r1,
                (trk_shell && !box) ? "told" : "not told");
  }
  size_t own = 0;
  auto add = [&](const auto &... v) {((own += v.span()*sizeof(*v.data())), ...);};
  add(D.hc, D.sg, D.rc, D.rw, D.sx, D.off, D.lw, D.s0, D.tu, D.tv, D.core, D.boff, D.bent,
      D.bdk, D.bwq);
  for (auto &v : D.bus) {add(v);}
  // the tallies of I = 1: the same for every lane, of all lines on every rank
  {
    TrkRanges(D);
    const TrkStore q = {D.q, n3};
    // (all rows a batch may have, whole ones: a row's exits lie behind its lanes' light, those
    // of a part of one beyond the store's end)
    const int64_t nq = D.rgq*n3;
    Kokkos::parallel_for("trk_q1", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, nq),
    KOKKOS_LAMBDA(const int64_t t) {q.Put(t/n3, t % n3, TrkLight{1.0, 0.0, 1.0});});
  }
  if (box) {TrkBeams(D, all, pm, ibm_t, Mb.Coarse(0)*Mb.Coarse(1));}
  Kokkos::deep_copy(D.b0, TrkCell{0.0, 1.0});
  Kokkos::deep_copy(D.cs, TrkCell{0.0, 0.0});
  Kokkos::deep_copy(D.gd, TrkSlope{0.0, 0.0, 0.0});
  TrkPack(D, false);
  TrkLeaves(D, 0.0, [](const int) {});
  const TrkMap mp = D.mp;
  const TrkCells ce = D.ce;
  std::vector<DvceArray2D<Real>> isos, bisos;   // (the own sums')
  for (const int y : D.at) {
  auto u = D.us[y];
  DvceArray2D<Real> iso("trk_iso", TRK_N, nc), bu = D.bus[y], bis("trk_biso", 5, nbu);
  isos.push_back(iso);
  bisos.push_back(bis);
  par_for("trk_iso", DevExeSpace(), 0, nc - 1, 0, TRK_N - 1,
  KOKKOS_LAMBDA(const int c, const int v) {
    const TrkPos a = ce.Mesh(static_cast<int64_t>(c)*n3);
    const int g = mp.Gid(a.i, a.j, a.k);
    iso(v,c) = u(mp.At(TRK_N, g, a.i, a.j, a.k) + v*mp.Num(g));
  });
  par_for("trk_isob", DevExeSpace(), 0, nbu - 1, 0, 4,
  KOKKOS_LAMBDA(const int j, const int v) {bis(v,j) = bu(v,j*n3);});
  }
  TrkTreeHost(D, isos);
  TrkTreeHost(D, bisos);
  D.iso = isos[0];
  D.biso = bisos[0];
  // the half ranges' sums for the light n_b, b = 0 .. 2 (TrkLevelFlux)
  std::vector<DvceArray2D<Real>> aims;
  for (size_t y = 0; y < D.at.size(); ++y) {aims.emplace_back("trk_aim", 18, nc);}
  for (int b = 0; b < 3; ++b) {
    TrkLeaves(D, 0.0, [&](const int ib) {
      if (D.ce.g == TRK_CART) {
        TrkAim<TRK_CART>(D, ib, b);
      } else if (D.ce.g == TRK_CS) {
        TrkAim<TRK_CS>(D, ib, b);
      } else {
        TrkAim<TRK_SP>(D, ib, b);
      }
    }, false);
    for (size_t y = 0; y < D.at.size(); ++y) {
      auto u = D.us[D.at[y]];
      auto aim = aims[y];
      par_for("trk_aims", DevExeSpace(), 0, nc - 1, 0, 5,
      KOKKOS_LAMBDA(const int c, const int s) {
        const TrkPos a = ce.Mesh(static_cast<int64_t>(c)*n3);
        const int g = mp.Gid(a.i, a.j, a.k);
        aim(6*b+s,c) = u(mp.At(TRK_N, g, a.i, a.j, a.k) + (TRK_HP + s)*mp.Num(g));
      });
    }
  }
  TrkTreeHost(D, aims);
  D.aim = aims[0];
  // (a box's cells are sampled alike: no such error there)
  if (trk_shell && !box) {
    TrkShellSet(D);
    const TrkData &M = *D.mn;
    add(M.cs, M.gd, M.be, M.rt, M.co, M.sr, M.se, M.sl, M.b0, M.st, D.kt, D.ks, D.kf);
    for (size_t q = 0; q < M.us.size(); ++q) {add(M.us[q], M.bus[q]);}
  }
  D.own = 1.0e-9*own;
  if (D.me == 0 && cln_verbose > 0) {
    std::printf("<rad_vet> ray_trk tables, cycle %d: %.2f GB on rank 0\n", pm->ncycle, D.own);
  }
  if (!trk_inb) {TrkScratchDrop();}   // (the shared scratch is made next: not both at once)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, S's slopes and
//! the rates of S and chi: q (x - V), V the step's old value from the two past states as the
//! moments' (x that falls more than 4 x in a step goes over to backward Euler: V >= 0), 0
//! for a state that stands still, to the last bit.  A build that keeps its state
//! writes its cells into trk_cur, all of the mesh: the lines may move

void RadiationVet::TrkLoad(const TrkPast *o) {
  TrkPhase("ph:trk_fill");
  TrkData &D = *trk;
  TrkScratch();
  // (cln_nbon, RaysNoBath: what an end cell sends per its own J, S level or on its own slope.
  // The shared values follow E, in which the bath's light is: that is not the cells' own)
  D.wall = !cln_nbon;
  D.it = D.iz = INT_MAX;
  if (D.mn != nullptr) {
    D.mn->wall = D.wall;
    D.mn->nge = D.nge;
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = D.n1, n3 = D.n3;
  const TrkCells ce = D.ce;
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  auto hr = D.hr;
  auto org = D.org;
  auto v = vray_cs;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto la = D.la, fr = D.fr;
  const bool dop = ScDop(), cub = (ce.g == TRK_CS), box = (ce.g == TRK_CART);
  // (q < 0, the light at t^n itself: the rates of the step that ended there)
  const bool td = (trk_old != 0), was = (o != nullptr), put = td && trk_put && !was;
  Real q = 0.0, v0 = 0.0;
  RayArr5D h0, h1;   // (I^n's cells; x's)
  if (was) {
    q = o->q;
    h0 = h1 = o->y;
  } else if (td && !vgd_tdf && !cln_insteady) {
    if (vgd_tdq > 0.0) {
      q = vgd_tdq;
      h0 = trk_s2 ? vgd_tdp : vgd_tds;
      h1 = vgd_tds;
      if (trk_s2) {v0 = trk_b[0];}
    } else if (vgd_tdq < 0.0 && vgd_tdook && vgd_tdo.is_allocated() &&
               vgd_tdot < pmy_pack->pmesh->time) {
      q = 1.0/(c_light*(pmy_pack->pmesh->time - vgd_tdot));
      h0 = h1 = vgd_tdo;
    }
  }
  if (q != 0.0 && !h0.is_allocated()) {TrkFatal("no past state of the cells");}
  D.qr = q;
  D.wv = v0;
  // (x is the state before I^n: its light is held beside I^n's)
  D.one = D.pt.k > 0 && !was && v0 != 0.0 && SameLight(vgd_tds, vgd_tdo) &&
          vgd_tdp.data() != trk_np;
  if (D.one) {h1 = h0;}
  D.rbe = (v0 != 0.0) ? 1.0/(c_light*pmy_pack->pmesh->dt*q) : 1.0;
  auto cur = was ? o->x : trk_cur;   // (written, or a state held before: read)
  auto rt = D.rt;
  D.wi[0] = D.wi[1] = -1;
  const bool wtd = D.wall && td;   // (with the pasts' shared values)
  TrkFaceRise(D);
  // (a start with the cells' E for light: to the walk in the place of a past chi's, TrkToLoc)
  const bool loc = td && !was && vgd_tdloc && vgd_tdf && !cln_insteady;
  auto iw_ = iw;
  auto gs = D.gs;   // (td: rho and T beside chi, S, v/c, E and dS/dE)
  D.kap = VetKapLaw(this, FluidRef::Get(pmy_pack).eos);
  auto eg = D.eg;
  if (ce.op[0] || ce.op[1]) {   // the black cells beyond an open end
    Kokkos::parallel_for("trk_off", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
    KOKKOS_LAMBDA(const int t) {
      if (!ce.Off(ce.Pos(t))) {return;}
      cs(t) = TrkCell{1.0e30, 0.0};
      gd(t) = TrkSlope{0.0, 0.0, 0.0};
      be(t) = TrkVec{0.0, 0.0, 0.0, 1.0};
      if (td) {rt(t) = TrkRate();}
      for (int e = 0; td && e < 6; ++e) {gs(6*static_cast<int64_t>(t)+e) = 1.0f;}
    });
  }
  par_for("trk_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (put) {
      for (int c = 0; c < 2; ++c) {   // (and what its stored digits leave out)
        const Real x = exp(v(m,c,k,j,i)), a = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,c) = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,5+c) = static_cast<RayReal>(x - a);
      }
      for (int c = 2; c < 5; ++c) {   // (v/c, as vray_cs has it)
        cur(m,i-id.is,j-id.js,k-id.ks,c) = dop ? static_cast<RayReal>(v(m,c,k,j,i)) :
                                                 static_cast<RayReal>(0.0);
      }
      const Real x = exp(v(m,5,k,j,i)), a = static_cast<RayReal>(x);
      cur(m,i-id.is,j-id.js,k-id.ks,7) = static_cast<RayReal>(x);
      cur(m,i-id.is,j-id.js,k-id.ks,8) = static_cast<RayReal>(x - a);
      cur(m,i-id.is,j-id.js,k-id.ks,9) = static_cast<RayReal>(v(m,6,k,j,i));
      cur(m,i-id.is,j-id.js,k-id.ks,10) = static_cast<RayReal>(exp(v(m,7,k,j,i)));
      cur(m,i-id.is,j-id.js,k-id.ks,11) = static_cast<RayReal>(exp(0.25*v(m,8,k,j,i)));
    }
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    // chi or S of a held state: its error, the same for all lines through the cell, is
    // divided by c dt
    auto two = [&](const RayArr5D &y, const int c) {   // (c: 0 chi, 1 S, 7 E)
      return static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,c)) +
             static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,(c < 2) ? 5+c : c+1));
    };
    auto now = [&](const int c) {return was ? two(cur, c) : exp(v(m,c,k,j,i));};
    cs(t).chi = now(0);
    cs(t).s = now(1);
    if (td) {
      TrkRate y;
      for (int c = 0; c < 2 && q != 0.0; ++c) {
        const Real z = now(c), z0 = static_cast<RayReal>(z);
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));   // (as the past)
        const Real a = two(h0, c), b = two(h1, c);
        ((c == 0) ? y.a.c : y.a.s) = static_cast<float>((x - a)/x);
        ((c == 0) ? y.b.c : y.b.s) = static_cast<float>((x - b)/x);
      }
      if (loc && cs(t).s > 0.0) {
        y.b.c = TrkToLoc(iw_(m,VET_IW_EN,k,j,i)/cs(t).s);
      }
      if (was) {
        eg(2*t) = two(cur, 7);
        eg(2*t+1) = cur(m,i-id.is,j-id.js,k-id.ks,9);
      }
      if (wtd && q != 0.0) {
        const Real z = eg(2*t), z0 = static_cast<RayReal>(z);
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));
        const float s = static_cast<float>(eg(2*t+1));
        y.a.g[0] = static_cast<float>((x - two(h0, 7))/x);
        y.b.g[0] = static_cast<float>((x - two(h1, 7))/x);
        y.a.g[1] = s - static_cast<float>(h0(m,i-id.is,j-id.js,k-id.ks,9));
        y.b.g[1] = s - static_cast<float>(h1(m,i-id.is,j-id.js,k-id.ks,9));
      }
      rt(t) = y;
      for (int e = 0; e < 3; ++e) {   // (now, at I^n, at x)
        float d, tg;
        if (e == 0 || q == 0.0) {
          d = static_cast<float>(was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,10)) :
                                       exp(v(m,7,k,j,i)));
          tg = static_cast<float>(was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,11)) :
                                        exp(0.25*v(m,8,k,j,i)));
        } else {
          d = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,10));
          tg = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,11));
        }
        gs(6*t+2*e) = d;
        gs(6*t+2*e+1) = tg;
      }
    }
    if (dop) {
      Real u[3], z[3];
      for (int c = 0; c < 3; ++c) {
        u[c] = was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,2+c)) : v(m,2+c,k,j,i);
      }
      // (from the mesh's axes into the cell's frame; cs: by the lane's axes; a Cartesian
      // mesh's axes are the cell's)
      auto turn = [&](const Real bx, const Real by, const Real bz) {
        if (box) {
          z[0] = bx; z[1] = by; z[2] = bz;
          return;
        }
        if (cub) {
          const int g = t % ce.n, o = ce.sl(t/ce.n).o;
          Real w[3];
          for (int c = 0; c < 3; ++c) {w[c] = la(g,c)*bx + la(g,3+c)*by + la(g,6+c)*bz;}
          for (int a = 0; a < 3; ++a) {
            z[a] = fr(3*a,o)*w[0] + fr(3*a+1,o)*w[1] + fr(3*a+2,o)*w[2];
          }
          return;
        }
        const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
        const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
        z[0] = st*(cp*bx + sp*by) + ct*bz;
        z[1] = ct*(cp*bx + sp*by) - st*bz;
        z[2] = cp*by - sp*bx;
      };
      be(t).d = 1.0/sqrt(1.0 - (u[0]*u[0] + u[1]*u[1] + u[2]*u[2]));
      turn(u[0], u[1], u[2]);
      be(t).a = z[0]; be(t).b = z[1]; be(t).c = z[2];
      if (td && q != 0.0) {
        for (int e = 0; e < 2; ++e) {
          Real d[3];
          for (int c = 0; c < 3; ++c) {
            const Real o = e ? h1(m,i-id.is,j-id.js,k-id.ks,2+c) :
                               h0(m,i-id.is,j-id.js,k-id.ks,2+c);
            d[c] = static_cast<Real>(static_cast<RayReal>(u[c])) - o;
          }
          turn(d[0], d[1], d[2]);
          TrkWas &r = e ? rt(t).b : rt(t).a;
          for (int c = 0; c < 3; ++c) {r.b[c] = static_cast<float>(z[c]);}
        }
      }
    }
  });
  if (D.nr > 1) {   // the other ranks' cells
    TrkPhase("ph:trk_gather");
    const int nl = (dop ? 5 : 2) + (wtd ? 2 : 0);   // (a past state's)
    const int np = (dop ? 6 : 2) + (td ? nl : 0);
    const int nc = dop ? 6 : 2, ng = D.nge,
              nv = np + ng + (td ? 3 : 0);
    // (in the first tally, behind the slopes and the velocity: TrkScratch)
    static_assert(TRK_N >= 11 + 22, "no room for the cells of all ranks");
    const DvceArray1D<Real> gb(D.us[0].data() + (7 + D.nge)*static_cast<size_t>(D.nc)*n3,
                               nv*D.rb[D.nr]);
    if (gb.data() + gb.size() > D.us[0].data() + D.us[0].size()) {
      TrkFatal("no room for the cells of all ranks");
    }
    const TrkMap mp = D.mp;
    auto copy = [&](const bool out) {
      Kokkos::parallel_for("trk_gather", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        const TrkPos p = ce.Mesh(t);
        if (ce.Off(p)) {return;}
        const int i = p.i, j = p.j, k = p.k;
        const int g = mp.Gid(i, j, k);
        if ((g >= mp.g0 && g < mp.g1) != out) {return;}
        const int64_t a = mp.At(nv, g, i, j, k), n = mp.Num(g);
        // (the past states' floats, two to a Real)
        auto fl = [&](const int l) -> float & {
          return reinterpret_cast<float *>(&gb(a + (nc + l/2)*n))[l % 2];
        };
        if (out) {
          gb(a) = cs(t).chi;
          gb(a+n) = cs(t).s;
          if (td) {
            const TrkRate y = rt(t);
            for (int e = 0; e < 2; ++e) {   // (S, chi and beta: 2 or 5; E and dS/dE)
              const TrkWas w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {fl(l+nl-2+d) = w.g[d];}
              fl(l) = w.s; fl(l+1) = w.c;
              for (int d = 0; nc > 2 && d < 3; ++d) {fl(l+2+d) = w.b[d];}
            }
          }
          for (int l = 0; l < ng; ++l) {
            gb(a + (np + l)*n) = eg(ng*static_cast<int64_t>(t) + l);
          }
          for (int l = 0; td && l < 6; ++l) {
            fl(2*(np + ng - nc) + l) = gs(6*static_cast<int64_t>(t) + l);
          }
          if (nc > 2) {
            gb(a+2*n) = be(t).a; gb(a+3*n) = be(t).b;
            gb(a+4*n) = be(t).c; gb(a+5*n) = be(t).d;
          }
        } else {
          for (int l = 0; l < ng; ++l) {
            eg(ng*static_cast<int64_t>(t) + l) = gb(a + (np + l)*n);
          }
          for (int l = 0; td && l < 6; ++l) {
            gs(6*static_cast<int64_t>(t) + l) = fl(2*(np + ng - nc) + l);
          }
          cs(t).chi = gb(a);
          cs(t).s = gb(a+n);
          if (td) {
            TrkRate y;
            for (int e = 0; e < 2; ++e) {
              TrkWas &w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {w.g[d] = fl(l+nl-2+d);}
              w.s = fl(l); w.c = fl(l+1);
              for (int d = 0; nc > 2 && d < 3; ++d) {w.b[d] = fl(l+2+d);}
            }
            rt(t) = y;
          }
          if (nc > 2) {
            be(t).a = gb(a+2*n); be(t).b = gb(a+3*n);
            be(t).c = gb(a+4*n); be(t).d = gb(a+5*n);
          }
        }
      });
    };
    copy(true);
    std::vector<int64_t> o;
    for (int64_t r : D.rb) {o.push_back(nv*r);}
    TrkAll(gb, o, D);
    copy(false);
    TrkSpent(gb);
  }
  TrkPhase("ph:trk_grad");
  // S's change over half a cell along r, theta, phi: the two one-sided slopes per optical
  // depth, each weighted by its neighbour's optical depth (exact for S linear in optical
  // depth; an opaque body beside a vacuum keeps its own S)
  // Neighbours together thinner than the cell do not resolve its slope: they count over the
  // cell's own depth.  S >= 0 at every place of the cell if the three changes add up to <=
  // S: the slope is scaled to that where it exceeds it, elsewhere it stays the linear one
  // An x1 end: a mirror's cell has itself beyond, a periodic one the other end's, an open
  // one nothing (its cell's slope is that to the inner one; what the solver takes of it at
  // that face: EndSlope)
  // (w: the cells as they are; as they were at the step's I^n; at x)
  auto iv = D.iv;
  const TrkPlace pl = D.pl;
  const bool per = D.per, m0 = D.mir[0], m1 = D.mir[1];
  auto grad = [&](const int w) {
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    auto cell = [&](const int64_t e) {
      TrkCell x = cs(e);
      if (w > 0) {
        x.chi *= 1 - static_cast<TrkReal>((w == 1) ? rt(e).a.c : rt(e).b.c);
        x.s *= 1 - static_cast<TrkReal>((w == 1) ? rt(e).a.s : rt(e).b.s);
      }
      return x;
    };
    const TrkPos p = ce.Pos(t);
    if (ce.Off(p)) {return;}
    const int i = p.i, j = p.j, k = p.k;
    const TrkShell h = ce.sh(i);
    const TrkCell c = cell(t), z = {0.0, c.s};
    auto sl = [&](const TrkCell l, const TrkReal hl, const TrkReal h, const TrkCell u,
                  const TrkReal hu) {return TrkRise(c, l, hl, h, u, hu);};
    auto next = [&](const TrkPos &o, const int f) {
      const TrkPos a = ce.Next(o, f);
      return ce.Off(a) ? TrkCell{0.0, 0.0} : cell(ce.Cell(a));
    };
    // the cell below or above: across layers the finer cells' volume mean, or the coarser
    // cell's own lateral slope taken to this column
    auto nb = [&](const int ii) {
      const int n2 = ce.sh(ii).n2;
      TrkPos a = p;
      a.i = ii;
      if (n2 == h.n2) {return cell(ce.Cell(a));}
      TrkCell o = {0.0, 0.0};
      if (n2 > h.n2) {
        const int q = n2/h.n2, q3 = ce.flat ? 1 : q;
        TrkReal v = 0.0;
        for (int b = 0; b < q*q3; ++b) {
          a.j = j*q + b/q3;
          a.k = k*q3 + b % q3;
          const int64_t e = ce.Cell(a);
          const TrkCell x = cell(e);
          const TrkReal y = 1/iv(e/n3);
          v += y;
          o.chi += y*x.chi;
          o.s += y*x.s;
        }
        o.chi /= v;
        o.s /= v;
        return o;
      }
      const int q = h.n2/n2;
      a.j = j/q;
      a.k = ce.flat ? k : k/q;
      o = cell(ce.Cell(a));
      const TrkReal b = TrkRise(o, next(a, 2), 1.0, 1.0, next(a, 3), 1.0);
      const TrkReal d = TrkRise(o, next(a, 4), 1.0, 1.0, next(a, 5), 1.0);
      const TrkReal y = TrkReal(2*(j - a.j*q) + 1)/q - 1, x = TrkReal(2*(k - a.k*q) + 1)/q - 1;
      const TrkReal f = o.s/(Kokkos::fabs(b) + Kokkos::fabs(d) + TrkReal(1e-35));
      o.s += Kokkos::fmin(f, TrkReal(1.0))*(y*b + x*d);
      return o;
    };
    TrkSlope g;
    const bool lo = (i == 0), hi = (i == n1 - 1);
    const int im = lo ? (per ? n1 - 1 : 0) : i - 1, ip = hi ? (per ? 0 : i) : i + 1;
    g.a = sl((!lo || per) ? nb(im) : (m0 ? c : z), hr(im), hr(i),
             (!hi || per) ? nb(ip) : (m1 ? c : z), hr(ip));
    g.b = sl(next(p, 2), 1.0, 1.0, next(p, 3), 1.0);
    g.c = sl(next(p, 4), 1.0, 1.0, next(p, 5), 1.0);
    // (from the crossings' mean place on, TrkPlace)
    float v[3] = {0.0f, 0.0f, 0.0f};
    if (dop) {
      const TrkVec b = be(t);
      const TrkWas r = (w == 0) ? TrkWas() : ((w == 1) ? rt(t).a : rt(t).b);
      v[0] = static_cast<float>(b.a) - r.b[0];
      v[1] = static_cast<float>(b.b) - r.b[1];
      v[2] = static_cast<float>(b.c) - r.b[2];
    }
    Real X[3];
    pl(t/n3, v, X);
    const TrkReal f = TrkReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a)*(1 + Kokkos::fabs(X[0])) +
                                             Kokkos::fabs(g.b)*(1 + Kokkos::fabs(X[1])) +
                                             Kokkos::fabs(g.c)*(1 + Kokkos::fabs(X[2])) +
                                             TrkReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    if (w == 0) {
      gd(t) = g;
      return;
    }
    const TrkSlope n = gd(t);
    // (S/gamma^4 as the walk has it, TrkPack; y1: what the past state's 1/gamma^4 is above)
    Real y = 1.0, y1 = 0.0;
    TrkWas &r = (w == 1) ? rt(t).a : rt(t).b;
    if (dop) {
      const TrkVec b = be(t);
      const Real u = 1.0/(static_cast<Real>(b.d)*b.d), a = TrkGamWas(b, r);
      y = u*u;
      y1 = y*a*(2.0 - a)/((1.0 - a)*(1.0 - a));
    }
    r.g[0] = static_cast<float>(y*(n.a - g.a) - y1*g.a);
    r.g[1] = static_cast<float>(y*(n.b - g.b) - y1*g.b);
    r.g[2] = static_cast<float>(y*(n.c - g.c) - y1*g.c);
  });
  };
  grad(0);
  if (q != 0.0) {
    if (wtd) {   // (comoving, before TrkWalkRate)
      Kokkos::parallel_for("trk_ratec", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {rt(t).a.g[2] = rt(t).a.c; rt(t).b.g[2] = rt(t).b.c;});
    } else {
      grad(1);
      if (v0 != 0.0 && !D.one) {grad(2);}
    }
    if (dop) {TrkWalkRate(D);}
  }
  if (D.mn != nullptr) {TrkShellLanes(D, dop);}   // (S about the cells' centres)
  if (D.wall) {
    if (!D.told && D.me == 0 && cln_verbose > 0) {TrkNodesCount(D);}
    TrkEmpty(D, dop, cln_rcut_err, cln_verbose);
    D.told = true;
    if (!td) {TrkNodes(D, dop);}   // (td: batch by batch, TrkWindow)
  }
  TrkPack(D, dop);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkWalkRate
//! \brief the past states' S and chi (TrkWas) as TrkOne has them: S/gamma^4 and chi gamma

void TrkWalkRate(TrkData &D) {
  auto be = D.be;
  auto rt = D.rt;
  Kokkos::parallel_for("trk_rate", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.nc)*D.n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkVec b = be(t);
    TrkRate y = rt(t);
    for (int e = 0; e < 2; ++e) {
      TrkWas &r = e ? y.b : y.a;
      const Real a = TrkGamWas(b, r), g = 1.0 - a, h = a/(1.0 + sqrt(g));   // (1 - gamma_V/gamma)
      r.c = static_cast<float>(r.c + (1.0 - r.c)*h);
      r.s = static_cast<float>(r.s - (1.0 - r.s)*(a*(2.0 - a)/(g*g)));
    }
    rt(t) = y;
  });
}

namespace {
// what the values shared at a cell's 27 places are above its own (TrkNodes), of the cells at(t).
// At the lines' two ends and at an open side no cell lies beyond: the value goes on as it came to
// the cell's middle (level there, the light of an opaque end cell held no flux: first order).
// One S at a shared place, the cells' own values S + s (E_n - E) there by their depths; each cell
// goes to it by 1 - e^-t of its own depth t: an opaque cell's surface is its own beside a thin
// one, which keeps its own S.  (Were each cell to hold its S - E at all its faces, a step of S
// would lie between opaque cells there, 3/4 step/(dB/dtau) of the flux)
struct TrkHolds {   // (chi, E, S, dS/dE; Rise's)
  Real chi, s, o, g, u[3];
};
struct TrkGas {Real x, d, s;};   // (ln chi, ln rho, 4 ln T)
struct TrkSharer {
  int n1;
  bool one, per, m0, m1;   // (per: with both m)
  TrkCells ce;
  DvceArray1D<TrkReal> hr, iv;
  VetKapLaw kap;
  explicit TrkSharer(const TrkData &D) :
    n1(D.n1), one(D.kd == 0), per(D.per), m0(D.mir[0]), m1(D.mir[1]),
    ce(D.ce), hr(D.hr), iv(D.iv), kap(D.kap) {}
  KOKKOS_INLINE_FUNCTION TrkPos Pos(const int64_t t) const {return ce.Pos(one ? t*ce.n : t);}
  // the cell of shell ii in the column of x, a place of shell x.i
  template <class A>
  KOKKOS_INLINE_FUNCTION
  TrkHolds Column(const A &at, const TrkPos &x, const int ii) const {
    auto cell = [&](const TrkPos &y) {return at(one ? ce.Cell(y)/ce.n : ce.Cell(y));};
    TrkPos a = x;
    a.i = ii;
    const int n0 = ce.sh(x.i).n2, n2 = ce.sh(ii).n2;
    if (n2 == n0) {return cell(a);}
    if (n2 < n0) {
      const int q = n0/n2;
      a.j = x.j/q;
      a.k = ce.flat ? x.k : x.k/q;
      return cell(a);
    }
    const int q = n2/n0, q3 = ce.flat ? 1 : q;
    TrkHolds o = {0.0, 0.0, 0.0, 0.0, {0.0, 0.0, 0.0}};
    Real v = 0.0;
    for (int b = 0; b < q*q3; ++b) {
      a.j = x.j*q + b/q3;
      a.k = x.k*q3 + b % q3;
      const TrkHolds e = cell(a);
      const Real y = 1.0/iv(ce.Cell(a)/ce.n);
      v += y;
      o.chi += y*e.chi;
      o.s += y*e.s;
      o.o += y*e.o;
      o.g += y*e.g;
      for (int d = 0; d < 3; ++d) {o.u[d] += y*e.u[d];}
    }
    o.chi /= v;
    o.s /= v;
    o.o /= v;
    o.g /= v;
    for (int d = 0; d < 3; ++d) {o.u[d] /= v;}
    return o;
  }
  // By how much the gas of cell p is brighter at its high face along r, theta, phi than at its
  // centre (darker at the low one): towards either face E changes by its share, by the two
  // cells' depths, of the step to the next centre; the smaller of the two changes, 0 where they
  // differ in sign.  Along E linear in depth both are the cell's own rise; beside a wall, and in
  // a lone cold cell, 0
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Rise(const int64_t t, const TrkPos &p, const A &at, float (&u)[3]) const {
    const TrkHolds c0 = at(t);
    const Real h0 = 1.0/TrkNodeW(c0.chi, 0.5*hr(p.i));
    auto to = [&](const TrkHolds &y, const int ii) {
      return (y.s - c0.s)*h0/(h0 + 1.0/TrkNodeW(y.chi, 0.5*hr(ii)));
    };
    for (int d = 0; d < 3; ++d) {
      Real v[2] = {0.0, 0.0};
      bool on[2] = {true, true};
      for (int e = 0; e < 2; ++e) {
        if (d == 0) {
          int ii = p.i + 2*e - 1;
          if (per) {ii = (ii + n1) % n1;}
          if (ii < 0 || ii >= n1) {
            on[e] = e ? m1 : m0;   // (a mirror: the cell itself)
          } else {
            v[e] = to(Column(at, p, ii), ii);
          }
        } else if (!one) {
          const TrkPos x = ce.Next(p, 2*d + e);
          on[e] = !ce.Off(x);
          if (on[e]) {v[e] = to(at(ce.Cell(x)), p.i);}
        }
      }
      const Real lo = on[0] ? -v[0] : v[1], hi = on[1] ? v[1] : -v[0];   // (open: as across)
      u[d] = static_cast<float>((lo*hi > 0.0) ? ((Kokkos::fabs(lo) < Kokkos::fabs(hi)) ? lo : hi)
                                              : 0.0);
    }
  }
  // f(b, c, x, on, gb, gc) for the 9 columns b, c = 0, 1, 2 (theta, phi) around cell p: x p's
  // neighbour there, on: there is one; gb, gc its own faces towards the place
  template <class F>
  KOKKOS_INLINE_FUNCTION
  void Around(const TrkPos &p, const F &f_) const {
    for (int b = 0; b < 3; ++b) {
      for (int c = 0; c < 3; ++c) {
        TrkPos x = p;
        bool on = true;
        int gb = 3, gc = 5;   // (the cell's own face towards the place, or its high one)
        if (!one) {
          const int fb = (b == 2) ? 3 : 2, fc = (c == 2) ? 5 : 4;
          if (b != 1) {
            x = ce.Next(p, fb);
            gb = ce.Back(p, fb);
            if (ce.Over(p, fb)) {gc ^= 6;}
          }
          if (c != 1) {
            // (behind a quarter's edge theta and phi have changed places)
            const bool ov = (b != 1) && ce.Over(p, fb);
            const int f = ov ? fc - 2 : fc;
            gc = ce.Back(x, f);
            if (ce.Over(x, f)) {gb ^= 6;}
            x = ce.Next(x, f);
            if (b != 1 && ce.g == TRK_CS) {
              const int64_t z = ce.Cell(x);
              on = (z != ce.Cell(ce.Next(p, fb)) && z != ce.Cell(ce.Next(p, fc)));
            }
          }
          on = on && !ce.Off(x);
        } else {
          on = (b == 1 && c == 1);
        }
        f_(b, c, x, on, gb, gc);
      }
    }
  }
  // the values at a line end and at an open side: as they came to the cell's middle
  KOKKOS_INLINE_FUNCTION
  void Ends(const TrkPos &p, Real (&s)[TRK_NW]) const {
    for (int e = 0; e < 9 && n1 > 1; ++e) {
      if (p.i == 0 && !m0) {s[e] = 2.0*s[9+e] - s[18+e];}
      if (p.i == n1 - 1 && !m1) {s[18+e] = 2.0*s[9+e] - s[e];}
    }
    for (int f = 2; f < 6 && (ce.op[0] || ce.op[1]); ++f) {
      if (one || !ce.Off(ce.Next(p, f))) {continue;}
      const int d = (f < 4) ? 3 : 1, g = (f & 1) ? -d : d;   // (inwards)
      for (int e = 0; e < TRK_NW; ++e) {
        if ((e/d) % 3 == ((f & 1) ? 2 : 0)) {s[e] = 2.0*s[e+g] - s[e+2*g];}
      }
    }
  }
  // Get's values without what light that crosses a clear cell takes off and without an opaque
  // cell's own way to them; returned: what these two can change of any of them at most.  (The
  // first is a mean of (E_n - E)+ e^-delta less the deepest cell's, both within the range of E
  // around the cell; the second is 1 - e^-t of what S and s E differ)
  template <class A>
  KOKKOS_INLINE_FUNCTION
  Real Near(const int64_t t, const TrkPos &p, const A &at, Real (&s)[TRK_NW], Real &r) const {
    const TrkHolds c0 = at(t);
    Real w[TRK_NW], lo = 0.0, hi = 0.0, D = 0.0, o = 0.0, g = Kokkos::fabs(c0.g);
    Around(p, [&](const int b, const int c, const TrkPos &x, const bool on, const int,
                  const int) {
      for (int a = 0; a < 3; ++a) {
        const int e = 9*a + 3*b + c, ii = p.i + a - 1;
        w[e] = s[e] = 0.0;
        if (!on || ii < 0 || ii >= n1) {continue;}
        const TrkHolds y = Column(at, x, ii);
        const Real v = y.s - c0.s;
        w[e] = TrkNodeW(y.chi, 0.5*hr(ii));
        s[e] = w[e]*v;
        lo = Kokkos::fmin(lo, v);
        hi = Kokkos::fmax(hi, v);
        D = Kokkos::fmax(D, 1.0/w[e]);
        o = Kokkos::fmax(o, Kokkos::fabs(y.o - c0.o));
        g = Kokkos::fmax(g, Kokkos::fabs(y.g));
      }
    });
    for (int d = 1; d <= 9; d *= 3) {
      for (int e = 0; e < TRK_NW; ++e) {
        const int m = (e/d) % 3;
        if (m != 1) {
          const int n = e + (1 - m)*d;
          w[e] += w[n];
          s[e] += s[n];
        }
      }
    }
    for (int e = 0; e < TRK_NW; ++e) {s[e] *= c0.g/w[e];}
    Ends(p, s);
    r = g*(hi - lo);
    // (an end's value: up to three of the others)
    return 3.0*(Kokkos::fmin(D, 1.0)*r + Kokkos::fmin(c0.chi*hr(p.i), 1.0)*(o + 2.0*r));
  }
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Get(const int64_t t, const TrkPos &p, const A &at, Real (&s)[TRK_NW]) const {
    const TrkHolds c0 = at(t);
    Real wm[TRK_NW], sm[TRK_NW], gm[TRK_NW];   // of delta, delta (S - s E), delta s
    Real en[TRK_NW], w1[TRK_NW], de[TRK_NW], ex[TRK_NW];   // (a cell's own E, 1/delta, delta,
    Real clear = 0.0;                                      // e^-delta; the largest of these)
    float up[TRK_NW][3];   // (its rise towards the place, along an axis it lies in the middle of
                           // to the high side)
    Real w[TRK_NW];   // sums of 1/delta, S/delta
    Around(p, [&](const int b, const int c, const TrkPos &x, const bool on, const int gb,
                  const int gc) {
      for (int a = 0; a < 3; ++a) {
        const int e = 9*a + 3*b + c, i_ = p.i + a - 1;
        const int ii = !per ? i_ : ((i_ < 0) ? n1 - 1 : ((i_ == n1) ? 0 : i_));
        w[e] = s[e] = wm[e] = sm[e] = gm[e] = 0.0;
        en[e] = w1[e] = 0.0;
        if (!on || ii < 0 || ii >= n1) {continue;}
        const TrkHolds y = Column(at, x, ii);
        w[e] = TrkNodeW(y.chi, 0.5*hr(ii));
        s[e] = w[e]*(y.s - c0.s);
        wm[e] = 1.0/w[e];
        gm[e] = wm[e]*y.g;
        sm[e] = wm[e]*(y.o - c0.o) - gm[e]*(y.s - c0.s);
        en[e] = y.s - c0.s;
        w1[e] = w[e];
        de[e] = wm[e];
        ex[e] = Kokkos::exp(-de[e]);
        clear = Kokkos::fmax(clear, ex[e]);
        up[e][0] = (a == 2) ? -y.u[0] : y.u[0];
        up[e][1] = (gb & 1) ? y.u[gb/2] : -y.u[gb/2];
        up[e][2] = (gc & 1) ? y.u[gc/2] : -y.u[gc/2];
      }
    });
    for (int d = 1; d <= 9; d *= 3) {   // (a side takes in the middle: phi, theta, r)
      for (int e = 0; e < TRK_NW; ++e) {
        const int m = (e/d) % 3;
        if (m != 1) {
          const int o = e + (1 - m)*d;
          w[e] += w[o];
          s[e] += s[o];
          wm[e] += wm[o];
          sm[e] += sm[o];
          gm[e] += gm[o];
        }
      }
    }
    // Light that only crosses a clear cell does not fall on an opaque one beside it: what a cell
    // is brighter at the place (E_n there, by its own Rise) than the gas (the E_n by the depths
    // themselves) counts there less the share that crosses it and not the deepest cell at the
    // place, e^-delta - e^-D.  Nothing where E is linear in depth, whatever the depths, and
    // between cells alike in depth.  E_n stays between the least and the greatest E of the
    // cells at the place: at an edge or a corner the rises along two or three axes add up, at
    // a front to more than any cell there holds.  (E at the centres in place of E_n: up to .5 %
    // of the flux where the hotter one of two cells ~4 deep is the thinner.)  One value for all
    // cells there.  (clear 0: no light crosses any of them)
    for (int e = 0; clear > 0.0 && e < TRK_NW; ++e) {
      const int a[3] = {e/9, (e/3) % 3, e % 3};
      Real D = 0.0, m = 0.0, r = 0.0, o = 0.0, g = 0.0, lo = 1.0e300, hi = -1.0e300;
      for (int l = 0; l < 3; ++l) {   // (the range of the E_n; the gas's E; the sum)
        for (int z = 0; z < 8; ++z) {   // (its cells: along each axis the side's, the middle's)
          if (((z & 4) && a[0] == 1) || ((z & 2) && a[1] == 1) || ((z & 1) && a[2] == 1)) {
            continue;
          }
          const int n = 9*((z & 4) ? 1 : a[0]) + 3*((z & 2) ? 1 : a[1]) + ((z & 1) ? 1 : a[2]);
          if (!(w1[n] > 0.0)) {continue;}
          if (l == 0) {
            lo = Kokkos::fmin(lo, en[n]);
            hi = Kokkos::fmax(hi, en[n]);
            continue;
          }
          Real v = en[n];
          for (int d = 0; d < 3; ++d) {
            if (a[d] != 1) {v += ((z & (4 >> d)) && a[d] == 0) ? -up[n][d] : up[n][d];}
          }
          v = Kokkos::fmin(Kokkos::fmax(v, lo), hi);
          if (l == 1) {
            if (de[n] > D) {
              D = de[n];
              g = ex[n];
            }
            m += de[n];
            r += de[n]*v;
          } else {
            o += Kokkos::fmax(v - r, 0.0)*w1[n]*(ex[n] - g);
          }
        }
        if (l == 1) {r /= m;}
      }
      s[e] -= o;
    }
    for (int e = 0; e < TRK_NW; ++e) {s[e] /= w[e];}
    Ends(p, s);
    const Real q = -Kokkos::expm1(-c0.chi*hr(p.i));
    for (int e = 0; e < TRK_NW; ++e) {   // (of what is shared to the cell's S)
      const Real y = c0.g*s[e];
      s[e] = y + q*((sm[e] + gm[e]*s[e])/wm[e] - y);
    }
  }
  // one over the depths from cell t at p to the six neighbours' centres, those over
  // t_a + t_b (VetKirch; no cell there: 1), of the gas own(cell)
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Depths(const int64_t t, const TrkPos &p, const A &own, float (&ph)[6]) const {
    auto gas = [&](const TrkPos &x) {return own(one ? ce.Cell(x)/ce.n : ce.Cell(x));};
    auto side = [&](const TrkPos &x) {   // (as column: finer cells by their mean)
      TrkPos a = x;
      const int n0 = ce.sh(p.i).n2, n2 = ce.sh(x.i).n2;
      if (n2 <= n0) {
        a.j = x.j/(n0/n2);
        a.k = x.k/(n0/n2);
        return gas(a);
      }
      const int q = n2/n0;
      TrkGas o = {0.0, 0.0, 0.0};
      for (int b = 0; b < q*q; ++b) {
        a.j = x.j*q + b/q;
        a.k = x.k*q + b % q;
        const TrkGas e = gas(a);
        o.x += e.x/(q*q);
        o.d += e.d/(q*q);
        o.s += e.s/(q*q);
      }
      return o;
    };
    const TrkGas g0 = own(t);
    const Real o0 = kap(g0.d, g0.s);
    for (int f = 0; f < 6; ++f) {
      ph[f] = 1.0f;
      TrkPos x = p;
      Real h0 = 1.0, h1 = 1.0;   // (in one shell the widths are alike)
      if (f < 2) {
        x.i = p.i + 2*f - 1;
        if (per) {x.i = (x.i + n1) % n1;}
        if (x.i < 0 || x.i >= n1) {continue;}
        h0 = hr(p.i);
        h1 = hr(x.i);
      } else {
        if (one) {continue;}
        x = ce.Next(p, f);
        if (ce.Off(x)) {continue;}
      }
      const TrkGas g = (f < 2) ? side(x) : gas(x);
      ph[f] = static_cast<float>(1.0/VetKirch(kap, {g0.d, g0.s, g0.x - g0.d, o0},
         {g.d, g.s, g.x - g.d, (g.d == g0.d) ? o0 : kap(g.d, g.s)}, h0*exp(g0.x), h1*exp(g.x)));
    }
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn DvceArray1D<float> TrkRises
//! \brief n floats for TrkSharer::Rise while the shared values are made: in the store of the
//! batch's light, which holds none then, before the shared values if they lie in it (TrkWindow)

static DvceArray1D<float> TrkRises(TrkData &D, const int64_t n) {
  float *q = reinterpret_cast<float *>(D.q.data()), *w = D.nw.data();
  int64_t m = D.q.size()*(sizeof(TrkReal)/sizeof(float));
  if (std::less_equal<float *>()(q, w) && std::less<float *>()(w, q + m)) {m = w - q;}
  if (n <= m) {return DvceArray1D<float>(q, n);}
  if (static_cast<int64_t>(D.ri.size()) < n) {
    D.ri = DvceArray1D<float>();
    D.ri = DvceArray1D<float>("trk_ri", n);
  }
  return D.ri;
}

//----------------------------------------------------------------------------------------
//! \fn void TrkEmpty
//! \brief [D.it, D.iz): the shells whose light does not feel the values the cells share.  There
//! the walk and the tallies are those of the cell's own linear S (Wall) and no values are made.
//! By a crossing of length l that changes the light, over E, by less than chi l times
//!   the most that S' differs from the cell's own linear S at any of the 27 places,
//!   |phi - 1| (E + S), phi the depth's factors,
//!   and of either past state the most that S - S_V differs from the cell's own, and phi_V;
//! and what the tallies take off J for S's shape by chi l times the range of S around the cell.
//! The largest of all this in any cell of a shell, now, from the values themselves (Near, Depths),
//! times the longest way that a line can have in the shells, in and out: over all of them less
//! than ray_cut_err, the error the ray cut leaves at the thick end, for every line.  Of the rows
//! of shells for which this holds, the longest.  Left out: chi l squared, and the digits of the
//! sums themselves.  One cell is enough to show that a shell is not in such a row: some cells of
//! each first, then all those of the shells that are left

void TrkEmpty(TrkData &D, const bool dop, const Real err, const int verbose) {
  if (D.kd == 0 || D.per || D.mir[1]) {return;}
  const int n1 = D.n1, n3 = D.n3;
  const TrkSharer sh(D);
  const TrkCells ce = D.ce;
  auto cs = D.cs;
  auto gd = D.gd;
  auto eg = D.eg;
  auto rt = D.rt;
  auto be = D.be;
  auto gs = D.gs;
  const int64_t ne = D.nge;
  const bool td = (rt.size() > 0);
  const int ns = (!td || D.qr == 0.0) ? 1 : ((D.wv != 0.0 && !D.one) ? 3 : 2);
  // (not the first shell walked: a line that starts there has S's slope over the cell's depth)
  const int lo = std::max(D.ic, 0) + 1;
  // (r: of what changes the light along a line; b: of what the cell's own tally takes off.
  // Every rank has all cells: each looks at its part of the slots so, every st-th cell)
  Kokkos::View<Real *[2], DevMemSpace> top("trk_thin", D.nc);
  DvceArray1D<int> so("trk_slots", D.nc);
  auto hso = Kokkos::create_mirror_view(so);
  auto look = [&](const int64_t nso, const int st) {
  Kokkos::deep_copy(DevExeSpace(), so, hso);
  const int64_t c0 = nso*n3/st*D.me/D.nr, c1 = nso*n3/st*(D.me + 1)/D.nr;
  Kokkos::parallel_for("trk_thin", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(c0, c1),
  KOKKOS_LAMBDA(const int64_t w_) {
    const int64_t t = static_cast<int64_t>(so(w_*st/n3))*n3 + w_*st % n3;
    const TrkPos p = sh.Pos(t);
    if (ce.Off(p)) {return;}
    auto hold = [&](const int64_t c, const int q) {
      TrkHolds y = {cs(c).chi, eg(ne*c), cs(c).s, eg(ne*c+1), {0.0, 0.0, 0.0}};
      if (q > 0) {
        const TrkRate z_ = rt(c);
        const TrkWas &z = (q == 1) ? z_.a : z_.b;
        y.chi *= 1 - static_cast<TrkReal>(z.g[2]);
        y.s *= 1 - static_cast<TrkReal>(z.g[0]);
        y.o *= 1 - static_cast<TrkReal>(z.s);
        y.g -= z.g[1];
      }
      return y;
    };
    const TrkCell x = cs(t);
    const TrkSlope g = gd(t);
    const Real E = eg(ne*t);
    Real v[TRK_NW], y[TRK_NW], d = 0.0, r = 0.0, o = 0.0, f = 0.0, X = x.chi;
    for (int q = 0; q < ns; ++q) {
      Real z;
      auto at = [&](const int64_t c) {return hold(c, q);};
      o += sh.Near(t, p, at, y, z);
      r = Kokkos::fmax(r, z);
      Real u = 0.0;
      for (int e = 0; e < TRK_NW; ++e) {
        const Real l = (e/9 - 1)*g.a + ((e/3) % 3 - 1)*g.b + (e % 3 - 1)*g.c;
        u = Kokkos::fmax(u, Kokkos::fabs(y[e] - ((q == 0) ? l : v[e])));
        if (q == 0) {v[e] = y[e];}
      }
      d += u;
      float ph[6];
      sh.Depths(t, p, [&](const int64_t c) {
        if (!td) {return TrkGas{log(static_cast<Real>(cs(c).chi)), eg(ne*c+2), eg(ne*c+3)};}
        const Real a = gs(6*c + 2*q), b = gs(6*c + 2*q + 1);
        return TrkGas{log(at(c).chi), log(a), 4.0*log(b)};
      }, ph);
      u = 0.0;
      for (int e = 0; e < 6; ++e) {
        u = Kokkos::fmax(u, Kokkos::fabs(1.0/static_cast<Real>(ph[e]) - 1.0));
      }
      f += (td && q == 0) ? 3.0*u : u;   // (with the lag, the light before less that now)
      X = Kokkos::fmax(X, at(t).chi);
    }
    // (chi gamma (1 - n.b) and S/(gamma (1 - n.b))^4 of a moving cell)
    const TrkVec vb = be(t);
    const Real b2 = dop ? sqrt(static_cast<Real>(vb.a)*vb.a + static_cast<Real>(vb.b)*vb.b +
                               static_cast<Real>(vb.c)*vb.c) : 0.0;
    const Real w = (1.0 + b2)/((1.0 - b2)*(1.0 - b2)*(1.0 - b2)*(1.0 - b2));
    const Real a = w*w*X/E, s = Kokkos::fabs(static_cast<Real>(x.s));
    const Real l0 = a*(d + o + f*(E + s)), l1 = a*(r + o + f*(E + s));
    const int c = static_cast<int>(t/n3);
    // (no light, or no number: never thin)
    const bool ok = (E > 0.0 && l0 < 1.0e300 && l1 < 1.0e300);
    const Real m0 = ok ? l0 : 1.0e300, m1 = ok ? l1 : 1.0e300;
    if (m0 > top(c,0)) {Kokkos::atomic_max(&top(c,0), m0);}
    if (m1 > top(c,1)) {Kokkos::atomic_max(&top(c,1), m1);}
  });
  };
  // The longest way in shell k of a line whose nearest place to the centre lies in shell j <= k: a
  // line that touches shell j's high face (k > j), its low one (k = j).  A box: the flattest line's
  const bool box = (ce.g == TRK_CART);
  const Real mu = box ? D.mu : 1.0;
  auto way = [&](const int j, const int k) {
    if (box) {return (D.rf[k+1] - D.rf[k])/mu;}
    const Real q = D.rf[(k == j) ? j : j + 1], q2 = q*q;
    return 2.0*(std::sqrt(std::max(D.rf[k+1]*D.rf[k+1] - q2, 0.0)) -
                std::sqrt(std::max(D.rf[k]*D.rf[k] - q2, 0.0)));
  };
  // (ray_cut_err = 0: no cut there either)
  const Real eps = std::max(err, 0.5*std::numeric_limits<float>::epsilon());
  std::vector<Real> s(n1, 0.0), x(2*n1, 0.0);
  Real *y = x.data() + n1;
  auto b = Kokkos::create_mirror_view(top);
  for (const int st : {61, 1}) {
    int64_t n = 0;
    for (int i = lo; i < n1; ++i) {   // (fits below: false for it whatever the others show)
      const Real l = way(i, i);
      if (!(y[i]*l < eps) || x[i]*l > 1.000001*eps) {continue;}
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {hso(n++) = c;}
    }
    if (n == 0) {break;}
    look(n, st);
    Kokkos::deep_copy(b, top);
    for (int i = lo; i < n1; ++i) {
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
        x[i] = std::max(x[i], b(c,0));
        y[i] = std::max(y[i], b(c,1));
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, x.data(), 2*n1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  }
  // the most shells in a row [it, iz): for every end z how far down, a, the lines' sums s of
  // [a, z) stay below it
  auto fits = [&](const int i) {
    if (!(y[i]*way(i, i) < eps)) {return false;}
    for (int j = i; j >= 0; --j) {
      if (!(s[j] + x[i]*way(j, i) < eps)) {return false;}
    }
    return true;
  };
  int it = n1, iz = n1;
  for (int z = n1, a = n1; z > lo; --z) {
    a = std::min(a, z);
    for (; a > lo && fits(a - 1); --a) {
      for (int j = 0; j < a; ++j) {s[j] += x[a-1]*way(j, a - 1);}
    }
    if (z - a > iz - it) {it = a; iz = z;}
    if (a < z) {
      for (int j = 0; j < z; ++j) {s[j] -= x[z-1]*way(j, z - 1);}
    }
  }
  D.it = it;
  D.iz = iz;
  if ((D.rgt != it || D.rgz != iz) && D.me == 0 && verbose > 0) {
    std::printf("<rad_vet> ray_trk: in shells %d .. %d of %d the light does not feel the shared "
                "values\n", D.i0 + it, D.i0 + iz - 1, D.i0 + n1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkNodes
//! \brief static light: the values of S that the cells share (TrkNodeW), of every cell of the
//! star (each rank holds them all: no exchange).  Between shells of finer and coarser
//! columns a cell sees the finer ones' mean, so there the two sides' values differ; at a
//! pole an edge is shared with the cell across it, not by all around it; at a corner of the
//! cube three cells touch.  The shell-mean star (kd = 0): along r alone.  Beyond a mirror
//! at an x1 end lies the cell itself, beyond a periodic one the other end's shell, beyond an
//! open end or side nothing.
//! E (D.eg) is shared, a cell's S follows it by its dS/dE (sc_trk_face.cpp)

void TrkNodes(TrkData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  // (of the cells whose values are read alone: in what the arena has left, or on their own)
  const int64_t nu = static_cast<int64_t>(D.hs[D.Nodes()].c0)*D.n3;
  auto hold = [&](DvceArray1D<float> &a, DvceArray1D<float> &own, const char *nm,
                  const int64_t n, const int64_t at) {
    if (at + n <= static_cast<int64_t>(D.rm.size())) {
      a = DvceArray1D<float>(D.rm.data() + at, n);
      return;
    }
    const int64_t m = own.size();
    if (m < n || m > n + n/4) {
      a = own = DvceArray1D<float>();
      own = DvceArray1D<float>(Kokkos::view_alloc(std::string(nm),
                                                  Kokkos::WithoutInitializing), n);
    }
    a = DvceArray1D<float>(own.data(), n);
  };
  hold(D.dp, D.dpw, "trk_dp", 6*nu, 0);
  hold(D.nw, D.nww, "trk_nw", TRK_NW*nu, 6*nu);
  D.nw0 = 0;
  D.nws = TRK_NW;
  const TrkSharer sh(D);
  auto cs = D.cs;
  auto be = D.be;
  auto nw = D.nw;
  auto eg = D.eg;
  auto hr = D.hr;
  const int n1 = D.n1, n3 = D.n3;
  const TrkCells ce = D.ce;
  const int64_t ne = D.nge;
  const int64_t nr = D.per ? nt : static_cast<int64_t>(D.hs[std::min(D.Nodes() + 1, n1)].c0)*n3;
  auto dp = D.dp;
  const DvceArray1D<float> us = TrkRises(D, 3*nt);
  Kokkos::parallel_for("trk_rise", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nr),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    float u[3] = {0.0f, 0.0f, 0.0f};
    if (!sh.ce.Off(p)) {
      sh.Rise(t, p, [&](const int64_t c) {
        const TrkCell o = cs(c);
        return TrkHolds{o.chi, eg(ne*c), o.s, eg(ne*c+1), {0.0, 0.0, 0.0}};
      }, u);
    }
    for (int d = 0; d < 3; ++d) {us(3*t+d) = u[d];}
  });
  Kokkos::parallel_for("trk_nodes", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nu),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    if (sh.ce.Off(p)) {   // (outside a box's open sides: lines cross these places too; the
                          // memory is the build's, what another left in it)
      for (int e = 0; e < TRK_NW; ++e) {nw(TrkNodeNum(t, e, n3)) = 0.0f;}
      for (int f = 0; f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = 1.0f;}
      return;
    }
    auto at = [&](const int64_t c) {
      const TrkCell o = cs(c);
      return TrkHolds{o.chi, eg(ne*c), o.s, eg(ne*c+1), {us(3*c), us(3*c+1), us(3*c+2)}};
    };
    float ph[6];
    sh.Depths(t, p, [&](const int64_t c) {
      const TrkCell y = cs(c);
      return TrkGas{log(static_cast<Real>(y.chi)), eg(ne*c+2), eg(ne*c+3)};
    }, ph);
    for (int f = 0; f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = ph[f];}
    Real s[TRK_NW];
    sh.Get(t, p, at, s);
    Real f = 1.0;
    if (dop) {
      const TrkVec b = be(t);
      const Real g = 1.0/(static_cast<Real>(b.d)*b.d);
      f = g*g;
    }
    const Real lo = -(1.0 - 1.0e-6)*cs(t).s;
    for (int e = 0; e < TRK_NW; ++e) {
      nw(TrkNodeNum(t, e, n3)) = static_cast<float>(f*Kokkos::fmax(s[e], lo));
    }
  });
}

namespace {
// what a cell shares (TrkHolds) in state q: 0 now, 1, 2 the past ones
struct TrkPast {
  DvceArray1D<TrkCell> cs;
  DvceArray1D<Real> eg;
  DvceArray1D<TrkRate> rt;
  KOKKOS_INLINE_FUNCTION TrkHolds operator()(const int64_t c, const int q) const {
    TrkHolds y = {cs(c).chi, eg(2*c), cs(c).s, eg(2*c+1), {0.0, 0.0, 0.0}};
    if (q > 0) {
      const TrkRate r = rt(c);
      const TrkWas &z = (q == 1) ? r.a : r.b;
      y.chi *= 1 - static_cast<TrkReal>(z.g[2]);
      y.s *= 1 - static_cast<TrkReal>(z.g[0]);
      y.o *= 1 - static_cast<TrkReal>(z.s);
      y.g -= z.g[1];
    }
    return y;
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkNodesOf
//! \brief old light: the shared values (TrkNodes) of the cells of the shells [i0,
//! i1), from D.nw0 on, and what they are above those of the two past states, each of its own E,
//! dS/dE and chi (TrkRate) by the same rule: 0 to the last bit in a cell that has not changed
//! and whose neighbours have not.  all: each rank those of its part of the slots, then every
//! rank has them all (a card makes them slower than the others' reach it)

void TrkNodesOf(TrkData &D, const bool dop, const int i0, const int i1, const bool all) {
  constexpr int nv = TRK_NTD;
  D.nws = nv;
  const TrkSharer sh(D);
  auto gs = D.gs;
  auto cs = D.cs;
  auto co = D.co;
  auto rt = D.rt;
  auto nw = D.nw;
  auto eg = D.eg;
  const int ns = (D.qr == 0.0) ? 1 : ((D.wv != 0.0 && !D.one) ? 3 : 2);
  const int64_t n = D.n3, w0 = D.nw0;
  const TrkPast hold = {cs, eg, rt};
  // (Rise: of these shells and the ones beside them)
  const int j0 = D.per ? 0 : std::max(i0 - 1, 0), j1 = D.per ? D.n1 : std::min(i1 + 1, D.n1);
  const int64_t r0 = D.hs[j0].c0*n, r1 = D.hs[j1].c0*n;
  const DvceArray1D<float> us = TrkRises(D, 3*ns*(r1 - r0));
  Kokkos::parallel_for("trk_rise_td", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(r0, r1),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    for (int q = 0; q < ns; ++q) {
      float u[3] = {0.0f, 0.0f, 0.0f};
      if (!sh.ce.Off(p)) {sh.Rise(t, p, [&](const int64_t c) {return hold(c, q);}, u);}
      for (int d = 0; d < 3; ++d) {us(3*((t - r0)*ns + q) + d) = u[d];}
    }
  });
  std::vector<int64_t> o_;   // (the ranks' slots)
  const int64_t s0 = D.hs[i0].c0, s1 = D.hs[i1].c0;
  for (int r = 0; r <= D.nr; ++r) {o_.push_back(s0 + (s1 - s0)*r/D.nr);}
  Kokkos::parallel_for("trk_nodes_td", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>((all ? o_[D.me] : s0)*n,
                                                   (all ? o_[D.me+1] : s1)*n),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    const int64_t o = ((t - w0)/n*nv)*n + t % n;   // (a slot's lanes side by side)
    for (int e = 0; e < nv; ++e) {nw(o + e*n) = (e < TRK_NT) ? 0.0f : 1.0f;}
    if (sh.ce.Off(p)) {return;}
    const TrkOne x = co(t);   // (its S is S/gamma^4)
    Real v[TRK_NW];
    for (int q = 0; q < ns; ++q) {
      auto at = [&](const int64_t c) {
        TrkHolds y = hold(c, q);
        for (int d = 0; d < 3; ++d) {y.u[d] = us(3*((c - r0)*ns + q) + d);}
        return y;
      };
      // (of rho and T as held, floats: a cell that has not changed gives the same bits)
      float ph[6];
      sh.Depths(t, p, [&](const int64_t c) {
        const Real d = gs(6*c + 2*q), tg = gs(6*c + 2*q + 1);
        return TrkGas{log(at(c).chi), log(d), 4.0*log(tg)};
      }, ph);
      // (a past not asked for: as now)
      for (int l = q; l < ((q == ns - 1) ? 3 : q + 1); ++l) {
        for (int f = 0; f < 6; ++f) {nw(o + (TRK_NT + 6*l + f)*n) = ph[f];}
      }
      Real s[TRK_NW];
      sh.Get(t, p, at, s);
      TrkWas z;
      if (q > 0) {z = (q == 1) ? rt(t).a : rt(t).b;}
      Real f = 1.0;
      if (dop) {
        for (int a = 0; a < 3; ++a) {
          const Real u = static_cast<Real>(x.b[a]) - z.b[a];
          f -= u*u;
        }
        f *= f;
      }
      const Real lo = -(1.0 - 1.0e-6)*x.s*(1.0 - z.s);
      for (int e = 0; e < TRK_NW; ++e) {
        const Real y = Kokkos::fmax(f*s[e], lo);
        if (q == 0) {v[e] = y;}
        nw(o + (q*TRK_NW + e)*n) = static_cast<float>((q == 0) ? y : v[e] - y);
      }
    }
  });
  if (!all) {return;}
  for (int64_t &r : o_) {r = (r*n - w0)*nv;}
  TrkAll(nw, o_, D);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkWindow
//! \brief TrkNodesOf for batch ib: its shells and one more each side (a crossing asks the next one
//! for S at their face), in the end of the store of the batch's light (TrkRanges leaves room;
//! what goes between the ranks lies elsewhere).  The next batch keeps those of its own shells.
//! Every pair of leaves and both ways ask for the same shells again: where all of them fit
//! (TrkRanges: D.nt) they are made once a pass, those below the thin shells and those above
//! them one after the other, by all ranks together if each makes them so (a pass has no other
//! exchange before its end)

void TrkWindow(TrkData &D, const bool dop, const int ib) {
  const TrkRange &g = D.rg[ib];
  const bool all = (D.nt.size() > 0);
  const int b1 = D.Below(), a0 = D.Above(), n1 = D.n1;
  const bool made = all && D.wi[0] == D.nti && D.wi[1] == b1;
  if (ib == 0) {
    bool any = false;
    for (const TrkRange &r : D.rg) {any = any || !r.thin;}
    int j = (all && any && !made);
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1 && D.kd != 0) {
      MPI_Allreduce(MPI_IN_PLACE, &j, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    }
#endif
    D.join = (j == 1 && D.nr > 1 && D.kd != 0);
  }
  if (g.thin) {   // (its light may lie where the last window was)
    if (!all) {D.wi[0] = D.wi[1] = -1;}
    return;
  }
  const int64_t n3 = D.n3;
  if (all) {
    const int64_t c = D.hs[D.nti].c0, cu = D.hs[a0].c0 - (D.hs[b1].c0 - c);
    D.nw = D.nt;
    D.nws = TRK_NTD;
    if (!made) {
      D.nw0 = c*n3;
      TrkNodesOf(D, dop, D.nti, b1, D.join);
      if (a0 < n1) {
        D.nw0 = cu*n3;
        TrkNodesOf(D, dop, a0, n1, D.join);
      }
      D.wi[0] = D.nti;
      D.wi[1] = b1;
    }
    D.nw0 = ((g.i0 >= a0) ? cu : c)*n3;
    return;
  }
  const int i0 = g.w0, i1 = g.w1;
  if (D.wi[0] == i0 && D.wi[1] == i1) {return;}
  const int64_t n = static_cast<int64_t>(D.hs[i1].c0 - D.hs[i0].c0)*n3*TRK_NTD;
  const int64_t at = D.nq*static_cast<int64_t>(sizeof(Real)/sizeof(float)) - n;
  D.nw = DvceArray1D<float>(reinterpret_cast<float *>(D.q.data()) + at, n);
  D.nw0 = static_cast<int64_t>(D.hs[i0].c0)*n3;
  TrkNodesOf(D, dop, i0, i1, false);
  D.wi[0] = i0;
  D.wi[1] = i1;
}

// the crossings in cells where the shared values are approximate (TrkNodes)
void TrkNodesCount(const TrkData &D) {
  auto sg = D.sg;
  auto sl = D.ce.sl;
  auto sh = D.ce.sh;
  const int n1 = D.n1, g = D.ce.g, w0 = D.ce.w[0], w1 = D.ce.w[1];
  int64_t n[3] = {0, 0, 0};
  Kokkos::parallel_reduce("trk_nodes_n", Kokkos::RangePolicy<DevExeSpace,
                          Kokkos::IndexType<int64_t>>(0, sg.size()),
  KOKKOS_LAMBDA(const int64_t s, int64_t &a, int64_t &b, int64_t &c) {
    const TrkSlt p = sl(sg(s).c);
    const int m = sh(p.i).n2;
    a += (p.i > 0 && sh(p.i-1).n2 != m) || (p.i < n1 - 1 && sh(p.i+1).n2 != m);
    b += (g != TRK_CS) && ((p.j == 0 && w0 == 2) || (p.j == m - 1 && w1 == 2));
    c += (g == TRK_CS) && (p.j == m/2 - 1 && p.k == m/2 - 1);
  }, n[0], n[1], n[2]);
  const Real x = 100.0/std::max<Real>(sg.size(), 1.0);
  std::printf("<rad_vet> tracks: %lld crossings a lane; %% of them in cells beside "
              "another layer %.4f, at a pole %.4f, at the cube's corners %.4f\n",
              static_cast<long long>(sg.size()), n[0]*x, n[1]*x, n[2]*x);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPack
//! \brief the cells as the walk and the tallies read them (TrkOne), S about their crossings'
//! mean place (TrkPlace), and with it the past states' S (TrkWas): (S - S_V less the change of
//! what the place takes off)/(the new S)

void TrkPack(TrkData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  auto co = D.co;
  const TrkPlace pl = D.pl;
  auto rt = D.rt;
  const bool wall = D.wall;
  const bool old = (D.qr != 0.0 && rt.size() > 0) && !wall;   // (wall: S_c is the cell's)
  const int n3 = D.n3;
  Kokkos::parallel_for("trk_pack", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nt),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkCell c = cs(t);
    const TrkSlope g = gd(t);
    TrkOne o = {c.chi, c.s, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}};
    Real f = 1.0;
    if (dop) {
      const TrkVec b = be(t);
      const Real w = 1.0/(static_cast<Real>(b.d)*b.d);
      f = w*w;
      o.chi = c.chi*b.d;
      o.s = c.s*f;
      o.b[0] = static_cast<float>(b.a);
      o.b[1] = static_cast<float>(b.b);
      o.b[2] = static_cast<float>(b.c);
    }
    o.g[0] = static_cast<float>(f*g.a);
    o.g[1] = static_cast<float>(f*g.b);
    o.g[2] = static_cast<float>(f*g.c);
    const int s = t/n3;
    const Real s0 = o.s;
    Real X[3];
    pl(s, o.b, X);
    o.o = wall ? 0.0 : o.g[0]*X[0] + o.g[1]*X[1] + o.g[2]*X[2];
    o.s = s0 - o.o;
    if (old) {
      TrkRate y = rt(t);
      const Real i = (o.s > 0.0) ? 1.0/o.s : 0.0;
      y.a.s = static_cast<float>((s0*y.a.s - TrkShift(pl, s, o, X, y.a))*i);
      y.b.s = static_cast<float>((s0*y.b.s - TrkShift(pl, s, o, X, y.b))*i);
      rt(t) = y;
    }
    co(t) = o;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkCut
//! \brief the lines' parts below the ray cut

void TrkCut(TrkData &D, const int ic) {
  D.ic = ic;
}

//----------------------------------------------------------------------------------------
//! \fn void TrkHold
//! \brief the crossings that hold the lag (TrkPts) for the interval m, both stars'

// f(s, x, e) of a line's stretches (TrkPts): as many crossings each as fit into the length h
// (twice, in the lines' units; 1: every crossing its own) and into the largest one, mr, of
// their slots
template <class S, class R, class F>
KOKKOS_INLINE_FUNCTION
void TrkHoldLine(const S &sg, const R &mr, const int a, const int e, const TrkReal xu,
                 const int h, const F &f) {
  int l = 0, b = a, x0 = 0;
  for (int s = a; s < e; ++s) {
    const auto g = sg(s);
    const int n = 2*TrkLen(g.len, xu), o = mr(g.c), k = (o < h) ? o : h;
    if (s > a && (k <= 1 || l + n > k)) {
      f(b, x0, 2*x0 + l);
      b = s;
      x0 += l;
      l = 0;
    }
    l += n;
  }
  if (e > a) {f(b, x0, 2*x0 + l);}
}

void TrkHold(TrkData &D, const int m) {
  TrkPts P;
  P.m = m;
  P.k = (D.kp > 0 && m == 0) ? 1 : D.kp;   // (every crossing its own)
  const int hm = static_cast<int>(std::floor(std::pow(2.0, 0.25*m)));
  const TrkReal xu = D.xu;
  auto sg = D.sg;
  auto s0 = D.s0;
  // (a line turns against the radius within r, and the lag with it, however long c dt is; in
  // a box it does not turn)
  DvceArray1D<int> mr("trk_pr", D.nc);
  {
    auto h = Kokkos::create_mirror_view(mr);
    for (int i = 0; i < D.n1; ++i) {
      const Real y = D.hor * (D.rf[i] + D.rf[i+1])*xu;   // (2 hr_ r)
      const int k = (D.ce.g == TRK_CART) ? 1000000000 :
                    static_cast<int>(std::min(std::max(y, Real(1.0)), Real(1.0e9)));
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {h(c) = k;}
    }
    Kokkos::deep_copy(mr, h);
  }
  P.p0 = DvceArray1D<int>("trk_p0", D.nl + 1);
  auto p0 = P.p0;
  Kokkos::parallel_scan("trk_hold0", Kokkos::RangePolicy<DevExeSpace>(0, D.nl + 1),
  KOKKOS_LAMBDA(const int l, int &k, const bool last) {
    if (last) {p0(l) = k;}
    if (l == p0.extent_int(0) - 1) {return;}
    int c = 0;
    TrkHoldLine(sg, mr, s0(l), s0(l+1), xu, hm, [&](const int, const int, const int) {++c;});
    k += c;
  });
  int e = 0;
  Kokkos::deep_copy(e, Kokkos::subview(P.p0, D.nl));
  P.n = e;
  P.s = DvceArray1D<int>("trk_ps", e);
  P.x = DvceArray1D<int>("trk_px", e);
  P.e = DvceArray1D<int>("trk_pe", e);
  P.v = DvceArray1D<float>("trk_pv", e);
  P.w = DvceArray1D<float>("trk_pw", e);
  P.q = DvceArray1D<TrkSpan>("trk_pq", e);
  auto s_ = P.s, x_ = P.x, e_ = P.e;
  auto v_ = P.v, w_ = P.w;
  auto q_ = P.q;
  const int kp = P.k;
  Kokkos::parallel_for("trk_hold", Kokkos::RangePolicy<DevExeSpace>(0, D.nl),
  KOKKOS_LAMBDA(const int l) {
    int k = p0(l);
    TrkHoldLine(sg, mr, s0(l), s0(l+1), xu, hm, [&](const int s, const int x, const int y) {
      s_(k) = s;
      x_(k) = x;
      e_(k++) = y;
    });
    for (int j = p0(l); j < k; ++j) {
      const int b = (j + 1 < k) ? s_(j+1) : s0(l+1);
      Real v = 0.0, w = 0.0;
      int X = x_(j);
      for (int i = s_(j); i < b; ++i) {
        const int n = TrkLen(sg(i).len, xu);
        const Real z = 2*(X + n) - e_(j);
        X += 2*n;
        v += n;
        w += n*z*z;
      }
      // (0: a stretch of no length, where a line passes from cell to cell through an edge, as
      // a box's lines at 45 degrees do: it holds no lag)
      v_(j) = (v > 0.0) ? static_cast<float>(1.0/v) : 0.0f;
      w_(j) = (b - s_(j) > 1 && w > 0.0) ? static_cast<float>(1.0/w) : 0.0f;
      const int ca = sg(s_(j)).c, cb = sg(b-1).c;
      q_(j) = {s_(j), b - 1, e_(j), (ca > cb) ? ca : cb, v_(j), w_(j), 0, 0.0f};
      // (X: twice its length on by now)
      q_(j).u = (X > x_(j)) ? 0.5f*kp/static_cast<float>(X - x_(j)) : 0.0f;
    }
  });
  {   // (the rows)
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), P.q);
    std::vector<int> sh(D.nc);
    for (int i = 0; i < D.n1; ++i) {
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {sh[c] = i;}
    }
    P.up.assign(D.n1 + 1, 0);
    for (int j = 0; j < P.n; ++j) {++P.up[sh[h(j).c]];}
    for (int i = D.n1; i > 0; --i) {P.up[i-1] += P.up[i];}
    std::vector<int> at(P.up.begin() + 1, P.up.end());
    for (int j = 0; j < P.n; ++j) {h(j).p = at[sh[h(j).c]]++;}
    Kokkos::deep_copy(P.q, h);
  }
  int64_t n = P.n;
  P.na = n;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(&n, &P.na, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    MPI_Exscan(&n, &P.a0, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (D.me == 0) {P.a0 = 0;}
  }
#endif
  D.pt = P;
  D.nh = D.n3 + 1;
  D.ah = 0;
  D.rgc = -1;   // (the pieces know their places)
  if (D.mn != nullptr) {
    D.mn->pt = P;
    D.mn->nh = D.nh;
    D.mn->ah = D.n3;
    D.mn->rgc = -1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkRanges
//! \brief the batches (TrkRange) for the present ray cut: as many shells as the store holds
//! the light of, and the pieces of lines in each.  With old light the store (D.nqb) holds the
//! light, the crossings' mean S and the cells' shared values: those of all cells (TrkWindow)
//! if that saves more than its smaller batches cost, else those of each batch's own shells

// (their floats)
static int64_t TrkAllNodes(const TrkData &D, const int i0) {
  return static_cast<int64_t>(D.hs[std::max(D.Below(), i0)].c0 - D.hs[i0].c0 +
                              D.hs[D.n1].c0 - D.hs[D.Above()].c0)*D.n3*TRK_NTD;
}

void TrkRanges(TrkData &D) {
  const int64_t rl = static_cast<int64_t>(sizeof(TrkLight))*D.n3, re = sizeof(Real);
  const int64_t row0 = D.nq*re/rl;
  // (the store's parts: the light's rows, its mean S, all cells' values at the end)
  auto part = [&]() {
    if (!D.win || D.nqb == 0) {return;}
    TrkReal *q = D.q.data();
    const int64_t m = D.rgq*D.n3;
    D.qs = DvceArray1D<TrkReal>(D.rgw ? q + 3*m : q + D.nqs, D.rgw ? m : row0*D.n3);
    const int64_t n = TrkAllNodes(D, D.nti);
    D.nt = DvceArray1D<float>();
    if (D.rgw) {D.nt = DvceArray1D<float>(reinterpret_cast<float *>(q) +
                                          D.nqb*(re/static_cast<int64_t>(sizeof(float))) - n, n);}
  };
  const int it = std::min(D.it, D.n1), iz = std::min(D.iz, D.n1);
  if (D.rgc == D.ic && D.rgb == D.nqb && D.rgl == row0 && D.rgt == it &&
      D.rgz == iz) {part(); return;}
  D.rgc = D.ic; D.rgb = D.nqb; D.rgl = row0; D.rgt = it; D.rgz = iz;
  D.rg.clear();
  int64_t rows = row0;
  bool win = D.win;   // (the shared values lie in the light's part)
  const int n1 = D.n1, ic = std::min(D.ic, n1), nlf = D.lf.size() - 1;
  const int up = std::max(ic - 1, 0);   // (outwards: the exits of the shell below the cut)
  // the shells [a, b) and one more each side fit for every leaf both ways, with their cells'
  // shared values (TrkWindow) behind the light, in rows of it
  auto from = [&](const int a) {return (a == ic) ? up : a;};
  auto fit = [&](const int a, const int b) {
    int64_t n = 0, v = 0;
    for (int q = 0; q < 2*nlf; ++q) {
      const unsigned *e = &D.pe[q*(n1 + 1)];
      n = std::max(n, static_cast<int64_t>(e[b] - e[(q & 1) ? from(a) : a]));
    }
    if (win && (a < it || b > iz)) {
      const int64_t c = D.hs[std::min(b + 1, n1)].c0 - D.hs[std::max(from(a) - 1, 0)].c0;
      v = (c*TRK_NTD*static_cast<int64_t>(sizeof(float)) - 1)/
          static_cast<int64_t>(sizeof(TrkLight)) + 1;
    }
    return n + v <= rows;
  };
  // (two halves of a branch at once, below: they share a window)
  auto mate = [&](const int f) {
    return ((D.lo[D.me] + f) % 2 == 0) ? std::min(f + 2, nlf) : f + 1;
  };
  // the shells [lo, hi) in batches, from the top down
  using Part = std::pair<int, int>;
  auto cut = [&](const int lo, const int hi) {
    std::vector<Part> p;
    for (int b = hi, a; b > lo; b = a) {
      for (a = b - 1; a > lo && a != it && a != iz && fit(a - 1, b); ) {--a;}   // (thin ones apart)
      p.push_back({a, b});
    }
    return p;
  };
  if (D.win && D.nqb > 0) {
    D.nti = std::max(from(ic) - 1, 0);
    int64_t made = 0;   // (the cells whose values the windows of a pass make: a window for each
                        // range on the way in and out, the turn's once, for every two halves)
    auto num = [&]() {   // (-1: a shell alone does not fit)
      int n = 0;
      made = 0;
      for (const Part &p : cut(ic, n1)) {
        if (!fit(p.first, p.second)) {return -1;}
        const bool thin = (p.first >= it && p.first < iz);
        const int64_t c = thin ? 0 : static_cast<int64_t>(D.hs[std::min(p.second + 1, n1)].c0 -
                                     D.hs[std::max(from(p.first) - 1, 0)].c0)*D.n3;
        made += (p.first == ic) ? c : 2*c;
        ++n;
      }
      return n;
    };
    const int n0 = num();
    int64_t mw = 0;
    for (int f = 0; f < nlf; f = mate(f)) {mw += made;}
    win = false;
    rows = (D.nqb*re - TrkAllNodes(D, D.nti)*static_cast<int64_t>(sizeof(float)))/
           (rl + D.n3*static_cast<int64_t>(sizeof(TrkReal)));
    const int na = (rows > 0) ? num() : -1;
    // (a batch's launches cost about what the values of 1e4 cells do, .05 ms on an H200)
    const int64_t all = TrkAllNodes(D, D.nti)/TRK_NTD;
    if (na < 0 || (n0 >= 0 && all + int64_t{20000}*nlf*(na - n0) > mw)) {win = true; rows = row0;}
    if (D.me == 0 && D.whole != static_cast<int>(!win)) {
      std::printf("<rad_vet> ray_trk: the cells' shared values (%.2f GB of a store of %.2f) made "
                  "once %s, %d ranges of shells (otherwise %d)\n",
                  TrkAllNodes(D, D.nti)*sizeof(float)/1.0e9, D.nqb*re/1.0e9,
                  win ? "a range" : "a pass", win ? n0 : na, win ? na : n0);
      D.whole = !win;
    }
  }
  D.rgq = rows;
  D.rgw = D.win && !win;
  part();
  // way go of the leaves [f0, f1), shell range by shell range: they share a window
  auto put = [&](const std::vector<Part> &p, const int f0, const int f1, const int go) {
    for (size_t j = 0; j < p.size(); ++j) {
      const Part &r = p[go ? p.size() - 1 - j : j];
      const int a = go ? from(r.first) : r.first, w = std::max(from(r.first) - 1, 0);
      for (int f = f0; f < f1; ++f) {
        D.rg.push_back({f, go, a, r.second, D.pe[(2*f + go)*(n1 + 1) + a], 0, 0, false,
                        w, std::min(r.second + 1, n1), r.first >= it && r.first < iz});
      }
    }
  };
  {   // (two halves of a branch at once: no more open sums than one by one)
    std::vector<Part> p = cut(ic, n1);
    if (p.empty()) {p.push_back({n1, n1});}   // (the cut at the top: the exits below it)
    for (int f = 0, g; f < nlf; f = g) {
      g = mate(f);
      if (ic < n1) {put(p, f, g, 0);}
      put(p, f, g, 1);
    }
  }
  std::vector<char> z(nlf, 0);
  for (int b = static_cast<int>(D.rg.size()) - 1; b >= 0; --b) {
    if (!z[D.rg[b].f]) {D.rg[b].last = true;}
    z[D.rg[b].f] = 1;
  }
  D.nb = D.rg.size();
  // the pieces: along a way's part the shells do not turn, so a batch's are one run
  std::vector<int> q = {0};
  for (TrkRange &r : D.rg) {q.push_back(q.back() + 2*(D.lf[r.f+1] - D.lf[r.f]));}
  auto s0 = D.s0, tu = D.tu, tv = D.tv;
  auto sg = D.sg;
  const bool pts = (D.pt.p0.size() > 0);
  auto p0_ = D.pt.p0, ps = D.pt.s, px = D.pt.x;
  const TrkReal xu = D.xu;
  for (int fill = 0; fill < 2; ++fill) {
    int at = 0;
    if (fill == 1) {
      const int n = D.rg.empty() ? 0 : D.rg.back().p1;
      D.pc = DvceArray1D<TrkPiece>();
      D.pc = DvceArray1D<TrkPiece>("trk_pc", n);
    }
    auto pc = D.pc;
    for (TrkRange &r : D.rg) {
      const int l0 = D.lf[r.f], go = r.go, p0 = at;
      const int cc = D.hs[ic].c0, ca = std::max(D.hs[r.i0].c0, cc), cb = D.hs[r.i1].c0;
      int n = 0;
      Kokkos::parallel_scan("trk_piece", Kokkos::RangePolicy<DevExeSpace>(
                            0, 2*(D.lf[r.f+1] - l0)),
      KOKKOS_LAMBDA(const int t, int &k, const bool last) {
        const int l = l0 + t/2, d = t % 2, sa = s0(l), se = s0(l+1);
        // the part [x0, x1), walked from its j = 0 on
        const int x0 = (go == d) ? sa : (go ? tu(l) : tv(l));
        const int x1 = (go == d) ? (go ? tv(l) : tu(l)) : se;
        const int m = x1 - x0, st = d ? -1 : 1, b0 = d ? x1 - 1 : x0;
        // (j: the first whose shell is not before the range, and not in it)
        auto first = [&](const bool past) {
          int a = 0, b = m;
          while (a < b) {
            const int j = (a + b)/2, c = sg(b0 + st*j).c;
            const bool out = go ? c >= (past ? cb : ca) : c < (past ? ca : cb);
            if (out) {b = j;} else {a = j + 1;}
          }
          return a;
        };
        const int j0 = first(false), j1 = first(true);
        if (j1 <= j0) {return;}
        if (last && fill == 1) {
          const int s = b0 + st*j0;
          const bool way = (s == (d ? se - 1 : sa));
          const int kind = way ? 1 : ((go && sg(s - st).c < cc) ? 2 : 0);
          int x = 0, h = 0;
          if (pts) {   // (its stretch, then on to s)
            int a = p0_(l), b = p0_(l+1);
            while (b - a > 1) {
              const int q = (a + b)/2;
              if (ps(q) <= s) {a = q;} else {b = q;}
            }
            h = a;
            x = px(a) + TrkLen(sg(ps(a)).len, xu);
            for (int q = ps(a); q < s; ++q) {x += TrkLen(sg(q).len, xu) + TrkLen(sg(q+1).len, xu);}
          }
          pc(p0 + k) = TrkPiece{l, s, j1 - j0, 2*kind + d, x, h};
        }
        ++k;
      }, n);
      r.p0 = at;
      at += n;
      r.p1 = at;
    }
  }
  // the longest first: none of them is left to run alone at a batch's end, and the pieces of
  // a block of threads end together
  auto pc = D.pc;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc);
  std::vector<TrkPiece> x;
  std::vector<int> at;
  for (const TrkRange &r : D.rg) {
    int m = 0;
    for (int p = r.p0; p < r.p1; ++p) {m = std::max(m, h(p).n);}
    at.assign(m + 2, 0);
    for (int p = r.p0; p < r.p1; ++p) {++at[m - h(p).n + 1];}
    for (int q = 0; q <= m; ++q) {at[q+1] += at[q];}
    x.resize(r.p1 - r.p0);
    for (int p = r.p0; p < r.p1; ++p) {x[at[m - h(p).n]++] = h(p);}
    std::copy(x.begin(), x.end(), h.data() + r.p0);
  }
  Kokkos::deep_copy(pc, h);
}

// the mesh's own walk and tallies (sc_trk_walk.hpp)
void RadiationVet::TrkWalkOn(TrkData &D, const bool dop, const bool td, const int ib,
                             const bool first) {
  if (D.win && D.wall) {TrkWindow(D, dop, ib);}
  if (D.ce.g == TRK_CART) {
    TrkWalkAs<TRK_CART>(D, dop, td, ib, first);
  } else if (D.ce.g == TRK_CS) {
    TrkWalkAs<TRK_CS>(D, dop, td, ib, first);
  } else {
    TrkWalkAs<TRK_SP>(D, dop, td, ib, first);
  }
}

void RadiationVet::TrkBookOn(TrkData &D, const int ib, const Real top, const int lv,
                             const bool sides) {
  if (D.ce.g == TRK_CART) {
    TrkBook<TRK_CART>(D, ib, top, lv, sides);
  } else if (D.ce.g == TRK_CS) {
    TrkBook<TRK_CS>(D, ib, top, lv, sides);
  } else {
    TrkBook<TRK_SP>(D, ib, top, lv, sides);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkScratch
//! \brief the rays' source, the tallies and a batch's light, dead outside a build: over the
//! mem_arena behind the rays' sources (the solver's and the hydro's scratch, dead in a
//! build), each in its own memory where there is no room or no build is on (the lines'
//! tallies of I = 1)

// the other ranks' parts (nv) lie in a sum that is free once the leaves are added: the
// second tally, or with one leaf a rank the batch's light, as large as the larger of both.
// (not where it is one of several own sums)
static bool TrkSecond(const TrkData &D) {
  return D.us.size() > 1 && D.at.size() == 1 && D.nu >= D.nv;
}
static int64_t TrkScratchLight(const TrkData &D) {
  return TrkSecond(D) ? D.nq : std::max(D.nq, D.nv);
}

static int64_t TrkAlign(const int64_t n) {return n + (64 - n % 64) % 64;}

// the cells' source, slopes and velocity; the lines' light at the ends of pieces and at the
// mesh's inner face
template <class T> static int64_t TrkReals(const int64_t n) {
  return TrkAlign((n*static_cast<int64_t>(sizeof(T)) + sizeof(Real) - 1)/sizeof(Real));
}
// (the depth's part of a batch's crossings, TrkData::qs: one number beside TrkLight's three)
static int64_t TrkScratchMean(const TrkData &D) {
  return D.nq*static_cast<int64_t>(sizeof(Real))/static_cast<int64_t>(sizeof(TrkLight)) + 1;
}
static int64_t TrkScratchSource(const TrkData &D, const bool td) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3, nl = static_cast<int64_t>(D.nl)*D.n3;
  return TrkReals<TrkCell>(nt) +
         TrkReals<TrkOne>(nt) +
         TrkReals<TrkCell>(2*nl) +
         TrkReals<TrkCell>(static_cast<int64_t>(D.bent.size())*D.n3) +
         TrkReals<TrkReal>(TrkScratchMean(D)) +
         (td ? TrkReals<Real>(2*nt) + TrkReals<float>(6*nt) + TrkReals<TrkRate>(nt) +
               TrkReals<float>(4*nl) + TrkReals<float>(10*nl) + TrkReals<float>(6*nl) : 0);
}

// (the arena's Reals with it, from the arena's start)
int64_t RadiationVet::TrkScratchNeed() const {
  if (trk == nullptr) {return 0;}
  const int64_t nus = trk->us.size();
  return TrkAlign(MemArenaTailNeed()) +
         nus*TrkAlign(trk->nu) + TrkAlign(TrkScratchLight(*trk)) +
         TrkScratchSource(*trk, trk_old != 0);
}

// (of these the first ones, which TrkPass reads after the walk: the sources, the cells' S, the
// first tally and behind it the ranks' parts; from there on cln_s may lie, MemArenaBind)
int64_t RadiationVet::TrkScratchKeep() const {
  if (trk == nullptr) {return 0;}
  return TrkAlign(MemArenaTailNeed()) +
         TrkReals<TrkCell>(static_cast<int64_t>(trk->nc)*trk->n3) + TrkAlign(trk->nu) +
         ((trk->nr > 1) ? TrkAlign(trk->nv) : 0);
}

void RadiationVet::TrkScratch() {
  TrkData &D = *trk;
  const bool in = trk_inb && marena_in;
  int64_t off = TrkAlign(MemArenaTailNeed());
  const int64_t need = TrkScratchNeed();
  if (in && (need > static_cast<int64_t>(marena.extent(0)) ||
             TrkScratchKeep() > MemArenaFree())) {
    MemArenaRemake(need);
  }
  const int64_t have = in ? marena.extent(0) : 0;
  D.ow.resize(D.us.size() + 14);
  auto set = [&](const size_t j, const char *nm, const int64_t n) {
    if (off + n <= have) {
      DvceArray1D<Real> x(marena.data() + off, n);
      off += TrkAlign(n);
      return x;
    }
    if (static_cast<int64_t>(D.ow[j].size()) < n) {
      if (in && D.me == 0) {   // (one array short, and the last one, 4 GB, lies outside)
        std::printf("CLEAN WARNING ray scratch: %s (%.2f GB) beside the arena, TrkScratchNeed "
                    "counts too little\n", nm, n*sizeof(Real)/1.0e9);
      }
      D.ow[j] = DvceArray1D<Real>();
      D.ow[j] = DvceArray1D<Real>(Kokkos::view_alloc(std::string(nm),
                                                     Kokkos::WithoutInitializing), n);
    }
    return DvceArray1D<Real>(D.ow[j].data(), n);
  };
  {
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3, nw = static_cast<int64_t>(D.nl)*D.n3;
    size_t j = D.us.size() + 1;
    auto src = [&](auto &a, const char *nm, const int64_t n) {
      using T = std::remove_reference_t<decltype(*a.data())>;
      a = DvceArray1D<T>(reinterpret_cast<T *>(set(j++, nm, TrkReals<T>(n)).data()), n);
    };
    src(D.cs, "trk_cs", nt);
    for (size_t q = 0; q < D.us.size(); ++q) {D.us[q] = set(q, "trk_u", D.nu);}
    src(D.co, "trk_co", nt);   // (from here on: dead after the walk, TrkScratchKeep)
    src(D.st, "trk_st", 2*nw);
    src(D.b0, "trk_b0", static_cast<int64_t>(D.bent.size())*D.n3);
    if (trk_old != 0) {
      src(D.rt, "trk_rt", nt);
      src(D.sr, "trk_sr", 4*nw);
      src(D.se, "trk_se", 10*nw);
      src(D.sl, "trk_sl", 6*nw);
    }
    if (D.win) {
      // (the shared values lie behind a batch's light, TrkWindow, made of E and dS/dE batch
      // after batch: those outlive the first tally's use as scratch.  So does the mean S)
      src(D.eg, "trk_eg", 2*nt);
      src(D.gs, "trk_gs", 6*nt);
    } else {
      src(D.qs, "trk_qs", TrkScratchMean(D));
      if (D.mn != nullptr) {D.mn->qs = D.qs;}
    }
  }
  // (win: the crossings' mean S with it, and in the arena all that is left: TrkRanges parts it)
  const int64_t nl = TrkScratchLight(D), ns = D.win ? TrkReals<TrkReal>(TrkScratchMean(D)) : 0;
  const int64_t nm = TrkAlign(nl) + ns;
  const int64_t left = (D.win && off + nm <= have) ? (have - off - nm)/64*64 : 0;
  const DvceArray1D<Real> q = set(D.us.size(), "trk_q", (D.win ? nm : nl) + left);
  D.nqb = D.win ? static_cast<int64_t>(q.size()) : 0;
  D.nqs = TrkAlign(nl)*static_cast<int64_t>(sizeof(Real))/static_cast<int64_t>(sizeof(TrkReal));
  D.q = DvceArray1D<TrkReal>(reinterpret_cast<TrkReal *>(q.data()),
                             q.size()*sizeof(Real)/sizeof(TrkReal));
  if (D.mn != nullptr) {   // (one lane, after the others')
    D.mn->q = D.q;
    if (D.win) {D.mn->qs = DvceArray1D<TrkReal>(D.q.data() + D.nqs, TrkScratchMean(D));}
  }
  {   // (the slopes and the velocity, 7 Reals a cell, E and dS/dE: only to make TrkOne and the
      // shared values, before the first tally is cleared; behind them the cells on their way
      // between the ranks, TrkLoad)
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
    D.gd = DvceArray1D<TrkSlope>(reinterpret_cast<TrkSlope *>(D.us[0].data()), nt);
    D.be = DvceArray1D<TrkVec>(reinterpret_cast<TrkVec *>(D.us[0].data() + 3*nt), nt);
    D.nge = D.win ? 2 : 4;
    if (!D.win) {D.eg = DvceArray1D<Real>(D.us[0].data() + 7*nt, D.nge*nt);}
  }
  if (D.nr > 1) {D.rv = TrkSecond(D) ? D.us[1] : DvceArray1D<Real>(q.data(), D.nv);}
  D.rm = DvceArray1D<float>();   // (what is left of the arena, TrkNodes)
  if (!D.win && off < have) {
    D.rm = DvceArray1D<float>(reinterpret_cast<float *>(marena.data() + off),
                              (have - off)*(sizeof(Real)/sizeof(float)));
  }
}

// dbg_poison: shared memory whose user is done with it, before the next one's
void RadiationVet::TrkSpent(const DvceArray1D<Real> &a) {
  if (cln_poisonon && a.size() > 0) {Kokkos::deep_copy(a, cln_poison);}
}

void RadiationVet::TrkScratchDrop() {
  if (trk == nullptr) {return;}
  for (auto &v : trk->us) {v = DvceArray1D<Real>();}
  trk->q = DvceArray1D<TrkReal>();
  if (trk->mn != nullptr) {trk->mn->q = trk->q;}
  trk->rv = DvceArray1D<Real>();
  trk->nw = trk->nt = trk->rm = DvceArray1D<float>();
  trk->eg = DvceArray1D<Real>();
  trk->dp = trk->gs = DvceArray1D<float>();
  trk->qs = DvceArray1D<TrkReal>();
  if (trk->mn != nullptr) {trk->mn->qs = trk->qs;}
  trk->cs = trk->st = trk->b0 = DvceArray1D<TrkCell>();
  trk->gd = DvceArray1D<TrkSlope>();
  trk->be = DvceArray1D<TrkVec>();
  trk->co = DvceArray1D<TrkOne>();
  trk->rt = DvceArray1D<TrkRate>();
  trk->sr = trk->se = trk->sl = DvceArray1D<float>();
  trk->ow.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLeaves
//! \brief the own batches, walked and booked, the leaves added as a tree: this rank's sums
//! in us, bus at D.at (one, at 0, where the ranks are a power of two)

void RadiationVet::TrkLeaves(TrkData &D, const Real top,
                             const std::function<void(int)> &walk, const bool sides) {
  std::vector<int> up;   // the open sums' heights
  D.wi[0] = D.wi[1] = -1;   // (D.q held other light since)
  TrkRanges(D);
  auto phase = [&](const char *x) {TrkPhase(D.kd == 0 ? "ph:trk_shell" : x);};
  auto add = [&](const int a, const int b) {   // (tally b into a)
    auto x = D.us[a], y = D.us[b];
    auto v = D.bus[a], w = D.bus[b];
    Kokkos::parallel_for("trk_leaf", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, x.size()),
    KOKKOS_LAMBDA(const int64_t t) {x(t) += y(t);});
    Kokkos::parallel_for("trk_leafb", Kokkos::RangePolicy<DevExeSpace>(0, v.extent(1)),
    KOKKOS_LAMBDA(const int t) {for (int r = 0; r < 5; ++r) {v(r,t) += w(r,t);}});
  };
  const int nlf = D.lf.size() - 1, l0 = D.lo[D.me];
  int nd = 0;   // (the leaves done; of two at once the second's tally lies behind the first's)
  std::vector<char> on(nlf, 0);
  for (int b = 0; b < D.nb; ++b) {
    const int f = D.rg[b].f, lv = static_cast<int>(up.size()) + f - nd;
    if (!on[f]) {Kokkos::deep_copy(D.bus[lv], 0.0);}
    on[f] = 1;
    phase("ph:trk_walk");
    walk(b);
    phase("ph:trk_book");
    TrkBookOn(D, b, top, lv, sides);
    if (!D.rg[b].last) {continue;}
    phase("ph:trk_tree");
    ++nd;
    int h = 0;   // (only the right half of a branch is added, to the left one)
    for (int g = l0 + f; (g & 1) && !up.empty() && up.back() == h; ++h, g >>= 1) {
      up.pop_back();
      add(up.size(), up.size() + 1);
    }
    up.push_back(h);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Before a fresh
//! start's cut or edge is known, and at an inner face below the lines, the isotropic
//! light's

void RadiationVet::TrkHin() {
  const bool wait = (trk == nullptr && ((cln_rcut_on && cln_rcut < 0) ||
                                        TrkNoRim()));
  if (trk == nullptr && !wait) {TrkSetup();}
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks;
  auto hin = vgd_hin;
  if (wait) {
    par_for("trk_hin0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
            id.nx2 - 1, 0, 7,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int s) {
      hin(m,ks+k,js+j,s) = (s % 4 == 0) ? 0.25 : 0.0;
    });
    return;
  }
  TrkData &D = *trk;
  const int n1 = D.n1, n3 = D.n3, i0 = D.i0;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto bis = D.biso;
  auto ar = D.ar;
  const Real w4 = D.w/(4.0*M_PI);
  const bool kn = (D.mn != nullptr);   // (each end's mean, as the outflow: TrkShellTell)
  const Real a0 = D.hin[0], a1 = D.hin[1];
  par_for("trk_hin", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    for (int s = 0; s < 8; ++s) {hin(m,ks+k,js+j,s) = 0.0;}
    // (read at the mesh's ends only: by MeshBlocks of the end shells' layers)
    const TrkShell a = ce.sh(0), b = ce.sh(n1 - 1);
    hin(m,ks+k,js+j,0) = (i0 > 0 || a.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a0 : w4*bis(1,ce.Num(0, gj, gk)/n3)/ar(ce.sl(ce.Num(0, gj, gk)/n3).r).r0;
    hin(m,ks+k,js+j,4) = (b.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a1 : w4*bis(1,b.hr + ce.Num(n1 - 1, gj, gk)/n3 - b.c0)/
                     ar(ce.sl(ce.Num(n1 - 1, gj, gk)/n3).r).r1;
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::TrkBase
//! \brief the lines' first shell for the present cut

int RadiationVet::TrkBase() const {
  const int c = cln_rcut_on ? cln_rcut : 0;
  return std::max(0, c - 1 - std::max(cln_rcut_pad, 1)) & ~1;   // (even: a moved base passes whole pairs of shells)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkMove
//! \brief the lines anew, from shell i0 up: they cross the cells elsewhere.  Nothing they
//! need of the past lies on them (TrkLoad)

void RadiationVet::TrkMove(const int i0) {
  const int j0 = trk->i0;
  trk = nullptr;
  trk_lags.clear();   // (they lie on the old lines)
  trk_ends.clear();
  trk_np = nullptr;
  TrkSetup(i0);
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): new lines\n",
                pmy_pack->pmesh->ncycle, j0, i0, vray_icut);
  }
}

// the numbers held of the MeshBlocks' cells (TrkNpast)
RayArr5D RadiationVet::TrkMake(const char *n) const {
  auto &id = pmy_pack->pmesh->mb_indcs;
  return RayArr5D(Kokkos::view_alloc(std::string(n), Kokkos::WithoutInitializing),
                  pmy_pack->nmb_thispack, id.nx1, id.nx2, id.nx3, TrkNpast());
}

// memory for n numbers of a lag; none left: the run ends and says what to do
DvceArray1D<float> RadiationVet::TrkLagMem(const size_t n) const {
  try {
    return DvceArray1D<float>("trk_lag", n);
  } catch (const std::exception &) {
    char b[480];
    std::snprintf(b, sizeof(b), "no memory left on the GPU of rank %d for the light of a past "
                  "state: %.2f GiB at the time step %.4g, held on stretches of the lines at most "
                  "<rad_vet>/ray_trk_hold = %g c dt long (the shorter the step, the more).  "
                  "Restart from the last file on more GPUs", trk->me,
                  n*sizeof(float)/1073741824.0, pmy_pack->pmesh->dt, trk_hold);
    TrkFatal(b);
  }
}

// the lag held with the state x of the cells (none: a settled light); make: x's own, 0
DvceArray1D<float> RadiationVet::TrkLag(const RayArr5D &x, const bool make) {
  const TrkPts &P = trk->pt;
  const size_t n = P.up.empty() ? 0 : P.Row()*static_cast<size_t>(P.Up(trk->ic))*trk->nh;
  std::vector<TrkLagOf> k;
  DvceArray1D<float> o;
  if (!x.is_allocated()) {return o;}
  for (auto &p : trk_lags) {
    const bool own = SameLight(p.first, x);
    // (of a light no build reads any more: its memory, if it is the right size)
    // (D.one: that before I^n is held with I^n's)
    if (!own && (trk->one || !SameLight(p.first, vgd_tds)) && !SameLight(p.first, vgd_tdp) &&
        (trk->one || !SameLight(p.first, vgd_tdo))) {
      if (make && p.second.size() == n) {o = p.second;}
      continue;
    }
    if (own && (p.m != P.m || (make && p.second.size() != n))) {continue;}
    if (own) {o = p.second;}
    k.push_back(p);
    if (own && !make) {return o;}
  }
  if (!make) {return DvceArray1D<float>();}
  bool in = false;
  for (auto &p : k) {in = in || SameLight(p.first, x);}
  if (in) {
    for (auto &p : k) {if (SameLight(p.first, x)) {o = p.second;}}
    trk_lags = k;
    Kokkos::deep_copy(o, 0.0f);
    return o;
  }
  trk_lags = k;
  if (o.size() == n && n > 0) {
    Kokkos::deep_copy(o, 0.0f);
  } else {
    o = TrkLagMem(n);
  }
  trk_lags.push_back({x, o, P.m});
  return o;
}

// the lag of the stage 1 light (vgd_tds in a step of two builds, the only one that reads it), as
// that of the light being made (trk_cur): written over it, a stretch once it is walked.  None
// if there is none of this size (a settled light; the ray cut has moved)
DvceArray1D<float> RadiationVet::TrkLagOver() {
  const TrkPts &P = trk->pt;
  const size_t n = P.Row()*static_cast<size_t>(P.Up(trk->ic))*trk->nh;
  std::vector<TrkLagOf> k;
  DvceArray1D<float> o;
  for (auto &p : trk_lags) {
    if (SameLight(p.first, vgd_tds) && p.m == P.m && p.second.size() == n) {o = p.second;}
  }
  if (o.size() == 0) {return o;}
  for (auto &p : trk_lags) {
    if (SameLight(p.first, trk_cur) || SameLight(p.first, vgd_tds)) {continue;}
    k.push_back(p);
  }
  k.push_back({trk_cur, o, P.m});
  trk_lags = k;
  return o;
}

// TrkPts::m for this step: stretches of ray_trk_hold c dt, down to the next power of 2^(1/4).
// (0: every crossing).  Before the first step's dt is known a settled start holds 0, on the
// longest ones, a local start every crossing
int RadiationVet::TrkHoldNow() const {
  // (in a retry's episode: of the step the state itself would allow, at most the one the
  // episode began with (DtRetry).  They are as short as they were, for a lag no larger, and
  // finer ones for a few steps would hold 1/dt as much.  A run that is back at the CFL step
  // has the stretches of one that never had an episode)
  const Mesh *pm = pmy_pack->pmesh;
  const Real dt = std::max(pm->dt, std::min(dtretry::g_dt_ep, pm->dt_cfl));
  const Real x = 2.0*trk_hold*c_light*dt*trk->xu;
  if (!(trk_hold > 0.0)) {return 0;}
  if (!(dt > 0.0) || !(x < 1.0e9)) {return vgd_tdloc ? 0 : 4*29;}
  return std::max(static_cast<int>(std::floor(4.0*std::log2(std::max(x, 1.0)))), 0);
}

// the stretches of x's lag, or of all the past states', that hold the light itself (all ranks')
Real RadiationVet::TrkLights(const RayArr5D &x) {
  const TrkData &D = *trk;
  const TrkPts &P = D.pt;
  Real nl = 0.0;
  for (auto &p : trk_lags) {
    if (x.is_allocated() && !SameLight(p.first, x)) {continue;}
    auto u = p.second;
    const int64_t w = P.Row()*D.nh, h = D.nh;
    Real y = 0.0;
    Kokkos::parallel_reduce("trk_lights", Kokkos::RangePolicy<DevExeSpace,
                            Kokkos::IndexType<int64_t>>(0, (p.m == P.m) ? u.size() : 0),
    KOKKOS_LAMBDA(const int64_t t, Real &n) {
      const int64_t r = (t % w)/h;
      n += (r == 1 || r == 3) && TrkIsLight(u(t));
    }, y);
    nl += y;
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  return nl;
}

// the walk of the past states' cells alone, as TrkLoad has them: the lag that rests, or the
// steady light itself (steady), on the present stretches
void RadiationVet::TrkWalkRest(const DvceArray1D<float> &lag, const DvceArray1D<float> &to,
                               const bool steady) {
  TrkData &D = *trk;
  const bool dop = ScDop();
  if (D.mn != nullptr) {TrkShellStar(D, dop);}
  for (TrkData *p : {&D, D.mn.get()}) {
    if (p == nullptr) {continue;}
    p->la0 = p->la1 = lag;
    p->lac = to;
    p->loc = false;
    p->rest = true;
    p->dim = steady;
    if (p != &D) {p->xa = D.xa; p->xb = D.xb; p->xc = D.xc;}
    TrkTurns(*p, dop, true, -1.0);
    TrkRanges(*p);
    for (int q = 0; q < p->nb; ++q) {TrkWalkOn(*p, dop, true, q, false);}
    p->rest = p->dim = false;
    p->la0 = p->la1 = p->lac = DvceArray1D<float>();
  }
  for (TrkData *p : {&D, D.mn.get()}) {
    if (p != nullptr) {p->xa = p->xb = p->xc = DvceArray1D<Real>();}
  }
}

// f with all the light, also in a build without the bath's (RaysNoBath)
template <class F> void RadiationVet::TrkAllLight(const F &f) {
  const Real e0 = iebath_x1min, e1 = iebath_x1max;
  const bool nb = cln_nbon;
  if (nb) {
    cln_nbon = false;
    iebath_x1min = cln_nbe[0];
    iebath_x1max = cln_nbe[1];
  }
  f();
  cln_nbon = nb;
  iebath_x1min = e0;
  iebath_x1max = e1;
}

// the held lags on other stretches: what the walk would read at every crossing, held anew.
// No light is lost, and nothing is added to the sum of len e^2.  A stretch over old ones that
// all hold the light itself holds it again.  Over some that do and some that do not it takes
// the smaller of the two, as the walk: each is the other with the steady light of its state's
// own cells between them, walked here once more (within a build, before its TrkLoad)
void RadiationVet::TrkHoldTo(const int m) {
  TrkData &D = *trk;
  if (m == D.pt.m) {return;}
  const TrkPts P = D.pt;
  // (first the memory of the lags no build reads any more: an old and a new one lie side by
  // side below.  Those of I^n and I^{n-1} stay, the next step's one build reads both)
  for (TrkData *p : {&D, D.mn.get()}) {
    if (p != nullptr) {p->la0 = p->la1 = p->lac = DvceArray1D<float>();}
  }
  std::vector<TrkLagOf> in;
  for (auto &p : trk_lags) {
    if (SameLight(p.first, vgd_tds) || SameLight(p.first, vgd_tdp) ||
        SameLight(p.first, vgd_tdo)) {
      in.push_back(p);
    }
  }
  trk_lags = in;
  std::vector<DvceArray1D<float>> st(in.size());   // (the steady lights)
  for (size_t i = 0; trk_dim && i < in.size(); ++i) {
    if (in[i].m != P.m || !(TrkLights(in[i].first) > 0.0)) {continue;}
    TrkAllLight([&]() {
      TrkCut(D, vray_icut - D.i0);
      st[i] = TrkLagMem(P.Row()*static_cast<size_t>(P.Up(D.ic))*D.nh);
      const TrkPast p = {in[i].first, in[i].first, 0.0};
      TrkLoad(&p);
      D.xa = D.xb = TrkEnds(in[i].first, false);   // (its own light at the ends)
      TrkWalkRest(DvceArray1D<float>(), st[i], true);
    });
  }
  in.clear();
  TrkHold(D, m);
  if (D.me == 0 && cln_verbose > 0) {
    std::printf("<rad_vet> ray_trk cycle %d: the light's lag held at %lld of %zu crossings (was "
                "%lld), %.3f GB a GPU and state\n", pmy_pack->pmesh->ncycle,
                static_cast<long long>(D.pt.na), D.nsg, static_cast<long long>(P.na),
                4.0e-9*D.pt.Row()*D.pt.Up(D.ic)*D.nh);
  }
  const int nh = D.nh;
  auto aq = P.q, bq = D.pt.q;
  auto a0 = P.p0, as = P.s, ae = P.e, b0 = D.pt.p0, bs = D.pt.s, bx = D.pt.x, be = D.pt.e;
  auto bv = D.pt.v, bw = D.pt.w;
  auto sg = D.sg;
  auto s0 = D.s0;
  const TrkReal xu = D.xu;
  for (size_t g = 0; g < trk_lags.size(); ++g) {
    auto &p = trk_lags[g];
    if (p.m != P.m) {continue;}
    auto u = p.second, sl = st[g];
    const int ka = P.k, kb = D.pt.k;
    const int64_t wa = P.Row()*nh, wb = D.pt.Row()*nh;
    const int nu = u.size()/wa, ns = sl.size()/wa;
    // (the rows: up to the last new stretch over an old one that is held.  By the ray cut of
    // the light, a stretch below it lost what an old one across it had held there, and a lower
    // cut then found none: not so after a restart, which has all rows)
    int nv = 0;
    Kokkos::parallel_reduce("trk_holdn", Kokkos::RangePolicy<DevExeSpace>(0, D.pt.n),
    KOKKOS_LAMBDA(const int k, int &n) {
      const int s = bs(k), l = sg(s).l, up = a0(l+1);
      const int se = (k + 1 < b0(l+1)) ? bs(k+1) : s0(l+1);
      int a = a0(l), b = up;
      while (b - a > 1) {
        const int j = (a + b)/2;
        if (as(j) <= s) {a = j;} else {b = j;}
      }
      for (int j = a; j < up && (j == a || as(j) < se); ++j) {
        if (aq(j).p < nu) {n = Kokkos::max(n, bq(k).p + 1); return;}
      }
    }, Kokkos::Max<int>(nv));
    DvceArray1D<float> v = TrkLagMem(wb*nv);
    Kokkos::parallel_for("trk_holdto", Kokkos::TeamPolicy<DevExeSpace>(D.pt.n, Kokkos::AUTO),
    KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
      const int k = t.league_rank(), s = bs(k), l = sg(s).l;
      if (bq(k).p >= nv) {return;}
      int a = a0(l), b = a0(l+1);
      while (b - a > 1) {
        const int j = (a + b)/2;
        if (as(j) <= s) {a = j;} else {b = j;}
      }
      const int up = a0(l+1), se = (k + 1 < b0(l+1)) ? bs(k+1) : s0(l+1);
      Kokkos::parallel_for(Kokkos::TeamThreadRange(t, 2*nh), [&](const int q) {
        const int o = 2*(q/nh)*nh + q % nh;   // (the mean's; the slope's nh on)
        int j = a, X = bx(k);
        float e0 = 0.0f, e1 = 0.0f, i0 = 0.0f, i1 = 0.0f;   // (of the lag, of the light)
        bool lag = false, lit = false;
        for (int i = s; i < se; ++i) {
          if (j + 1 < up && as(j+1) == i) {++j;}
          const int n = TrkLen(sg(i).len, xu);
          const int64_t r = wa*aq(j).p + o;
          const float x = static_cast<float>(2*(X + n) - ae(j)),
                      z = static_cast<float>(2*(X + n) - be(k));
          float y = (aq(j).p < nu) ? static_cast<float>(n)*Kokkos::fma(u(r + nh), x, u(r)) :
                                     0.0f;
          if (ns > 0) {
            const float l = (aq(j).p < ns) ? static_cast<float>(n)*
                                             Kokkos::fma(sl(r + nh), x, sl(r)) : 0.0f;
            const bool h = aq(j).p < nu && TrkIsLight(u(r + nh));
            const float w = h ? y : y + l;
            if (h) {y = (l > 0.0f) ? y - l : 0.0f;}   // (below the ray cut: settled)
            (h ? lit : lag) = true;
            i0 += w;
            i1 = Kokkos::fma(w, z, i1);
          }
          e0 += y;
          e1 = Kokkos::fma(y, z, e1);
          X += 2*n;
        }
        const bool h = lit && (!lag || i0 < -e0);
        v(wb*bq(k).p + o) = (h ? i0 : e0)*bv(k);
        v(wb*bq(k).p + o + nh) = TrkMark((h ? i1 : e1)*bw(k), h);
      });
      if (kb == 0) {return;}
      // (the parts, by length)
      Kokkos::parallel_for(Kokkos::TeamThreadRange(t, 2*nh), [&](const int q) {
        float y[TRK_PART] = {0.0f}, z[TRK_PART] = {0.0f};
        int j = a, X = bx(k);
        for (int i = s; i < se; ++i) {
          if (j + 1 < up && as(j+1) == i) {++j;}
          const float f = sg(i).len;
          const int n = TrkLen(f, xu);
          X += n;
          const int ja = TrkPart(2*X - ae(j), aq(j).u, ka), jb = TrkPart(2*X - be(k), bq(k).u, kb);
          if (aq(j).p < nu) {y[jb] += f*u(wa*aq(j).p + (4 + (q/nh)*ka + ja)*nh + q % nh);}
          z[jb] += f;
          X += n;
        }
        for (int i = 0; i < kb; ++i) {
          v(wb*bq(k).p + (4 + (q/nh)*kb + i)*nh + q % nh) = (z[i] > 0.0f) ? y[i]/z[i] : 0.0f;
        }
      });
    });
    p.second = v;
    p.m = m;
  }
}

void RadiationVet::TrkThin() {
  if (trk == nullptr || trk_old == 0 || trk->pt.m >= TrkHoldNow() - 1) {return;}
  if (trk_dim && TrkLights() > 0.0) {return;}   // (the next step's build: TrkPass)
  TrkHoldTo(TrkHoldNow());
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::TrkLower
//! \brief a fresh start's first step: has the ray cut fallen below the lines the try began
//! with?  Two bases have two sets of lines through the gas above (the light between their
//! radii comes along other ones), so the closure the try took is not that of the lines it
//! ended with; the first step then begins again on the lower ones.  (Not if I^0 has a lag:
//! it lies on the lines it was made on)

bool RadiationVet::TrkLower() {
  if (trk == nullptr || pmy_pack->pmesh->ncycle != 0) {return false;}
  if (trk_old != 0 && !trk_low0) {return false;}
  const int j0 = (trk_low >= 0) ? trk_low : trk_i00;
  if (j0 < 0 || trk->i0 >= j0) {return false;}
  trk_low = trk_0[0] = trk->i0;
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX first step: the ray cut fell below the lines' first shell %d; begun "
                "again on lines from shell %d\n", j0, trk_low);
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRedo
//! \brief the first step's redos (ClosureRedo) take I^0 again: on the lines and with the
//! ray cut it was made with

void RadiationVet::TrkRedo(const bool save) {
  if (save) {
    trk_0[0] = trk->i0;
    trk_0[1] = trk->ic;
    trk_0e = trk->rim;
    trk_0[2] = trk->pt.m;
    auto e = TrkLag(vgd_tds, false);
    trk_0x = TrkEnds(vgd_tds, false);   // (I^0's: no build writes over it)
    trk_0l = HostArray1D<float>("trk_0l", e.size());
    Kokkos::deep_copy(trk_0l, e);
    bool lag = e.size() > 0;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_CXX_BOOL, MPI_LOR, MPI_COMM_WORLD);
#endif
    trk_low0 = !lag;
    return;
  }
  trk_lags.clear();
  trk_ends.clear();
  if (trk_0x.size() > 0) {trk_ends.push_back({vgd_tds, trk_0x});}
  if (trk_rimk) {
    trk_rim = trk_0e;
    TrkRimTell();
  }
  if (trk->i0 != trk_0[0] || trk->rim != trk_rim) {
    trk = nullptr;
    TrkSetup(trk_0[0]);
  }
  if (trk_old != 0 && trk->pt.m != trk_0[2]) {TrkHold(*trk, trk_0[2]);}
  if (trk_0l.size() > 0) {
    DvceArray1D<float> e = TrkLagMem(trk_0l.size());
    Kokkos::deep_copy(e, trk_0l);
    trk_lags.push_back({vgd_tds, e, trk->pt.m});
  }
  trk_dim = trk_dim || TrkLights() > 0.0;   // (I^0's own, whatever the try left)
  TrkCut(*trk, trk_0[1]);
  if (cln_rcut_on) {
    vgd_tdb0_rst = trk->i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", trk->i0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<Real> RadiationVet::TrkEdgeLight
//! \brief the mean light of the lines tangent to each shell (1: opaque), 0 at the top.  The
//! edge of an uneven star is wider than one column's, and its shells' mean opacity is their
//! clumps', whose edge lies further out: the light is averaged, not the opacity.  A cell's
//! line has the depth chi l, l the path that the typical column (the mean of ln chi) gives
//! a line tangent to that shell.  top: the face above which no cell has a light of q

std::vector<Real> RadiationVet::TrkEdgeLight(const Real q, int &top) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const std::vector<Real> &rf = trk_rfa;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nsh = rf.size() - 1;
  auto row = x1rows::Of(pmy_pack);
  auto v = vray_cs;
  auto vol = pmy_pack->pcoord->volume;
  DvceArray1D<Real> l("trk_edge_l", nsh);
  std::vector<Real> s, x(nsh);
  for (int n = 0; n < 2; ++n) {
    const bool lit = (n == 1);
    repro::ShellSums("trk_edge_sum", 2, is + nsh, pmy_pack->nmb_thispack, id.ks, id.ke,
                     id.js, id.je, is, is + nsh - 1,
                     KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                   const int g) {
      const int i = g - nx1*row(m);
      if (i < is || i > ie) {return 0.0;}
      const Real c = v(m,0,k,j,i);
      return vol(m,k,j,i)*((q == 1) ? 1.0 : lit ? 1.0 - exp(-exp(c)*l(g-is)) : c);
    }, s, true);
    if (lit) {break;}
    for (int i = 0; i < nsh; ++i) {x[i] = exp(s[is+i]/s[is+nsh+is+i]);}
    auto h = Kokkos::create_mirror_view(l);
    for (int i = 0; i < nsh; ++i) {
      const Real y = rf[i]*rf[i];
      Real d = 0.0;
      for (int q = i; q < nsh; ++q) {
        d += 2.0*x[q]*(sqrt(rf[q+1]*rf[q+1] - y) - sqrt(std::max(0.0, rf[q]*rf[q] - y)));
      }
      h(i) = d/x[i];
    }
    Kokkos::deep_copy(l, h);
  }
  std::vector<Real> I(nsh + 1, 0.0);
  for (int i = 0; i < nsh; ++i) {I[i] = s[is+i]/s[is+nsh+is+i];}
  Kokkos::parallel_reduce("trk_edge_top", Kokkos::MDRangePolicy<DevExeSpace,
                          Kokkos::Rank<4>>(DevExeSpace(), {0, id.ks, id.js, is},
                          {pmy_pack->nmb_thispack, id.ke + 1, id.je + 1, ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &t) {
    const int g = i - is + nx1*row(m);
    if (1.0 - exp(-exp(v(m,0,k,j,i))*l(g)) >= q) {t = Kokkos::max(t, g + 1);}
  }, Kokkos::Max<int>(top));
  top = std::max(top, 0);   // (no such cell: the reducer's smallest int)
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &top, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
  return I;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRimMove
//! \brief where families of tangents start at the star's edge for the next lines (trk::Edges),
//! from the opacity of the light now made.  Those held stay until the light changes by twice
//! the step over one of their families, or something shines or shades beyond the narrow ones:
//! a photosphere that breathes does not draw new lines at every breath.  In the restart
//! file: the held ones are not a function of the state

void RadiationVet::TrkRimMove() {
  const std::vector<Real> &rf = trk_rfa;
  constexpr Real dI = 0.0125;   // (the error of J that a family may make)
  const Real fd = SQR(trk_ang)/8.0;
  int top = 0;
  const std::vector<double> I = TrkEdgeLight(dI, top);
  const Real m = trk_rimk ? trk::EdgeStep(rf, I, trk_rim) : 1.0;
  if (trk_rimk && m <= 2.0*dI && trk::EdgeFine(rf, fd, top, trk_rim)) {
    TrkRimTell();   // (a repeated step has its own back)
    return;
  }
  trk_rim = trk::Edges(rf, I, fd, dI, top);
  trk_rimk = true;
  TrkRimTell();
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray edge cycle %d (J of a family wrong by up to %.4f, light below face "
                "%d): starts%s\n",
                pmy_pack->pmesh->ncycle, m, top,
                pin_trk_->GetString("rad_vet", "ray_trk_rim_now").c_str());
    std::printf("CLEAN ray edge light, shells with .02 to .98:");
    for (size_t i = 0; i < I.size(); ++i) {
      if (I[i] > 0.02 && I[i] < 0.98) {std::printf(" %d:%.2f", static_cast<int>(i), I[i]);}
    }
    std::printf("\n");
  }
}

// the starts at the edge into the restart file
void RadiationVet::TrkRimTell() {
  std::string s = "at";
  for (int i : trk_rim) {s += "_" + std::to_string(i);}
  pin_trk_->SetString("rad_vet", "ray_trk_rim_now", s);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkLagTell
//! \brief to the log: at how many of the held numbers the lag is not 0, and its size over the
//! cell's source

void TrkLagTell(const TrkData &D, const int cyc) {
  const TrkCells ce = D.ce;
  const int n3 = D.n3, cc = D.hs[std::min(D.ic, D.n1)].c0;
  const int64_t nh = D.nh;
  auto e = D.lac;
  auto cs = D.cs;
  auto sg = D.sg;
  auto pq = D.pt.q;
  const int64_t rw = D.pt.Row();
  const int nr = e.size()/(rw*nh);
  // (a sum on each thread, not atomics on 8 numbers: 1.1 s a step on t9)
  TrkSum8 y;
  Kokkos::parallel_reduce("trk_tell", Kokkos::RangePolicy<DevExeSpace,
                          Kokkos::IndexType<int64_t>>(0, 2*static_cast<int64_t>(D.pt.n)*n3),
  KOKKOS_LAMBDA(const int64_t t, TrkSum8 &w) {
    const int64_t r = t/n3;
    const int a = t % n3;
    const TrkSpan u = pq(r/2);
    const TrkSeg g = sg(u.s);
    int b = 0;   // (0: its first crossing is below the ray cut)
    if (u.p >= nr) {return;}
    if (g.c >= cc) {
      const int k = ce.Lane(a, g.dk);
      const Real x = fabs(e((rw*u.p + 2*(r % 2))*nh + a))/
                     cs(static_cast<int64_t>(g.c)*n3 + k).s;
      // (the light itself: its lag is the larger one of the two)
      b = TrkIsLight(e((rw*u.p + 2*(r % 2) + 1)*nh + a)) ? 7 : !(x > 0.0) ? 1 :
          (x < 1.0e-6) ? 2 : (x < 1.0e-4) ? 3 : (x < 1.0e-3) ? 4 : (x < 1.0e-2) ? 5 :
          (x < 0.1) ? 6 : 7;
    }
    w.the_array[b] += 1.0;
  }, Kokkos::Sum<TrkSum8>(y));
  Real big = 4.0e-9*D.lac.size();
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, y.the_array, 8, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  Real n = 0.0;
  for (int b = 1; b < 8; ++b) {n += y.the_array[b];}
  const Real f = 100.0/std::max(n, 1.0);
  if (D.me != 0) {return;}
  std::printf("RAYLAG cycle %d: %.3e held above the cut, %.3e below, %.3f GB a state on the "
              "fullest GPU; |lag|/S in %%: 0 %.3g, < 1e-6 %.3g, < 1e-4 %.3g, < 1e-3 %.3g, < "
              "1e-2 %.3g, < .1 %.3g, more %.3g\n", cyc, n, y.the_array[0], big,
              f*y.the_array[1], f*y.the_array[2], f*y.the_array[3], f*y.the_array[4],
              f*y.the_array[5], f*y.the_array[6], f*y.the_array[7]);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTurns
//! \brief x1 mirrors and periodic x1 ends: passes until the light that enters there is the one
//! that leaves.  Only I = L + e has to be the same at both ends, so L enters with all of it, x,
//! and e with none; x is held with the cells' states (TrkEnds), and a past's L_V enters with its
//! own.  Settled light then has no lag, uniform gas its own light to the last bit, and a round
//! of the box takes exp(-(depth + q length)) of an error of x, also where the box is empty and
//! the steady light alone would go round until it meets matter.  Where two passes do not end
//! it, one with more light at every end tells the share of it that comes through, exact as
//! the walk is linear in x but where it keeps light from falling below 0, and the next has the
//! answer.  From I^n's x each time, so
//! that a step tried again and a restart repeat the passes.  The light, the lag and x are those
//! of the last pass, whose x no round changes by more than the tolerance.  top >= 0: a pass
//! that may be the last (the build before took as many) is booked as it is walked (TrkLeaves);
//! true: the sums are there

bool RadiationVet::TrkTurns(TrkData &D, const bool dop, const bool td, const Real top) {
  if (!D.mir[0] && !D.mir[1]) {return false;}
  D.wi[0] = D.wi[1] = -1;
  TrkRanges(D);
  auto x = D.ei;
  auto xa = D.xa, xb = D.xb;
  const int n3 = D.n3, nh = n3 + D.ah + ((D.ah == 0) ? 1 : 0), ah = D.ah, ne = x.extent(0);
  const int e0 = 2*D.lr[D.me], e1 = e0 + 2*D.nl;
  const bool in = (xa.size() > 0);
  if (in) {
    Kokkos::parallel_for("trk_ends", Kokkos::RangePolicy<DevExeSpace>(0, ne*n3),
    KOKKOS_LAMBDA(const int q) {x(q/n3,q % n3) = xa(static_cast<int64_t>(q/n3)*nh + ah + q % n3);});
  }
  // (what the past states' L_V lack of it; none is known: they entered with the same)
  auto was = [&]() {
    Kokkos::parallel_for("trk_endw", Kokkos::RangePolicy<DevExeSpace>(e0*n3, e1*n3),
    KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      const int64_t t = static_cast<int64_t>(e)*nh + ah + a;
      x(e,n3 + a) = in ? x(e,a) - xa(t) : 0.0;
      x(e,2*n3 + a) = in ? x(e,a) - xb(t) : 0.0;
      x(e,3*n3 + a) = 0.0;
    });
  };
  was();
  // (a line's light and the lag are floats)
  const Real tol = std::max(cln_tol, static_cast<Real>(td ? std::numeric_limits<float>::epsilon()
                                                       : std::numeric_limits<TrkReal>::epsilon()));
  // wd: of light put wrong at an end only what goes there within the step counts, against what
  // the end's cell holds (a step much below a cell's crossing time: next to nothing).  tm: a way
  // through a periodic x1 is as long as the box
  const auto &ms = pmy_pack->pmesh->mesh_size;
  const Real qc = td ? static_cast<Real>(D.qr) : 0.0;
  const Real hx = ms.x1max - ms.x1min, wd = 1.0/std::max(1.0, qc*hx/D.n1);
  const TrkReal tm = D.per ? std::exp(-qc*hx) : 1.0;
  // np1: the pass before the one with more light.  The second where light may be spent on its
  // way through the box: in the step, or in the gas (each shell's most transparent cell)
  int np1 = 2;
  if (D.per && tm > tol) {
    DvceArray1D<Real> c("trk_endc", D.n1);
    auto cs = D.cs;
    auto sl = D.ce.sl;
    Kokkos::deep_copy(c, std::numeric_limits<Real>::max());
    Kokkos::parallel_for("trk_endc", Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>
                         (0, static_cast<int64_t>(D.nc)*n3),
    KOKKOS_LAMBDA(const int64_t t) {
      Kokkos::atomic_min(&c(sl(t/n3).i), static_cast<Real>(cs(t).chi));
    });
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c);
    Real tau = qc*hx;
    for (int i = 0; i < D.n1; ++i) {tau += h(i)*(D.rf[i+1] - D.rf[i]);}
    if (std::exp(-tau) > tol) {np1 = 1;}
  }
  auto en = D.en;
  const Kokkos::RangePolicy<DevExeSpace> all(0, ne*n3);
  Real d = 0.0, d0 = 0.0, p = 0.0;
  int np = 0, how = 0;
  bool put = false;
  std::string txt;
  // (the moments of I^n itself, a past state's steady light: nothing to find)
  for (bool on = !(td && in && (D.rest ? D.dim : vgd_tdq < 0.0)); on;) {
    const bool s = (np == 0 && !in);   // (the first pass of all: with S; no light to keep)
    put = (top >= 0.0 && !s && how != 1 && np + 1 >= D.npl);
    Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
    if (put) {
      TrkLeaves(D, top, [&](const int b) {TrkWalkOn(D, dop, td, b, false);});
    } else {
      for (int b = 0; b < D.nb; ++b) {TrkWalkOn(D, dop, td, b, s);}
    }
    d = wd*TrkTurn(D, td, how, tm, p);
    ++np;
    if (cln_verbose > 0) {
      char c[16];
      std::snprintf(c, sizeof(c), " %.1e", d);
      txt += c;
    }
    if (how == 1) {   // (the shares are known: x is the answer, but for round-off)
      how = 2;
      d0 = std::numeric_limits<Real>::max();
    } else {
      // (a second pass has the answer to more digits where the light is spent on its way)
      on = s ? !D.loc : (d > ((np == 1 && np1 == 2) ? cln_tol : tol) && !(how == 2 && d >= d0));
      d0 = d;
      if (!on && !s) {   // (the light walked last is that of the x before)
        Kokkos::parallel_for("trk_endx", all, KOKKOS_LAMBDA(const int q) {
          x(q/n3,q % n3) = en(q/n3,q % n3);
        });
      } else if (on && how == 0 && !s && np >= np1) {   // (light goes round: the shares, by p more)
        how = 1;
        Kokkos::parallel_for("trk_endp", all, KOKKOS_LAMBDA(const int q) {
          x(q/n3,q % n3) = en(q/n3,q % n3) + p;
        });
      }
    }
    was();
  }
  if (np > 0) {D.npl = np;}
  if (cln_verbose > 0 && D.me == 0 && np > 0) {
    std::printf("RAYTRK cycle %d: x1 ends, %d passes, changes%s\n", pmy_pack->pmesh->ncycle,
                np, txt.c_str());
  }
  // (what the round-off of a line's crossings can add up to is no fault)
  if (D.me == 0 && !D.loc && d > tol*std::max(1.0, static_cast<Real>(D.nsg)/D.lr.back())) {
    std::printf("CLEAN WARNING cycle %d: rays: the light that enters at the x1 ends is not the one "
                "that leaves, by %.1e of the largest, after %d passes\n",
                pmy_pack->pmesh->ncycle, d, np);
  }
  if (D.xc.size() > 0) {
    auto xc = D.xc;
    Kokkos::parallel_for("trk_endk", Kokkos::RangePolicy<DevExeSpace>(0, ne*n3),
    KOKKOS_LAMBDA(const int q) {xc(static_cast<int64_t>(q/n3)*nh + ah + q % n3) = x(q/n3,q % n3);});
  }
  if (!put) {Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);}
  return put;
}

// the light that entered at the x1 ends with the state x of the cells, (end, lane) of all lines
// (none: not known); make: x's own, to be written
DvceArray1D<Real> RadiationVet::TrkEnds(const RayArr5D &x, const bool make) {
  DvceArray1D<Real> o;
  if (!x.is_allocated() || (!trk->mir[0] && !trk->mir[1]) || trk_old == 0) {return o;}
  decltype(trk_ends) k;
  for (auto &p : trk_ends) {
    const bool own = SameLight(p.first, x);
    if (own) {o = p.second;}
    if (own ? !make : (SameLight(p.first, vgd_tds) || SameLight(p.first, vgd_tdp) ||
                       SameLight(p.first, vgd_tdo))) {k.push_back(p);}
  }
  if (!make) {return o;}
  if (o.size() == 0) {
    o = DvceArray1D<Real>("trk_ends", trk->ei.extent(0)*static_cast<size_t>(trk->n3 + 1));
  }
  k.push_back({x, o});
  trk_ends = k;
  return o;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::TrkLagNew
//! \brief the past states' lags on new lines, from the cells alone: the lag that rests,
//! de/ds = -chi e - R with the rates between the two states.  What it leaves out is the
//! lag's own change while light crosses its path; the old lines' is not carried over

bool RadiationVet::TrkLagNew() {
  TrkData &D = *trk;
  const Real t0 = pmy_pack->pmesh->time;
  // (I^n; I^{n-1}, or else the step's stage 1 light; a stage's vector has its own time)
  const RayArr5D a = trk_s2 ? vgd_tdp : vgd_tds;
  std::vector<std::pair<RayArr5D, Real>> b;
  if (vgd_tdook && vgd_tdo.is_allocated() && vgd_tdot < t0) {b.push_back({vgd_tdo, vgd_tdot});}
  if (trk_s2 && (b.empty() || !SameLight(vgd_tds, vgd_tdo))) {
    b.push_back({vgd_tds, t0 + imex_sdirk2::Gamma()*pmy_pack->pmesh->dt});
  }
  if (b.empty() || !a.is_allocated()) {return false;}
  auto make = [&](const RayArr5D &x, const RayArr5D &y, const Real dt, const bool was) {
    const TrkPast p = {x, y, 1.0/(c_light*dt)};
    TrkLoad(&p);
    const auto z = was ? TrkLag(y, false) : DvceArray1D<float>();   // (y's own, for TrkPts::k)
    D.xa = D.xb = TrkEnds(y, false);
    D.xc = TrkEnds(x, true);
    TrkWalkRest(z, TrkLag(x, true), false);
  };
  const bool was = (D.pt.k > 0);
  if (!was) {make(a, b[0].first, t0 - b[0].second, false);}
  for (auto &x : b) {make(x.first, a, x.second - t0, false);}
  if (was) {make(a, b[0].first, t0 - b[0].second, true);}
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::TrkPass(const HostArray5D<Real> &old) {
  if (trk == nullptr) {TrkFatal("no lines");}
  trk_inb = true;
  TrkPhase("ph:trk_setup");
  if (vgd_slab != 1) {TrkRimMove();}
  // (the cut near the lines' base, or far above it; the first step the lowest one its tries
  // needed, TrkLower; static lines: the base a repeated step began with)
  const bool low = trk_low >= 0 && pmy_pack->pmesh->ncycle == 0;
  const int j0 = low ? trk_low : (trk_old == 0 && trk_i0 >= 0) ? trk_i0 : trk->i0;
  const bool base = (j0 > 0 && vray_icut < j0 + 2) ||
                    (!low && TrkBase() > j0 + 2*std::max(cln_rcut_pad, 1));
  const bool moved = base || j0 != trk->i0 || trk->rim != trk_rim;
  bool lag = false;
  if (moved) {
    for (auto &p : trk_lags) {lag = lag || p.second.size() > 0;}
    TrkMove(base ? TrkBase() : j0);
  }
  TrkData &D = *trk;
  TrkScratch();
#if MPI_PARALLEL_ENABLED
  if (moved && D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_CXX_BOOL, MPI_LOR, MPI_COMM_WORLD);
  }
#endif
  if (lag && !vgd_tdf && !cln_insteady) {
    TrkCut(D, vray_icut - D.i0);
    bool ok = false;
    TrkAllLight([&]() {ok = TrkLagNew();});
    ++trk_nnew[ok ? 0 : 1];
    if (global_variable::my_rank == 0 && (!ok || cln_verbose > 0)) {
      std::printf(ok ? "CLEAN ray TD cycle %d: the old light on the new lines from the "
                       "cells' two states (so far %d)\n" :
                       "CLEAN WARNING ray TD cycle %d: OLD LIGHT LOST with the old lines, one "
                       "state only: taken as settled (so far %d)\n",
                  pmy_pack->pmesh->ncycle, trk_nnew[ok ? 0 : 1]);
    }
  }
  // (a build that HrTdKeep does not keep, the moments of I^n itself, writes no state)
  trk_put = trk_old != 0 && (vgd_tdq > 0.0 || vgd_tdf || cln_insteady || vgd_tds1);
  if (trk_put) {TrkTdSpare();}
  // (light itself held: other stretches need the past states' steady light, walked before this
  // build's cells are loaded.  A longer step's too: the step before had no build left for it)
  if (trk_put && vgd_tdq > 0.0 && trk_dim && TrkLights() > 0.0) {
    const int m = TrkHoldNow();
    if (D.pt.m > m || D.pt.m < m - 1) {TrkHoldTo(m);}
  }
  if (trk_old != 0 && vgd_tdq < 0.0 && !vgd_tdf && !cln_insteady) {
    // the light at t^n: the static one of the cells it was made of (they may have changed
    // since), and its lag
    const TrkPast p = {vgd_tds, vgd_tds, 0.0};
    TrkLoad(&p);
  } else {
    TrkLoad();
  }
  const bool put = trk_put;
  trk_put = false;
  TrkPhase("ph:trk_setup");
  const int icl = vray_icut - D.i0;
  TrkCut(D, icl);
  // (a start with the light of the cells alone: its lag behind the static light is held)
  D.loc = trk_old != 0 && vgd_tdloc && vgd_tdf && !cln_insteady;
  if (D.mn != nullptr) {TrkShellStar(D, ScDop());}   // (before the tally takes D.be's place)
  TrkSpent(D.us[0]);   // (D.gd and D.be with it)
  Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  if (trk_old != 0) {
    for (TrkData *p : {&D, D.mn.get()}) {
      if (p != nullptr) {
        p->la0 = p->la1 = p->lac = DvceArray1D<float>();
        p->xa = p->xb = p->xc = DvceArray1D<Real>();
      }
    }
    const bool old = vgd_tdq != 0.0 && !vgd_tdf && !cln_insteady;
    const bool two = old && vgd_tdq > 0.0 && trk_s2;
    // (a shorter step at once, a longer one from two powers on and once it is accepted, TrkThin:
    // a step tried again finds the lags it began with)
    if (put && vgd_tdq > 0.0 && D.pt.m > TrkHoldNow()) {TrkHoldTo(TrkHoldNow());}
    // (mirrors: several passes read the past.  The one build a step: vgd_tds is I^{n-1}, which
    // a step tried again reads once more)
    if (put && two && !D.mir[0] && !D.mir[1] && !SameLight(vgd_tds, vgd_tdo)) {
      D.lac = TrkLagOver();
    }
    const bool over = D.lac.size() > 0;
    D.la0 = old ? TrkLag(two ? vgd_tdp : vgd_tds, false) : DvceArray1D<float>();
    D.la1 = over ? D.lac : (two && !D.one) ? TrkLag(vgd_tds, false) : D.la0;
    if (old) {
      D.xa = TrkEnds(two ? vgd_tdp : vgd_tds, false);
      D.xb = two ? TrkEnds(vgd_tds, false) : D.xa;
      if (D.xb.size() == 0) {D.xa = D.xb;}
    }
    if (put) {D.xc = TrkEnds(trk_cur, true);}
    if (cln_verbose > 0 && D.me == 0) {
      std::printf("RAYLAG cycle %d q %.3e: past states %d (walked %d), their lags held %d %d; "
                  "kept %d, m %d\n",
                  pmy_pack->pmesh->ncycle, vgd_tdq, old + two, old + (two && !D.one),
                  D.la0.size() > 0, D.la1.size() > 0, put, D.pt.m);
    }
    // (a settled start: no lag, no memory)
    if (put && !over && (vgd_tdq != 0.0 || D.loc)) {D.lac = TrkLag(trk_cur, true);}
    if (put && trk_cur.data() == trk_np) {trk_np = nullptr;}
    if (D.mn != nullptr) {
      TrkData &N = *D.mn;
      N.la0 = D.la0; N.la1 = D.la1; N.lac = D.lac;
      N.xa = D.xa; N.xb = D.xb; N.xc = D.xc;
      N.loc = D.loc;
    }
  }
  D.dim = D.loc || trk_dim;
  if (D.mn != nullptr) {D.mn->dim = D.dim;}
  const bool dop = ScDop(), td = trk_old != 0 && (vgd_tdq != 0.0 || D.loc);
  if (D.mn != nullptr) {TrkTurns(*D.mn, dop, td, -1.0);}   // (before D's sums and counts)
  const bool done = TrkTurns(D, dop, td, cln_laydbg ? -1.0 : top);
  DvceArray1D<Real> own;   // (dbg_lay_book)
  if (cln_laydbg && D.nld > 0) {
    own = DvceArray1D<Real>("trk_layown", 2*static_cast<size_t>(D.nc)*D.n3);
  }
  if (!done) {
    TrkLeaves(D, top, [&](const int b) {
      TrkWalkOn(D, dop, td, b, false);
      if (own.size() > 0) {TrkLayOwn(b, own);}
    });
  }
  if (cln_verbose > 0 && D.lac.size() > 0) {TrkLagTell(D, pmy_pack->pmesh->ncycle);}
  TrkPhase("ph:trk_reduce");
  TrkReduce(D);
  TrkSpent(D.rv);
  TrkPhase("ph:trk_shell");
  if (D.mn != nullptr) {   // the same lines through the shell-mean star (sc_trk_shell.cpp)
    TrkData &M = *D.mn;
    TrkLeaves(M, top, [&](const int b) {TrkWalkOn(M, dop, td, b, false);});
    TrkShellTell(D, top);
    TrkSpent(D.rv);
  }
  {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), D.cnt);
    for (int a = 0; a < 5; ++a) {
      D.nneg[a] = 0.0;
      for (int i = 0; i < D.NCNT; ++i) {D.nneg[a] += h(i,a);}
    }
  }
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, D.nneg, sizeof(D.nneg)/sizeof(Real), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  trk_dim = D.nneg[4] > 0.0 || (D.dim && TrkLights() > 0.0);
  // (from here on cln_s is written: what is read of the walk's arrays lies before it,
  // TrkScratchKeep; the other tallies, summed, may lie under it)
  for (size_t q = 1; q < D.us.size(); ++q) {TrkSpent(D.us[q]);}
  if (D.nr > 1 && MemArenaIn(D.us[0].data())) {
    D.rv = DvceArray1D<Real>(D.us[0].data() + TrkAlign(D.nu), D.nv);
  }
  if (old.size() > 0 && (vgd_tdnm || vgd_tdnl)) {
    Kokkos::deep_copy(cln_s, old);
  } else if (cln_nbon) {   // (RaysNoBath: J = 0 where no line goes)
    Kokkos::deep_copy(cln_s, 0.0);
  } else {
    if (cln_poisonon) {Kokkos::deep_copy(cln_s, cln_poison);}
    if (D.ce.g == TRK_CS) {   // (written in the cells at a panel's edge only, TrkFaces)
      auto a = Kokkos::ALL;
      Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(cln_s, a,
                        std::make_pair(CLN_FH, CLN_KP), a, a, a), 0.0);
    }
  }
  if (D.me == 0 && cln_verbose > 0 &&
      D.nneg[0] + D.nneg[1] + D.nneg[2] + D.nneg[3] + D.nneg[4] > 0.0) {
    const double nc = 2.0*D.nsg*D.n3;
    std::printf("RAYTRK cycle %d q %.3e: time order 1 instead of 2 in %.2g %% of all crossings "
                "(%.0f of %.0f); held old light < 0 in %.0f; mean light < 0 in %.0f, S < 0 in "
                "%.0f\n",
                pmy_pack->pmesh->ncycle, vgd_tdq, 100.0*D.nneg[2]/nc, D.nneg[2], nc,
                D.nneg[3], D.nneg[0], D.nneg[1]);
    if (D.nneg[4] > 0.0) {
      std::printf("RAYTRK cycle %d: light below half the steady light at %.3g crossings\n",
                  pmy_pack->pmesh->ncycle, D.nneg[4]);
    }
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int n1 = D.n1, n3 = D.n3, nct = D.nct, nbu = D.nbu;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso, bu = D.bus[0], bis = D.biso;
  const TrkMap mp = D.mp;
  const int i0 = D.i0, nf = std::max(nx2*nx3, nx1*std::max(nx2, nx3));
  const int nsd = D.nsd;
  auto fb = D.rv;   // (the ranks' parts are summed)
  auto vs = vray_cs;
  TrkPhase("ph:trk_sides");
  if (D.nr > 1) {   // the light through every MeshBlock's low sides, to all ranks
    auto org_ = mp.org;
    const int g0 = mp.g0;
    par_for("trk_sides", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nsd - 1, 0, nf - 1,
    KOKKOS_LAMBDA(const int m, const int s, const int a) {
      // (side s: the low ones along r, theta, phi; cs: r, then all four lateral ones, as
      // a low face of the lanes' frame can be a high one of the mesh)
      const int d = (nsd > 3) ? (s + 1)/2 : s;
      const int g = m + g0, nq = (d == 2) ? nx2 : nx3, np = (d == 0) ? nx2 : nx1;
      const int p = a/nq, q = a % nq;
      if (p >= np) {return;}
      // (shells of the MeshBlock's own count: the first ones may lie below the lines)
      const int i = ((d == 0) ? 0 : p) - (nx1 - org_(g,3));
      if (i < 0) {return;}
      const bool up = (nsd > 3 && d > 0 && s % 2 == 0);
      const int j = (d == 0) ? p : ((d == 1) ? (up ? nx2 - 1 : 0) : q);
      const int k = (d == 2) ? (up ? nx3 - 1 : 0) : q;
      const int gi = org_(g,0) + i, gj = org_(g,1) + j, gk = org_(g,2) + k;
      int l = 2*d;
      if (nsd > 3 && d > 0) {l = ce.OfMesh(2*d + up, ce.At(gi, gj, gk).a);}
      const int64_t t = mp.At(TRK_N, g, gi, gj, gk);
      for (int r = 0; r < 5; ++r) {
        fb(((static_cast<int64_t>(g)*nsd + s)*5 + r)*nf + a) =
            (l & 1) ? 0.0 : u(t + (TRK_F+5*(l/2)+r)*mp.Num(g));
      }
    });
    std::vector<int64_t> o, ob;
    for (int q = 0; q < D.nr; ++q) {
      o.push_back(static_cast<int64_t>(pmy_pack->pmesh->gids_eachrank[q])*5*nsd*nf);
      ob.push_back(static_cast<int64_t>(D.so[q])*5*nbu*n3);
    }
    o.push_back(static_cast<int64_t>(pmy_pack->pmesh->nmb_total)*5*nsd*nf);
    ob.push_back(static_cast<int64_t>(D.ts.n)*5*nbu*n3);
    TrkAll(fb, o, D);
    // the light no cell keeps: a sum over the ranks
    const DvceArray1D<Real> bb(D.rv.data() + D.nfb, D.nv - D.nfb);
    const TrkSums ts = D.ts;
    const int64_t nn = 5*static_cast<int64_t>(nbu)*n3;
    for (size_t y = 0; y < D.at.size(); ++y) {
      const int64_t o0 = (D.so[D.me] + y)*nn;
      auto by = D.bus[D.at[y]];
      Kokkos::parallel_for("trk_bb0", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
      KOKKOS_LAMBDA(const int t) {
        for (int r = 0; r < 5; ++r) {bb(o0 + static_cast<int64_t>(t)*5 + r) = by(r,t);}
      });
    }
    TrkAll(bb, ob, D);
    Kokkos::parallel_for("trk_bb1", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
    KOKKOS_LAMBDA(const int t) {
      for (int r = 0; r < 5; ++r) {
        Real x[kTrkRanks];
        for (int q = 0; q < ts.n; ++q) {x[q] = bb(q*nn + static_cast<int64_t>(t)*5 + r);}
        bu(r,t) = ts(x);
      }
    });
  }
  auto ar = D.ar;
  auto cl = cln_s;
  const int ic = D.ic;
  auto cs = D.cs;
  auto sb = fvc_dsb;
  const Real w4 = D.w/(4.0*M_PI);
  TrkPhase("ph:trk_faces");
  TrkHin();
  const bool per = D.per, x0 = D.mir[0] && !per, x1 = D.mir[1] && !per;
  // the same faces of one lane's light: uniform, and the shell-mean star's
  const TrkEdges eg = {ce, ar, n1, nct, x0, x1};
  const TrkSide si = {eg, iso, bis};
  const bool kn = (D.mn != nullptr);
  const TrkSide sm = kn ? TrkSide{eg, D.kt, D.kb} : si;
  auto kf = D.kf;
  const bool cub = (ce.g == TRK_CS), flat = ce.flat;
  auto la = D.la, fr = D.fr;
  auto gn = cln_gn;
  auto ga0 = cln_ga[0], ae0 = pmy_pack->pcoord->area.x1f;
  DvceArray4D<Real> raw;   // (dbg_lay_book: the x1 faces' net light before that)
  const bool lb = (own.size() > 0);
  if (lb) {
    raw = DvceArray4D<Real>("trk_layraw", pmy_pack->nmb_thispack, nx3, nx2, 2);
  }
  par_for("trk_faces", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3, 0, nx2, 0,
          nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int hi = (i == nx1) + (j == nx2) + (k == nx3);
    if (hi > 1 || (flat && k == nx3)) {return;}   // (flat: x3 has no faces)
    const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k;
    const int n2 = org(m,3);   // (the MeshBlock's layer)
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the MeshBlock's own cell beside the face, and the layer across it
      TrkFaceAt at(ce, n1, n2, per, dir, hi, gi, gj, gk);
      const int io = at.io, f_ = at.f_, cj = at.cj, ck = at.ck;
      const bool in = at.in, edge = at.edge;
      const int no = in ? ce.sh(io == gi ? gi - 1 : gi).n2 : n2;
      int n0 = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3), kn_ = ks + k, jn_ = js + j;
      auto put = [&](const Real *y) {
        for (int c = 0; c < 4; ++c) {cl(m,n0+c,kn_,jn_,is+i) = y[c];}
        if (edge) {   // (and in its ghost slot, as every MeshBlock's high face)
          for (int c = 0; c < 4; ++c) {
            cl(m,CLN_FH+4*(dir-1)+c,ks+k-(dir == 2),js+j-(dir == 1),is+i) = y[c];
          }
        }
      };
      // cs: the exact face vector over the rows' area (rad_vet_geometry.cpp)
      Real nv[3] = {0.0, 0.0, 0.0};
      if (cub) {
        const int a = is + i, b = js + j, c = ks + k;
        const Real q = (dir == 0) ? ga0(m,c,b,a)/ae0(m,c,b,a) : 1.0;
        for (int e = 0; e < 3; ++e) {nv[e] = q*gn.At<CLG_N>(m,3*dir+e,c,b,a);}
      }
      if (gi < ic) {   // (below the ray cut: of the isotropic cells beside the face)
        Real el, er;
        if (gi > 0 || i0 == 0) {
          const TrkPos p = ce.At(io, cj, ck);
          auto of = [&](const int ii) {
            const int nn = ce.sh(ii).n2;
            TrkPos a = p;
            a.i = ii;
            if (nn == n2) {return static_cast<Real>(cs(ce.Cell(a)).s);}
            if (nn < n2) {
              a.j = p.j*nn/n2;
              a.k = flat ? p.k : p.k*nn/n2;
              return static_cast<Real>(cs(ce.Cell(a)).s);
            }
            const int q = nn/n2, q3 = flat ? 1 : q;
            Real v = 0.0;
            for (int b = 0; b < q*q3; ++b) {
              a.j = p.j*q + b/q3;
              a.k = p.k*q3 + b % q3;
              v += cs(ce.Cell(a)).s;
            }
            return v/(q*q3);
          };
          if (dir == 0) {
            er = of(gi);
            el = (gi == 0) ? er : of(gi - 1);
          } else {
            const Real a = cs(ce.Cell(p)).s, b = cs(ce.Cell(ce.Next(p, ce.OfMesh(f_, p.a)))).s;
            er = (f_ & 1) ? b : a;
            el = (f_ & 1) ? a : b;
          }
        } else {   // (below the lines: the MeshBlock's own ghosts)
          const bool lo = (dir == 0 && gi == -i0) || (dir == 1 && gj == 0 && ce.w[0] != 0);
          const bool up = (dir == 1 && gj == n2 && ce.w[1] != 0);
          const int a = is + i, b = js + j, c = ks + k;
          er = exp(vs(m,1,c,up ? b - 1 : b,a));
          el = lo ? er : exp(vs(m,1,c-(dir == 2),b-(dir == 1),a-(dir == 0)));
        }
        Real y[4] = {0.25*(el - er), 0.0, 0.0, 0.0};
        for (int c = 0; c < 3; ++c) {
          y[1+c] = cub ? (el + er)/6.0*nv[c] : ((c == dir) ? (el + er)/6.0 : 0.0);
        }
        put(y);
        continue;
      }
      if (no > n2) {   // (the coarser side: LayerBV::FixFlux, below)
        const Real y[4] = {0.0, 0.0, 0.0, 0.0};
        put(y);
        continue;
      }
      Real f[5], o[5];
      at.Frame(ce);
      const int64_t tc = at.tc;
      const int lf = at.lf, ld = lf/2;   // (in the lane's frame)
      si.Sum(lf, tc, 1.0, si, o);
      eg.Sum(lf, tc,
             [&](const int r, const int, const int64_t z) {
               const TrkPos c_ = ce.Mesh(z);
               const int ci = c_.i, cj = c_.j, ck = c_.k, g = mp.Gid(ci, cj, ck);
               if (g >= mp.g0 && g < mp.g1) {
                 return u(mp.At(TRK_N, g, ci, cj, ck) + (TRK_F+5*ld+r)*mp.Num(g));
               }
               const int li = (ci + i0) % nx1, lj = cj % nx2, lk = ck % nx3;
               const int e = cub ? ce.ToMesh(2*ld, z % n3) : 2*ld, d = e/2;
               const int a = (d == 0) ? lj*nx3 + lk : ((d == 1) ? li*nx3 + lk : li*nx2 + lj);
               return fb(((static_cast<int64_t>(g)*nsd + ((cub && e > 0) ? e - 1 : d))*5 + r)*nf +
                         a);
             },
             [&](const int r, const int y, const int64_t t) {
               return bu(r, static_cast<int64_t>(y)*n3 + t % n3);
             },
             [&](const int r, const int y) {return (r == 0) ? 0.0 : top*bis(r, y);}, f);
      const Real sf = eg.Area(lf, tc/n3);
      const Real wa = (sf > 0.0) ? w4/sf : 0.0;   // (0: the axis)
      Real y[5];
      TrkFace(f, o, wa, ld, y);
      if (lb && dir == 0 && (i == 0 || i == nx1)) {raw(m,k,j,i == nx1) = y[0];}
      if (kn) {   // less what the lines add to the shell-mean star's light
        Real g[5], v[5];
        sm.Sum(lf, tc, top, si, g);
        TrkFace(g, o, wa, ld, v);
        if (v[1] > 0.0) {
          const int t = (dir == 0) ? 0 : 2, e = (dir == 0) ? gi : io;
          const Real b = TrkCommon(y[1], v[1]);
          y[0] -= b*(v[0] - kf(t,e));
          for (int c = 0; c < 3; ++c) {y[2+c] -= b*(v[2+c] - ((c == ld) ? kf(t+1,e) : 0.0));}
        }
      }
      if (cub) {   // (to Cartesian, uniform light along the exact face vector)
        const Real sg = ((lf ^ f_) & 1) ? -1.0 : 1.0, p = y[1]/3.0;
        const int g = tc % n3, q = ce.sl(tc/n3).o, a0 = (lf > 1) ? 9*(lf - 1) : 0;
        Real w[3] = {0.0, 0.0, 0.0};
        y[2+ld] -= p;
        for (int a = 0; a < 3; ++a) {
          for (int c = 0; c < 3; ++c) {w[c] += fr(a0+3*a+c,q)*y[2+a];}
        }
        y[0] *= sg;
        for (int c = 0; c < 3; ++c) {
          y[2+c] = sg*(la(g,3*c)*w[0] + la(g,3*c+1)*w[1] + la(g,3*c+2)*w[2]) + p*nv[c];
        }
      }
      y[1] = y[0];
      put(y + 1);
    }
  });
  TrkSpent(D.rv);
  if (lb) {TrkLayBook(own, raw);}
  if (D.nld > 0) {pmy_pack->pmesh->play->FixFlux(cln_s, CLN_FX, 4);}
  TrkPhase(nullptr);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::TrkFaceLevel
//! \brief the light of moving gas, 4 beta.n S, through the faces: the few lines that cross one
//! give it the flux 4 beta.K_1 S, K_1 uniform light's momentum flux by the same lines, 1/3 of
//! the face's normal to some % (TrkLevelFlux: the same error of the cells' own flux).  What
//! they miss, 4 beta.(n/3 - K_1) S, the mean of the two cells beside the face, to slot CLF_GL
//! for the face law, which takes the part emitted there (SbracketDir).  Of the closure alone:
//! once per build and solve (trk_lvl).  false: gas at rest
//! Each cell emits by its own beta, (10 (beta.n)^2 - 2 beta^2) S to second order, the same both
//! ways: through half the directions Q S, Q = 5/8 beta_N^2 + 1/8 beta^2.  Between opaque cells
//! of one S the face so had the flux (Q_l - Q_r) S, first order in the cells' size and without
//! dt (rotating gas: 2 to 4 % of its light's radial flux, 18 % after a short step), where one
//! beta at the face, as S is one there, has none
//! And P v goes through the face with the gas's mass, as E v does there (FaceAdvect) and P v in
//! the diffusion share (FaceCross): by the cells' mean beta.N plus the face's slip.  The
//! cells' own beta.N is not 0 where the gas moves along the face: a cubed sphere's cell has its
//! v about its centre's direction, its x1 face the area's mean normal

bool RadiationVet::TrkFaceLevel() {
  if (!ScDop()) {return false;}
  if (trk == nullptr) {   // (a restart's first solve; none before the lines' ends are known: TrkHin)
    if ((cln_rcut_on && cln_rcut < 0) || TrkNoRim()) {return false;}
    TrkSetup();
  }
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto cs = cln_s;
  auto la = D.la, fr = D.fr;
  auto gn = cln_gn;
  const int n1 = D.n1, n3 = D.n3, ic = D.ic, sf = cs.extent_int(1) - CLN_NSF;
  const Real w4 = D.w/(4.0*M_PI);
  const bool slp = cln_slip.size() > 0;
  auto sl = cln_slip;
  const Real cl = c_light;
  const bool per = D.per, cub = (ce.g == TRK_CS), flat = ce.flat;
  const TrkEdges eg = {ce, D.ar, n1, D.nct, D.mir[0] && !per, D.mir[1] && !per};
  const TrkSide si = {eg, D.iso, D.biso};
  for (int dir = 0; dir < (flat ? 2 : 3); ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for("trk_facelevel", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3 - 1 + dk,
            0, nx2 - 1 + dj, 0, nx1 - 1 + di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k, n2 = org(m,3);
      const int c = ks + k, b = js + j, a = is + i;
      Real &y = fc(m,CLF_GL,c,b,a);
      y = 0.0;
      const int hi = di*(i == nx1) + dj*(j == nx2) + dk*(k == nx3);
      TrkFaceAt at(ce, n1, n2, per, dir, hi, gi, gj, gk);
      // (none below the ray cut and through the mesh's own ends; between layers the finer
      // cells' faces: TrkFaces)
      if (gi < ic || (dir == 0 && !at.in && !per) ||
          (at.in && ce.sh(at.io == gi ? gi - 1 : gi).n2 != n2)) {
        return;
      }
      at.Frame(ce);
      Real o[5], K[3], N[3] = {0.0, 0.0, 0.0};
      si.Sum(at.lf, at.tc, 1.0, si, o);
      const Real s = eg.Area(at.lf, at.tc/n3), wa = (s > 0.0) ? w4/s : 0.0;
      for (int e = 0; e < 3; ++e) {K[e] = wa*o[2+e];}
      N[dir] = 1.0;
      if (cub) {   // (to Cartesian, as TrkFaces' momentum flux)
        const int f = at.lf, g = at.tc % n3, q = ce.sl(at.tc/n3).o;
        const int a0 = (f > 1) ? 9*(f - 1) : 0;
        const Real sg = ((f ^ at.f_) & 1) ? -1.0 : 1.0;
        Real w[3] = {0.0, 0.0, 0.0}, x2 = 0.0;
        for (int d = 0; d < 3; ++d) {
          for (int e = 0; e < 3; ++e) {w[e] += fr(a0+3*d+e,q)*K[d];}
        }
        for (int e = 0; e < 3; ++e) {
          K[e] = sg*(la(g,3*e)*w[0] + la(g,3*e+1)*w[1] + la(g,3*e+2)*w[2]);
          N[e] = gn.At<CLG_N>(m,3*dir+e,c,b,a);
          x2 += N[e]*N[e];
        }
        for (int e = 0; e < 3; ++e) {N[e] /= sqrt(x2);}
      }
      Real l = 0.0, r = 0.0, nl = 0.0, nr = 0.0, bl = 0.0, br = 0.0;
      for (int e = 0; e < 3; ++e) {
        const Real u = cs(m,sf+2+e,c-dk,b-dj,a-di), v = cs(m,sf+2+e,c,b,a);
        l += u*(N[e]/3.0 - K[e]);
        r += v*(N[e]/3.0 - K[e]);
        nl += u*N[e];
        nr += v*N[e];
        bl += u*u;
        br += v*v;
      }
      const Real Sl = fmax(cs(m,sf,c-dk,b-dj,a-di)*cs(m,CLN_JR,c-dk,b-dj,a-di), 0.0);
      const Real Sr = fmax(cs(m,sf,c,b,a)*cs(m,CLN_JR,c,b,a), 0.0);
      y = 2.0*(l*Sl + r*Sr) + 0.0625*(Sl + Sr)*(5.0*(nr*nr - nl*nl) + (br - bl));
      if (slp) {y += sl(m,dir,c,b,a)/(3.0*cl)*0.5*(Sl + Sr);}
    });
  }
  LayerMatch(cln_fc1, CLF_GL);   // (a coarser cell's face: its sub-faces' mean)
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLayOwn
//! \brief dbg_lay_book: the energy through the faces between a coarse and a finer shell,
//! summed by the coarse cell from the lines' own segments in it (own(2 t + side), t its
//! slot and lane, + along r), both ways of every line of batch ib: apart from the
//! solver's tallies, which sort the same light by the fine cells

void RadiationVet::TrkLayOwn(const int ib, const DvceArray1D<Real> &own) {
  TrkData &D = *trk;
  const int n3 = D.n3;
  const TrkRange R = D.rg[ib];
  const int p0 = R.p0;
  const unsigned eb = R.e0;
  auto pc = D.pc;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto lw = D.lw;
  const TrkStore q = {D.q, n3};
  const TrkCells ce = D.ce;
  const DvceArray1D<Real> o = own;
  Kokkos::parallel_for("trk_layown", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    const TrkPiece P = pc(p0 + t/n3);
    const int a = t % n3, d = P.f & 1, st = d ? -1 : 1, e1 = d ? s0(P.l) - 1 : s0(P.l+1);
    // (with the crossing below the ray cut, whose exit the walk made)
    for (int j = (P.f >> 1) == 2 ? -1 : 0; j < P.n; ++j) {
      const int s = P.s + st*j;
      if (s + st == e1) {continue;}
      const TrkSeg g = sg(s), h = sg(s+st);
      const int ig = ce.sl(g.c).i, ih = ce.sl(h.c).i;
      if (ig == ih || ce.sh(ig).n2 == ce.sh(ih).n2) {continue;}
      const bool gc = ce.sh(ig).n2 < ce.sh(ih).n2;   // (g is the coarse one)
      const TrkSeg c = gc ? g : h;
      const int side = (gc ? ih > ig : ig > ih) ? 1 : 0;
      const Real up = (ih > ig) ? 1.0 : -1.0;
      const Real f = q.X((d ? g.e1 : g.e0) - eb, ce.Lane(a, g.dk)).d;
      const int64_t z = static_cast<int64_t>(c.c)*n3 + ce.Lane(a, c.dk);
      Kokkos::atomic_add(&o(2*z + side), up*lw(P.l)*f);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLayBook
//! \brief dbg_lay_book: TrkLayOwn's sums, all ranks', per area to LayerBook, with the
//! fine faces' own sums raw(m,k,j,side): the lines' light on both sides, before the fine
//! faces are cleared of the shell-mean star's error (sc_trk_shell.cpp; the coarse face
//! then takes their mean, FixFlux, so the rows have one flux: LAYROW)

void RadiationVet::TrkLayBook(const DvceArray1D<Real> &sum, const DvceArray4D<Real> &raw) {
  TrkData &D = *trk;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sum);
    MPI_Allreduce(MPI_IN_PLACE, h.data(), static_cast<int>(h.size()), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
    Kokkos::deep_copy(sum, h);
  }
#endif
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic;
  const Real w4 = D.w/(4.0*M_PI);
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto ar = D.ar;
  auto cl = cln_s;
  auto ro = pmy_pack->pmesh->play->Roles();
  DvceArray5D<Real> own("lay_own", pmy_pack->nmb_thispack, 1, cl.extent_int(2),
                        cl.extent_int(3), cl.extent_int(4));
  par_for("trk_laybook", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 1, 0, nx3 - 1,
          0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    const int i = s ? nx1 : 0, gi = org(m,0) + (s ? nx1 - 1 : 0);
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    Real &y = own(m,0,ks+k,js+j,is+i);
    if (ro(2*m + s,0) != 2) {
      y = raw(m,k,j,s);
    } else if (gi + s < ic || gi < 0) {
      y = NAN;
    } else {
      const int64_t t = ce.Num(gi, gj, gk);
      const TrkArea A = ar(ce.sl(t/ce.n).r);
      y = w4*sum(2*t + s)/(s ? A.r1 : A.r0);
    }
  });
  LayerBook(own);
}

// a cell's stored moments, per its J (Realizable)
struct CellSet {
  DvceArray5D<Real> cs;
  int m, k, j, i;
  KOKKOS_INLINE_FUNCTION
  Real operator[](const int c) const {return (c == CLN_J) ? 1.0 : cs(m,c,k,j,i);}
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkClosure
//! \brief ClosureFromSc's cell moments from the tallies

void RadiationVet::TrkClosure() {
  TrkPhase("ph:trk_closure");
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n3 = D.n3;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso, aim = D.aim;
  const TrkMap mp = D.mp;
  auto cs = cln_s;
  auto sc = D.cs;
  auto ar = D.ar;
  const int n1 = D.n1, ic = D.ic, i00 = D.i0;
  const Real w4 = D.w/(4.0*M_PI);
  auto valid = cln_v;
  auto iw_ = iw;
  const Real ray_min = cln_raymin;
  const bool kn = (D.mn != nullptr);
  auto kt = D.ks;
  auto ke = D.kt, kh = D.kb;   // (the mean star's own exits)
  auto kc_ = kn ? D.mn->cs : D.cs;
  auto bu = D.bus[0], bis = D.biso;
  const Real a0 = D.end[0], a1 = D.end[1], b0 = D.end[2], b1 = D.end[3];
  const bool cub = (ce.g == TRK_CS);
  auto la = D.la, fr = D.fr;
  auto ne = D.ne;
  auto gn = cln_gn;
  const int kb = KpSlot(cub);
  const bool per = D.per;
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX && !per);
  // (vet_vsc's J, K, H: as the slab sweep's)
  auto vc = vet_cell;
  const bool jo = (ce.g == TRK_CART && vc.extent_int(0) >= pmy_pack->nmb_thispack);
  const int sfs = cs.extent_int(1) - CLN_NSF;
  auto fz = trk_fz;
  auto bv = vray_bf;
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  if (cln_verbose > 0) {
    Real nj = 0.0, sj[2] = {1.0e9, 1.0e9};   // (cells; minus their last shell, their first)
    Kokkos::parallel_reduce("trk_nj", Kokkos::RangePolicy<DevExeSpace>(D.hs[D.ic].c0*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a, Real &hi, Real &lo) {
      const TrkPos p = ce.Mesh(t);
      if (ce.Off(p)) {return;}
      const int i = p.i, j = p.j, k = p.k;
      const int g = mp.Gid(i, j, k);
      if (g < mp.g0 || g >= mp.g1) {return;}
      const int64_t q = mp.At(TRK_N, g, i, j, k), n = mp.Num(g);
      if (!(u(q + TRK_J*n)/iso(TRK_J,t/n3) > u(q + TRK_X*n)/sc(t).chi)) {
        a += 1.0;
        hi = fmin(hi, -1.0*(i + i00));
        lo = fmin(lo, 1.0*(i + i00));
      }
    }, Kokkos::Sum<Real>(nj), Kokkos::Min<Real>(sj[0]), Kokkos::Min<Real>(sj[1]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nj, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, sj, 2, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
    if (nj > 0.0 && D.me == 0) {
      std::printf("RAYTRK cycle %d q %.3e: told J <= 0 in %.0f cells of shells %.0f .. %.0f\n",
                  pmy_pack->pmesh->ncycle, vgd_tdq, nj, sj[1], -sj[0]);
    }
  }
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto x3v = pmy_pack->pcoord->x3v;
  const Real ic_ = 1.0/c_light;
  par_for("trk_closure", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int gi = org(m,0) + i - id.is, gj = org(m,1) + j - id.js;
    Real q[CLN_N] = {0.0}, km[3] = {0.0, 0.0, 0.0};   // (km: k- of the r family)
    for (int a = CLN_FH; a < CLN_KP && cub && a < cs.extent_int(1); ++a) {q[a] = cs(m,a,k,j,i);}
    for (int a = 0; a < 4; ++a) {
      q[CLN_F2+a] = cs(m,CLN_F2+a,k,j,i);
      q[CLN_FX+a] = cs(m,CLN_FX+a,k,j,i);
      q[CLN_F3+a] = cs(m,CLN_F3+a,k,j,i);
    }
    const Real en = iw_(m,VET_IW_EN,k,j,i);
    // (the sweep's S and E over its J, beta, dS/dE for the faces, FaceLight)
    auto face = [&]() {
      const Real jr = cs(m,CLN_J,k,j,i);
      for (int a = 0; a < 2; ++a) {cs(m,sfs+a,k,j,i) = (jr > 0.0) ? fz(m,a,k,j,i)/jr : 1.0;}
      // (sph: beta along the cell's own axes, which a ghost beyond a periodic end of a
      // phi wedge shares with its cell; the Cartesian parts turn by the wedge)
      Real e[3][3];
      if (px->sph) {LocalBasis(px->x2v(m,j), x3v(m,k), e);}
      for (int a = 0; a < 3; ++a) {
        cs(m,sfs+2+a,k,j,i) = !dop ? 0.0 : !px->sph ? bv(m,a,k,j,i) :
            e[a][0]*bv(m,0,k,j,i) + e[a][1]*bv(m,1,k,j,i) + e[a][2]*bv(m,2,k,j,i);
      }
      cs(m,sfs+5,k,j,i) = fz(m,5,k,j,i);
    };
    const int gk = org(m,2) + k - id.ks, gm = m + mp.g0;
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      // (I = J + 3 n . H of the cell's E and F, as today's rays: ThickI.  With H = 0 the
      // light of moving gas, 4/3 beta J, looked like a flux against the gas and gave the
      // faces a thin share.  H at most J/3: no light below 0)
      Real e[3][3], h[3] = {0.0, 0.0, 0.0}, kc[9], v2 = 0.0;
      ThickFrame(*px, x3v, m, k, j, i, e);
      for (int b = 0; b < 3; ++b) {
        const Real y = ic_*iw_(m,VET_IW_F1+b,k,j,i);
        v2 += y*y;
        if (cub) {
          for (int c = 0; c < 3; ++c) {h[c] += y*e[b][c];}
        } else {
          h[b] = y;
        }
      }
      if (9.0*v2 > en*en) {
        for (int b = 0; b < 3; ++b) {h[b] *= en/(3.0*sqrt(v2));}
      }
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        if (cub) {continue;}
        q[CLN_HP+a] = 0.25*en + 0.5*h[a];
        q[CLN_HM+a] = -0.25*en + 0.5*h[a];
        for (int b = 0; b < 3; ++b) {
          q[kb+3*a+b] = (a == b) ? en/6.0 + 0.375*h[a] : 0.1875*h[b];
        }
        q[CLN_KMX+a] = (a == 0) ? en/6.0 - 0.375*h[0] : -0.1875*h[a];
      }
      if (cub) {   // (half ranges about the face families' normals, CsFamily's)
        for (int f = 0; f < 3; ++f) {
          Real n[3], w = 0.0, hn = 0.0;
          for (int c = 0; c < 3; ++c) {
            n[c] = (f == 0) ? gn.At<CLG_R>(m,c,k,j,i) :
                   gn.At<CLG_N>(m,3*f+c,k,j,i) + gn.At<CLG_N>(m,3*f+c,k+(f == 2),j+(f == 1),i);
            w += n[c]*n[c];
          }
          for (int c = 0; c < 3; ++c) {n[c] /= sqrt(w); hn += h[c]*n[c];}
          q[CLN_HP+f] = 0.25*en + 0.5*hn;
          q[CLN_HM+f] = -0.25*en + 0.5*hn;
          for (int c = 0; c < 3; ++c) {
            const Real y = 0.1875*(hn*n[c] + h[c]);
            q[kb+3*f+c] = en/6.0*n[c] + y;
            kc[3*f+c] = en/6.0*n[c] - y;
          }
        }
        StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
        const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
        for (int a = 0; a < 9; ++a) {
          cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/en : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
        }
        face();
        return;
      }
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      face();
      return;
    }
    const int64_t t = ce.Num(gi, gj, gk);
    const int c = t/n3;
    // cs: the cell's axes in the mesh's Cartesian frame: r, the lane's xi normal, r x this
    Real ax[3][3] = {{0.0}}, n3_[2] = {0.0, 1.0};
    const TrkPos at = ce.At(gi, gj, gk);
    auto csput = [&]() {   // (q: in those axes, the half ranges about the lane's normals)
      Real K[3][3], P[3][3], M[3][3], N[3][3], V[3][3];
      const int s[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          K[a][b] = 0.0;
          for (int c = 0; c < 3; ++c) {
            for (int d = 0; d < 3; ++d) {K[a][b] += ax[c][a]*q[CLN_D11+s[c][d]]*ax[d][b];}
          }
        }
      }
      // (the third family's own axes: r, the direction level with r and the normal, it)
      for (int c = 0; c < 3; ++c) {
        N[0][c] = ax[0][c]; N[1][c] = ax[1][c];
        N[2][c] = n3_[0]*ax[1][c] + n3_[1]*ax[2][c];
        V[0][c] = ax[0][c]; V[2][c] = N[2][c];
        V[1][c] = n3_[1]*ax[1][c] - n3_[0]*ax[2][c];
      }
      for (int f = 0; f < 3; ++f) {
        for (int c = 0; c < 3; ++c) {
          P[f][c] = M[f][c] = 0.0;
          for (int a = 0; a < 3; ++a) {
            P[f][c] += q[kb+3*f+a]*((f == 2) ? V[a][c] : ax[a][c]);
            M[f][c] += (f == 0) ? km[a]*ax[a][c] : N[f][a]*K[a][c];
          }
          if (f > 0) {M[f][c] -= P[f][c];}
        }
      }
      q[CLN_D11] = K[0][0]; q[CLN_D11+1] = K[1][1]; q[CLN_D11+2] = K[2][2];
      q[CLN_D11+3] = K[0][1]; q[CLN_D11+4] = K[0][2]; q[CLN_D11+5] = K[1][2];
      Real hp[3], hm[3], kc[9];
      for (int f = 0; f < 3; ++f) {   // the mesh's families: a quarter's may be turned
        const int l = ce.OfMesh(2*f + 1, at.a), e = l/2;
        const bool up = (l & 1);
        hp[f] = up ? q[CLN_HP+e] : -q[CLN_HM+e];
        hm[f] = up ? q[CLN_HM+e] : -q[CLN_HP+e];
        for (int c = 0; c < 3; ++c) {
          q[kb+3*f+c] = up ? P[e][c] : -M[e][c];
          kc[3*f+c] = up ? M[e][c] : -P[e][c];
        }
      }
      for (int f = 0; f < 3; ++f) {q[CLN_HP+f] = hp[f]; q[CLN_HM+f] = hm[f];}
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
      for (int a = 0; a < 9; ++a) {   // (k-, as rad_vet_closure_rays.cpp)
        cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/q[CLN_J] : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
      }
    };
    if (cub) {
      const int o = ce.sl(c).o;
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {
          for (int b = 0; b < 3; ++b) {ax[a][c] += la(at.a,3*c+b)*fr(3*a+b,o);}
        }
      }
      n3_[0] = ne(0,o); n3_[1] = ne(1,o);
    }
    const TrkArea A = ar(ce.sl(c).r);
    const int64_t ua = mp.At(TRK_N, gm, gi, gj, gk), un = mp.Num(gm);
    auto ut = [&](const int s) {return u(ua + s*un);};
    const Real jm = ut(TRK_J)/iso(TRK_J,c);   // (the shares' float sum taken out)
    // (a moment: the sampled one of I - J, J's exact)
    // (ray_trk_shell: less what the lines add to the shell-mean light's)
    // (out- and inward light take off the share of the round star's error that each holds of that
    // star's light, TrkCommon.  One share for both, the darkest half range's, fell from .04 to
    // .004 in the clear cells above a star, where next to no light comes back in, with any small
    // change of that: J 12 % off with the lines' own light right.  The sideways half ranges cut the
    // same light otherwise: they have the two shares' mean by the star's light, no shares of their
    // own.  With those (a spotted star's disc) J lost another light than K_rr and H_r did, by 1e-3
    // J, as much as K_rr - H_r^2/J of a star's narrow light: below 0 in 38900 clear cells.  The
    // error's J' part by the same shares.  The shares are of the light with J' off, as it stays in
    // the moments: of the light before, a dark half range kept the difference of the two J', K
    // below 0 by 1e-9 to 1e-6 J)
    // (J': file head; what it takes out of J, the isotropic share of K and H+- loses too,
    // so that D's trace is 1 and the flux in thick gas is S's own difference)
    const Real xj = ut(TRK_X)/static_cast<Real>(sc(t).chi);
    Real sh_[3][2] = {}, ck[3] = {0.0, 0.0, 0.0}, b = 0.0;   // (up, down; K's part; J's share)
    const Real xh = kn ? static_cast<Real>(kt(TRK_X,c)) : 0.0;
    const Real xe = kn ? ke(TRK_X,c)/static_cast<Real>(kc_(c).chi) : 0.0;   // (its lines' J')
    if (kn && TrkCommon(ut(TRK_J), ke(TRK_J,c)) > 0.0) {
      const Real gp = ke(TRK_KP,c), gm_ = ke(TRK_KM,c);
      sh_[0][0] = fmax(TrkCommon(ut(TRK_KP) - xj/6.0, gp - xe/6.0), 0.0);
      sh_[0][1] = fmax(TrkCommon(ut(TRK_KM) - xj/6.0, gm_ - xe/6.0), 0.0);
      b = (gp + gm_ > 0.0) ? (sh_[0][0]*gp + sh_[0][1]*gm_)/(gp + gm_) : 0.0;
      ck[0] = sh_[0][0]*(kt(TRK_KP,c) - xh/6.0) + sh_[0][1]*(kt(TRK_KM,c) - xh/6.0);
      for (int a = 1; a < 3; ++a) {
        sh_[a][0] = sh_[a][1] = b;
        ck[a] = b*(kt(TRK_K+a-1,c) - xh/3.0);
      }
    }
    // (what a moment loses of the star's error)
    auto off = [&](const int s) {
      if (s == TRK_K || s == TRK_K + 1) {return ck[s-TRK_K+1];}
      Real f = b;
      if (s >= TRK_HP && s < TRK_HP + 3) {f = sh_[s-TRK_HP][0];}
      if (s >= TRK_HM && s < TRK_HM + 3) {f = sh_[s-TRK_HM][1];}
      if (s >= TRK_KP && s < TRK_KP + 9) {f = sh_[(s-TRK_KP)/3][0];}
      if (s >= TRK_KM && s < TRK_KM + 3) {f = sh_[0][1];}
      return f*(kt(s,c) - xh*TrkEven(s));
    };
    const Real ju = TrkUniform(ut, [&](const int s) {return iso(s,c);}, jm);
    auto mo = [&](const int s) {
      const Real y = ut(s) + ju*(TrkEven(s) - iso(s,c)) - xj*TrkEven(s);
      return kn ? y - off(s) : y;
    };
    q[CLN_J] = q[CLN_JR] = jm - xj - (kn ? ck[0] + ck[1] + ck[2] : 0.0);
    for (int a = 0; a < 6; ++a) {q[CLN_D11+a] = TrkKat(mo, a);}
    // (of the flux beyond the shell-mean star's, whose own moments are exact already: ke - kt,
    // by the half range's own share as in off: by the mean one a cell whose two half ranges
    // hold unequal shares had some of the star's flux mended a second time.  Less the star's
    // level light, js, which has no flux: in moving gas the out- and inward shares differ by that
    // of v, and that difference of level light passed for flux of the star, so .4 of the error of
    // the flux 4 beta.K_1 J stayed.  The sideways pairs have one share: none of it there)
    const Real je = kn ? ke(TRK_J,c)/iso(TRK_J,c) : 0.0;
    const Real js = !(je > 0.0) ? 0.0 : TrkUniform([&](const int s) {return ke(s,c);},
                                                   [&](const int s) {return iso(s,c);}, je);
    Real hp_[3], hm_[3], ep_[3], em_[3], dp_[3], dm_[3];
    for (int a = 0; a < 3; ++a) {
      const int s = TRK_HP + a, r = TRK_HM + a;
      hp_[a] = mo(s);
      hm_[a] = mo(r);
      ep_[a] = kn ? hp_[a] - sh_[a][0]*(ke(s,c) - kt(s,c) - (a ? 0.0 : js*iso(s,c))) :
                    hp_[a];
      em_[a] = kn ? hm_[a] - sh_[a][1]*(ke(r,c) - kt(r,c) - (a ? 0.0 : js*iso(r,c))) :
                    hm_[a];
    }
    TrkLevelFlux([&](const int s, const int b) {return aim(6*b+s,c);},
                 (jm > 0.0) ? ju/jm : 0.0, n3_[0], n3_[1], ep_, em_, dp_, dm_);
    for (int a = 0; a < 3; ++a) {
      q[CLN_HP+a] = hp_[a] + dp_[a];
      q[CLN_HM+a] = hm_[a] + dm_[a];
      km[a] = mo(TRK_KM+a);
      for (int b = 0; b < 3; ++b) {q[kb+3*a+b] = mo(TRK_KP+3*a+b);}
    }
    // the end cells' outward half ranges: the light the lines take out through the mesh's
    // x1 face (read by that face only; the face slots beyond the top are x1 ghosts)
    // Their momentum likewise (HrPi: div Pi, the flux that pushes the gas): the cell's mean
    // holds less of its outward light the thicker it is.  By the lines' own sum for
    // uniform light, so that this one is exact: 1/6 along r, 0 across
    // (TrkLevelFlux's change of H lies in both half ranges: none to the other alone)
    if (gi == 0 && opn && i00 == 0) {
      q[CLN_HP] = hp_[0];
      q[CLN_HM] = -w4*ut(TRK_F+1)/A.r0;
      const Real g = ut(TRK_F+2)/iso(TRK_F+2,c);
      for (int a = 0; a < 3; ++a) {
        km[a] = (a == 0) ? g/6.0 : w4*(ut(TRK_F+2+a) - g*iso(TRK_F+2+a,c))/A.r0;
      }
      const Real v = kn ? ke(TRK_F+2,c)/iso(TRK_F+2,c) : 0.0;
      if (v > 0.0) {
        q[CLN_HM] += sh_[0][1]*w4*(ke(TRK_F+1,c)/A.r0 - a0);
        for (int a = 0; a < 3; ++a) {
          km[a] -= sh_[0][1]*((a == 0) ? (v - b0)/6.0 :
                             w4*(ke(TRK_F+2+a,c) - v*iso(TRK_F+2+a,c))/A.r0);
        }
      }
    }
    if (gi == n1 - 1 && !per) {
      const int y = ce.sh(gi).hr + c - ce.sh(gi).c0, z = y*n3 + t % n3;
      q[CLN_HM] = hm_[0];
      q[CLN_HP] = w4*bu(1,z)/A.r1;
      const Real g = bu(2,z)/bis(2,y);
      for (int a = 0; a < 3; ++a) {
        q[kb+a] = (a == 0) ? g/6.0 : w4*(bu(2+a,z) - g*bis(2+a,y))/A.r1;
      }
      const Real v = kn ? kh(2,y)/bis(2,y) : 0.0;
      if (v > 0.0) {
        q[CLN_HP] -= sh_[0][0]*w4*(kh(1,y)/A.r1 - a1);
        for (int a = 0; a < 3; ++a) {
          q[kb+a] -= sh_[0][0]*((a == 0) ? (v - b1)/6.0 :
                        w4*(kh(2+a,y) - v*bis(2+a,y))/A.r1);
        }
      }
    }
    q[CLN_C1] = ut(TRK_C1) - (kn ? b*kt(TRK_C1,c) : 0.0);
    if (cub) {csput(); face(); return;}
    if (jo) {
      vc(m,VETRAY_J,k,j,i) = q[CLN_J];
      for (int a = 0; a < 6; ++a) {vc(m,VETRAY_J+1+a,k,j,i) = q[CLN_D11+a];}
      for (int a = 0; a < 3; ++a) {vc(m,VETRAY_J+7+a,k,j,i) = q[CLN_HP+a] + q[CLN_HM+a];}
    }
    for (int a = 0; a < 3; ++a) {q[CLN_KMX+a] = km[a];}
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
    face();
  });
  TrkSpent(D.us[0]);
  HrShapes();
  TrkPhase(nullptr);
  trk_inb = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdInit
//! \brief the old light (one value per held crossing, way and lane) made at the
//! first build: the cells' E (rays_td_init = local), else the first build's static light

void RadiationVet::TrkTdInit() {
  if (t2_beonly) {vgd_tds2 = false;}
  if (trk == nullptr) {   // (a redo of the start makes I^0 again)
    // (in a build: the uniform light is walked in the shared scratch, not in another one)
    const bool in = trk_inb;
    trk_inb = true;
    TrkSetup();
    trk_inb = in;
  }
  TrkData &D = *trk;
  const TrkCells ce = D.ce;
  const bool rf = HrTdFileFits();
  // (in a step ScSweepPost makes and names the steady light it starts from)
  if (pmy_pack->pmesh->ncycle > 0 && !rf && trk_old != 0 && !(vgd_tdq > 0.0) && D.me == 0) {
    std::printf("<rad_vet> NOTE ray_trk: no stored light at this step's start: the restart file "
                "has no I^n of these lines, they start from the restart state\n");
  }
  if (trk_old == 0) {   // (static lines: none held)
    vgd_tds = RayArr5D("trk_old", 1, 1, 1, 1, 1);
    trk_cur = RayArr5D("trk_cur", 1, 1, 1, 1, 1);
  } else {
    vgd_tds = TrkMake("trk_old");
  }
  if (cln_poisonon && trk_old != 0) {Kokkos::deep_copy(vgd_tds, RayReal(cln_poison));}
  // (static lines need no first light: every build is made from its state alone)
  vgd_tdf = !rf && trk_old != 0;   // (I^0: the first build, static or local, TrkPass)
  vgd_tdook = false;
  if (rf) {   // the file's light and its cut, as after the build that made them
    auto &id = pmy_pack->pmesh->mb_indcs;
    if (trk_old != 0) {TrkRstLoad(vgd_tds, 0);}
    TrkCut(D, std::max((cln_rcut_on ? cln_rcut : 0) - D.i0, 0));
    const Real lt = vgd_tdrh(0, 2*HrTdNd(), id.ks, id.js, id.is);
    if (lt > -1.0e299) {
      vgd_tdo = TrkMake("trk_tdo");
      if (trk_old != 0) {TrkRstLoad(vgd_tdo, 1);}
      vgd_tdot = lt;
      vgd_tdook = true;
    }
    if (trk_old != 0) {TrkLagRead();}
    vgd_tdrcyc = pmy_pack->pmesh->ncycle;   // (a redo of this step: HrTdRedo)
    vgd_tdrok = vgd_tdook;
    vgd_tdrot = vgd_tdot;
  } else if (trk_old != 0 && !cln_insteady) {
    // (I^0 made in a step, of a file without light or a start that is given: a redo makes it
    // again, HrTdRedo.  Kept, the redo's first build walked it as an old light, with floats
    // for S and its lag, and the closure moved by their rounding.  ClosureRedo keeps it: from
    // the accepted try on, HrTdAccept)
    vgd_tdrcyc = -2 - pmy_pack->pmesh->ncycle;
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRstLoad
//! \brief the cells' chi and S of I^n (q = 0) or I^{n-1} from a restart's channels (HrTdRst)

void RadiationVet::TrkRstLoad(const RayArr5D &x, const int q) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto h = Kokkos::create_mirror_view(x);
  auto f = vgd_tdrh;
  const int np = TrkNpast();
  for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
    for (int i = 0; i < id.nx1; ++i) {
      for (int j = 0; j < id.nx2; ++j) {
        for (int k = 0; k < id.nx3; ++k) {
          for (int d = 0; d < np; ++d) {
            h(m,i,j,k,d) = static_cast<RayReal>(f(m,np*q+d,k+id.ks,j+id.js,i+id.is));
          }
        }
      }
    }
  }
  Kokkos::deep_copy(x, h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLagWrite, TrkLagRead
//! \brief the light's lag in the restart file, behind all MeshBlocks' records: a header, then
//! the lag of I^n and of I^{n-1} (none of a settled light) by global point, way and lane,
//! every rank its own lines' run: any number of ranks and any MeshBlocks read it back

namespace {
constexpr int kTrkHd = 512;                    // the header's bytes
constexpr int64_t kTrkIo = int64_t{1} << 26;   // values at a time through the host

// (l: 1 the lag of I^n is there, 2 that of I^{n-1}; 4, 8 their TrkEnds, behind both)
void TrkLagHead(const TrkData &D, const int *set, const int64_t l, const bool dim,
                int64_t *h) {
  const int64_t v[] = {0x4b52545941524d56, 13, l, D.pt.m, D.pt.na, D.i0, D.n1, D.nct, D.n3,
                       static_cast<int64_t>(D.nsg), set[0], set[1], dim, set[2], 1,
                       D.nru, D.ng, D.nh, D.pt.k};
  std::fill(h, h + kTrkHd/8, 0);
  std::copy(std::begin(v), std::end(v), h);
}
}  // namespace

void RadiationVet::TrkLagWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one) {
  if (trk == nullptr || trk_old == 0 || !vgd_tds.is_allocated()) {return;}
  TrkData &D = *trk;
  DvceArray1D<float> e[2] = {TrkLag(vgd_tds, false), DvceArray1D<float>()};
  if (vgd_tdook) {e[1] = TrkLag(vgd_tdo, false);}
  int has = (e[0].size() > 0 ? 1 : 0) + (e[1].size() > 0 ? 2 : 0);
  const DvceArray1D<Real> ex[2] = {TrkEnds(vgd_tds, false), vgd_tdook ? TrkEnds(vgd_tdo, false) :
                                                            DvceArray1D<Real>()};
  for (int q = 0; q < 2; ++q) {has += (ex[q].size() > 0) ? 4 << q : 0;}
  const int64_t w = D.pt.Row()*D.nh;
  int64_t n = w*D.pt.n, nm = n;
#if MPI_PARALLEL_ENABLED   // (a rank without lines; packed files: as many flushes everywhere)
  MPI_Allreduce(MPI_IN_PLACE, &has, 1, MPI_INT, MPI_BOR, MPI_COMM_WORLD);
  if (!one) {MPI_Allreduce(MPI_IN_PLACE, &nm, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);}
#endif
  int64_t h[kTrkHd/8];
  TrkLagHead(D, trk_set, has, trk_dim, h);
  auto put = [&](const void *p, const IOWrapperSizeT m, const IOWrapperSizeT o) {
    if (f.Write_any_type_at(p, m, o, "byte", one) != m) {
      TrkFatal("the light's lag was not written to the restart file");
    }
    f.PackFlush();   // (p is used again)
  };
  if (D.me == 0 || one) {put(h, kTrkHd, at);} else {f.PackFlush();}
  const IOWrapperSizeT z = sizeof(float);
  const int64_t nt = one ? n : w*D.pt.na, s0 = one ? 0 : w*D.pt.a0;
  const int64_t io = kTrkIo/w*w;   // (whole rows)
  auto pq = D.pt.q;
  DvceArray1D<float> d("trk_iod", (has & 3) ? std::min(n, io) : 0);
  HostArray1D<float> b("trk_io", (has & 3) ? std::min(n, io) : 0);
  int64_t o = at + kTrkHd;
  for (int q = 0; q < 2; ++q) {
    if (!(has & (q + 1))) {continue;}
    for (int64_t c = 0; c < nm; c += io) {
      const int64_t m = std::min(io, n - c);
      if (m <= 0) {f.PackFlush(); continue;}
      const auto u = e[q];
      const int nr = u.size()/w;
      Kokkos::parallel_for("trk_io", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, m),
      KOKKOS_LAMBDA(const int64_t t) {   // (by line; not held: 0)
        const int p = pq((c + t)/w).p;
        d(t) = (p < nr) ? u(p*w + t % w) : 0.0f;
      });
      Kokkos::deep_copy(b, d);
      if (f.Packed()) {
        f.PackAdd(b.data(), z, D.nh, 1, m/D.nh, o + (s0 + c)*z);
        f.PackFlush();
      } else {
        put(b.data(), m*z, o + (s0 + c)*z);
      }
    }
    o += nt*z;
  }
  for (const auto &x : ex) {   // (every rank holds all lines' ends)
    const auto u = Kokkos::create_mirror_view_and_copy(HostMemSpace(), x);
    const int64_t nx = u.size();
    for (int64_t c = 0; c < nx; c += kTrkIo) {
      const int64_t m = std::min(kTrkIo, nx - c);
      if (D.me != 0 && !one) {f.PackFlush(); continue;}
      if (f.Packed()) {
        f.PackAdd(u.data() + c, sizeof(Real), m, 1, 1, o + c*sizeof(Real));
        f.PackFlush();
      } else {
        put(u.data() + c, m*sizeof(Real), o + c*sizeof(Real));
      }
    }
    o += nx*sizeof(Real);
  }
}

void RadiationVet::TrkLagRead() {
  if (trk_rstf.empty()) {return;}
  TrkData &D = *trk;
  int64_t h[kTrkHd/8], g[kTrkHd/8] = {0};
  IOWrapper f;
  f.Open(trk_rstf.c_str(), IOWrapper::FileMode::read, trk_rst1);
  bool ok = f.Read_bytes_at(g, 1, kTrkHd, trk_rsta, trk_rst1) == kTrkHd && g[1] == 13 &&
            g[3] >= 0 && g[3] <= 4*30;
  if (ok) {   // (the file's choice of points)
    if (g[3] != D.pt.m) {TrkHold(D, g[3]);}
    TrkLagHead(D, trk_set, g[2], g[12] != 0, h);
    if (trk_rst1) {h[4] = g[4];}
    h[18] = g[18];   // (TrkPts::k, below)
    if (!trk_rst1 && g[16] > 0 && g[16] <= g[9]) {h[15] = g[15]; h[16] = g[16];}   // (below)
    ok = std::equal(h, h + kTrkHd/8, g);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_CXX_BOOL, MPI_LAND, MPI_COMM_WORLD);
#endif
  if (!ok && D.me == 0) {
    std::printf("<rad_vet> NOTE ray_trk: no stored light at this step's start: the restart file "
                "has no lag of the light on these lines, it starts settled\n");
  }
  // (written without the light before I^n beside its lag: this file's first step walks both)
  const int kf = ok ? static_cast<int>(g[18]) : D.pt.k;
  if (kf != D.pt.k) {
    if (kf != 0) {
      TrkFatal("the restart file holds the light before the last in " + std::to_string(kf) +
               " parts a stretch: <rad_vet>/ray_trk_past must be " + std::to_string(kf));
    }
    trk_np = vgd_tds.data();
  }
  trk_dim = ok && g[12] != 0;
  const int64_t wn = D.pt.Row()*D.nh, w = (4 + 2*kf)*static_cast<int64_t>(D.nh), n = w*D.pt.n;
  const int64_t nt = trk_rst1 ? n : w*D.pt.na, s0 = trk_rst1 ? 0 : w*D.pt.a0;
  const IOWrapperSizeT z = sizeof(float);
  const int64_t io = kTrkIo/w*w;
  // the own points' runs: the first here, the first in the file, how many.  Where the file's
  // lines were dealt to another number of leaves, line by line
  std::vector<std::array<int64_t, 3>> run = {{0, s0/w, D.pt.n}};
  if (ok && (g[15] != D.nru || g[16] != D.ng)) {
    const int nlg = D.lns.size();
    std::vector<int> od, lf, np(nlg, 0);
    ok = g[16] <= nlg &&
         TrkDeal(D.lns, D.nsg, D.n3, static_cast<int>(g[16]), od, lf) == g[15];
    if (!ok) {TrkFatal("the restart file's light lies in another order of lines");}
    auto p0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), D.pt.p0);
    for (int l = 0; l < D.nl; ++l) {np[D.lid[l]] = p0(l+1) - p0(l);}
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, np.data(), nlg, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    std::vector<int64_t> at(nlg, 0);
    int64_t t = 0;
    for (int l : od) {at[l] = t; t += np[l];}
    run.clear();
    for (int l = 0; l < D.nl; ++l) {
      const int64_t a = at[D.lid[l]], m = p0(l+1) - p0(l);
      if (!run.empty() && run.back()[1] + run.back()[2] == a) {
        run.back()[2] += m;
      } else {
        run.push_back({p0(l), a, m});
      }
    }
    if (D.me == 0) {
      std::printf("<rad_vet> ray_trk: the restart file's light is of %d leaves, here are %d: "
                  "read line by line\n", static_cast<int>(g[16]), D.ng);
    }
  }
  auto pq = D.pt.q;
  HostArray1D<float> b("trk_io", (ok && (g[2] & 3)) ? std::min(n, io) : 0);
  DvceArray1D<float> d("trk_iod", b.size());
  int64_t o = trk_rsta + kTrkHd;
  for (int q = 0; q < 2 && ok; ++q) {
    if (!(g[2] & (q + 1))) {continue;}
    const RayArr5D &x = q ? vgd_tdo : vgd_tds;
    if (n > 0 && x.is_allocated()) {
      DvceArray1D<float> e = TrkLagMem(wn*D.pt.n);
      for (const auto &r : run) {
        for (int64_t y = 0; y < r[2]*w; y += io) {
          const int64_t m = std::min(io, r[2]*w - y), c = r[0]*w + y;
          if (f.Read_bytes_at(b.data(), 1, m*z, o + (r[1]*w + y)*z, trk_rst1) != m*z) {
            TrkFatal("the light's lag in the restart file is not complete");
          }
          Kokkos::deep_copy(d, b);
          Kokkos::parallel_for("trk_io", Kokkos::RangePolicy<DevExeSpace,
                               Kokkos::IndexType<int64_t>>(0, m),
          KOKKOS_LAMBDA(const int64_t t) {e(pq((c + t)/w).p*wn + t % w) = d(t);});
        }
      }
      trk_lags.push_back({x, e, D.pt.m});   // (all rows)
    }
    o += nt*z;
  }
  for (int q = 0; q < 2 && ok; ++q) {
    if (!(g[2] & (4 << q))) {continue;}
    const auto x = TrkEnds(q ? vgd_tdo : vgd_tds, true);
    const auto u = Kokkos::create_mirror_view(x);
    const int64_t nx = u.size();
    for (int64_t c = 0; c < nx; c += kTrkIo) {
      const IOWrapperSizeT m = std::min(kTrkIo, nx - c)*sizeof(Real);
      if (f.Read_bytes_at(u.data() + c, 1, m, o + c*sizeof(Real), trk_rst1) != m) {
        TrkFatal("the light at the x1 ends in the restart file is not complete");
      }
    }
    Kokkos::deep_copy(x, u);
    o += nx*sizeof(Real);
  }
  f.Close(trk_rst1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkDelay
//! \brief static lines drop (1/c) dI/dt: the next term is the change of the light while it
//! crosses its path, |dJ/dt|/(c J) min(1/chi, r), from the ray sets of t^n and t^{n+1}, of
//! the shells' means (a cell's own flicker cancels along a ray; cell by cell this is 50 times
//! the true error on m35). The worst shell goes to the log, with a warning where it passes the lines' own
//! error (their worst volume error, TrkSetup)

void RadiationVet::TrkDelay() {
  if (trk_old != 0 || trk == nullptr || !cln_have_n || !(cln_tn < cln_tm)) {
    return;
  }
  const TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic, n1 = D.n1, nji = nx3*nx2;
  const Real q = 1.0/(c_light*(cln_tm - cln_tn));
  std::vector<double> rm(n1);
  for (int i = 0; i < n1; ++i) {rm[i] = 0.5*(D.rf[i] + D.rf[i+1]);}
  DvceArray1D<Real> r("trk_dr", n1), s("trk_ds", 4*n1);
  auto rh = Kokkos::create_mirror_view(r);
  const bool box = (D.ce.g == TRK_CART);   // (its height for the radius)
  for (int i = 0; i < n1; ++i) {rh(i) = box ? D.rf[n1] - D.rf[0] : rm[i];}
  Kokkos::deep_copy(r, rh);
  auto org = D.org;
  auto a = cln_mn, b = cln_mc;
  auto op = opac;
  Kokkos::parallel_for("trk_delay", Kokkos::TeamPolicy<DevExeSpace>(
                       pmy_pack->nmb_thispack*nx1, Kokkos::AUTO),
  KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
    const int m = t.league_rank()/nx1, i = t.league_rank() % nx1, g = org(m,0) + i;
    if (g < ic || g >= n1) {return;}
    for (int l = 0; l < 4; ++l) {
      Real v = 0.0;
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(t, nji),
      [&](const int c, Real &v_) {
        const int k = c/nx2, j = c % nx2;
        const Real ja = a(m,CLN_J,k,j,i), jb = b(m,CLN_J,k,j,i);
        if (!(ja > 0.0 && jb > 0.0)) {return;}
        const Real x = op(m,VET_OP_T,k+ks,j+js,i+is);
        v_ += (l == 0) ? jb - ja : (l == 1) ? jb : (l == 2) ? 1.0 :
              (x*r(g) > 1.0) ? 1.0/x : r(g);
      }, v);
      Kokkos::atomic_add(&s(4*g+l), v);
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), s);
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, h.data(), 4*n1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  double w = 0.0;
  int at = ic;
  for (int i = ic; i < n1; ++i) {
    const double e = (h(4*i+2) > 0.0) ?
                     q*std::abs(h(4*i))/h(4*i+1)*h(4*i+3)/h(4*i+2) : 0.0;
    if (e > w) {w = e; at = i;}
  }
  const bool up = w > D.ev;
  if (D.me == 0 && (cln_verbose > 0 || (up && !trk_dl))) {
    std::printf("<rad_vet> ray_trk static, cycle %d: light changes by %.2e over its path "
                "(shell %d, r %.4e; the lines' own error %.2e)%s\n",
                pmy_pack->pmesh->ncycle, w, at + D.i0, rm[at], D.ev,
                !up ? "" : " WARNING: the delay of light matters more than the lines: "
                "ray_trk_old = 3 keeps it");
  }
  trk_dl = up;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdPoison
//! \brief dbg_poison: a discarded attempt's light, which no redo may read

void RadiationVet::TrkTdPoison() {
  for (const RayArr5D &a : {vgd_tdp, trk_cur}) {
    if (!a.is_allocated() || SameLight(a, vgd_tds) || SameLight(a, vgd_tdo)) {continue;}
    Kokkos::deep_copy(a, RayReal(cln_poison));
    for (auto &p : trk_lags) {
      if (SameLight(p.first, a)) {Kokkos::deep_copy(p.second, static_cast<float>(cln_poison));}
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdCopy, TrkTdSpare, TrkTdVec
//! \brief the held states of the cells, of I^n (vgd_tds), one more, x, and the one a build
//! writes (chi and S: TrkMake).
//! TrkTdVec: x (vgd_tdp) beside I^n for the second-order build, whose old light V = b0 x +
//! b1 I^n gives the rates (TrkLoad): x = I^{n-1} (BDF2) or the stage 1 light
//! (SDIRK2).  TrkTdSpare: where a build writes, never over I^n, x or I^{n-1}: a step tried
//! again takes the same light.  TrkTdCopy: the last build's light is I^{n+1}

void RadiationVet::TrkTdCopy() {
  if (trk_old == 0) {return;}   // (static lines: vgd_tds is one empty handle)
  std::swap(vgd_tds, trk_cur);
  if (SameLight(vgd_tds, trk_cur)) {trk_cur = RayArr5D();}
}

void RadiationVet::TrkTdSpare() {
  // (x: ClosureIterate and HrTdAccept swap it into vgd_tds for the build)
  if (!trk_s2) {vgd_tdp = vgd_tdo = RayArr5D();}
  trk_cur = RayArr5D();
  for (const RayArr5D &a : trk_free) {
    if (!SameLight(a, vgd_tds) && !SameLight(a, vgd_tdp) && !SameLight(a, vgd_tdo)) {
      trk_cur = a;
    }
  }
  if (trk_cur.is_allocated()) {return;}
  trk_cur = TrkMake("trk_cur");
  // (the ones in use and this)
  std::vector<RayArr5D> f = {trk_cur};
  for (const RayArr5D &a : {vgd_tds, vgd_tdp, vgd_tdo}) {
    bool in = !a.is_allocated();
    for (const RayArr5D &b : f) {in = in || SameLight(a, b);}
    if (!in) {f.push_back(a);}
  }
  trk_free = f;
}

void RadiationVet::TrkTdVec(const bool bdf, const Real b0, const Real b1) {
  if (trk_old == 0) {vgd_tdp = vgd_tds; return;}   // (nothing to combine)
  if (bdf) {
    trk_cur = RayArr5D();
    vgd_tdp = vgd_tdo;
  } else {
    vgd_tdp = trk_cur;
    trk_cur = RayArr5D();
  }
  trk_b[0] = b0;
  trk_b[1] = b1;
}

}  // namespace radvet
