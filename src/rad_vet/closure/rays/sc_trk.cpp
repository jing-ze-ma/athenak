//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk.cpp
//! \brief rad_vet/ray_trk: the rays as shared straight tracks through a spherical-polar
//! wedge (periodic phi, any MeshBlock layout, lines over ranks: sc_trk.hpp), in place of the sweep.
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
//! moments are 1/3 to a per cent only); energy fluxes need none of it.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_closure.cpp (TraceRays),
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
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"
#include "rad_vet/closure/rays/sc_trk_geo.hpp"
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
void TrkWire(const std::vector<TrkMsg> &q, const TrkData &D) {
#if MPI_PARALLEL_ENABLED
  if (q.empty()) {return;}
  const int64_t c = 1 << 24;   // (bytes of a piece)
  const int nn = (D.nr + D.np - 1)/D.np;
  const int ns = 2*std::max({(D.np - 1)*nn, nn - 1, D.nr - 1});
  auto w = ScratchView<DvceArray1D<Real>>("trk_wire", 2*ns*c/sizeof(Real));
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
  for (int r = 0; r < nr; ++r) {mx = std::max(mx, TRK_N*(D.rb[r+1] - D.rb[r]));}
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
    if (np > 1) {   // on the node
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
void TrkTreeHost(const TrkData &D, const DvceArray2D<Real> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), a);
  const int n = h.size(), nr = D.nr;
  std::vector<Real> g(static_cast<size_t>(n)*nr);
  MPI_Allgather(h.data(), n, MPI_ATHENA_REAL, g.data(), n, MPI_ATHENA_REAL,
                MPI_COMM_WORLD);
  for (int q = 0; q < n; ++q) {
    Real x[kTrkRanks];
    for (int r = 0; r < nr; ++r) {x[r] = g[static_cast<size_t>(r)*n + q];}
    h.data()[q] = TrkTree(x, nr);
  }
  Kokkos::deep_copy(a, h);
#endif
}

// x1 mirrors: a line enters with the light that left the same surface cell towards the
// mirrored direction ((mu, -t) beside its own (mu, t) outwards), here the mean of the
// three nearest exits.  Inner face: the line of the same p, psi + pi, exactly
void TrkMirrors(TrkData &D, const std::vector<trk::Line> &ln) {   // (all ranks' lines)
  if (!D.mir[0] && !D.mir[1]) {return;}
  const int nl = ln.size(), n3 = D.n3;
  D.eo = DvceArray2D<TrkReal>("trk_eo", 2*nl, n3);
  D.ei = DvceArray2D<TrkReal>("trk_ei", 2*nl, n3);
  D.mw = DvceArray2D<TrkReal>("trk_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("trk_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("trk_md", 2*nl, 3);
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  std::vector<std::vector<int>> at(D.nct + D.nc);   // the ends in a surface cell's slot
  for (int e = 0; e < 2*nl; ++e) {
    const bool in = (e % 2 == 0 && ln[e/2].core);
    const int *c = ln[e/2].e[e % 2];
    at[(in ? 0 : D.nct) + D.hs[c[0]].c0 + c[1]].push_back(e);
  }
  for (auto &v : at) {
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
        md(e,a) = (D.ce.g == TRK_CS) ? trk::MeshCs::Lanes().div[x][y] : ((x - y) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

// the mirrors' entering light from the last pass's exits; its largest change
Real TrkTurn(TrkData &D, const bool first) {
  auto eo = D.eo, ei = D.ei, mw = D.mw;
  auto ms = D.ms, md = D.md;
  const TrkCells ce = D.ce;
  const int n3 = D.n3;
  Real dm = 0.0, vm = 0.0;
  if (D.nr > 1) {   // (the ends of all lines)
    std::vector<int64_t> o;
    for (int l : D.lr) {o.push_back(static_cast<int64_t>(2*l)*n3);}
    TrkAll(DvceArray1D<TrkReal>(eo.data(), eo.size()), o, D);
  }
  const int e0 = 2*D.lr[D.me];
  Kokkos::parallel_reduce("trk_turn", Kokkos::RangePolicy<DevExeSpace>(e0*n3,
                          (e0 + 2*D.nl)*n3),
  KOKKOS_LAMBDA(const int t, Real &d, Real &v) {
    const int e = t/n3, a = t % n3;
    TrkReal x = 0.0;
    for (int b = 0; b < 3; ++b) {x += mw(e,b)*eo(ms(e,b),ce.Lane(a, md(e,b)));}
    d = fmax(d, first ? fabs(x) : fabs(x - ei(e,a)));
    v = fmax(v, fabs(x));
    ei(e,a) = x;
  }, Kokkos::Max<Real>(dm), Kokkos::Max<Real>(vm));
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    Real x[2] = {dm, vm};
    MPI_Allreduce(MPI_IN_PLACE, x, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
    dm = x[0]; vm = x[1];
  }
#endif
  return (vm > 0.0) ? dm/vm : 0.0;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkSumRanks
//! \brief all ranks' parts of a, summed as the leaves are, on every rank

void TrkSumRanks(TrkData &D, const DvceArray2D<Real> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int nr = D.nr, n = a.size(), n0 = a.extent(0);
  auto v = D.rv;
  const int64_t o = static_cast<int64_t>(D.me)*n;
  Kokkos::parallel_for("trk_ts0", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {v(o + q) = a(q % n0, q/n0);});
  std::vector<int64_t> at(nr + 1);
  for (int r = 0; r <= nr; ++r) {at[r] = static_cast<int64_t>(r)*n;}
  TrkAll(v, at, D);
  Kokkos::parallel_for("trk_ts1", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {
    Real x[kTrkRanks];
    for (int r = 0; r < nr; ++r) {x[r] = v(static_cast<int64_t>(r)*n + q);}
    a(q % n0, q/n0) = TrkTree(x, nr);
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPorts
//! \brief the merged lines' starts and the ends of lines that meet there (TrkRungs); all: the
//! lines leaf by leaf, leaf f's from lf[f] on; tn: an own line's two ends, 1 where the way in
//! begins with the cell it turns in

void TrkPorts(TrkData &D, const trk::Rungs &g, const std::vector<trk::Line> &all,
              const std::vector<int> &lf, const std::vector<char> &tn) {
  TrkRungs &N = D.rn;
  N = TrkRungs();
  if (g.f0 < 0) {return;}
  const int ng = D.ng, nr = D.nr, nf = ng/nr, nl = D.nl, la = D.lr[D.me];
  if (ng > kTrkRanks) {TrkFatal("ray_trk_merge: at most 64 leaves");}
  size_t ni = 0;
  for (auto &l : all) {ni = std::max<size_t>(ni, l.id + 1);}
  std::vector<int> port(ni, -1), c;
  std::vector<TrkReal> w, lw;
  N.p = {0}; N.m = {0}; N.t = {0};
  std::vector<int> r, dk, tl;
  std::vector<TrkEnd> e(2*static_cast<size_t>(nl), TrkEnd{-1, 0, 0});
  for (int k = g.f0; k < D.n1; ++k) {
    if (!g.on[k]) {continue;}
    const int p0 = c.size();
    N.k.push_back(k);
    for (int f = 0; f <= ng; ++f) {
      N.f.push_back(static_cast<int>(c.size()) - p0);
      if (f % nf == 0) {N.o.push_back(c.size() - p0);}
      for (int l = (f < ng) ? lf[f] : 0; f < ng && l < lf[f+1]; ++l) {
        const trk::Line &q = all[l];
        if (q.core < 2 || q.c0[0] != k) {continue;}
        port[q.id] = c.size();
        if (l >= la && l < la + nl) {
          e[2*static_cast<size_t>(l-la)] = {static_cast<int>(c.size()), 0, -1};
        }
        c.push_back(D.hs[k].c0 + q.e[0][1]);
        w.push_back(q.wd/D.w);
      }
    }
    N.p.push_back(c.size());
    N.mp = std::max(N.mp, N.p.back() - p0);
    const int64_t *o = &N.o[N.o.size() - (nr + 1)];
    N.mo = std::max(N.mo, static_cast<int>(o[D.me+1] - o[D.me]));
    // the own ends that meet here: leaf by leaf, port by port, in the lines' order
    const int np = N.p.back() - p0;
    for (int f = 0; f < nf; ++f) {
      std::vector<std::vector<std::array<int, 2>>> at(np);
      for (int l = lf[D.me*nf+f]; l < lf[D.me*nf+f+1]; ++l) {
        for (int d = 0; d < 2; ++d) {
          const int t = all[l].to[d];
          if (t >= 0 && all[l].e[d][0] == k - 1) {at[port[t]-p0].push_back({l, d});}
        }
      }
      for (int p = 0; p < np; ++p) {
        r.push_back(lw.size());
        for (auto &x : at[p]) {
          const trk::Line &q = all[x[0]];
          e[2*static_cast<size_t>(x[0]-la) + x[1]] = {p0 + p, q.e[x[1]][2],
                                                      static_cast<int>(lw.size())};
          const int z = 2*(x[0] - la) + x[1];
          if (tn[z]) {tl.push_back(z);}
          dk.push_back(q.e[x[1]][2]);
          lw.push_back(q.wd/D.w);
        }
      }
    }
    N.m.push_back(lw.size());
    N.t.push_back(tl.size());
    N.mr = std::max(N.mr, N.m[N.m.size()-1] - N.m[N.m.size()-2]);
  }
  r.push_back(lw.size());
  N.n = N.k.size();
  Put(N.c, "trk_pc_", c); Put(N.w, "trk_pw", w); Put(N.e, "trk_pe", e); Put(N.r, "trk_pr", r);
  Put(N.dk, "trk_pdk", dk); Put(N.lw, "trk_plw", lw); Put(N.tl, "trk_ptl", tl);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPassOn
//! \brief the light at rung q on its way: down to every rank (go = 0), or up, from the own ends
//! through the leaves' sums to the own ports, w I/w'.  All of it is I - S of the port's cell

template <int G>
void TrkPassUp(TrkData &D, const int q) {
  const TrkRungs &N = D.rn;
  const int n3 = D.n3, nr = D.nr, me = D.me, nf = D.ng/nr, ng = D.ng;
  const int np = N.p[q+1] - N.p[q], p0 = N.p[q], m0 = N.m[q];
  const int64_t *o = &N.o[q*(nr + 1)];
  auto x = N.x;
  auto r = N.r, dk = N.dk;
  auto lw = N.lw;
  auto w = N.w;
  const TrkStep<G> st = TrkLaneStep<G>(D);
  const int64_t up = N.Up(n3), sm = N.Sum(n3), al = N.All(nf, n3);
  // (the leaves' sums for rank a's ports: nf runs of them from nf o[a] on)
  auto rk = Kokkos::View<int *, DevMemSpace>("trk_ro_", nr + 1);
  auto rh = Kokkos::create_mirror_view(rk);
  for (int a = 0; a <= nr; ++a) {rh(a) = o[a];}
  Kokkos::deep_copy(rk, rh);
  const int64_t r0 = static_cast<int64_t>(p0)*nf;
  Kokkos::parallel_for("trk_rung_sum", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(np)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int p = t/n3, a = t % n3;
    int b = 0;
    while (rk(b+1) <= p) {++b;}
    for (int f = 0; f < nf; ++f) {
      Real s = 0.0;
      const int64_t y = r0 + static_cast<int64_t>(f)*np + p;
      for (int e = r(y); e < r(y+1); ++e) {
        s += lw(e)*x(static_cast<int64_t>(e - m0)*n3 + st.From(a, dk(e)));
      }
      x(sm + (static_cast<int64_t>(nf)*rk(b) + f*(rk(b+1) - rk(b)) + p - rk(b))*n3 + a) = s;
    }
  });
  const int64_t mo = o[me+1] - o[me], one = nf*mo*n3;
  std::vector<TrkMsg> q_;
  for (int a = 0; a < nr; ++a) {
    if (a != me) {
      q_.push_back({reinterpret_cast<char *>(x.data() + al + a*one),
                    static_cast<int64_t>(one*sizeof(Real)), a, true});
    }
  }
  for (int a = 0; a < nr; ++a) {
    if (a != me) {
      q_.push_back({reinterpret_cast<char *>(x.data() + sm + nf*o[a]*n3),
                    static_cast<int64_t>(nf*(o[a+1] - o[a])*n3*sizeof(Real)), a, false});
    }
  }
  TrkWire(q_, D);
  const int64_t mine = sm + nf*o[me]*n3, pm = p0 + o[me];
  Kokkos::parallel_for("trk_rung_up", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, mo*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    Real y[kTrkRanks];
    for (int f = 0; f < ng; ++f) {
      const int a = f/nf;
      y[f] = x(((a == me) ? mine : al + a*one) + (f % nf)*mo*n3 + t);
    }
    x(up + t) = TrkTree(y, ng)/w(pm + t/n3);
  });
}

// the light down for the tangents of TrkRungs::tl
template <int G>
void TrkPassTurn(TrkData &D, const int q) {
  const TrkRungs &N = D.rn;
  const int n3 = D.n3, t0 = N.t[q];
  const int64_t x0 = N.Dn(q, n3) - static_cast<int64_t>(N.p[q])*n3;
  const TrkStep<G> st = TrkLaneStep<G>(D);
  auto x = N.x;
  auto tl = N.tl, c = N.c;
  auto e = N.e;
  auto co = D.co;
  auto s = D.st;
  Kokkos::parallel_for("trk_rung_turn", Kokkos::RangePolicy<DevExeSpace>(0, (N.t[q+1] - t0)*n3),
  KOKKOS_LAMBDA(const int t) {
    const int y = tl(t0 + t/n3), a = t % n3;
    const TrkEnd z = e(y);
    const int k = st.To(a, z.dk);
    s(static_cast<size_t>(y)*n3 + a) = TrkCell{x(x0 + static_cast<int64_t>(z.g)*n3 + k),
                                               co(static_cast<int64_t>(c(z.g))*n3 + k).s};
  });
}

void TrkPassOn(TrkData &D, const int q, const bool go) {
  const TrkRungs &N = D.rn;
  if (go) {
    if (D.ce.g == TRK_CS) {TrkPassUp<TRK_CS>(D, q);} else {TrkPassUp<TRK_SP>(D, q);}
    return;
  }
  if (D.nr > 1) {
    std::vector<int64_t> o(D.nr + 1);
    for (int r = 0; r <= D.nr; ++r) {o[r] = N.o[q*(D.nr + 1) + r]*D.n3;}
    TrkAll(DvceArray1D<Real>(N.x.data() + N.Dn(q, D.n3), o[D.nr]), o, D);
  }
  if (D.ce.g == TRK_CS) {TrkPassTurn<TRK_CS>(D, q);} else {TrkPassTurn<TRK_SP>(D, q);}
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
  const bool cub = pm->use_cubed_sphere;
  if (!cub && (!pm->use_spherical_polar || !pm->three_d || pm->use_grid_stretch_theta)) {
    TrkFatal("the cubed sphere, or a 3-D spherical-polar wedge with uniform theta");
  }
  if (cub && pm->mesh_indcs.nx2 != pm->mesh_indcs.nx3) {TrkFatal("square panels only");}
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    if (cub) {break;}
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {TrkFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  int wt[2] = {0, 0};
  for (int e = 0; e < 2 && !cub; ++e) {
    const auto f = pm->mesh_bcs[e ? BoundaryFace::outer_x2 : BoundaryFace::inner_x2];
    wt[e] = (f == BoundaryFlag::periodic) ? 0 : ((f == BoundaryFlag::reflect) ? 1 :
            ((f == BoundaryFlag::polar) ? 2 : -1));
    if (wt[e] < 0) {TrkFatal("periodic, reflecting or polar x2 only");}
    if (wt[e] == 2 && (pm->mesh_indcs.nx3 % 2 != 0 ||
        fabs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) > 1.0e-9)) {
      TrkFatal("a pole: an even number of cells over 2 pi in x3 only");
    }
  }
  if (ibm_n > 0) {TrkFatal("no beam at the x1 faces");}
  trk = std::make_shared<TrkData>();
  TrkData &D = *trk;
  auto &mi = pm->mesh_indcs;
  if (i0 < 0) {i0 = (vgd_tdb0_rst >= 0) ? vgd_tdb0_rst : TrkBase();}
  if (cln_rcut_on) {   // (a restart has the same lines)
    vgd_tdb0_rst = i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", i0);
  }
  D.i0 = trk_i0 = i0;
  const int nsh = pm->layered ? pm->lay_nrow*id.nx1 : mi.nx1;   // the mesh's shells
  const int n1 = nsh - i0, n2 = mi.nx2, n3f = mi.nx3*pm->npanels;   // (its finest cells)
  int fm = 1;   // the coarsest layer (of the whole mesh: the same lanes for any i0)
  for (int r = 0; r < nsh/id.nx1; ++r) {fm = std::max(fm, pm->LayF(r));}
  const int n3 = cub ? 24 : n3f/fm;   // (lanes)
  if (cub && (n2/fm) % 2 != 0) {TrkFatal("an even number of cells along a panel's edge");}
  D.n1 = n1; D.n3 = n3; D.nh = n3;
  D.nr = global_variable::nranks; D.me = global_variable::my_rank;
  D.ng = trk_leaves;
  if (D.ng < 1 || (D.ng & (D.ng - 1)) != 0 || D.nr > D.ng || D.ng % D.nr != 0 ||
      D.nr > kTrkRanks) {
    TrkFatal("ray_trk_leaves a power of two, the ranks a power of two up to it (64)");
  }
  D.np = TrkNode(D.nr, trk_node);
  D.ce.g = cub ? TRK_CS : TRK_SP;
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
      a += rh(r,1)*(n3f/f/id.nx3);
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
        oh(g-P.g0,3) = n2/pm->LayF(l.lx1); oh(g-P.g0,4) = n3f/pm->LayF(l.lx1);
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
    auto xf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx1f);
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
  // the ladder: the faces nearest to r_top cos(ang)^(2 n), each between two shells of one
  // layer.  Lines merge at them (ray_trk_merge) from the lowest active one (trk_rung) on
  trk::Rungs rg;
  if ((trk_merge || cln_rcut_on) && trk_faces.empty()) {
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
  if (trk_merge && trk_rung < -1) {TrkRungStart(rfa);}
  D.rung = trk_rung;
  // under a ray cut the core lines hang on a face of the ladder above the base, so that a
  // moved base draws no line anew (trk::Rungs): the next one up, kept until the base passes
  // it or a second one fits between them
  rg.base = i0;
  if (cln_rcut_on) {
    const int nk = trk_faces.size();
    int q = 0;
    while (q < nk && trk_faces[q] < i0 + 2) {++q;}
    if (q == nk) {
      trk_hang = -1;
    } else if (trk_hang < trk_faces[q] || trk_hang > trk_faces[std::min(q + 1, nk - 1)]) {
      trk_hang = trk_faces[q];
    }
    rg.hang = (trk_hang > 0) ? trk_hang - i0 : 0;
    D.hang = trk_hang;
    pin_rcut_->SetInteger("rad_vet", "ray_trk_hang_now", trk_hang);
  }
  if (trk_merge && trk_rung >= 0 && trk_shell && ibc_x1min != VET_IBC_REFLECT &&
      ibc_x1max != VET_IBC_REFLECT) {
    rg.on.assign(n1 + 1, 0);
    for (int i : trk_faces) {
      if (i >= trk_rung && i - i0 > 1) {
        rg.on[i-i0] = 1;
        if (rg.f0 < 0) {rg.f0 = i - i0;}
      }
    }
    if (trk_thin) {   // (three rungs below the first: two below the photosphere's at least)
      const int q = std::lower_bound(trk_faces.begin(), trk_faces.end(), trk_rung) -
                    trk_faces.begin();
      rg.thin = (q >= 3) ? trk_faces[q-3] - i0 : 0;
    }
    rg.nc = trk_set[0]; rg.npsi = trk_set[1];
    rg.um = sin(0.5*trk_ang); rg.da = trk_ang*2.0/3.0; rg.dl = -2.0*log(cos(trk_ang));
    rg.nz = std::max(1, static_cast<int>(lround(0.5*M_PI/rg.da)));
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
  M.dp = (ms.x3max - ms.x3min)/n3f;
  M.rf = D.rf;
  for (int j = 0; j <= n2; ++j) {
    D.tf[j] = ms.x2min + j*M.dt;
    M.cf.push_back(cos(D.tf[j]));
  }
  M.tf = D.tf;
  M.wt[0] = wt[0]; M.wt[1] = wt[1];
  if (!trk_ntn) {   // the tangent lines from the mesh and one angle, ray_trk_ang
    // x: the shells' mean dr/r.  Lines tangent to one shell rise to sqrt(2 x) above the
    // horizon inside it: two shells share a family where both stay below the angle, else a
    // family a shell.  A cell sees the families of the ang^2/(2 x) shells below it within
    // the angle: together their azimuths are 2 pi/ang
    const Real x = log(M.rf[M.n1]/M.rf[0])/M.n1;
    if (!trk_angn && sqrt(4.0*x) < 0.2) {
      TrkFatal("the " + std::to_string(M.n1) + " shells are thin (dr/r = " +
               std::to_string(x) + "): name the angle between the lines, rad_vet/ray_trk_ang "
               "(0.3 on a star; the default 2 pi/192 is for coarse test meshes and would not "
               "fit in the memory here), or name the lines, ray_trk_nt and ray_trk_nta");
    }
    const Real two = (sqrt(4.0*x) < trk_ang) ? 2.0 : 1.0;
    const Real nf = std::max(1.0, SQR(trk_ang)/(2.0*two*x));
    const int mlt = 4;   // (the images in the mirrors)
    trk_set[2] = (two > 1.5) ? 0 : -1;
    trk_set[3] = mlt*std::max(1, static_cast<int>(lround(2.0*M_PI/(trk_ang*nf*mlt))));
  }
  const int nth = std::min(std::max(1u, std::thread::hardware_concurrency()/D.nr), 16u);
  // Every rank makes its share of the lines to count their crossings and forgets them; a
  // line's record (trk::Line) is on every rank, its crossings on the one that walks it
  auto share = [&](std::vector<trk::Line> &v, const size_t n0) {
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1) {   // (the records of the other ranks' lines are zeros)
      char *x = reinterpret_cast<char *>(v.data() + n0);
      const size_t n = (v.size() - n0)*sizeof(trk::Line), mx = size_t{1} << 30;
      for (size_t a = 0; a < n; a += mx) {
        MPI_Allreduce(MPI_IN_PLACE, x + a, static_cast<int>(std::min(mx, n - a)), MPI_BYTE,
                      MPI_BOR, MPI_COMM_WORLD);
      }
    }
#else
    (void) v; (void) n0;
#endif
  };
  auto make = [&](const auto &m) {
    auto v = trk::Build(m, trk_set[0], trk_set[1], trk_set[2], nth, trk_set[3], trk_set[4], rg,
                        D.me, D.nr);
    share(v, 0);
    // (starts in the finer cells of a coarser shell: none)
    v.erase(std::remove_if(v.begin(), v.end(), [](const trk::Line &l) {return l.ns == 0;}),
            v.end());
    for (size_t l = 0; l < v.size(); ++l) {v[l].id = l; v[l].to[0] = v[l].to[1] = -1;}
    if (rg.f0 >= 0) {trk::Merge(m, v, rg, nth, D.me, D.nr, share);}
    return v;
  };
  std::vector<trk::Line> all = cub ? make(Mc) : make(M);
  // the slots, the rows (i, j) and the layers' face frames
  std::vector<TrkSlt> sl;
  std::vector<int> fr(2*fm, -1), lof;   // (ro's first column of a layer; its F)
  int nrw = 0, nro = 0;
  for (int i = 0; i <= n1; ++i) {
    TrkShell h = {static_cast<int>(sl.size()), nrw, 1, 0, 0, {-1, -1}, -1, -1};
    if (i < n1) {
      const int F = M.F(i);
      h.u = fm/F; h.n2 = n2/F; h.n3 = n3f/F;
      // (cs: every slot its own areas and frames)
      const int nj = cub ? h.n2/2 : h.n2, nk = cub ? nj : h.u, no = cub ? nj*nk : nj;
      if (cub) {h.u = 1;}
      if (fr[F] < 0) {
        fr[F] = nro;
        nro += no;
        lof.push_back(F);
      }
      for (int j = 0; j < nj; ++j) {
        for (int k = 0; k < nk; ++k) {
          const int r = cub ? j*nk + k : j;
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
  // the leaves' lines: runs of about equal numbers of segments (6 GB of light, the same ones
  // on any number of ranks).  The lines come family by family and a family's crossings cost
  // their own time, so the leaves take the runs in turn, up and down: each holds some of
  // every kind.  Merged lines: every rung waits for all leaves, so the lines are shared out
  // kind by kind, those that end at one rung (tangents, merged ones) alike to all leaves
  std::vector<int> lf;   // the leaves' first lines
  {
    const double b = 2.0*n3*sizeof(TrkLight)*nsg/D.ng;
    const int nbl = std::max(1, static_cast<int>(std::ceil(b/6.0e9)));
    if (nlg < D.ng) {TrkFatal("fewer lines than leaves");}
    auto kind = [&](const trk::Line &l) {
      return (rg.f0 < 0) ? 0 : 2*l.e[1][0] + (l.core > 1 ? 1 : 0);
    };
    if (rg.f0 >= 0) {
      std::stable_sort(all.begin(), all.end(), [&](const trk::Line &x, const trk::Line &y) {
        return kind(x) < kind(y);
      });
    }
    std::vector<std::vector<int>> of(D.ng);   // (each leaf's lines)
    D.nru = 0;
    for (int l0 = 0, l1 = 0; l0 < nlg; l0 = l1) {
      size_t ns = 0;
      while (l1 < nlg && kind(all[l1]) == kind(all[l0])) {ns += all[l1++].ns;}
      const int nl = l1 - l0, nr = std::max(1, static_cast<int>(std::ceil(
                                   static_cast<double>(nbl)*ns/nsg)));
      const int nru = std::min(nr*D.ng, std::max(D.ng, nl/D.ng*D.ng));
      // (runs l0 + c[r] .. of a kind; fewer lines than leaves: a line each)
      std::vector<int> c = {0};
      size_t s = 0;
      for (int l = 1; l < nl; ++l) {
        s += all[l0+l-1].ns;
        const int left = nru - static_cast<int>(c.size());
        if (left > 0 && (nl - l <= left || static_cast<double>(s)*nru >=
                                           static_cast<double>(ns)*c.size())) {
          c.push_back(l);
        }
      }
      c.resize(nru + 1, nl);
      for (int r = 0; r < nru; ++r) {
        const int q = r/D.ng, f = (q % 2 == 0) ? r % D.ng : D.ng - 1 - r % D.ng;
        for (int l = c[r]; l < c[r+1]; ++l) {of[f].push_back(l0 + l);}
      }
      D.nru += nru;
    }
    std::vector<trk::Line> T;
    T.reserve(nlg);
    size_t n = 0;
    for (int f = 0; f < D.ng; ++f) {
      lf.push_back(T.size());
      for (int l : of[f]) {
        T.push_back(all[l]);
        T.back().s0 = n;
        n += all[l].ns;
      }
    }
    std::swap(all, T);
  }
  lf.push_back(nlg);
  const int nlf = D.ng/D.nr;
  for (int r = 0; r <= D.nr; ++r) {D.lr.push_back(lf[r*nlf]);}
  const int la = D.lr[D.me], nl = D.lr[D.me+1] - la;
  const size_t s1 = all[la].s0, nw = all[la+nl-1].s0 + all[la+nl-1].ns - s1;
  const std::vector<trk::Line> mine(all.begin() + la, all.begin() + la + nl);
  // (the own lines, segments from 0 on)
  const trk::Set S = cub ? trk::Segments(Mc, nth, rg, mine) : trk::Segments(M, nth, rg, mine);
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
  std::vector<double> vs(nc, 0.0), vt(nc);
#if MPI_PARALLEL_ENABLED
  if (D.me > 0) {
    MPI_Recv(vs.data(), nc, MPI_DOUBLE, D.me - 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  }
#endif
  for (auto &l : S.ln) {
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {vs[cid(S.sg[s])] += 2.0*l.wd*S.wl[s];}
  }
#if MPI_PARALLEL_ENABLED
  if (D.me + 1 < D.nr) {
    MPI_Send(vs.data(), nc, MPI_DOUBLE, D.me + 1, 0, MPI_COMM_WORLD);
  }
  if (D.nr > 1) {MPI_Bcast(vs.data(), nc, MPI_DOUBLE, D.nr - 1, MPI_COMM_WORLD);}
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
      } else {
        dc = M.cf[j0] - M.cf[j1];
        dp = M.dp*F;
        ar[sl[c].r] = {SQR(D.rf[i])*dc*dp, SQR(D.rf[i+1])*dc*dp, h*sin(D.tf[j0])*dp,
                       h*sin(D.tf[j1])*dp, h*(M.dt*F), h*(M.dt*F)};
      }
      vt[c] = 4.0*M_PI*dc*dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
      if (!(vs[c] > 0.0)) {TrkFatal("a cell without a line: a finer set (ray_trk_n)");}
      iv[c] = 1.0/vt[c];   // (the crossings' lengths are scaled to it, below)
      r0 = std::min(r0, vs[c]/vt[c]);
      r1 = std::max(r1, vs[c]/vt[c]);
    }
  }
  Put(D.iv, "trk_iv", iv); Put(D.hr, "trk_hr", hr);
  // a direction's components in the frame at the middle of a lateral face, from those at the
  // cell's centre
  D.ro = DvceArray2D<TrkReal>("trk_ro", 36, nro);
  auto ro = Kokkos::create_mirror_view(D.ro);
  if (cub) {
    D.fr = DvceArray2D<Real>("trk_fr", 45, nro);
    D.ne = DvceArray2D<TrkReal>("trk_nu", 2, nro);
  }
  auto frh = Kokkos::create_mirror_view(D.fr);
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
      const double q = Mc.h*F*(sl[c].k + 0.5), n[3] = {0.0, cos(q), -sin(q)};
      for (int a = 0; a < 2; ++a) {
        const double *y = e[0][1+a];
        nuh(a,o) = y[1]*n[1] + y[2]*n[2];
      }
    }
  }
  if (cub) {Kokkos::deep_copy(D.fr, frh); Kokkos::deep_copy(D.ne, nuh);}
  for (int o = 0; o < nro && !cub; ++o) {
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
  Put(D.ar, "trk_ar", ar);
  for (int f = 0; f <= nlf; ++f) {D.lf.push_back(lf[D.me*nlf + f] - la);}
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  TrkMirrors(D, all);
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
  const bool tab = cub ? TrkStep<TRK_CS>::rec : TrkStep<TRK_SP>::rec;
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    std::vector<TrkRec> rc(tab ? 2*nw : 0);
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
            r.lw = static_cast<TrkReal>(S.ln[l].wd/D.w);
            r.len = g.len;
            for (int c = 0; c < 3; ++c) {r.n[c] = z*g.n[c]; r.x[c] = g.xi[c] + g.xi[c+3];}
          }
        }
      }
    }
    Put(D.rc, "trk_rc", rc); Put(D.sx, "trk_sx", sx);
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
  std::vector<char> core(nl);
  std::vector<TrkReal> lw(nl);
  std::vector<unsigned> bo(nlf*nct + 1, 0), bent;
  std::vector<TrkReal> bwq;
  std::vector<std::vector<int>> bj(nlf*nct);
  for (int l = 0, f = 0; l < nl; ++l) {
    const trk::Line &q = S.ln[l];
    while (la + l >= lf[D.me*nlf + f + 1]) {++f;}
    s0[l] = q.s0 + no; core[l] = (q.core == 1);
    lw[l] = q.wd/D.w;
    for (int s = 0; s < q.ns; ++s) {sg[s0[l]+s].l = l;}
    if (core[l]) {bj[f*nct + sg[s0[l]].c].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < nlf*nct; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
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
  Put(D.sg, "trk_sg", sg); Put(D.off, "trk_off", off);
  Put(D.lw, "trk_lw", lw);
  Put(D.s0, "trk_s0", s0);
  Put(D.core, "trk_core", core); Put(D.boff, "trk_boff", bo);
  Put(D.bent, "trk_bent", bent); Put(D.bdk, "trk_bdk", bdk); Put(D.bwq, "trk_bwq", bwq);
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.nq = (std::max(std::min(static_cast<int64_t>(trk_store*1.0e9),
                            2*static_cast<int64_t>(nw)*n3*static_cast<int64_t>(sizeof(TrkLight))),
                   static_cast<int64_t>(mxs*n3*sizeof(TrkLight))) + sizeof(Real) - 1)/sizeof(Real);
  std::vector<char> tn(2*static_cast<size_t>(nl), 0);
  for (int l = 0; l < nl; ++l) {
    tn[2*l] = (S.ln[l].core == 0 && tu[l] == s0[l]);
    tn[2*l+1] = (S.ln[l].core == 0 && tv[l] == s0[l+1]);
  }
  TrkPorts(D, rg, all, lf, tn);
  // (leaf after leaf the sums of a tree's open branches; with rungs every leaf's own)
  for (int q = nlf; q > 0; q = (D.rn.n > 0) ? q - 1 : q/2) {
    D.us.push_back(DvceArray1D<Real>());
    D.bus.push_back(DvceArray2D<Real>("trk_bu", 5, nbu*n3));
  }
  D.nu = TRK_N*nt;
  if (D.nr > 1) {
    const int nf = std::max(id.nx2*id.nx3, id.nx1*std::max(id.nx2, id.nx3));
    // (TrkReduce: the parts of the node's ranks, then of the nodes, by runs that fit into
    // what is free then: the second tally or a batch's light; whole messages of TrkWire)
    const int64_t w = 1 << 21, nn = (D.nr + D.np - 1)/D.np;
    int64_t sp = (D.us.size() > 1) ? std::max(D.nq, D.nu) : D.nq;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &sp, 1, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
#endif
    D.rp = std::max(sp/std::max<int64_t>((D.np - 1)*nn, nn - 1)/w*w, w);
    auto num = [&](const int r) {return std::min(TRK_N*(D.rb[r+1] - D.rb[r]), D.rp);};
    int64_t nv = 0;
    for (int r = D.me % D.np; r < D.nr; r += D.np) {nv += (D.np - 1)*num(r);}
    nv = std::max(nv, (D.nr/D.np - 1)*num(D.me));
    // (what else crosses lies there too, a thing at a time: TrkData::rv)
    D.nsd = cub ? 5 : 3;
    D.nfb = static_cast<int64_t>(pm->nmb_total)*5*D.nsd*nf;
    const int64_t nbb = static_cast<int64_t>(D.nr)*5*nbu*n3;
    const int64_t nhv = static_cast<int64_t>(D.nr)*std::max(TRK_N*nc, 5*nbu);
    D.nv = std::max({nv, D.nfb + nbb, nhv, 6*D.rb[D.nr]});
  }
  TrkScratch();
  TrkRanges(D);
  RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
  RV_REALLOC(fvc_xn, nmb, id.nx3, id.nx2, id.nx1);
  D.ev = std::max(1.0 - r0, r1 - 1.0);
  if (D.me == 0 && trk_old == 0) {
    std::printf("<rad_vet> ray_trk: STATIC lines (ray_trk_old = 0): light crosses the grid "
                "at once in the closure, the moments keep dE/dt and dF/dt; no old light "
                "held; for light fronts (shock breakout) take ray_trk_old = 3\n");
  }
  if (D.me == 0) {
    std::printf("<rad_vet> ray_trk: set %d %d %d (tangent azimuths %d) from shell %d up, "
                "%d lines, %zu segments x %d lanes, %d leaves on %d ranks (%d a node); rank 0: %zu "
                "segments, %d batches (%.2f GB light), %zu open tallies of %.2f GB, "
                "sampled/true volume %.4f .. %.4f; shell-mean light %s\n", trk_set[0],
                trk_set[1], trk_set[2], trk_set[3], i0, nlg,
                nsg, n3, D.ng, D.nr, D.np, ns, D.nb,
                D.nq*sizeof(Real)/1.0e9, D.us.size(),
                D.nu*sizeof(Real)/1.0e9, r0, r1,
                (trk_shell && !D.mir[0] && !D.mir[1]) ? "told" : "not told");
  }
  size_t own = 0;
  auto add = [&](const auto &... v) {((own += v.span()*sizeof(*v.data())), ...);};
  add(D.hc, D.sg, D.rc, D.sx, D.off, D.lw, D.s0, D.tu, D.tv, D.core, D.boff, D.bent, D.bdk,
      D.bwq);
  for (auto &v : D.bus) {add(v);}
  // the tallies of I = 1: the same for every lane, of all lines on every rank
  {
    const TrkStore q = {D.q, n3};
    const int64_t nq = D.nq*sizeof(Real)/sizeof(TrkLight);   // (D.q may be longer: D.rv)
    Kokkos::parallel_for("trk_q1", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, nq),
    KOKKOS_LAMBDA(const int64_t t) {q.Put(t/n3, t % n3, TrkLight{1.0, 0.0, 1.0});});
  }
  Kokkos::deep_copy(D.b0, TrkCell{0.0, 1.0});
  Kokkos::deep_copy(D.cs, TrkCell{0.0, 0.0});
  Kokkos::deep_copy(D.gd, TrkSlope{0.0, 0.0, 0.0});
  TrkPack(D, false);
  TrkLeaves(D, 0.0, [](const int) {});
  D.iso = DvceArray2D<Real>("trk_iso", TRK_N, nc);
  D.biso = DvceArray2D<Real>("trk_biso", 5, nbu);
  auto u = D.us[0];
  auto iso = D.iso, bu = D.bus[0], bis = D.biso;
  const TrkMap mp = D.mp;
  const TrkCells ce = D.ce;
  par_for("trk_iso", DevExeSpace(), 0, nc - 1, 0, TRK_N - 1,
  KOKKOS_LAMBDA(const int c, const int v) {
    const TrkPos a = ce.Mesh(static_cast<int64_t>(c)*n3);
    const int g = mp.Gid(a.i, a.j, a.k);
    iso(v,c) = u(mp.At(TRK_N, g, a.i, a.j, a.k) + v*mp.Num(g));
  });
  par_for("trk_isob", DevExeSpace(), 0, nbu - 1, 0, 4,
  KOKKOS_LAMBDA(const int j, const int v) {bis(v,j) = bu(v,j*n3);});
  TrkTreeHost(D, iso);
  TrkTreeHost(D, bis);
  if (trk_shell && !D.mir[0] && !D.mir[1]) {
    TrkShellSet(D);
    const TrkData &M = *D.mn;
    add(M.cs, M.gd, M.be, M.co, M.b0, M.st, D.kt, D.ks, D.kf);
    for (size_t q = 0; q < M.us.size(); ++q) {add(M.us[q], M.bus[q]);}
  }
  D.own = 1.0e-9*own;
  if (!trk_inb) {TrkScratchDrop();}   // (the shared scratch is made next: not both at once)
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPack
//! \brief the cells as the walk and the tallies read them (TrkOne)

void TrkPack(TrkData &D, const bool dop) {
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  auto co = D.co;
  Kokkos::parallel_for("trk_pack", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.nc)*D.n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkCell c = cs(t);
    const TrkSlope g = gd(t);
    TrkVec b = {0.0, 0.0, 0.0, 1.0};
    if (dop) {b = be(t);}
    const TrkReal w = 1.0/(b.d*b.d), f = w*w;
    co(t) = TrkOne{c.chi*b.d, c.s*f,
                   {static_cast<float>(f*g.a), static_cast<float>(f*g.b),
                    static_cast<float>(f*g.c)},
                   {static_cast<float>(b.a), static_cast<float>(b.b),
                    static_cast<float>(b.c)}, 0.0f, 0.0f};
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, and S's slopes

void RadiationVet::TrkLoad() {
  TrkPhase("ph:trk_fill");
  TrkData &D = *trk;
  TrkScratch();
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
  const bool dop = ScDop(), cub = (ce.g == TRK_CS);
  par_for("trk_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    cs(t).chi = exp(v(m,0,k,j,i));
    cs(t).s = exp(v(m,1,k,j,i));
    if (dop) {
      const Real bx = v(m,2,k,j,i), by = v(m,3,k,j,i), bz = v(m,4,k,j,i);
      be(t).d = 1.0/sqrt(1.0 - (bx*bx + by*by + bz*bz));
      if (cub) {   // (the lane's axes, then the cell's frame)
        const int g = t % ce.n, o = ce.sl(t/ce.n).o;
        Real w[3], z[3];
        for (int c = 0; c < 3; ++c) {w[c] = la(g,c)*bx + la(g,3+c)*by + la(g,6+c)*bz;}
        for (int a = 0; a < 3; ++a) {
          z[a] = fr(3*a,o)*w[0] + fr(3*a+1,o)*w[1] + fr(3*a+2,o)*w[2];
        }
        be(t).a = z[0]; be(t).b = z[1]; be(t).c = z[2];
        return;
      }
      const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
      const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
      be(t).a = st*(cp*bx + sp*by) + ct*bz;
      be(t).b = ct*(cp*bx + sp*by) - st*bz;
      be(t).c = cp*by - sp*bx;
    }
  });
  if (D.nr > 1) {   // the other ranks' cells
    TrkPhase("ph:trk_gather");
    const int nv = dop ? 6 : 2;
    auto gb = D.rv;
    const TrkMap mp = D.mp;
    auto copy = [&](const bool out) {
      Kokkos::parallel_for("trk_gather", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        const TrkPos p = ce.Mesh(t);
        const int i = p.i, j = p.j, k = p.k;
        const int g = mp.Gid(i, j, k);
        if ((g >= mp.g0 && g < mp.g1) != out) {return;}
        const int64_t a = mp.At(nv, g, i, j, k), n = mp.Num(g);
        if (out) {
          gb(a) = cs(t).chi;
          gb(a+n) = cs(t).s;
          if (nv > 2) {
            gb(a+2*n) = be(t).a; gb(a+3*n) = be(t).b;
            gb(a+4*n) = be(t).c; gb(a+5*n) = be(t).d;
          }
        } else {
          cs(t).chi = gb(a);
          cs(t).s = gb(a+n);
          if (nv > 2) {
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
  auto iv = D.iv;
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const TrkPos p = ce.Pos(t);
    const int i = p.i, j = p.j, k = p.k;
    const TrkShell h = ce.sh(i);
    const TrkCell c = cs(t), z = {0.0, c.s};
    auto sl = [&](const TrkCell l, const TrkReal hl, const TrkReal h, const TrkCell u,
                  const TrkReal hu) {return TrkRise(c, l, hl, h, u, hu);};
    auto next = [&](const TrkPos &o, const int f) {return cs(ce.Cell(ce.Next(o, f)));};
    // the cell below or above: across layers the finer cells' volume mean, or the coarser
    // cell's own lateral slope taken to this column
    auto nb = [&](const int ii) {
      const int n2 = ce.sh(ii).n2;
      TrkPos a = p;
      a.i = ii;
      if (n2 == h.n2) {return cs(ce.Cell(a));}
      TrkCell o = {0.0, 0.0};
      if (n2 > h.n2) {
        const int q = n2/h.n2;
        TrkReal v = 0.0;
        for (int b = 0; b < q*q; ++b) {
          a.j = j*q + b/q;
          a.k = k*q + b % q;
          const int64_t e = ce.Cell(a);
          const TrkCell x = cs(e);
          const TrkReal w = 1/iv(e/n3);
          v += w;
          o.chi += w*x.chi;
          o.s += w*x.s;
        }
        o.chi /= v;
        o.s /= v;
        return o;
      }
      const int q = h.n2/n2;
      a.j = j/q;
      a.k = k/q;
      o = cs(ce.Cell(a));
      const TrkReal b = TrkRise(o, next(a, 2), 1.0, 1.0, next(a, 3), 1.0);
      const TrkReal d = TrkRise(o, next(a, 4), 1.0, 1.0, next(a, 5), 1.0);
      const TrkReal y = TrkReal(2*(j - a.j*q) + 1)/q - 1, x = TrkReal(2*(k - a.k*q) + 1)/q - 1;
      const TrkReal f = o.s/(Kokkos::fabs(b) + Kokkos::fabs(d) + TrkReal(1e-35));
      o.s += Kokkos::fmin(f, TrkReal(1.0))*(y*b + x*d);
      return o;
    };
    TrkSlope g;
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    g.a = sl(i > 0 ? nb(im) : z, hr(im), hr(i),
             i < n1 - 1 ? nb(ip) : z, hr(ip));
    g.b = sl(next(p, 2), 1.0, 1.0, next(p, 3), 1.0);
    g.c = sl(next(p, 4), 1.0, 1.0, next(p, 5), 1.0);
    const TrkReal f = TrkReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a) + Kokkos::fabs(g.b) +
                                             Kokkos::fabs(g.c) + TrkReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    gd(t) = g;
  });
  TrkPack(D, dop);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkCut
//! \brief the lines' parts below the ray cut

void TrkCut(TrkData &D, const int ic) {
  D.ic = ic;
}

//----------------------------------------------------------------------------------------
//! \fn void TrkRanges
//! \brief the batches (TrkRange) for the present ray cut: as many shells as the store holds
//! the light of, and the pieces of lines in each

void TrkRanges(TrkData &D) {
  const int64_t rows = D.nq*static_cast<int64_t>(sizeof(Real))/
                       (static_cast<int64_t>(sizeof(TrkLight))*D.n3);
  if (D.rgc == D.ic && D.rgq == rows) {return;}
  D.rgc = D.ic; D.rgq = rows;
  D.rg.clear();
  const int n1 = D.n1, ic = std::min(D.ic, n1), nlf = D.lf.size() - 1;
  // leaf f's batches in part go of the shells [lo, hi)
  auto cut = [&](const int f, const int go, const int lo, const int hi, const int y, int op) {
    const unsigned *e = &D.pe[(2*f + go)*(n1 + 1)];
    auto fit = [&](const int a, const int b) {return static_cast<int64_t>(e[b] - e[a]) <= rows;};
    auto put = [&](const int a, const int b) {
      D.rg.push_back({f, go, a, b, e[a], 0, 0, y, op, false});
      op = -1;
    };
    if (go) {
      for (int a = lo, b; a < hi; a = b) {
        for (b = std::min((a < ic) ? a + 2 : a + 1, hi); b < hi && fit(a, b + 1); ) {++b;}
        put(a, b);
      }
    } else {
      for (int b = hi, a; b > lo; b = a) {
        for (a = b - 1; a > lo && fit(a - 1, b); ) {--a;}
        put(a, b);
      }
    }
  };
  const int up = std::max(ic - 1, 0);   // (outwards: the exits of the shell below the cut)
  const TrkRungs &N = D.rn;
  if (N.n == 0) {
    for (int f = 0; f < nlf; ++f) {
      cut(f, 0, ic, n1, 0, -1);
      cut(f, 1, up, n1, 0, -1);
      if (!D.rg.empty()) {D.rg.back().last = true;}
    }
  } else {   // layer by layer: all lines down to a rung, its light handed on, the next layer
    if (N.k[0] < ic + 2) {TrkFatal("ray_trk_merge: a rung at the ray cut");}
    for (int go = 0; go < 2; ++go) {
      for (int q = 0; q <= N.n; ++q) {
        const int y = go ? q : N.n - q;
        const int lo = (y > 0) ? N.k[y-1] : (go ? up : ic), hi = (y < N.n) ? N.k[y] : n1;
        for (int f = 0; f < nlf; ++f) {
          cut(f, go, lo, hi, y, (q > 0 && f == 0) ? (go ? y - 1 : y) : -1);
        }
      }
    }
    std::vector<char> z(nlf, 0);
    for (int b = static_cast<int>(D.rg.size()) - 1; b >= 0; --b) {
      if (!z[D.rg[b].f]) {D.rg[b].last = true;}
      z[D.rg[b].f] = 1;
    }
  }
  D.nb = D.rg.size();
  // the pieces: along a way's part the shells do not turn, so a batch's are one run
  std::vector<int> q = {0};
  for (TrkRange &r : D.rg) {q.push_back(q.back() + 2*(D.lf[r.f+1] - D.lf[r.f]));}
  auto s0 = D.s0, tu = D.tu, tv = D.tv;
  auto sg = D.sg;
  auto pe = D.rn.e;
  const bool rung = (D.rn.n > 0);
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
          // (3 also where a merged line starts; a tangent's way in that starts outwards: st)
          const TrkEnd z = rung ? pe(2*l + d) : TrkEnd{-1, 0, 0};
          const int kind = way ? ((z.g >= 0) ? ((go && z.w >= 0) ? 0 : 3) : 1) :
                                 ((go && sg(s - st).c < cc) ? 2 : 0);
          pc(p0 + k) = TrkPiece{l, s, j1 - j0, 2*kind + d};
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
  if (D.rg[ib].op >= 0) {TrkPassOn(D, D.rg[ib].op, D.rg[ib].go == 1);}
  if (D.ce.g == TRK_CS) {
    TrkWalkAs<TRK_CS>(D, dop, td, ib, first);
  } else {
    TrkWalkAs<TRK_SP>(D, dop, td, ib, first);
  }
}

void RadiationVet::TrkBookOn(TrkData &D, const int ib, const Real top, const int lv,
                             const bool sides) {
  if (D.ce.g == TRK_CS) {
    TrkBook<TRK_CS>(D, ib, top, lv, sides);
  } else {
    TrkBook<TRK_SP>(D, ib, top, lv, sides);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkScratch
//! \brief the rays' source, the tallies and a batch's light, dead outside a build: over the mem_arena behind
//! the rays' sources (the solver's and the hydro's scratch, dead in a build), each in its
//! own memory where there is no room or no build is on (the lines' tallies of I = 1)

// the other ranks' parts (nv) lie in a sum that is free once the leaves are added: the
// second tally, or with one leaf a rank the batch's light, as large as the larger of both.
static bool TrkSecond(const TrkData &D) {return D.us.size() > 1 && D.nu >= D.nv;}
static int64_t TrkScratchLight(const TrkData &D) {
  return TrkSecond(D) ? D.nq : std::max(D.nq, D.nv);
}

static int64_t TrkAlign(const int64_t n) {return n + (64 - n % 64) % 64;}

// the cells' source, slopes and velocity; the lines' light at the ends of pieces and at the
// mesh's inner face
template <class T> static int64_t TrkReals(const int64_t n) {
  return TrkAlign((n*static_cast<int64_t>(sizeof(T)) + sizeof(Real) - 1)/sizeof(Real));
}
// (the light at two rungs)
static int64_t TrkRungLight(const TrkData &D) {
  return (D.rn.n > 0) ? D.rn.Num(D.ng/D.nr, D.ng, D.n3) : 0;
}
static int64_t TrkScratchSource(const TrkData &D) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3, nl = static_cast<int64_t>(D.nl)*D.n3;
  return TrkReals<TrkCell>(nt) +
         TrkReals<TrkOne>(nt) +
         TrkReals<TrkCell>(2*nl) + TrkReals<TrkCell>(nl) + TrkAlign(TrkRungLight(D));
}

// (the arena's Reals with it, from the arena's start)
int64_t RadiationVet::TrkScratchNeed() const {
  if (!vgd_trk || trk == nullptr) {return 0;}
  const int64_t nus = trk->us.size();
  return TrkAlign(marena_sw + MemArenaBuildNeed() + MemArenaTailNeed()) +
         nus*TrkAlign(trk->nu) + TrkAlign(TrkScratchLight(*trk)) + TrkScratchSource(*trk);
}

// how much more lines from 16 shells further down take, as a share: with that room a cut on
// its way down makes the arena anew a few times in a run, not with every re-make
static Real TrkDeeper(const TrkData &D, const Mesh *pm) {
  int64_t c = 0;
  for (int i = std::max(D.i0 - 16, 0); i < D.i0; ++i) {
    const int f = pm->LayF(i/pm->mb_indcs.nx1);
    c += static_cast<int64_t>(pm->mesh_indcs.nx2/f)*(pm->mesh_indcs.nx3/f)*pm->npanels;
  }
  return static_cast<Real>(c)/std::max<int64_t>(static_cast<int64_t>(D.nc)*D.n3, 1);
}

void RadiationVet::TrkScratch() {
  TrkData &D = *trk;
  const bool in = trk_inb && marena_on && marena_gl >= 0;
  int64_t off = TrkAlign(marena_sw + MemArenaBuildNeed() + MemArenaTailNeed());
  const int64_t need = TrkScratchNeed();
  if (in && need > static_cast<int64_t>(marena.extent(0))) {
    const Real more = marena_bound ? TrkDeeper(D, pmy_pack->pmesh) : 0.0;
    MemArenaRemake(need + static_cast<int64_t>(more*(need - off)));
  }
  const int64_t have = in ? marena.extent(0) : 0;
  D.ow.resize(D.us.size() + 8);
  auto set = [&](const size_t j, const char *nm, const int64_t n) {
    if (off + n <= have) {
      DvceArray1D<Real> x(marena.data() + off, n);
      off += TrkAlign(n);
      return x;
    }
    if (static_cast<int64_t>(D.ow[j].size()) < n) {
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
    src(D.co, "trk_co", nt);
    src(D.st, "trk_st", 2*nw);
    src(D.b0, "trk_b0", nw);
    if (D.rn.n > 0) {
      D.rn.x = set(j++, "trk_px", TrkRungLight(D));
      if (D.mn != nullptr) {D.mn->rn.x = D.rn.x;}
    }
  }
  const int64_t nl = TrkScratchLight(D);
  const DvceArray1D<Real> q = set(D.us.size(), "trk_q", nl);
  D.q = DvceArray1D<TrkReal>(reinterpret_cast<TrkReal *>(q.data()),
                             nl*sizeof(Real)/sizeof(TrkReal));
  if (D.mn != nullptr) {D.mn->q = D.q;}   // (its one lane, after the others')
  for (size_t j = 0; j < D.us.size(); ++j) {D.us[j] = set(j, "trk_u", D.nu);}
  {   // (the slopes and the velocity: only to make TrkOne, before the first tally is cleared)
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
    D.gd = DvceArray1D<TrkSlope>(reinterpret_cast<TrkSlope *>(D.us[0].data()), nt);
    D.be = DvceArray1D<TrkVec>(reinterpret_cast<TrkVec *>(D.us[0].data() + 3*nt), nt);
  }
  if (D.nr > 1) {D.rv = TrkSecond(D) ? D.us[1] : DvceArray1D<Real>(q.data(), D.nv);}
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
  trk->cs = trk->st = trk->b0 = DvceArray1D<TrkCell>();
  trk->gd = DvceArray1D<TrkSlope>();
  trk->be = DvceArray1D<TrkVec>();
  trk->co = DvceArray1D<TrkOne>();
  trk->rn.x = DvceArray1D<Real>();
  if (trk->mn != nullptr) {trk->mn->rn.x = trk->rn.x;}
  trk->ow.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLeaves
//! \brief the own batches, walked and booked, the leaves added as a tree: this rank's part
//! in us[0], bus[0]

void RadiationVet::TrkLeaves(TrkData &D, const Real top,
                             const std::function<void(int)> &walk, const bool sides) {
  std::vector<int> up;   // the open sums' heights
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
  const bool all = (D.rn.n > 0);   // (all leaves at once: each its tally to the end)
  const int nlf = D.lf.size() - 1;
  for (int f = 0; f < nlf && all; ++f) {Kokkos::deep_copy(D.bus[f], 0.0);}
  for (int b = 0; b < D.nb; ++b) {
    const int lv = all ? D.rg[b].f : static_cast<int>(up.size());
    if (!all && (b == 0 || D.rg[b-1].last)) {Kokkos::deep_copy(D.bus[lv], 0.0);}
    phase("ph:trk_walk");
    walk(b);
    phase("ph:trk_book");
    TrkBookOn(D, b, top, lv, sides);
    if (all || !D.rg[b].last) {continue;}
    phase("ph:trk_tree");
    int h = 0;
    for (; !up.empty() && up.back() == h; ++h) {
      up.pop_back();
      add(up.size(), up.size() + 1);
    }
    up.push_back(h);
  }
  phase("ph:trk_tree");
  for (int m = 1; all && m < nlf; m *= 2) {
    for (int f = 0; f + m < nlf; f += 2*m) {add(f, f + m);}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Before a fresh
//! start's cut or first rung is known, and at an inner face below the lines, the isotropic
//! light's

void RadiationVet::TrkHin() {
  const bool wait = (trk == nullptr && ((cln_rcut_on && cln_rcut < 0) ||
                                        (trk_merge && trk_rung < -1)));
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
  return std::max(0, c - 1 - std::max(cln_rcut_pad, 1)) & ~1;   // (even: Rungs::base)
}

static bool SameLight(const RayArr5D &a, const RayArr5D &b) {
  return a.is_allocated() && b.is_allocated() && a.data() == b.data();
}

// TrkHeld's step for one cell: u(s) its tallies of the held light, q its J and H/J (out:
// A, b), G what they were to be
template <class U>
KOKKOS_INLINE_FUNCTION
void TrkFit(const U &u, const Real *G, const bool last, Real *q, Real &w, Real &z) {
  const Real J = G[0], v = q[0];
  Real y[4] = {0.0, 0.0, 0.0, 0.0};
  if (J >= 0.0) {
    if (J == 0.0) {
      y[0] = -1.0e300;
    } else if (!(v > 0.0)) {   // (no steady light at all: an even one)
      y[0] = 1.0e300;
      y[1] = J;
    } else {
      Real d[3], h[3], N[6];
      Real s = 0.0;
      for (int b = 0; b < 3; ++b) {
        h[b] = q[1+b];
        d[b] = G[1+b] - h[b];
        s += d[b]*d[b];
      }
      s = sqrt(s);
      w = fmax(w, s);
      if (s > 1.0e-8) {z += 1.0;}
      y[0] = log(J/v);
      if (!last) {
        const Real r = u(TRK_J);
        const int A[6] = {0, 1, 2, 0, 0, 1}, B[6] = {0, 1, 2, 1, 2, 2};
        for (int b = 0; b < 6; ++b) {N[b] = TrkKat(u, b)/r - h[A[b]]*h[B[b]];}
        // N b = d, N = L D L^T; a direction the lines do not span is left alone
        const Real eps = 1.0e-14;
        const Real i0 = (N[0] > eps) ? 1.0/N[0] : 0.0;
        const Real l1 = N[3]*i0, l2 = N[4]*i0, n1 = N[1] - l1*N[3];
        const Real i1 = (n1 > eps) ? 1.0/n1 : 0.0;
        const Real p = N[5] - l1*N[4], l3 = p*i1, n2 = N[2] - l2*N[4] - l3*p;
        const Real i2 = (n2 > eps) ? 1.0/n2 : 0.0;
        const Real r1 = d[1] - l1*d[0], r2 = d[2] - l2*d[0] - l3*r1;
        y[3] = r2*i2;
        y[2] = r1*i1 - l3*y[3];
        y[1] = d[0]*i0 - l1*y[2] - l2*y[3];
        const Real b2 = 2.0*sqrt(y[1]*y[1] + y[2]*y[2] + y[3]*y[3]);
        const Real c = (b2 > 1.0e-8) ? log1p(b2)/b2 : 1.0;
        for (int b = 1; b < 4; ++b) {
          y[b] *= c;
          y[0] -= y[b]*h[b-1];
        }
      }
    }
  }
  for (int b = 0; b < 4; ++b) {q[b] = y[b];}
}

// batch b's store from the light x held by place and the line's lane
template <int G>
void TrkPutHeld(const TrkData &D, const int b, const TrkKept &x) {
  const TrkRange R = D.rg[b];
  const int n3 = D.n3, ah = D.ah, p0 = R.p0;
  const unsigned eb = R.e0;
  const TrkStep<G> st = TrkLaneStep<G>(D);
  const TrkStore q = {D.q, n3};
  auto pc = D.pc;
  auto sg = D.sg;
  Kokkos::parallel_for("trk_mean", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    const TrkPiece P = pc(p0 + t/n3);
    const int a = t % n3, d = P.f & 1;
    for (int j = 0, s = P.s; j < P.n; ++j, s += d ? -1 : 1) {
      const TrkSeg g = sg(s);
      const TrkReal v = static_cast<Real>(x(d ? g.e1 : g.e0, ah + a));
      q.Put((d ? g.e1 : g.e0) - eb, st.To(a, g.dk), TrkLight{v, 0.0, 0.0});
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::TrkHeld
//! \brief of a stored light x in every cell, all ranks' (a, 4 a cell): its mean J and its
//! flux H/J (J = -1: no rays there).  With g, the values a light was to have: the step (A, b)
//! that takes x nearer to them, x exp(A + b.n) on a line of direction n, or (last) the factor
//! of the energy alone.  Returns the largest |H/J - g's|, in n the cells above 1e-8
//!
//! x exp(A + b.n) is the light of the given J and H with the least relative entropy to x:
//! positive, and the steady light's shape is changed no more than H asks.  b by Newton's
//! method on the convex dual, whose curvature is K/J - (H/J)(H/J), its step cut as for any
//! mean of exp over directions |n| <= 1 (log(1 + 2 |b|)/(2 |b|): it cannot overshoot)
//! gm, am: the same of the shell-mean star's light, by slot

Real RadiationVet::TrkHeld(const RayArr5D &x, const DvceArray1D<Real> &g, const int64_t sh,
                           const bool last, DvceArray1D<Real> &a, Real &nn,
                           const DvceArray1D<Real> &gm, DvceArray1D<Real> &am) {
  TrkData &D = *trk;
  TrkScratch();
  const int n3 = D.n3, ic = D.ic, nct = D.nc*n3;
  const TrkCells ce = D.ce;
  auto put = [&](const TrkData &A, const int b) {   // (the held light at its places)
    if (A.ce.g == TRK_CS) {
      TrkPutHeld<TRK_CS>(A, b, TrkKeep(x));
    } else {
      TrkPutHeld<TRK_SP>(A, b, TrkKeep(x));
    }
  };
  TrkLeaves(D, 0.0, [&](const int b) {put(D, b);}, false);
  TrkReduce(D);
  TrkSpent(D.rv);
  if (a.extent(0) != 4*static_cast<size_t>(nct)) {
    a = DvceArray1D<Real>();
    a = DvceArray1D<Real>(Kokkos::view_alloc("trk_mj", Kokkos::WithoutInitializing),
                          4*static_cast<size_t>(nct));
  }
  auto c = D.rv;   // (free again)
  auto o = a;
  auto u = D.us[0];
  auto iso = D.iso;
  const TrkMap mp = D.mp;
  const bool fit = g.extent(0) > 0;
  Real off = 0.0, cnt = 0.0;
  Kokkos::parallel_reduce("trk_meanf", Kokkos::RangePolicy<DevExeSpace>(0, nct),
  KOKKOS_LAMBDA(const int t, Real &w, Real &z) {
    const TrkPos p = ce.Mesh(t);
    const int i = p.i, j = p.j, k = p.k;
    const int m = mp.Gid(i, j, k);
    if (m < mp.g0 || m >= mp.g1) {return;}
    const int64_t e = mp.At(TRK_N, m, i, j, k), n = mp.Num(m);
    Real q[4] = {-1.0, 0.0, 0.0, 0.0};
    if (i >= ic) {
      const Real r = u(e + TRK_J*n);
      q[0] = r/iso(TRK_J,t/n3);
      for (int b = 0; b < 3 && r > 0.0; ++b) {
        q[1+b] = (u(e + (TRK_HP+b)*n) + u(e + (TRK_HM+b)*n))/r;
      }
    }
    if (fit) {
      const int64_t f = 4*(t + sh);
      const bool in = (f >= 0 && i >= ic);
      const Real G[4] = {in ? g(f) : -1.0, in ? g(f+1) : 0.0, in ? g(f+2) : 0.0,
                         in ? g(f+3) : 0.0};
      TrkFit([&](const int v) {return u(e + v*n);}, G, last, q, w, z);
    }
    for (int b = 0; b < 4; ++b) {o(4*static_cast<int64_t>(t)+b) = q[b];}
  }, Kokkos::Max<Real>(off), Kokkos::Sum<Real>(cnt));
  for (int b = 0; b < 4 && D.nr > 1; ++b) {
    for (int in = 0; in < 2; ++in) {
      Kokkos::parallel_for("trk_meang", Kokkos::RangePolicy<DevExeSpace>(0, nct),
      KOKKOS_LAMBDA(const int t) {
        const TrkPos p = ce.Mesh(t);
        const int i = p.i, j = p.j, k = p.k;
        const int m = mp.Gid(i, j, k);
        const int64_t e = mp.At(1, m, i, j, k);
        if (in == 1) {
            o(4*static_cast<int64_t>(t)+b) = c(e);
          } else if (m >= mp.g0 && m < mp.g1) {
            c(e) = o(4*static_cast<int64_t>(t)+b);
          }
      });
      if (in == 0) {TrkAll(c, D.rb, D);}
    }
    TrkSpent(c);
  }
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &off, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &cnt, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (D.mn != nullptr) {   // the shell-mean star's lane, by the same steps
    TrkData &M = *D.mn;
    M.ic = D.ic;
    TrkLeaves(M, 0.0, [&](const int b) {put(M, b);}, false);
    TrkSumRanks(D, D.kt);
    TrkSpent(D.rv);
    const int64_t s1 = sh/n3;
    if (am.extent(0) != 4*static_cast<size_t>(D.nc)) {
      am = DvceArray1D<Real>("trk_mjm", 4*static_cast<size_t>(D.nc));
    }
    auto k = D.kt;
    auto om = am;
    const DvceArray1D<Real> gs = gm;
    Kokkos::parallel_for("trk_meanm", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
    KOKKOS_LAMBDA(const int c) {
      const int i = ce.sl(c).i;
      Real q[4] = {-1.0, 0.0, 0.0, 0.0};
      if (i >= ic) {
        const Real r = k(TRK_J,c);
        q[0] = r/iso(TRK_J,c);
        for (int b = 0; b < 3 && r > 0.0; ++b) {q[1+b] = (k(TRK_HP+b,c) + k(TRK_HM+b,c))/r;}
      }
      if (fit) {
        const int64_t f = 4*(c + s1);
        const bool in = (f >= 0 && i >= ic);
        const Real G[4] = {in ? gs(f) : -1.0, in ? gs(f+1) : 0.0, in ? gs(f+2) : 0.0,
                           in ? gs(f+3) : 0.0};
        Real w = 0.0, z = 0.0;
        TrkFit([&](const int v) {return k(v,c);}, G, last, q, w, z);
      }
      for (int b = 0; b < 4; ++b) {om(4*static_cast<int64_t>(c)+b) = q[b];}
    });
  }
  nn = cnt;
  return off;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRoom
//! \brief what the lines hold, in the log.  ask: before their lights are made; a rank whose
//! GPU has no room for them ends the run, with the numbers

void RadiationVet::TrkRoom(const bool ask) {
  const TrkData &D = *trk;
  const int nl = (trk_old == 0) ? 0 : 2;   // (TrkTdSpare)
  const Real gb = 1.0e-9, b = gb*2.0*D.ns*D.nh*sizeof(RayReal);
  Real free = 0.0, all = 0.0;
  size_t fr = 0, tt = 0;
#if defined(KOKKOS_ENABLE_CUDA)
  if (cudaMemGetInfo(&fr, &tt) == cudaSuccess) {free = gb*fr; all = gb*tt;}
#elif defined(KOKKOS_ENABLE_HIP)
  if (hipMemGetInfo(&fr, &tt) == hipSuccess) {free = gb*fr; all = gb*tt;}
#endif
  (void) fr;
  (void) tt;
  const bool full = ask && all > 0.0 && nl*b > free;
  Real x[4] = {b, D.own, -free, full ? 1.0 : 0.0};   // (the largest of all ranks)
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, x, 4, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (D.me == 0 && (cln_verbose > 0 || x[3] > 0.0)) {
    std::printf("<rad_vet> ray_trk memory, cycle %d: lines from shell %d, cut %d, %zu "
                "segments; the fullest GPU: old light %d x %.2f GB, tables %.2f GB, in all "
                "%.2f GB; free %s it %.2f of %.2f GB\n", pmy_pack->pmesh->ncycle, D.i0,
                vray_icut, D.nsg, nl, x[0], x[1], nl*x[0] + x[1], ask ? "for" : "beside",
                -x[2], all);
    std::fflush(stdout);
  }
  if (x[3] > 0.0) {
#if MPI_PARALLEL_ENABLED
    MPI_Barrier(MPI_COMM_WORLD);   // (rank 0 has printed)
#endif
    char m[320];
    std::snprintf(m, sizeof(m), "cycle %d: no room for the old light of the lines from "
                  "shell %d up (ray cut %d): %d x %.2f GB needed, %.2f GB free of %.2f",
                  pmy_pack->pmesh->ncycle, D.i0, vray_icut, nl, x[0], -x[2], all);
    TrkFatal(m);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkMove
//! \brief the lines anew, from shell i0 up: they cross the cells elsewhere.  The held
//! lights: the angular shape of the present state's static light, every cell's mean and
//! flux those of the old lines (TrkHeld: the energy and the momentum it holds are kept; the
//! steady light's own flux is wrong by its whole size behind a front that leaves the star).
//! Where the new lines' directions cannot carry the old flux (|H| ~ J) the flux gives way,
//! never the energy; the log counts those cells.  The static light is made in the first held
//! light and copied to the others before they are scaled: no light beside the held

void RadiationVet::TrkMove(const int i0) {
  const bool held = (trk_old != 0 && vgd_tds.is_allocated());
  const bool keep = held && !vgd_tdf;
  if (keep && vgd_tdook && HrTdOldHave()) {HrTdOldDev();}
  HrTdOldSync();
  vgd_tdohv = false;
  vgd_tdo2p = nullptr;
  const int j0 = trk->i0;
  RayArr5D *const x[3] = {&vgd_tds, &vgd_tdp, &vgd_tdo};
  DvceArray1D<Real> a[3], am[3];   // (am: the shell-mean star's)
  int of[3] = {-1, -1, -1};   // (two may be the same memory: TrkTdVec)
  if (keep) {TrkLoad();}
  for (int q = 0; q < 3; ++q) {
    if (!keep || !x[q]->is_allocated()) {continue;}
    for (int p = q; p >= 0; --p) {
      if (x[p]->data() == x[q]->data()) {of[q] = p;}
    }
    Real n = 0.0;
    if (of[q] == q) {TrkHeld(*x[q], {}, 0, true, a[q], n, {}, am[q]);}
  }
  for (int q = 0; q < 3 && held; ++q) {*x[q] = RayArr5D();}
  if (held) {trk_cur = RayArr5D();}
  trk = nullptr;
  TrkSetup(i0);
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): new lines\n",
                pmy_pack->pmesh->ncycle, j0, i0, vray_icut);
  }
  if (!held) {return;}
  TrkRoom(true);
  TrkData &D = *trk;
  const int n3 = D.n3;
  auto make = [&](const char *n) {
    return RayArr5D(Kokkos::view_alloc(std::string(n), Kokkos::WithoutInitializing), 1, 1,
                    1, 2*D.ns, D.nh);
  };
  vgd_tds = make("trk_old");
  if (!keep) {   // (no light yet: TraceRays makes it)
    if (cln_poisonon) {Kokkos::deep_copy(vgd_tds, RayReal(cln_poison));}
    return;
  }
  TrkLoad();
  TrkCut(D, vray_icut - i0);
  trk_cur = vgd_tds;
  TrkStatic(0, std::numeric_limits<int>::max());
  trk_cur = RayArr5D();
  auto sg = D.sg;
  const TrkCells ce = D.ce;
  int64_t sh = 0;   // (cell t here was t + sh)
  for (int i = std::min(i0, j0); i < std::max(i0, j0); ++i) {
    const int f = pmy_pack->pmesh->LayF(i/pmy_pack->pmesh->mb_indcs.nx1);
    const int64_t c = static_cast<int64_t>(pmy_pack->pmesh->mesh_indcs.nx2/f)*
                      (pmy_pack->pmesh->mesh_indcs.nx3/f)*pmy_pack->pmesh->npanels;
    sh += (i0 > j0) ? c : -c;
  }
  for (int q = 1; q < 3; ++q) {
    if (of[q] == q) {
      *x[q] = make("trk_old");
      Kokkos::deep_copy(DevExeSpace(), *x[q], vgd_tds);
    } else if (of[q] >= 0) {
      *x[q] = *x[of[q]];
    }
  }
  for (int q = 0; q < 3; ++q) {
    if (of[q] != q) {continue;}
    const RayArr5D y = *x[q];
    DvceArray1D<Real> st, sm;
    const int mx = 60;   // (passes; the light's stored digits end them before)
    Real off = 0.0, was = 0.0, n = 0.0;
    int p = 0;
    for (bool last = false; !last; ++p) {
      off = TrkHeld(y, a[q], sh, false, st, n, am[q], sm);
      last = (off < 1.0e-8 || p == mx || (p > 8 && off > 0.999*was));
      was = off;
      if (last) {off = TrkHeld(y, a[q], sh, true, st, n, am[q], sm);}   // (the energy alone)
      const DvceArray1D<Real> c = st;
      const TrkKept x_ = TrkKeep(y);
      const DvceArray1D<Real> cm = sm;
      const int nh = D.nh;
      Kokkos::parallel_for("trk_move", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(2*D.ns)*nh),
      KOKKOS_LAMBDA(const int64_t t) {
        const int64_t h = t/nh;
        const int l = t % nh;
        const TrkSeg g = sg(h/2);
        const int64_t z = (h & 1) ? g.e1 : g.e0;
        const int64_t e = 4*((l < n3) ? static_cast<int64_t>(g.c)*n3 + ce.Lane(l, g.dk) :
                                        static_cast<int64_t>(g.c));
        Real f[4];
        for (int b = 0; b < 4; ++b) {f[b] = (l < n3) ? c(e+b) : cm(e+b);}
        const Real w = (h & 1) ? -1.0 : 1.0;
        if (f[0] > 1.0e299) {
          x_(z,l) = f[1];
        } else if (f[0] != 0.0 || f[1] != 0.0 || f[2] != 0.0 || f[3] != 0.0) {
          x_(z,l) = static_cast<Real>(x_(z,l))*
                    exp(f[0] + w*(f[1]*g.n[0] + f[2]*g.n[1] + f[3]*g.n[2]));
        }
      });
    }
    if (cln_verbose > 0) {
      DvceArray1D<Real> z;
      Real k = 0.0;
      TrkHeld(y, {}, 0, true, z, k, {}, sm);
      const DvceArray1D<Real> b = a[q];
      Real de = 0.0, e0 = 0.0, e1 = 0.0;
      const int64_t nb = b.extent(0)/4;
      Kokkos::parallel_reduce("trk_moved", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t, Real &d, Real &s, Real &v) {
        const Real J = (t + sh >= 0 && t + sh < nb) ? b(4*(t + sh)) : -1.0;
        if (!(J > 0.0) || z(4*static_cast<int64_t>(t)) < 0.0) {return;}
        d = fmax(d, fabs(z(4*static_cast<int64_t>(t))/J - 1.0));
        s += J;
        v += z(4*static_cast<int64_t>(t));
      }, Kokkos::Max<Real>(de), Kokkos::Sum<Real>(e0), Kokkos::Sum<Real>(e1));
      if (D.me == 0) {
        std::printf("CLEAN ray TD moved light %d cycle %d: %d passes; energy off by %.1e in "
                    "a cell, %.1e in all; flux not held in %.0f cells (by up to %.1e c E)\n",
                    q, pmy_pack->pmesh->ncycle, p, de, e1/e0 - 1.0, n, off);
      }
    }
    a[q] = DvceArray1D<Real>();
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkStatic
//! \brief the present state's steady light into trk_cur, for the crossings of cells c0 to
//! c1 - 1 alone: what shells new to the rays hold

void RadiationVet::TrkStatic(const int c0, const int c1) {
  const int n3 = trk->nh;   // (the mean star's lane too)
  auto sg = trk->sg;
  const TrkKept y = TrkKeep(trk_cur);
  Kokkos::parallel_for("trk_static0", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(trk->ns)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int64_t s = t/n3;
    const int k = t % n3, c = sg(s).c;
    if (c < c0 || c >= c1) {return;}
    y(sg(s).e0,k) = static_cast<Real>(0.0);
    y(sg(s).e1,k) = static_cast<Real>(0.0);
  });
  const bool dop = ScDop();
  if (trk->mn != nullptr) {TrkShellStar(*trk, dop);}
  for (TrkData *d : {trk.get(), trk->mn.get()}) {
    if (d == nullptr) {continue;}
    d->w0 = c0;
    d->w1 = c1;
    d->wr = true;
    TrkRanges(*d);
    for (int b = 0; b < d->nb; ++b) {TrkWalkOn(*d, dop, false, b, true);}
    d->w0 = 0;
    d->w1 = std::numeric_limits<int>::max();
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRedo
//! \brief the first step's redos (ClosureRedo) take I^0 again: on the lines and with the
//! ray cut it was made with

void RadiationVet::TrkRedo(const bool save) {
  if (save) {
    trk_0[0] = trk->i0;
    trk_0[1] = trk->ic;
    trk_0[2] = trk->rung;
    trk_0[3] = trk_hang;
    return;
  }
  if (trk_merge) {TrkRungSet(trk_0[2]);}
  if (trk->i0 != trk_0[0] || trk->hang != trk_0[3] || trk->rung != trk_rung) {
    if (trk_old != 0) {   // (static lines: no light that lies on the lines)
      trk_cur = RayArr5D();
      vgd_tdo = RayArr5D();
      vgd_tdohv = false;
      vgd_tdook = false;
    }
    trk = nullptr;
    trk_hang = trk_0[3];
    TrkSetup(trk_0[0]);
  }
  TrkCut(*trk, trk_0[1]);
  if (cln_rcut_on) {
    vgd_tdb0_rst = trk->i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", trk->i0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungSet
//! \brief the first rung of the next build, also for the restart file

void RadiationVet::TrkRungSet(const int k) {
  if (k != trk_rung && global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray merge cycle %d first rung %d -> %d\n", pmy_pack->pmesh->ncycle,
                trk_rung, k);
  }
  trk_rung = k;
  pin_trk_->SetInteger("rad_vet", "ray_trk_rung_now", k);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungStart
//! \brief the first rung of the first lines, by the same rule (t < 1) from the rays' source
//! itself: no lines are made without it.  rf: the mesh's radial faces

void RadiationVet::TrkRungStart(const std::vector<Real> &rf) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nsh = rf.size() - 1;
  auto row = x1rows::Of(pmy_pack);
  auto v = vray_cs;
  auto vol = pmy_pack->pcoord->volume;
  std::vector<Real> s;
  repro::ShellSums("trk_rung0", 2, is + nsh, pmy_pack->nmb_thispack, id.ks, id.ke, id.js,
                   id.je, is, is + nsh - 1,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int g) {
    const int i = g - nx1*row(m);
    if (i < is || i > ie) {return 0.0;}
    return (q == 0) ? vol(m,k,j,i)*exp(v(m,0,k,j,i)) : vol(m,k,j,i);
  }, s, true);
  int f = -1;
  Real t = 0.0;
  for (int i = nsh - 1; i > trk_i0; --i) {
    const int g = is + i;
    t += s[g]/s[is+nsh+g]*(rf[i+1] - rf[i]);
    if (!(t < 1.0)) {break;}
    if (std::binary_search(trk_faces.begin(), trk_faces.end(), i)) {f = i;}
  }
  TrkRungSet(f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungMove
//! \brief the first rung of the next build, from the shell-mean star's depth t outside a face:
//! out to the lowest one with t < 1 when its own t > 1, one further in only when the second
//! one below has t < 1 too, so that a photosphere at a face does not move it back and forth

void RadiationVet::TrkRungMove() {
  const TrkData &D = *trk;
  const int nk = trk_faces.size();
  auto cs = D.mn->cs;
  auto hr = D.hr;
  const TrkCells ce = D.ce;
  DvceArray1D<Real> td("trk_rtau", D.n1 + 1);
  Kokkos::parallel_for("trk_rtau", Kokkos::RangePolicy<DevExeSpace>(0, D.n1),
  KOKKOS_LAMBDA(const int i) {td(i) = cs(ce.sh(i).c0).chi*hr(i);});
  auto t = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), td);
  for (int i = D.n1 - 1; i >= 0; --i) {t(i) += t(i+1);}
  auto thin = [&](const int q) {
    return q >= 0 && trk_faces[q] > D.i0 && t(trk_faces[q] - D.i0) < 1.0;
  };
  int q = 0, lo = 0;
  while (q < nk && trk_faces[q] < trk_rung) {++q;}
  while (lo < nk && !thin(lo)) {++lo;}
  if (trk_rung < 0 || q == nk || !thin(q)) {
    q = lo;
  } else if (thin(q - 2)) {
    --q;
  }
  TrkRungSet(q < nk ? trk_faces[q] : -1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::TrkPass() {
  if (trk == nullptr) {TrkFatal("no lines");}
  trk_inb = true;
  TrkPhase("ph:trk_setup");
  if (trk_merge && trk_rung >= 0) {   // (never at the cut)
    int k = -1;
    for (int i : trk_faces) {if (k < 0 && i >= trk_rung && i > vray_icut + 1) {k = i;}}
    TrkRungSet(k);
  }
  // (the cut near the lines' base, or far above it; static lines: the base a repeated step
  // began with)
  const int j0 = (trk_old == 0 && trk_i0 >= 0) ? trk_i0 : trk->i0;
  const bool base = (j0 > 0 && vray_icut < j0 + 2) ||
                    TrkBase() > j0 + 2*std::max(cln_rcut_pad, 1);
  if (trk_hang < 0) {trk_hang = trk->hang;}   // (as trk_i0: a first step tried again)
  const bool moved = base || j0 != trk->i0 || trk_hang != trk->hang ||
                     (trk_merge && trk->rung != trk_rung);
  if (moved) {
    TrkMove(base ? TrkBase() : j0);
  }
  TrkData &D = *trk;
  TrkScratch();
  TrkLoad();
  TrkPhase("ph:trk_setup");
  const int icl = vray_icut - D.i0;
  const int ic0 = D.ic;
  TrkCut(D, icl);
  if (D.mn != nullptr) {TrkShellStar(D, ScDop());}   // (before the tally takes D.be's place)
  TrkSpent(D.us[0]);   // (D.gd and D.be with it)
  // shells new to the rays: their old light is the steady one of the present state (it
  // carries the flux; as TrkMove: the lines' base must not show), made in the first held
  // light and copied to the others: their other crossings stay
  if (icl < ic0 && trk_old != 0) {
    const int c0 = D.hs[icl].c0, c1 = D.hs[ic0].c0, n3 = D.n3, nh = D.nh;
    auto sg = D.sg;
    if (SameLight(trk_cur, vgd_tds) || SameLight(trk_cur, vgd_tdp) ||
        SameLight(trk_cur, vgd_tdo)) {trk_cur = RayArr5D();}
    const RayArr5D sp = trk_cur;
    const RayArr5D c = vgd_tds.is_allocated() ? vgd_tds : vgd_tdp.is_allocated() ?
                       vgd_tdp : vgd_tdo;
    if (c.is_allocated()) {
      trk_cur = c;
      TrkStatic(c0, c1);
      trk_cur = sp;
    }
    for (const RayArr5D &a : {vgd_tds, vgd_tdp, vgd_tdo}) {
      if (!a.is_allocated() || SameLight(a, c)) {continue;}
      const TrkKept o = TrkKeep(a), x = TrkKeep(c);
      Kokkos::parallel_for("trk_oldcut", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.ns)*nh),
      KOKKOS_LAMBDA(const int64_t t) {
        const int64_t s = t/nh;
        const int k = t % nh;
        const TrkSeg g = sg(s);
        if (g.c < c0 || g.c >= c1) {return;}
        o(g.e0,k) = x(g.e0,k);
        o(g.e1,k) = x(g.e1,k);
      });
    }
    if (cln_verbose > 0 && vgd_tds.is_allocated()) {   // (the walk's line, HrTdBase)
      int64_t nr = 0;
      Kokkos::parallel_reduce("trk_oldcut_n", Kokkos::RangePolicy<DevExeSpace>(0, D.ns),
      KOKKOS_LAMBDA(const int q, int64_t &a) {
        if (sg(q).c >= c0 && sg(q).c < c1) {++a;}
      }, nr);
#if MPI_PARALLEL_ENABLED
      MPI_Allreduce(MPI_IN_PLACE, &nr, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
#endif
      if (D.me == 0) {
        std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): %lld crossings "
                    "of the lines\n", pmy_pack->pmesh->ncycle, ic0 + D.i0, vray_icut,
                    vray_icut, static_cast<long long>(2*nr*n3));
      }
    }
  }
  // (a build that HrTdKeep does not keep, the moments of I^n itself, writes no light)
  const bool kept = trk_old != 0 &&
                    (vgd_tdq > 0.0 || vgd_tdf || cln_insteady || vgd_tds1);
  if (kept) {TrkTdSpare();}
  if (icl != ic0 || moved) {TrkRoom(false);}
  Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool dop = ScDop(), td = (vgd_tdq != 0.0 && trk_old != 0);
  auto walk = [&](const int b, const bool first) {TrkWalkOn(D, dop, td, b, first);};
  if (D.mir[0] || D.mir[1]) {   // passes until the mirrors' light stays, from S each time
    const int npm = 64;         // (so that a restart repeats them)
    const Real tol = 1.0e-10;
    Real d0 = 0.0;
    int np = 0;
    bool ok = false;
    TrkRanges(D);
    D.wr = false;   // (the last walk alone writes the new light, maybe over the old)
    while (!ok && np < npm) {
      for (int b = 0; b < D.nb; ++b) {walk(b, np == 0);}
      const Real d = TrkTurn(D, np == 0);
      const Real g = (np > 1 && d0 > 0.0) ? std::min(d/d0, 0.999) : 0.5;
      ok = (np > 0 && d/(1.0 - g) < tol);
      d0 = d;
      ++np;
    }
    if (!ok && cln_verbose > 0 && D.me == 0) {
      std::printf("RAYTRK cycle %d: mirrors, last change %.1e after %d passes\n",
                  pmy_pack->pmesh->ncycle, d0, np);
    }
    Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
  }
  D.wr = kept;
  DvceArray1D<Real> own;   // (dbg_lay_book)
  if (cln_laydbg && D.nld > 0) {
    own = DvceArray1D<Real>("trk_layown", 2*static_cast<size_t>(D.nc)*D.n3);
  }
  TrkLeaves(D, top, [&](const int b) {
    walk(b, false);
    if (own.size() > 0) {TrkLayOwn(b, own);}
  });
  TrkPhase("ph:trk_reduce");
  TrkReduce(D);
  TrkSpent(D.rv);
  TrkSpent(D.rn.x);
  TrkPhase("ph:trk_shell");
  if (D.mn != nullptr) {   // the same lines through the shell-mean star (sc_trk_shell.cpp)
    TrkData &M = *D.mn;
    M.wr = kept;
    TrkLeaves(M, top, [&](const int b) {TrkWalkOn(M, dop, td, b, false);});
    TrkShellTell(D, top);
    TrkSpent(D.rv);
    TrkSpent(D.rn.x);
    if (trk_merge) {TrkRungMove();}
  }
  {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), D.cnt);
    for (int a = 0; a < 4; ++a) {D.nneg[a] = h(a);}
  }
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, D.nneg, sizeof(D.nneg)/sizeof(Real), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (D.me == 0 && cln_verbose > 0 && D.nneg[0] + D.nneg[1] + D.nneg[2] > 0.0) {
    const double nc = 2.0*D.nsg*D.n3;
    std::printf("RAYTRK cycle %d q %.3e: time order 1 instead of 2 in %.2g %% of all "
                "crossings (%.0f of %.0f; old light < 0 in %.0f); mean light < 0 in %.0f, "
                "S < 0 in %.0f\n", pmy_pack->pmesh->ncycle, vgd_tdq, 100.0*D.nneg[2]/nc,
                D.nneg[2], nc, D.nneg[3], D.nneg[0], D.nneg[1]);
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
      ob.push_back(static_cast<int64_t>(q)*5*nbu*n3);
    }
    o.push_back(static_cast<int64_t>(pmy_pack->pmesh->nmb_total)*5*nsd*nf);
    ob.push_back(static_cast<int64_t>(D.nr)*5*nbu*n3);
    TrkAll(fb, o, D);
    // the light no cell keeps: a sum over the ranks
    const DvceArray1D<Real> bb(D.rv.data() + D.nfb, D.nv - D.nfb);
    const int nr = D.nr, me = D.me;
    const int64_t nn = 5*static_cast<int64_t>(nbu)*n3;
    Kokkos::parallel_for("trk_bb0", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
    KOKKOS_LAMBDA(const int t) {
      for (int r = 0; r < 5; ++r) {bb(me*nn + static_cast<int64_t>(t)*5 + r) = bu(r,t);}
    });
    TrkAll(bb, ob, D);
    Kokkos::parallel_for("trk_bb1", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
    KOKKOS_LAMBDA(const int t) {
      for (int r = 0; r < 5; ++r) {
        Real x[kTrkRanks];
        for (int q = 0; q < nr; ++q) {x[q] = bb(q*nn + static_cast<int64_t>(t)*5 + r);}
        bu(r,t) = TrkTree(x, nr);
      }
    });
  }
  auto ar = D.ar;
  auto cl = cln_s;
  const int ic = D.ic;
  auto cs = D.cs;
  auto sb = fvc_dsb, xn = fvc_xn;
  const Real w4 = D.w/(4.0*M_PI);
  TrkPhase("ph:trk_faces");
  TrkHin();
  const bool x0 = D.mir[0], x1 = D.mir[1];
  // the same faces of one lane's light: uniform, and the shell-mean star's
  const TrkEdges eg = {ce, ar, n1, nct, x0, x1};
  const TrkSide si = {eg, iso, bis};
  const bool kn = (D.mn != nullptr);
  const TrkSide sm = kn ? TrkSide{eg, D.kt, D.kb} : si;
  auto kf = D.kf;
  const bool cub = (ce.g == TRK_CS);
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
    if (hi > 1) {return;}
    const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k;
    const int n2 = org(m,3);   // (the MeshBlock's layer)
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
      xn(m,k,j,i) = 0.0;
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the MeshBlock's own cell beside the face, and the layer across it
      const int io = (dir == 0 && i == nx1) ? gi - 1 : gi;
      const bool in = (dir == 0 && gi > 0 && gi < n1);
      const int no = in ? ce.sh(io == gi ? gi - 1 : gi).n2 : n2;
      // cs: a panel's high face lies in its last cells' slots, any other high one is the low
      // one of the cell beside it, from the same numbers
      const bool edge = cub && dir > 0 && hi && ((dir == 1) ? gj : gk % n2) % n2 == 0;
      const int back = (cub && !edge) ? 0 : 1;
      const int f_ = 2*dir + ((dir == 0 || back) ? hi : 0);
      const int cj = gj - (dir == 1 && hi && back), ck = gk - (dir == 2 && hi && back);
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
              a.k = p.k*nn/n2;
              return static_cast<Real>(cs(ce.Cell(a)).s);
            }
            const int q = nn/n2;
            Real v = 0.0;
            for (int b = 0; b < q*q; ++b) {
              a.j = p.j*q + b/q;
              a.k = p.k*q + b % q;
              v += cs(ce.Cell(a)).s;
            }
            return v/(q*q);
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
      const int64_t tc = ce.Num(io, cj, ck);
      const int lf = ce.OfMesh(f_, cub ? tc % n3 : 0), ld = lf/2;   // (in the lane's frame)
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
  auto iso = D.iso;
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
  auto bu = D.bus[0], bis = D.biso;
  const Real a0 = D.end[0], a1 = D.end[1], b0 = D.end[2], b1 = D.end[3];
  const bool cub = (ce.g == TRK_CS);
  auto la = D.la, fr = D.fr;
  auto ne = D.ne;
  auto gn = cln_gn;
  const int kb = KpSlot(cub);
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX);
  if (cln_verbose > 0) {
    Real nj = 0.0;
    Kokkos::parallel_reduce("trk_nj", Kokkos::RangePolicy<DevExeSpace>(D.hs[D.ic].c0*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a) {
      const TrkPos p = ce.Mesh(t);
      const int i = p.i, j = p.j, k = p.k;
      const int g = mp.Gid(i, j, k);
      if (g < mp.g0 || g >= mp.g1) {return;}
      const int64_t q = mp.At(TRK_N, g, i, j, k), n = mp.Num(g);
      if (!(u(q + TRK_J*n)/iso(TRK_J,t/n3) > u(q + TRK_X*n)/sc(t).chi)) {a += 1.0;}
    }, Kokkos::Sum<Real>(nj));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nj, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (nj > 0.0 && D.me == 0) {
      std::printf("RAYTRK cycle %d: told J <= 0 in %.0f cells\n", pmy_pack->pmesh->ncycle,
                  nj);
    }
  }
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
    const int gk = org(m,2) + k - id.ks, gm = m + mp.g0;
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        q[CLN_HP+a] = 0.25*en;
        q[CLN_HM+a] = -0.25*en;
        q[kb+4*a] = en/6.0;
      }
      if (cub) {   // (half ranges about the face families' normals, CsFamily's)
        for (int f = 0; f < 3; ++f) {
          Real n[3], w = 0.0;
          for (int c = 0; c < 3; ++c) {
            n[c] = (f == 0) ? gn.At<CLG_R>(m,c,k,j,i) :
                   gn.At<CLG_N>(m,3*f+c,k,j,i) + gn.At<CLG_N>(m,3*f+c,k+(f == 2),j+(f == 1),i);
            w += n[c]*n[c];
          }
          for (int c = 0; c < 3; ++c) {q[kb+3*f+c] = en/6.0*n[c]/sqrt(w);}
        }
        StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
        for (int a = 0; a < 9; ++a) {cs(m,CLN_KMC+a,k,j,i) = cs(m,kb+a,k,j,i);}
        return;
      }
      q[CLN_KMX] = en/6.0;
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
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
    const Real b = kn ? TrkCommon(jm, ke(TRK_J,c)/iso(TRK_J,c)) : 0.0;
    auto mo = [&](const int s) {
      const Real y = ut(s) + jm*(TrkEven(s) - iso(s,c));
      return kn ? y - b*kt(s,c) : y;
    };
    // (J': file head)
    const Real xj = ut(TRK_X)/static_cast<Real>(sc(t).chi);
    q[CLN_J] = q[CLN_JR] = jm - xj - (kn ? b*(kt(TRK_J,c) - kt(TRK_X,c)) : 0.0);
    for (int a = 0; a < 6; ++a) {q[CLN_D11+a] = TrkKat(mo, a);}
    for (int a = 0; a < 3; ++a) {
      q[CLN_HP+a] = mo(TRK_HP+a);
      q[CLN_HM+a] = mo(TRK_HM+a);
      km[a] = mo(TRK_KM+a);
      for (int b = 0; b < 3; ++b) {q[kb+3*a+b] = mo(TRK_KP+3*a+b);}
    }
    // the end cells' outward half ranges: the light the lines take out through the mesh's
    // x1 face (read by that face only; the face slots beyond the top are x1 ghosts)
    // Their momentum likewise (HrPi: div Pi, the flux that pushes the gas): the cell's mean
    // holds less of its outward light the thicker it is.  By the lines' own sum for
    // uniform light, so that this one is exact: 1/6 along r, 0 across
    if (gi == 0 && opn && i00 == 0) {
      q[CLN_HM] = -w4*ut(TRK_F+1)/A.r0;
      const Real g = ut(TRK_F+2)/iso(TRK_F+2,c);
      for (int a = 0; a < 3; ++a) {
        km[a] = (a == 0) ? g/6.0 : w4*(ut(TRK_F+2+a) - g*iso(TRK_F+2+a,c))/A.r0;
      }
      const Real v = kn ? ke(TRK_F+2,c)/iso(TRK_F+2,c) : 0.0;
      if (v > 0.0) {
        q[CLN_HM] += b*w4*(ke(TRK_F+1,c)/A.r0 - a0);
        for (int a = 0; a < 3; ++a) {
          km[a] -= b*((a == 0) ? (v - b0)/6.0 :
                             w4*(ke(TRK_F+2+a,c) - v*iso(TRK_F+2+a,c))/A.r0);
        }
      }
    }
    if (gi == n1 - 1) {
      const int y = ce.sh(gi).hr + c - ce.sh(gi).c0, z = y*n3 + t % n3;
      q[CLN_HP] = w4*bu(1,z)/A.r1;
      const Real g = bu(2,z)/bis(2,y);
      for (int a = 0; a < 3; ++a) {
        q[kb+a] = (a == 0) ? g/6.0 : w4*(bu(2+a,z) - g*bis(2+a,y))/A.r1;
      }
      const Real v = kn ? kh(2,y)/bis(2,y) : 0.0;
      if (v > 0.0) {
        q[CLN_HP] -= b*w4*(kh(1,y)/A.r1 - a1);
        for (int a = 0; a < 3; ++a) {
          q[kb+a] -= b*((a == 0) ? (v - b1)/6.0 :
                        w4*(kh(2+a,y) - v*bis(2+a,y))/A.r1);
        }
      }
    }
    q[CLN_C1] = ut(TRK_C1) - (kn ? b*kt(TRK_C1,c) : 0.0);
    if (cub) {csput(); return;}
    for (int a = 0; a < 3; ++a) {q[CLN_KMX+a] = km[a];}
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
  });
  for (auto &v : D.us) {TrkSpent(v);}
  HrShapes();
  TrkPhase(nullptr);
  trk_inb = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdInit
//! \brief the old light (one value per crossing and lane, 2*segment + way) made at the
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
  const int n3 = D.n3;
  const TrkCells ce = D.ce;
  const size_t ns = D.ns;
  const size_t nst = (trk_old == 0) ? 1 : 2*ns;   // (static lines: none held)
  const int nsl = (trk_old == 0) ? 1 : D.nh;
  // (the file's scalars are cell channels, the light its last part: TrkRstLoad)
  const bool rf = vgd_tdrh.extent_int(0) == pmy_pack->nmb_thispack &&
                  vgd_tdrh.extent_int(1) == HrTdNch() && (trk_old == 0 || TrkRstHave());
  if (pmy_pack->pmesh->ncycle > 0 && !rf && trk_old != 0 && D.me == 0) {
    std::printf("<rad_vet> NOTE ray_trk: the restart file has no old light of these lines, "
                "they start from the restart state\n");
  }
  TrkRoom(true);
  vgd_tds = RayArr5D(Kokkos::view_alloc("trk_old", Kokkos::WithoutInitializing), 1, 1, 1,
                     nst, nsl);
  if (trk_old == 0) {   // (else TrkTdSpare)
    trk_cur = RayArr5D("trk_cur", 1, 1, 1, nst, nsl);
  }
  if (cln_poisonon && trk_old != 0) {Kokkos::deep_copy(vgd_tds, RayReal(cln_poison));}
  vgd_tdb0 = 0;
  // (static lines need no first light: every build is made from its state alone)
  vgd_tdf = !rf && !vgd_tdloc && trk_old != 0;
  vgd_tdal = !rf && vgd_tdloc && trk_old != 0;
  vgd_tdook = false;
  vgd_tdoa = -1.0e300;
  if (rf) {   // the file's light and its cut, as after the build that made them
    auto &id = pmy_pack->pmesh->mb_indcs;
    TrkRstLoad(vgd_tds, 0);
    TrkCut(D, std::max((cln_rcut_on ? cln_rcut : 0) - D.i0, 0));
    vgd_tda = vgd_tdrh(0, HrTdNch() - 1, id.ks, id.js, id.is);
    const Real lt = vgd_tdrh(0, 0, id.ks, id.js, id.is);
    if (lt > -1.0e299) {
      HrTdOldSync();
      vgd_tdo = RayArr5D(Kokkos::view_alloc("trk_tdo", Kokkos::WithoutInitializing),
                         vgd_tds.layout());
      TrkRstLoad(vgd_tdo, 1);
      vgd_tdohv = false;
      vgd_tdot = lt;
      vgd_tdoa = vgd_tda;
      vgd_tdook = true;
    }
    vgd_tdrcyc = pmy_pack->pmesh->ncycle;   // (a redo of this step: HrTdRedo)
    vgd_tdrta = vgd_tda;
    vgd_tdrok = vgd_tdook;
    vgd_tdrot = vgd_tdot;
    vgd_tdroa = vgd_tdoa;
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
  if (rf || !vgd_tdloc || trk_old == 0) {return;}
  auto &id = pmy_pack->pmesh->mb_indcs;
  DvceArray1D<Real> e("trk_e", static_cast<size_t>(D.nc)*n3);
  auto org = D.org;
  auto u0_ = u0;
  par_for("trk_e0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}
    e(ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js, org(m,2) + k - id.ks)) =
        fmax(u0_(m,VET_E,k,j,i), 0.0);
  });
  if (D.nr > 1) {   // (all ranks' cells)
    TrkScratch();
    auto g = D.rv;
    const TrkMap mp = D.mp;
    for (int q = 0; q < 2; ++q) {
      Kokkos::parallel_for("trk_e1", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        const TrkPos p = ce.Mesh(t);
        const int i = p.i, j = p.j, k = p.k;
        const int m = mp.Gid(i, j, k);
        const int64_t a = mp.At(1, m, i, j, k);
        if (q == 1) {e(t) = g(a);} else if (m >= mp.g0 && m < mp.g1) {g(a) = e(t);}
      });
      if (q == 0) {TrkAll(g, D.rb, D);}
    }
    TrkSpent(g);
  }
  const TrkKept ts = TrkKeep(vgd_tds);
  auto sg = D.sg;
  if (D.mn != nullptr) {   // (the mean star's: the shells' mean)
    auto iv = D.iv;
    DvceArray1D<Real> z("trk_e0s", D.n1);
    Kokkos::parallel_for("trk_e0m", Kokkos::RangePolicy<DevExeSpace>(0, D.n1),
    KOKKOS_LAMBDA(const int i) {
      Real v = 0.0, x = 0.0;
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        const Real w = 1.0/iv(c);
        for (int l = 0; l < n3; ++l) {x += w*e(static_cast<size_t>(c)*n3 + l);}
        v += w*n3;
      }
      z(i) = x/v;
    });
    Kokkos::parallel_for("trk_e0n", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(2*ns)),
    KOKKOS_LAMBDA(const int64_t h) {ts(TrkRow(sg, h),n3) = z(ce.sl(sg(h/2).c).i);});
  }
  Kokkos::parallel_for("trk_old0", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(2*ns)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int64_t h = t/n3;
    const int a = t % n3;
    const TrkSeg g = sg(h/2);
    ts((h & 1) ? g.e1 : g.e0,a) = e(static_cast<size_t>(g.c)*n3 + ce.Lane(a, g.dk));
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkDelay
//! \brief static lines drop (1/c) dI/dt: the next term is the change of the light while it
//! crosses its path, |dJ/dt|/(c J) min(1/chi, r), from the ray sets of t^n and t^{n+1}, of
//! the shells' means (a cell's own flicker cancels along a ray; cell by cell this is 50 times
//! the true error on m35). The worst shell goes to the log, with a warning where it passes the lines' own
//! error (their worst volume error, TrkSetup)

void RadiationVet::TrkDelay() {
  if (!vgd_trk || trk_old != 0 || trk == nullptr || !cln_have_n || !(cln_tn < cln_tm)) {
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
  for (int i = 0; i < n1; ++i) {rh(i) = rm[i];}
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
//! \fn void RadiationVet::TrkRstWrite, TrkRstHave, TrkRstLoad
//! \brief the old light in the restart file, behind all MeshBlocks' records: a header, then
//! I^n and I^{n-1} by global segment, way and lane, every rank its own lines' run; so any
//! number of ranks and any MeshBlocks read it back.  The shell-mean star's light is one lane
//! more (TrkData::nh)

namespace {
constexpr int kTrkHd = 512;                    // the header's bytes
constexpr int64_t kTrkIo = int64_t{1} << 25;   // values at a time through the host

void TrkRstHead(const TrkData &D, const int *set, const int nl, int64_t *h) {
  const int64_t v[] = {0x4b52545941524d56, 2, nl, D.i0, D.n1, D.nct, D.n3,
                       static_cast<int64_t>(D.nsg), set[0], set[1], set[2], set[3], set[4],
                       static_cast<int64_t>(sizeof(RayReal)), D.nru, D.ng, D.nh};
  std::fill(h, h + kTrkHd/8, 0);
  std::copy(std::begin(v), std::end(v), h);
}
}  // namespace

// rows h0 .. h0 + n - 1 of the file (segment by segment along the lines, both ways: no
// place of a crossing, which the ranks and the leaves set) and the held light's
void TrkRstRows(const TrkData &D, const RayArr5D &x, const DvceArray1D<RayReal> &b,
                const int64_t h0, const int64_t n, const bool out) {
  const TrkKept y = TrkKeep(x);
  const int nh = D.nh;
  auto sg = D.sg;
  Kokkos::parallel_for("trk_rst", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, n*nh),
  KOKKOS_LAMBDA(const int64_t t) {
    RayReal &a = y(TrkRow(sg, h0 + t/nh), t % nh);
    if (out) {b(t) = a;} else {a = b(t);}
  });
}

void RadiationVet::TrkRstWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one) {
  if (!vgd_trk || trk == nullptr || trk_old == 0 || !vgd_tds.is_allocated()) {return;}
  TrkData &D = *trk;
  if (D.no > 0) {TrkFatal("dbg_trk_edge writes no restart file");}
  const bool two = vgd_tdook && HrTdOldHave();
  if (two) {HrTdOldDev();}
  int64_t h[kTrkHd/8];
  TrkRstHead(D, trk_set, two ? 2 : 1, h);
  auto put = [&](const void *p, const IOWrapperSizeT n, const IOWrapperSizeT o) {
    if (f.Write_any_type_at(p, n, o, "byte", one) != n) {
      TrkFatal("the old light was not written to the restart file");
    }
    f.PackFlush();   // (p is used again)
  };
  if (D.me == 0 || one) {put(h, kTrkHd, at);} else {f.PackFlush();}
  // (packed files: as many flushes on every rank)
  int64_t n = 2*static_cast<int64_t>(D.ns)*D.nh, nm = n;
#if MPI_PARALLEL_ENABLED
  if (!one) {MPI_Allreduce(MPI_IN_PLACE, &nm, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);}
#endif
  const IOWrapperSizeT z = sizeof(RayReal);
  const int64_t nt = one ? n : 2*static_cast<int64_t>(D.nsg)*D.nh;
  const int64_t s0 = one ? 0 : 2*static_cast<int64_t>(D.sa)*D.nh;
  const int64_t io = kTrkIo/D.nh*D.nh;
  HostArray1D<RayReal> b("trk_io", std::min(n, io));
  DvceArray1D<RayReal> bd("trk_iod", std::min(n, io));
  for (int q = 0; q < (two ? 2 : 1); ++q) {
    const RayArr5D &x = q ? vgd_tdo : vgd_tds;
    for (int64_t c = 0; c < nm; c += io) {
      const int64_t m = std::min(io, n - c);
      if (m <= 0) {f.PackFlush(); continue;}
      TrkRstRows(D, x, bd, c/D.nh, m/D.nh, true);
      Kokkos::deep_copy(Kokkos::subview(b, std::make_pair(int64_t{0}, m)),
                        Kokkos::subview(bd, std::make_pair(int64_t{0}, m)));
      const IOWrapperSizeT o = at + kTrkHd + (q*nt + s0 + c)*z;
      if (f.Packed()) {
        f.PackAdd(b.data(), z, D.nh, 1, m/D.nh, o);
        f.PackFlush();
      } else {
        put(b.data(), m*z, o);
      }
    }
  }
}

bool RadiationVet::TrkRstHave() {
  if (trk_rstf.empty()) {return false;}
  int64_t h[kTrkHd/8], g[kTrkHd/8] = {0};
  IOWrapper f;
  f.Open(trk_rstf.c_str(), IOWrapper::FileMode::read, trk_rst1);
  bool ok = f.Read_bytes_at(g, 1, kTrkHd, trk_rsta, trk_rst1) == kTrkHd;
  f.Close(trk_rst1);
  TrkRstHead(*trk, trk_set, g[2], h);
  ok = ok && std::equal(h, h + kTrkHd/8, g);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_CXX_BOOL, MPI_LAND, MPI_COMM_WORLD);
#endif
  return ok;
}

void RadiationVet::TrkRstLoad(const RayArr5D &x, const int q) {
  if (trk_old == 0) {Kokkos::deep_copy(x, RayReal(0.0)); return;}
  TrkData &D = *trk;
  const int64_t n = 2*static_cast<int64_t>(D.ns)*D.nh;
  const int64_t nt = trk_rst1 ? n : 2*static_cast<int64_t>(D.nsg)*D.nh;
  const int64_t s0 = trk_rst1 ? 0 : 2*static_cast<int64_t>(D.sa)*D.nh;
  const IOWrapperSizeT z = sizeof(RayReal);
  IOWrapper f;
  f.Open(trk_rstf.c_str(), IOWrapper::FileMode::read, trk_rst1);
  const int64_t io = kTrkIo/D.nh*D.nh;
  HostArray1D<RayReal> b("trk_io", std::min(n, io));
  DvceArray1D<RayReal> bd("trk_iod", std::min(n, io));
  for (int64_t c = 0; c < n; c += io) {
    const int64_t m = std::min(io, n - c);
    if (f.Read_bytes_at(b.data(), 1, m*z, trk_rsta + kTrkHd + (q*nt + s0 + c)*z,
                        trk_rst1) != m*z) {
      TrkFatal("the restart file's old light is not complete");
    }
    Kokkos::deep_copy(Kokkos::subview(bd, std::make_pair(int64_t{0}, m)),
                      Kokkos::subview(b, std::make_pair(int64_t{0}, m)));
    TrkRstRows(D, x, bd, c/D.nh, m/D.nh, false);
  }
  f.Close(trk_rst1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdPoison
//! \brief dbg_poison: a discarded attempt's light, which no redo may read

void RadiationVet::TrkTdPoison() {
  for (const RayArr5D &a : {vgd_tdp, trk_cur}) {
    if (!a.is_allocated() || SameLight(a, vgd_tds) || SameLight(a, vgd_tdo)) {continue;}
    Kokkos::deep_copy(a, RayReal(cln_poison));
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdCopy, TrkTdSpare, TrkTdVec
//! \brief the stored lights: I^n (vgd_tds) and one more, x.  TrkTdVec: x (vgd_tdp) beside
//! I^n for the second-order build, whose old light V = b0 x + b1 I^n is made crossing by
//! crossing (TrkWalk), not stored: x = I^{n-1} (BDF2) or the stage 1 light (SDIRK2).
//! TrkTdSpare: where a build writes: the second-order one over x (a crossing reads its own
//! value, then writes it), any other over the second light.  So a step tried again after
//! its BDF2 build has I^n alone: it takes SDIRK2's two builds, as a step without a past
//! (HrTdLateReady); one that failed before finds I^{n-1} too.  TrkTdCopy: the last build's
//! light is I^{n+1}

void RadiationVet::TrkTdCopy() {
  if (trk_old == 0) {return;}   // (static lines: vgd_tds is one empty handle)
  std::swap(vgd_tds, trk_cur);
  if (SameLight(vgd_tds, trk_cur)) {trk_cur = RayArr5D();}
}

void RadiationVet::TrkTdSpare() {
  if (trk_s2) {
    // (x: ClosureIterate and HrTdAccept swap it into vgd_tds for the build)
    trk_cur = vgd_tds;
    if (SameLight(vgd_tdo, vgd_tds)) {vgd_tdo = RayArr5D();}
    return;
  }
  RayArr5D a;
  for (RayArr5D *p : {&trk_cur, &vgd_tdp, &vgd_tdo}) {
    if (!a.is_allocated() && p->is_allocated() && !SameLight(*p, vgd_tds)) {a = *p;}
    *p = RayArr5D();
  }
  trk_cur = a.is_allocated() ? a : RayArr5D(
      Kokkos::view_alloc("trk_cur", Kokkos::WithoutInitializing), vgd_tds.layout());
}

void RadiationVet::TrkTdVec(const bool bdf, const Real b0, const Real b1) {
  if (trk_old == 0) {vgd_tdp = vgd_tds; return;}   // (nothing to combine)
  if (bdf) {
    trk_cur = RayArr5D();
    vgd_tdp = vgd_tdo;   // (the same memory)
  } else {
    vgd_tdp = trk_cur;
    trk_cur = RayArr5D();
  }
  trk_b[0] = b0;
  trk_b[1] = b1;
}

}  // namespace radvet
