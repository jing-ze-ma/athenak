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
#include "utils/scratch_view.hpp"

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
  const int ns = 2*std::max((D.np - 1)*nn, nn - 1);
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
// to rank r
void TrkReduce(TrkData &D) {
  if (D.nr == 1) {return;}
  const int nr = D.nr, me = D.me, np = D.np, l = me % np, n0 = me - l;
  auto u = D.us[0];
  auto v = D.rv;
  std::vector<TrkMsg> q;
  auto msg = [&](Real *x, const int64_t n, const int r, const bool in) {
    q.push_back({reinterpret_cast<char *>(x), static_cast<int64_t>(n*sizeof(Real)), r, in});
  };
  auto at = [&](const int r) {return TRK_N*D.rb[r];};
  auto num = [&](const int r) {return TRK_N*(D.rb[r+1] - D.rb[r]);};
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
void TrkMirrors(TrkData &D, const trk::Set &S, const std::function<int(const trk::Seg &)> &cid,
                const std::function<int(const trk::Seg &)> &lan) {
  if (!D.mir[0] && !D.mir[1]) {return;}
  const int nl = S.ln.size(), n3 = D.n3;
  D.eo = DvceArray2D<TrkReal>("trk_eo", 2*nl, n3);
  D.ei = DvceArray2D<TrkReal>("trk_ei", 2*nl, n3);
  D.mw = DvceArray2D<TrkReal>("trk_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("trk_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("trk_md", 2*nl, 3);
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  std::vector<std::vector<int>> at(D.nct + D.nc);   // the ends in a surface cell's slot
  auto seg = [&](const int e) {
    const trk::Line &l = S.ln[e/2];
    return S.sg[(e % 2) ? l.s0 + l.ns - 1 : l.s0];
  };
  for (int e = 0; e < 2*nl; ++e) {
    const bool in = (e % 2 == 0 && S.ln[e/2].core);
    at[(in ? 0 : D.nct) + cid(seg(e))].push_back(e);
  }
  for (auto &v : at) {
    for (int e : v) {
      const double *u = S.ln[e/2].ue[e % 2];
      int b[3] = {e, e, e};
      double d[3] = {1.0e300, 1.0e300, 1.0e300};
      for (int o : v) {
        const double *w = S.ln[o/2].ue[o % 2];
        double q = SQR(w[0] - u[0]) + SQR(w[1] + u[1]) + SQR(w[2] + u[2]);
        int c = o;
        for (int a = 0; a < 3; ++a) {
          if (q < d[a]) {std::swap(q, d[a]); std::swap(c, b[a]);}
        }
      }
      double sw = 0.0, g[3];
      for (int a = 0; a < 3; ++a) {
        g[a] = (d[a] < 1.0e299) ? S.ln[b[a]/2].wd/(d[a] + 1.0e-14) : 0.0;
        sw += g[a];
      }
      for (int a = 0; a < 3; ++a) {
        mw(e,a) = g[a]/sw;
        ms(e,a) = b[a];
        md(e,a) = ((lan(seg(e)) - lan(seg(b[a]))) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

// the mirrors' entering light from the last pass's exits; its largest change
Real TrkTurn(TrkData &D, const bool first) {
  auto eo = D.eo, ei = D.ei, mw = D.mw;
  auto ms = D.ms, md = D.md;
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
    for (int b = 0; b < 3; ++b) {x += mw(e,b)*eo(ms(e,b),(a + md(e,b)) % n3);}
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
//! \fn void RadiationVet::TrkSetup
//! \brief the lines of the global mesh from shell i0 up and the tables of the own ones.
//! i0: ray_cut_pad shells under the ray cut, so that it can move; none below it
//! is walked.  i0 < 0: the restart file's, else chosen here

void RadiationVet::TrkSetup(int i0) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  if (!pm->use_spherical_polar || !pm->three_d || pm->use_grid_stretch_theta) {
    TrkFatal("a 3-D spherical-polar wedge with uniform theta only");
  }
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {TrkFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  int wt[2];
  for (int e = 0; e < 2; ++e) {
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
  D.i0 = i0;
  const int nsh = pm->layered ? pm->lay_nrow*id.nx1 : mi.nx1;   // the mesh's shells
  const int n1 = nsh - i0, n2 = mi.nx2, n3f = mi.nx3;           // (its finest cells)
  int fm = 1;   // the coarsest layer (of the whole mesh: the same lanes for any i0)
  for (int r = 0; r < nsh/id.nx1; ++r) {fm = std::max(fm, pm->LayF(r));}
  const int n3 = n3f/fm;
  D.n1 = n1; D.n3 = n3; D.nh = n3;
  D.nr = global_variable::nranks; D.me = global_variable::my_rank;
  D.ng = trk_leaves;
  if (D.ng < 1 || (D.ng & (D.ng - 1)) != 0 || D.nr > D.ng || D.ng % D.nr != 0 ||
      D.nr > kTrkRanks) {
    TrkFatal("ray_trk_leaves a power of two, the ranks a power of two up to it (64)");
  }
  D.np = TrkNode(D.nr, trk_node);
  D.wt[0] = wt[0]; D.wt[1] = wt[1];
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
      gh(rh(l.lx1,0) + l.lx3*rh(l.lx1,1) + l.lx2) = g;
      const int a = l.lx1*id.nx1 - i0;
      go(g,0) = std::max(a, 0);
      go(g,1) = l.lx2*id.nx2;
      go(g,2) = l.lx3*id.nx3;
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
  }
  trk::Mesh M;
  M.n1 = n1; M.n2 = n2; M.n3 = n3f;
  for (int i = 0; i < n1 && pm->layered; ++i) {M.f.push_back(pm->LayF((i0 + i)/id.nx1));}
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
  trk::Set S = trk::Build(M, 4, 0.0, trk_set[0], trk_set[1], trk_set[2], fm, nth,
                              trk_set[3], trk_set[4]);
  // the slots, the rows (i, j) and the layers' face frames
  std::vector<TrkSlt> sl;
  std::vector<int> fr(2*fm, -1), lof;   // (ro's first column of a layer; its F)
  int nrw = 0, nro = 0;
  for (int i = 0; i <= n1; ++i) {
    TrkShell h = {static_cast<int>(sl.size()), nrw, 1, 0, 0, {-1, -1}, -1, -1};
    if (i < n1) {
      const int F = M.F(i);
      h.u = fm/F; h.n2 = n2/F; h.n3 = n3f/F;
      if (fr[F] < 0) {
        fr[F] = nro;
        nro += h.n2;
        lof.push_back(F);
      }
      for (int j = 0; j < h.n2; ++j) {
        for (int k = 0; k < h.u; ++k) {sl.push_back({i, j, k, nrw + j, fr[F] + j});}
      }
      nrw += h.n2;
      for (int f = 0; f < 2; ++f) {
        const int o = i + 2*f - 1;
        if (o >= 0 && o < n1 && M.F(o) > F) {
          h.ld[f] = D.nld;
          D.nld += h.n2*h.u;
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
    if (i == n1 - 1 || M.F(i+1) > M.F(i)) {
      h.hr = D.nbu + hc.size();
      for (int q = 0; q < h.n2*h.u; ++q) {hc.push_back(h.c0 + q);}
    }
    if (wt[1] != 0) {
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < h.u; ++k) {hc.push_back(sl.size() + h.c0 + (h.n2 - 1)*h.u + k);}
    }
  }
  D.nbu += hc.size();
  Put(D.hc, "trk_hc", hc);
  D.ce.n = n3;
  Put(D.ce.sh, "trk_sh", D.hs); Put(D.ce.sl, "trk_sl", sl);
  auto cid = [&](const trk::Seg &g) {
    return D.hs[g.i].c0 + g.j*D.hs[g.i].u + g.dk % D.hs[g.i].u;
  };
  auto lan = [&](const trk::Seg &g) {return g.dk/D.hs[g.i].u;};
  const size_t nsg = S.sg.size();
  D.nsg = nsg; D.nc = sl.size(); D.w = S.ln[0].wd;
  const int nlg = S.ln.size(), nc = D.nc;
  // batches: runs of lines of about equal numbers of segments, whose light fits in
  // ray_trk_store GB (the same ones on any number of ranks).  The lines come family by
  // family and a family's crossings cost their own time, so the leaves take the runs in
  // turn, up and down: each holds some of every kind
  std::vector<int> lf, lb;   // first lines: of the leaves, of the batches
  {
    const double b = 2.0*n3*sizeof(TrkLight)*nsg/D.ng;
    const int nbl = std::max(1, static_cast<int>(std::ceil(b/(trk_store*1.0e9))));
    const int nru = std::min(nbl, nlg/D.ng)*D.ng;
    if (nru < 1) {TrkFatal("fewer lines than leaves");}
    std::vector<int> c = {0};
    for (int l = 1; l < nlg; ++l) {
      const int left = nru - static_cast<int>(c.size());
      if (left > 0 && (nlg - l == left || static_cast<double>(S.ln[l].s0)*nru >=
                                          static_cast<double>(nsg)*c.size())) {
        c.push_back(l);
      }
    }
    c.push_back(nlg);
    D.nru = nru;
    trk::Set T;
    T.nfam = S.nfam; T.nc = S.nc; T.nring = S.nring;
    T.ln.reserve(nlg); T.sg.reserve(nsg); T.wl.reserve(nsg);
    for (int f = 0; f < D.ng; ++f) {
      lf.push_back(T.ln.size());
      for (int q = 0; q < nru/D.ng; ++q) {
        const int r = q*D.ng + ((q % 2 == 0) ? f : D.ng - 1 - f);
        lb.push_back(T.ln.size());
        for (int l = c[r]; l < c[r+1]; ++l) {
          trk::Line x = S.ln[l];
          const size_t a = x.s0;
          x.s0 = T.sg.size();
          T.ln.push_back(x);
          T.sg.insert(T.sg.end(), S.sg.begin() + a, S.sg.begin() + a + x.ns);
          T.wl.insert(T.wl.end(), S.wl.begin() + a, S.wl.begin() + a + x.ns);
        }
      }
    }
    std::swap(S, T);
  }
  lf.push_back(nlg);
  const int nlf = D.ng/D.nr;
  for (int r = 0; r <= D.nr; ++r) {D.lr.push_back(lf[r*nlf]);}
  const int la = D.lr[D.me], nl = D.lr[D.me+1] - la;
  const size_t s1 = S.ln[la].s0, nw = S.ln[la+nl-1].s0 + S.ln[la+nl-1].ns - s1;
  // dbg_trk_edge: segments of no line before the own ones, so many that the held light's
  // place 2^32 is in the middle of the own ones (a small run then sees what a large one does)
  const int no = trk_edge ? static_cast<int>((int64_t{1} << 31)/n3 -
                                             static_cast<int64_t>(nw/2)) : 0;
  if (no < 0) {TrkFatal("dbg_trk_edge: the lines hold 2^32 numbers without it");}
  const int64_t sa = static_cast<int64_t>(s1) - no;   // (own segment s is all's sa + s)
  const size_t ns = nw + no;
  D.nl = nl; D.ns = ns; D.sa = s1; D.no = no;
  {   // what the kernels and tables count in 32 bits (all else in 64)
    const int64_t n_ = n3;
    const std::pair<const char *, int64_t> q[] = {
      {"crossings of all ranks' lines, two ways", 2*static_cast<int64_t>(nsg)},
      {"crossings of this rank's lines, two ways", 2*static_cast<int64_t>(ns)},
      {"line ends x lanes", 2*static_cast<int64_t>(S.ln.size())*n_},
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
  std::vector<double> sw(nsg), vs(nc, 0.0), vt(nc);
  for (auto &l : S.ln) {
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      sw[s] = l.wd;
      vs[cid(S.sg[s])] += 2.0*l.wd*S.wl[s];
    }
  }
  std::vector<TrkReal> hr(D.n1);
  std::vector<TrkReal> iv(nc);
  std::vector<TrkArea> ar(nrw);
  double r0 = 1.0e300, r1 = 0.0;
  for (int i = 0; i < n1; ++i) {
    const double ra = D.rf[i], rb = D.rf[i+1], h = 0.5*(rb - ra)*(rb + ra);
    const int F = M.F(i);
    hr[i] = rb - ra;
    for (int j = 0; j < D.hs[i].n2; ++j) {
      const int j0 = j*F, j1 = j0 + F;
      const double dc = M.cf[j0] - M.cf[j1], dp = M.dp*F;
      ar[D.hs[i].r0+j] = {SQR(D.rf[i])*dc*dp, SQR(D.rf[i+1])*dc*dp, h*sin(D.tf[j0])*dp,
                          h*sin(D.tf[j1])*dp, h*(M.dt*F)};
      for (int k = 0; k < D.hs[i].u; ++k) {
        const int c = D.hs[i].c0 + j*D.hs[i].u + k;
        vt[c] = 4.0*M_PI*dc*dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
        if (!(vs[c] > 0.0)) {TrkFatal("a cell without a line: a finer set (ray_trk_n)");}
        iv[c] = 1.0/vt[c];   // (the crossings' lengths are scaled to it, below)
        r0 = std::min(r0, vs[c]/vt[c]);
        r1 = std::max(r1, vs[c]/vt[c]);
      }
    }
  }
  Put(D.iv, "trk_iv", iv); Put(D.hr, "trk_hr", hr);
  // a direction's components in the frame at the middle of a theta or phi face, from those
  // at the cell's centre
  D.ro = DvceArray2D<TrkReal>("trk_ro", 36, nro);
  auto ro = Kokkos::create_mirror_view(D.ro);
  for (int o = 0; o < nro; ++o) {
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
  size_t mxs = 0;
  for (int l : lb) {
    if (l < la || l >= la + nl) {continue;}
    const bool lead = std::find(lf.begin(), lf.end(), l) != lf.end();
    if (lead && !D.b1lf.empty()) {   // (the batch before ends its leaf)
      D.b1lf.back() = std::count(D.b0lf.begin(), D.b0lf.end(), 1) - 1;
    }
    D.bl.push_back(l - la); D.bs.push_back(S.ln[l].s0 - sa); D.b0lf.push_back(lead);
    D.b1lf.push_back(-1);
  }
  D.b1lf.back() = nlf - 1;
  D.nb = D.bl.size();
  D.bl.push_back(nl);
  D.bs.push_back(ns);
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  TrkMirrors(D, S, cid, lan);
  for (int b = 0; b < D.nb; ++b) {mxs = std::max(mxs, D.bs[b+1] - D.bs[b]);}
  std::vector<int> sb(ns);
  for (int b = 0; b < D.nb; ++b) {
    for (size_t s = D.bs[b]; s < D.bs[b+1]; ++s) {sb[s] = b;}
  }
  std::vector<TrkSeg> sg(ns, TrkSeg{});
  std::vector<unsigned> en(2*ns), cg(ns);
  std::vector<unsigned> off(6*static_cast<size_t>(nc)*D.nb + 1, 0);
  for (size_t s = no; s < ns; ++s) {
    const trk::Seg &g = S.sg[sa+s];
    const size_t c = cid(g) + static_cast<size_t>(nc)*sb[s];
    ++off[6*c + g.xf + 1];
    ++off[6*c + g.xb + 1];
    TrkSeg &o = sg[s];
    // (one scale per cell, so that its crossings sample its true volume)
    o.c = cid(g); o.len = S.wl[sa+s]*(vt[cid(g)]/vs[cid(g)]);
    o.dk = lan(g);
    for (int a = 0; a < 3; ++a) {o.n[a] = g.n[a];}
    for (int a = 0; a < 6; ++a) {o.xi[a] = g.xi[a];}
  }
  for (size_t q = 1; q < off.size(); ++q) {off[q] += off[q-1];}
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    std::vector<unsigned> ac(static_cast<size_t>(nc)*D.nb);
    for (size_t q = 0; q < ac.size(); ++q) {ac[q] = off[6*q]/2;}   // (two exits a segment)
    for (size_t s = no; s < ns; ++s) {
      const trk::Seg &g = S.sg[sa+s];
      const int c = cid(g);
      cg[ac[c + static_cast<size_t>(nc)*sb[s]]++] = s - D.bs[sb[s]];
      for (int d = 0; d < 2; ++d) {
        en[at[6*(c + static_cast<size_t>(nc)*sb[s]) + (d ? g.xb : g.xf)]++] =
            2*(s - D.bs[sb[s]]) + d;
      }
    }
  }
  if (D.nld > 0) {   // the exits that enter a finer cell, by the slot they land in
    std::vector<int> ldi(D.nld);
    for (int i = 0; i < n1; ++i) {
      for (int f = 0; f < 2; ++f) {
        for (int z = 0; z < D.hs[i].n2*D.hs[i].u && D.hs[i].ld[f] >= 0; ++z) {
          ldi[D.hs[i].ld[f]+z] = i;
        }
      }
    }
    std::vector<unsigned> lo(static_cast<size_t>(D.nld)*D.nb + 1, 0), le;
    std::vector<std::pair<size_t, unsigned>> x;   // (batch and slot, exit)
    for (int l = la; l < la + nl; ++l) {
      const size_t a = S.ln[l].s0 - sa, b = a + S.ln[l].ns;
      for (size_t s = a; s < b; ++s) {
        for (int d = 0; d < 2; ++d) {
          if (d ? s == a : s + 1 == b) {continue;}
          const trk::Seg &g = S.sg[sa+s], &h = S.sg[sa+s+1-2*d];
          if (M.F(h.i) >= M.F(g.i)) {continue;}
          const int z = D.hs[h.i].ld[h.i < g.i] + cid(h) - D.hs[h.i].c0;
          x.emplace_back(static_cast<size_t>(D.nld)*sb[s] + z, 2*(s - D.bs[sb[s]]) + d);
        }
      }
    }
    std::stable_sort(x.begin(), x.end(), [](const std::pair<size_t, unsigned> &a,
                     const std::pair<size_t, unsigned> &b) {return a.first < b.first;});
    for (auto &e : x) {
      ++lo[e.first+1];
      le.push_back(e.second);
    }
    for (size_t q = 1; q < lo.size(); ++q) {lo[q] += lo[q-1];}
    Put(D.lof, "trk_lof", lo); Put(D.le, "trk_le", le); Put(D.ldi, "trk_ldi", ldi);
  }
  const int nct = D.nct, nbu = D.nbu;
  std::vector<int> s0(nl + 1), bdk;
  std::vector<char> core(nl);
  std::vector<TrkReal> lw(nl);
  std::vector<unsigned> bo(nlf*nct + 1, 0), bent;
  std::vector<TrkReal> bwq;
  std::vector<std::vector<int>> bj(nlf*nct);
  for (int l = 0, f = 0; l < nl; ++l) {
    const trk::Line &q = S.ln[la+l];
    while (la + l >= lf[D.me*nlf + f + 1]) {++f;}
    s0[l] = q.s0 - sa; core[l] = q.core;
    lw[l] = q.wd/D.w;
    for (int s = 0; s < q.ns; ++s) {sg[s0[l]+s].l = l;}
    if (core[l]) {bj[f*nct + sg[s0[l]].c].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < nlf*nct; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
      bdk.push_back(sg[s0[l]].dk);
      bwq.push_back(S.ln[la+l].wd/D.w);
    }
    bo[j+1] = bent.size();
  }
  D.bf = DvceArray2D<TrkReal>("trk_bf", std::max<size_t>(bent.size(), 1), 3);
  auto bfh = Kokkos::create_mirror_view(D.bf);
  for (size_t e = 0; e < bent.size(); ++e) {
    for (int a = 0; a < 3; ++a) {bfh(e,a) = S.sg[sa+s0[bent[e]]].fe[a];}
  }
  Kokkos::deep_copy(D.bf, bfh);
  Put(D.sg, "trk_sg", sg); Put(D.en, "trk_en", en); Put(D.ce_s, "trk_ce", cg); Put(D.off, "trk_off", off);
  Put(D.lw, "trk_lw", lw);
  Put(D.s0, "trk_s0", s0);
  D.lo = DvceArray1D<int>("trk_lo", nl);
  D.hi = DvceArray1D<int>("trk_hi", nl);
  Put(D.core, "trk_core", core); Put(D.boff, "trk_boff", bo);
  Put(D.bent, "trk_bent", bent); Put(D.bdk, "trk_bdk", bdk); Put(D.bwq, "trk_bwq", bwq);
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.cs = DvceArray1D<TrkCell>("trk_cs", nt);
  D.gd = DvceArray1D<TrkSlope>("trk_gd", nt);
  D.be = DvceArray1D<TrkVec>("trk_be", nt);
  D.nq = (2*mxs*n3*sizeof(TrkLight) + sizeof(Real) - 1)/sizeof(Real);
  D.b0 = DvceArray1D<TrkCell>("trk_b0", static_cast<size_t>(nl)*n3);
  for (int q = nlf; q > 0; q /= 2) {
    D.us.push_back(DvceArray1D<Real>());
    D.bus.push_back(DvceArray2D<Real>("trk_bu", 5, nbu*n3));
  }
  D.nu = TRK_N*nt;
  if (D.nr > 1) {
    const int nf = std::max(id.nx2*id.nx3, id.nx1*std::max(id.nx2, id.nx3));
    int64_t nv = 0;   // (TrkReduce: the parts of the node's ranks, then of the nodes)
    for (int r = D.me % D.np; r < D.nr; r += D.np) {nv += (D.np - 1)*(D.rb[r+1] - D.rb[r]);}
    nv = TRK_N*std::max(nv, (D.nr/D.np - 1)*(D.rb[D.me+1] - D.rb[D.me]));
    // (what else crosses lies there too, a thing at a time: TrkData::rv)
    D.nfb = static_cast<int64_t>(pm->nmb_total)*15*nf;
    const int64_t nbb = static_cast<int64_t>(D.nr)*5*nbu*n3;
    const int64_t nhv = static_cast<int64_t>(D.nr)*std::max(TRK_N*nc, 5*nbu);
    D.nv = std::max({nv, D.nfb + nbb, nhv, 6*D.rb[D.nr]});
  }
  TrkScratch();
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
                2.0*mxs*n3*sizeof(TrkLight)/1.0e9, D.us.size(),
                D.nu*sizeof(Real)/1.0e9, r0, r1,
                (trk_shell && !D.mir[0] && !D.mir[1]) ? "told" : "not told");
  }
  size_t own = 0;
  auto add = [&](const auto &... v) {((own += v.span()*sizeof(*v.data())), ...);};
  add(D.hc, D.sg, D.en, D.ce_s, D.off, D.lw, D.s0, D.lo, D.hi, D.core, D.boff, D.bent, D.bdk,
      D.bwq, D.cs, D.gd, D.be, D.b0);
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
  TrkLeaves(D, 0.0, [](const int) {});
  D.iso = DvceArray2D<Real>("trk_iso", TRK_N, nc);
  D.biso = DvceArray2D<Real>("trk_biso", 5, nbu);
  auto u = D.us[0];
  auto iso = D.iso, bu = D.bus[0], bis = D.biso;
  const TrkMap mp = D.mp;
  auto sl_ = D.ce.sl;
  par_for("trk_iso", DevExeSpace(), 0, nc - 1, 0, TRK_N - 1,
  KOKKOS_LAMBDA(const int c, const int v) {
    const TrkSlt a = sl_(c);
    const int g = mp.Gid(a.i, a.j, a.k);
    iso(v,c) = u(mp.At(TRK_N, g, a.i, a.j, a.k) + v*mp.Num(g));
  });
  par_for("trk_isob", DevExeSpace(), 0, nbu - 1, 0, 4,
  KOKKOS_LAMBDA(const int j, const int v) {bis(v,j) = bu(v,j*n3);});
  TrkTreeHost(D, iso);
  TrkTreeHost(D, bis);
  if (trk_shell && !D.mir[0] && !D.mir[1]) {
    TrkShellSet(D, mxs);
    const TrkData &M = *D.mn;
    add(M.cs, M.gd, M.be, M.b0, M.q, D.kt, D.ks, D.kf);
    for (size_t q = 0; q < M.us.size(); ++q) {add(M.us[q], M.bus[q]);}
  }
  D.own = 1.0e-9*own;
  if (!trk_inb) {TrkScratchDrop();}   // (the shared scratch is made next: not both at once)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, and S's slopes

void RadiationVet::TrkLoad() {
  TrkPhase("ph:trk_fill");
  TrkData &D = *trk;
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
  const bool dop = ScDop();
  par_for("trk_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.At(org(m,0) + i - id.is, org(m,1) + j - id.js,
                            org(m,2) + k - id.ks);
    cs(t).chi = exp(v(m,0,k,j,i));
    cs(t).s = exp(v(m,1,k,j,i));
    if (dop) {
      const Real bx = v(m,2,k,j,i), by = v(m,3,k,j,i), bz = v(m,4,k,j,i);
      const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
      const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
      be(t).a = st*(cp*bx + sp*by) + ct*bz;
      be(t).b = ct*(cp*bx + sp*by) - st*bz;
      be(t).c = cp*by - sp*bx;
      be(t).d = 1.0/sqrt(1.0 - (bx*bx + by*by + bz*bz));
    }
  });
  if (D.nr > 1) {   // the other ranks' cells
    TrkPhase("ph:trk_gather");
    const int nv = dop ? 6 : 2;
    TrkScratch();
    auto gb = D.rv;
    const TrkMap mp = D.mp;
    auto copy = [&](const bool out) {
      Kokkos::parallel_for("trk_gather", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        int i, j, k;
        ce.Of(t, i, j, k);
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
    TrkSpent(D.us[0]);
  }
  TrkPhase("ph:trk_grad");
  // S's change over half a cell along r, theta, phi: the two one-sided slopes per optical
  // depth, each weighted by its neighbour's optical depth (exact for S linear in optical
  // depth; an opaque body beside a vacuum keeps its own S)
  // Neighbours together thinner than the cell do not resolve its slope: they count over the
  // cell's own depth.  S >= 0 at every place of the cell if the three changes add up to <=
  // S: the slope is scaled to that where it exceeds it, elsewhere it stays the linear one
  const int w0 = D.wt[0], w1 = D.wt[1];
  auto iv = D.iv;
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    int i, j, k;
    ce.Of(t, i, j, k);
    const TrkShell h = ce.sh(i);
    auto at = [&](const int ii, const int jj, const int kk) {
      const TrkShell e = ce.sh(ii);
      const TrkCol q = TrkAcross(jj, kk, e.n2, e.n3, w0, w1);
      return ce.At(ii, q.j, q.k);
    };
    const TrkCell c = cs(t), z = {0.0, c.s};
    auto sl = [&](const TrkCell l, const TrkReal hl, const TrkReal h, const TrkCell u,
                  const TrkReal hu) {return TrkRise(c, l, hl, h, u, hu);};
    // the cell below or above: across layers the finer cells' volume mean, or the coarser
    // cell's own lateral slope taken to this column
    auto nb = [&](const int ii) {
      const int n2 = ce.sh(ii).n2;
      if (n2 == h.n2) {return cs(at(ii,j,k));}
      TrkCell o = {0.0, 0.0};
      if (n2 > h.n2) {
        const int q = n2/h.n2;
        TrkReal v = 0.0;
        for (int a = 0; a < q*q; ++a) {
          const int64_t e = at(ii, j*q + a/q, k*q + a % q);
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
      const int q = h.n2/n2, jj = j/q, kk = k/q;
      o = cs(at(ii,jj,kk));
      const TrkReal b = TrkRise(o, cs(at(ii,jj-1,kk)), 1.0, 1.0, cs(at(ii,jj+1,kk)), 1.0);
      const TrkReal d = TrkRise(o, cs(at(ii,jj,kk-1)), 1.0, 1.0, cs(at(ii,jj,kk+1)), 1.0);
      const TrkReal y = TrkReal(2*(j - jj*q) + 1)/q - 1, x = TrkReal(2*(k - kk*q) + 1)/q - 1;
      const TrkReal f = o.s/(Kokkos::fabs(b) + Kokkos::fabs(d) + TrkReal(1e-35));
      o.s += Kokkos::fmin(f, TrkReal(1.0))*(y*b + x*d);
      return o;
    };
    TrkSlope g;
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    g.a = sl(i > 0 ? nb(im) : z, hr(im), hr(i),
             i < n1 - 1 ? nb(ip) : z, hr(ip));
    g.b = sl(cs(at(i,j-1,k)), 1.0, 1.0, cs(at(i,j+1,k)), 1.0);
    g.c = sl(cs(at(i,j,k-1)), 1.0, 1.0, cs(at(i,j,k+1)), 1.0);
    const TrkReal f = TrkReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a) + Kokkos::fabs(g.b) +
                                             Kokkos::fabs(g.c) + TrkReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    gd(t) = g;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkCut
//! \brief the lines' parts below the ray cut

void TrkCut(TrkData &D, const int ic) {
  if (ic == D.ic) {return;}
  D.ic = ic;
  auto s0 = D.s0, lo = D.lo, hi = D.hi;
  auto sg = D.sg;
  const int cc = D.hs[ic].c0;
  // (r has one minimum along a line: its segments below a shell are one run)
  Kokkos::parallel_for("trk_cut", Kokkos::RangePolicy<DevExeSpace>(0, D.nl),
  KOKKOS_LAMBDA(const int l) {
    int a = 0, b = 0;
    for (int s = s0(l); s < s0(l+1); ++s) {
      if (sg(s).c < cc) {
        if (b == 0) {a = s;}
        b = s + 1;
      }
    }
    lo(l) = a;
    hi(l) = b;
  });
}

// 1/x of a number far from the ends of its range: Newton's steps from the hardware's first
// guess, to the last digit or two and without a division's branch
KOKKOS_INLINE_FUNCTION
TrkReal TrkInv(const TrkReal x) {
#if defined(__CUDA_ARCH__) && !defined(VET_TRK_FLOAT)
  double r;
  asm("rcp.approx.ftz.f64 %0, %1;" : "=d"(r) : "d"(x));
  const double e = Kokkos::fma(-x, r, 1.0);
  const double y = Kokkos::fma(Kokkos::fma(e, e, e), r, r);
  return Kokkos::fma(Kokkos::fma(-x, y, 1.0), y, y);
#else
  return 1/x;
#endif
}

// sqrt(x) in the same way, x > 0
KOKKOS_INLINE_FUNCTION
TrkReal TrkSqrt(const TrkReal x) {
#if defined(__CUDA_ARCH__) && !defined(VET_TRK_FLOAT)
  double r;
  asm("rsqrt.approx.ftz.f64 %0, %1;" : "=d"(r) : "d"(x));
  const double g = x*r, h = 0.5*r, e = Kokkos::fma(-g, h, 0.5);
  const double y = Kokkos::fma(g, e, g), k = Kokkos::fma(h, e, h);
  return Kokkos::fma(Kokkos::fma(-y, y, x), k, y);
#else
  return Kokkos::sqrt(x);
#endif
}

// of a depth d: t = e^-d, p = (1 - t)/d and h = (1 - p)/d.  d < .1: the series of h alone
// (no exponential, no division), 1 - t = d p
KOKKOS_INLINE_FUNCTION
void TrkGH(const TrkReal d, TrkReal &t, TrkReal &p, TrkReal &h) {
  using Kokkos::fma;
  if (d < TrkReal(0.1)) {
    h = fma(-d, TrkReal(1.0/362880), TrkReal(1.0/40320));
    h = fma(-d, h, TrkReal(1.0/5040));
    h = fma(-d, h, TrkReal(1.0/720));
    h = fma(-d, h, TrkReal(1.0/120));
    h = fma(-d, h, TrkReal(1.0/24));
    h = fma(-d, h, TrkReal(1.0/6));
    h = fma(-d, h, TrkReal(0.5));
    p = fma(-d, h, TrkReal(1.0));
    t = fma(-d, p, TrkReal(1.0));
  } else {
    const TrkReal di = TrkInv(d);
    t = Kokkos::exp(-d);
    p = fma(-t, di, di);
    h = fma(-p, di, di);
  }
}

// a crossing of depth d, source y S (S linear, Sa to Sb), entered with I - Sa = D: the
// exit's I - Sb and the mean I - (Sa + Sb)/2
KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean, TrkReal &p, TrkReal &h) {
  TrkReal t;
  TrkGH(d, t, p, h);
  const TrkReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), u = D - za;
  out = Kokkos::fma(u, t, Kokkos::fma(-dT, p, zb));
  mean = Kokkos::fma(u, p, Kokkos::fma(-dT, h, TrkReal(0.5)*(za + zb)));
}

KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean) {
  TrkReal p, h;
  TrkCross(d, y, Sa, Sb, D, out, mean, p, h);
}

// the same with the time term, ql = its depth, Io the stored mean (ray_trk_old = 1;
// TrkWalk)
KOKKOS_INLINE_FUNCTION
void TrkCrossOld(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkReal o0, m0, o1, m1, p, h;
  TrkCross(d, y, Sa, Sb, D, o0, m0);
  const TrkReal d1 = d + ql, w = ql/d1;
  TrkCross(d1, y*d/d1, Sa, Sb, D, o1, m1, p, h);
  const TrkReal M = TrkReal(0.5)*(Sa + Sb) + m0;
  const TrkReal in = 1/(Kokkos::fabs(Io) + Kokkos::fabs(M) + TrkReal(1e-35));
  const TrkReal u = Io*in, v = M*in, df = (Io - M)*in, k = 1/(u*u + v*v + TrkReal(1e-30));
  const TrkReal a1 = df*(u + v)*k, bt = Io*df*df*k;
  out = o0 + a1*(o0 - o1) + bt*w*d1*p;
  mean = m0 + a1*(m0 - m1) + bt*w*d1*h;
}

// the same with the time term q (Io - <I>), ql = its depth, Io the stored mean (ray_trk_old = 3).
// M, o: the static mean and exit light for what enters now.  A change that enters slowly
// reaches the exit after the whole crossing, the mean after half of it: the exit's change is
// P times the mean's, P = p/h (p = (1 - e^-d)/d, h = (1 - p)/d): 2 in a vacuum, 1 where
// thick.  With x = mean/M (rho = o/M):
//   filling (Io < M): exit = o ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing;
//   emptying: exit = o + P rho (mean - M);  one value and slope at x = 1.
// The crossing's balance, (d + ql) mean + exit = d M + o + ql Io, gives x.  Settled: x = 1,
// the static light for any dt; the closure holds no dt (the order in time is the steps').
// Io < 0 (sdirk2's second stage where light fell): the filling's line without its square.
// Sharper fronts than form 1 and the box of a constant exit ratio (kernel: trk_ver frontx,
// stab).  Io >= 0 as TrkWalk hands it over.
// As coded: the balance times M h, so no quotient is made before the last one.  With
// b = (d + ql) M h + o p, a = o (p - h), c = ql (M - Io) h the change z = 1 - x is
// 2 c/(b + r), r = sqrt(b^2 - 4 a c) filling and r = b emptying (its line); from z = 1/2 on
// x itself, 2 C/(B + r) with B = b - 2 a, C = (d M + o + ql Io) h and the same r
KOKKOS_INLINE_FUNCTION
void TrkCrossFill(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkReal p, h;
  TrkCross(d, y, Sa, Sb, D, out, mean, p, h);
  const TrkReal Sm = TrkReal(0.5)*(Sa + Sb), M0 = Sm + mean, o0 = Sb + out;
  const bool lit = M0 > TrkReal(1.0e-10)*Kokkos::fabs(Io) + TrkReal(1.0e-35) && o0 > 0;
  const bool fill = lit && Io < M0;
  const TrkReal M = lit ? M0 : TrkReal(1.0), o = lit ? o0 : TrkReal(1.0);
  const TrkReal op = o*p, e = (d + ql)*(M*h), b = e + op, c = ql*h*(M0 - Io);
  const TrkReal a = fill ? Kokkos::fma(-o, h, op) : TrkReal(0.0), c4 = 4*c;
  // (never below round-off of b^2)
  const TrkReal b2 = b*b;
  const TrkReal r = fill ? TrkSqrt(Kokkos::fmax(Kokkos::fma(-a, c4, b2),
                                                TrkReal(1.0e-32)*b2)) : b;
  const TrkReal q = b + r;
  if (!fill || c4 < q) {
    const TrkReal i = TrkInv(q*h), z = 2*c*h*i;
    mean = Kokkos::fma(-M, z, mean);
    out = Kokkos::fma(-z*(q*i), Kokkos::fma(-a, z, op), out);
    return;
  }
  const TrkReal B = Kokkos::fma(TrkReal(-2.0), a, b), C = (d*M + o + ql*Io)*h;
  const TrkReal k = (C > 0) ? B + r : 2*B, i = TrkInv(k*h), x = 2*C*h*i;
  mean = Kokkos::fma(M, x, -Sm);
  out = x*(op - 2*a + ((C > 0) ? a*x : TrkReal(0.0)))*(k*i) - Sb;
}

// the old light of a crossing and its rate (file head of TrkWalk: th) from the two held
// lights, I^n = in and x = old: V = v0 x + v1 I^n.  With i0 = r I^n and W = max(V, 0) both
// quotients are one: q Io/q_2 = (i0^2 - W i0 + W^2)/i0, q/q_2 = (r i0 + (1 - r) W)/i0
KOKKOS_INLINE_FUNCTION
void TrkOldMix(const TrkReal old, const TrkReal in, const TrkReal v0, const TrkReal v1,
               const TrkReal rb, const bool mix, TrkReal &io, TrkReal &ql, int &fl) {
  io = old;
  if (!mix) {return;}
  const TrkReal i0 = rb*in, V = Kokkos::fma(v0, old, v1*in);
  io = V;
  if (V < 0) {fl = 2;}
  if (V < i0) {
    const TrkReal W = Kokkos::fmax(V, TrkReal(0.0)), X = rb*i0 + (1 - rb)*W, z = i0*X;
    const bool ok = (z > 0);   // (no light at t^n: Io = 0)
    const TrkReal i = TrkInv(ok ? z : TrkReal(1.0));
    io = ok ? (i0*(i0 - W) + W*W)*i0*i : TrkReal(0.0);
    ql *= ok ? X*X*i : rb;
    fl |= 1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkWalk
//! \brief the lines of batch ib, both ways: the light of every crossing into the store and
//! its mean into trk_cur (the time term's next old light)

//! Old light: q, Io of the step's second-order formula, V of I^n and I^{n-1} (or of the
//! stages), mixed with backward Euler's, I^n, crossing by crossing: V < 0 where the light
//! falls more than 4 x in a step.  With r = q_be/q_2, th = min(1, V/(r I^n)) >= 0:
//! q = q_2 (r + (1 - r) th), q Io = q_2 ((1 - th) r I^n + th V) >= 0; th = 1 (second order)
//! while the light keeps half of itself.  A line's time term shapes the closure alone (the
//! row has its own), so its energy balance does not see th.  D.nneg[2] counts th < 1.
//! The time term of a crossing: TrkCrossFill, or (ray_trk_old = 1, first order in time)
//! TrkCrossOld: Io(s) = al Is(s) + bt with the stored mean Io, Is the static light of the crossing for what enters it now, M its
//! mean.  al = 2 r^2/(1 + r^2), r = Io/M: al, bt >= 0 for Io >= 0, and Io = M gives I =
//! Is: the settled light does not depend on dt.  (Io put back flat decays as
//! exp(-(chi + q) s), a settled state of its own for every dt.)  I = Is + (al - 1)(Is - Ia)
//! + bt W, Ia the light of depth d + ql without old light, W the answer to a unit Io

template <bool DOP, bool TD, bool KEEP>
void RadiationVet::TrkWalk(TrkData &D, const int ib, const bool first) {
  const int n3 = D.n3;
  const int kd = D.kd;   // (the shell-mean star's one lane: no shifts)
  const int nh = D.nh, ah = D.ah;   // (its place in a row of held light: the last)
  const size_t sb = D.bs[ib];
  auto sg = D.sg;
  auto s0 = D.s0;
  auto core = D.core;
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  const TrkStore q = {D.q, n3};
  auto b0 = D.b0;
  const int form = trk_old;
  const int w0 = D.w0, w1 = D.w1;   // (TrkStatic)
  const TrkKept in0 = TrkKeep(trk_s2 ? vgd_tdp : vgd_tds);   // (I^n beside x, TrkTdVec)
  const bool mix = trk_s2;
  const TrkReal v0 = trk_b[0], v1 = trk_b[1];
  const bool m0 = D.mir[0], m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei;
  const int la = D.lr[D.me];   // (the ends are of all lines)
  const TrkReal rb = trk_s2 ? 1.0/(c_light*pmy_pack->pmesh->dt*vgd_tdq) : 1.0;
  const TrkKept old = TrkKeep(vgd_tds), cur = TrkKeep(trk_cur);
  // (q < 0: the moments of I^n itself, the limit q -> infinity)
  const TrkReal tq = (vgd_tdq < 0.0) ? 1.0e30 : vgd_tdq;
  const TrkReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  auto lo = D.lo, hi = D.hi;
  const TrkReal bot = VetBathLo();
  Real n0 = 0.0, nx = 0.0, nb = 0.0, nn = 0.0;
  const int ie = D.whole ? D.nb : ib + 1;
  Kokkos::parallel_reduce("trk_walk", Kokkos::RangePolicy<DevExeSpace>(D.bl[ib]*n3,
                          D.bl[ie]*n3),
  KOKKOS_LAMBDA(const int t, Real &ng, Real &ns, Real &nt, Real &nv) {
    (void) v0; (void) v1; (void) in0; (void) rb; (void) mix; (void) form; (void) cur; (void) ei;
    (void) w0; (void) w1;
    (void) be; (void) old; (void) tq;   // (captured outside the constexpr branches)
    const int l = t/n3, a = t % n3;
    const int sa = s0(l), se = s0(l+1);
    // a crossing: optical depth d, its time term's ql and old light, T = xa Sx; Sx at its
    // two ends from the cell's S and slopes
    struct Cr {TrkReal d, ql, xa, io, chi, sin, sout; int fl;};   // (fl: 1 first order, 2 Io < 0)
    // (h: its held light's place, TrkKept)
    auto get = [&](const int s, const int dir, const int64_t h) {
      (void) h;
      const TrkSeg g = sg(s);
      int k = a + (g.dk & kd);
      if (k >= n3) {k -= n3;}
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const TrkCell x = cs(c);
      const TrkSlope G = gd(c);
      Cr o;
      o.chi = x.chi;
      TrkReal cl = x.chi;
      o.xa = 1.0;
      if constexpr (DOP) {
        const TrkVec b = be(c);
        const TrkReal u = Kokkos::fma(static_cast<TrkReal>(g.n[2]), b.c, Kokkos::fma(
          static_cast<TrkReal>(g.n[1]), b.b, static_cast<TrkReal>(g.n[0])*b.a));
        const TrkReal gm = Kokkos::fma(dir ? u : -u, b.d, b.d);
        const TrkReal i2 = TrkInv(gm*gm);
        cl *= gm;
        o.xa = i2*i2;
      }
      o.ql = o.io = 0.0;
      o.fl = 0;
      if constexpr (TD) {
        o.ql = tq*g.len;
        TrkReal in = 0.0;
        if (mix) {in = static_cast<TrkReal>(static_cast<Real>(in0.p[h]));}
        TrkOldMix(static_cast<TrkReal>(static_cast<Real>(old.p[h])), in,
                  v0, v1, rb, mix, o.io, o.ql, o.fl);
      }
      o.d = cl*g.len;
      // (no index found at run time: it would put the segment on the stack)
      const TrkReal s0_ = Kokkos::fma(static_cast<TrkReal>(g.xi[2]), G.c, Kokkos::fma(
        static_cast<TrkReal>(g.xi[1]), G.b, Kokkos::fma(static_cast<TrkReal>(g.xi[0]), G.a,
                                                        x.s)));
      const TrkReal s1_ = Kokkos::fma(static_cast<TrkReal>(g.xi[5]), G.c, Kokkos::fma(
        static_cast<TrkReal>(g.xi[4]), G.b, Kokkos::fma(static_cast<TrkReal>(g.xi[3]), G.a,
                                                        x.s)));
      o.sin = dir ? s1_ : s0_;
      o.sout = dir ? s0_ : s1_;
      return o;
    };
    // Sx between two crossings, one value for both and both ways: the reference the stored
    // exits are taken from
    auto cross = [&](const Cr &x, const Cr &y) {
      return Kokkos::fma(x.chi, x.sout, y.chi*y.sin)*TrkInv(x.chi + y.chi);
    };
    int m1_ = 0, m2_ = 0, m3_ = 0, m4_ = 0;   // (a reducer's own number sits in shared memory)
    const int blo = lo(l), bhi = hi(l);   // (below the ray cut)
    for (int dir = 0; dir < 2; ++dir) {   // (a thread each way: 25 registers more, slower)
      const int st = dir ? -1 : 1;
      const int e0 = dir ? se - 1 : sa, e1 = dir ? sa - 1 : se;
      const int dn_ = dir ? bhi - 1 : blo, up = dir ? blo - 1 : bhi;   // (the cut part)
      const bool gap = (blo < bhi), cut = (dir == 0) && core(l);   // (cut: it starts at the
                                                                  // mesh's inner face)
      // the way's one or two runs: down to the ray cut, and up from it (fresh)
      const bool in_ = gap && e0 >= blo && e0 < bhi;
      for (int run = in_ ? 1 : 0; run < (gap ? 2 : 1); ++run) {
        const bool fresh = (run == 1);
        int s = fresh ? up : e0;
        const int f1 = (gap && !fresh) ? dn_ : e1;   // (one past the run)
        if (s == e1) {break;}
        // (running places: no 64-bit product a crossing)
        int64_t h = static_cast<int64_t>(2*s + dir)*nh + ah + a;
        const int64_t dh = 2*st*nh;
        Cr c = get(s, dir, h);
        TrkReal Sa = c.sin, Dp = 0.0;
        if (fresh) {
          Sa = cross(get(s - st, dir, h - dh), c);
        } else {
          // (at a mirror: the light that came out; before the first pass the source)
          Dp = (cut ? m0 : m1) ? (mf ? TrkReal(0.0) : ei(2*(la + l) + dir,a) - Sa) :
                                 (cut ? bot : top) - Sa;
        }
        int64_t w = static_cast<int64_t>(2*(s - static_cast<int64_t>(sb)) + dir)*(3*n3) + a;
        const int64_t dw = static_cast<int64_t>(2*st)*(3*n3);   // (TrkStore: I at w, X n + a on)
        // fresh, or from the mesh's inner face: the line starts with the diffusion
        // intensity S - n.grad S/chi of its first cell (its S and old light)
        if (fresh || (cut && !emi && !m0)) {
          // (the cell's own linear S, as the crossing below: the faces' S holds the jump
          // to the cell before, which over a clipped corner's depth is no slope)
          Dp = c.xa*(c.sin - (c.sout - c.sin)/c.d) - Sa;
          if constexpr (TD) {   // (and its lag behind a changing source)
            Dp += c.ql/(c.d + c.ql)*(c.io - (Sa + Dp + TrkReal(0.5)*c.xa*(c.sout - c.sin)));
          }
          if (fresh) {   // (the light through the cut face: the exit of the cell below)
            q.Put(2*(s - st - static_cast<int64_t>(sb)) + dir, a, TrkLight{Sa + Dp, Dp, Sa});
          }
        }
        if (cut && !fresh) {b0(t) = TrkCell{Dp, Sa};}
        while (true) {
          const int s1 = s + st;
          const bool nxt = (s1 != e1);
          Cr n;
          if (nxt) {n = get(s1, dir, h + dh);}
          const TrkReal Sb = nxt ? cross(c, n) : c.sout;
          if constexpr (TD) {
            m3_ += c.fl & 1;
            m4_ += (c.fl >> 1) & 1;
          }
          // the source: the cell's own linear S at every depth (Sa, Sb are only the
          // reference)
          const TrkReal Ta = c.sin, Tb = c.sout;
          TrkReal dn, dm;   // (the exit's I - Sb, <I> - <Sx>)
          if constexpr (TD) {
            if (form == 1) {
              TrkCrossOld(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
            } else {
              TrkCrossFill(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
            }
          } else {
            TrkCross(c.d, c.xa, Ta, Tb, Dp + (Sa - Ta), dn, dm);
          }
          const TrkReal im = Kokkos::fma(TrkReal(0.5), Ta + Tb, dm);
          Dp = dn + (Tb - Sb);
          if (im < 0) {++m1_;}
          if (Sb < 0) {++m2_;}
          if constexpr (KEEP) {
            bool put = true;
            if constexpr (!TD) {const int gc = sg(s).c; put = (gc >= w0 && gc < w1);}
            if (put) {cur.p[h] = static_cast<Real>(im);}
          }
          TrkReal *v = &q.v(w);
          v[0] = im;
          v[n3 + a] = Dp;
          v[n3 + a + 1] = Sb;
          if (s1 == f1) {
            if (!nxt && (m0 || m1)) {eo(2*(la + l) + 1 - dir,a) = Sb + Dp;}
            break;
          }
          Sa = Sb;
          c = n;
          s = s1;
          w += dw;
          if constexpr (TD || KEEP) {h += dh;}
        }
      }
    }
    ng += m1_;
    ns += m2_;
    nt += m3_;
    nv += m4_;
  }, Kokkos::Sum<Real>(n0), Kokkos::Sum<Real>(nx), Kokkos::Sum<Real>(nb),
     Kokkos::Sum<Real>(nn));
  D.nneg[0] += n0;
  D.nneg[2] += nb;
  D.nneg[3] += nn;
  D.nneg[1] += nx;
}

// the walk's kernels: with the frame shifts, the old light, the new light written; what a
// kernel does not do costs it no registers
void RadiationVet::TrkWalkAs(TrkData &D, const bool dop, const bool td, const int ib,
                             const bool first) {
  using W = void (RadiationVet::*)(TrkData &, const int, const bool);
  using R = RadiationVet;
  static const W w[8] = {&R::TrkWalk<false, false, false>, &R::TrkWalk<false, false, true>,
                         &R::TrkWalk<false, true, false>, &R::TrkWalk<false, true, true>,
                         &R::TrkWalk<true, false, false>, &R::TrkWalk<true, false, true>,
                         &R::TrkWalk<true, true, false>, &R::TrkWalk<true, true, true>};
  (this->*w[4*dop + 2*td + D.wr])(D, ib, first);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBook
//! \brief every cell's own crossings of batch ib in a fixed order (no atomics); top: the
//! light entering through the outer face (its exits hold the net light); into us[lv]

void RadiationVet::TrkBook(TrkData &D, const int ib, const Real top, const int lv) {
  const int n1 = D.n1, n3 = D.n3, nc = D.nc;
  const TrkCells ce = D.ce;
  auto en = D.en;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto ro = D.ro;
  const size_t sb = D.bs[ib];
  const Real w0 = D.w;
  auto off = D.off;
  const TrkStore q = {D.whole ? DvceArray1D<TrkReal>(D.q.data() + 6*sb*n3,
                                                     6*(D.bs[ib+1] - sb)*n3) : D.q, n3};
  auto u = D.us[lv];
  const TrkMap mp = D.mp;
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  const bool dop = D.iso.is_allocated() && ScDop(), add = !D.b0lf[ib];
  const size_t ob = 6*static_cast<size_t>(nc)*ib;
  const TrkReal tp = top;
  const int ic = D.ic, kd = D.kd;
  const bool one = (kd == 0);   // (its tallies lie by slot, slot after slot)
  // two slim kernels, the moments and the faces: one of both needs 154 registers a thread
  // and leaves 3 warps of 16 to wait for the memory (ncu).  The moments: both ways of a
  // crossing at once, which share its geometry
  auto cg = D.ce_s;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<DevExeSpace>(0, nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;   // (the slot, the lane)
    const TrkSlt pl = ce.sl(c);
    const size_t oc = ob + 6*c;
    unsigned e = off(oc)/2;
    const unsigned e1 = off(oc + 6)/2;
    if (pl.i < ic || (add && e == e1)) {return;}
    const auto fma = [](const Real x, const Real y, const Real z) {return Kokkos::fma(x, y, z);};
    const TrkCell x = cs(t);
    TrkVec b = {0.0, 0.0, 0.0, 1.0};
    if (dop) {b = be(t);}
    const TrkSlope G = gd(t);
    const Real wv = w0*iv(c);
    Real J = 0.0, C1 = 0.0, X = 0.0, K1 = 0.0, K2 = 0.0, K5 = 0.0;
    Real hp0 = 0.0, hp1 = 0.0, hp2 = 0.0, hm0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    Real m0 = 0.0, m1 = 0.0, m2 = 0.0, p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0,
         p5 = 0.0, p6 = 0.0, p7 = 0.0, p8 = 0.0;
    for (; e < e1; ++e) {
      const unsigned s = cg(e);
      const TrkSeg g = sg(sb + s);
      int a = k - (g.dk & kd);
      if (a < 0) {a += n3;}
      const Real i0 = q.I(2*s, a), i1 = q.I(2*s + 1, a);
      const Real L = lw(g.l)*g.len*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      const Real a0 = L*i0, a1 = L*i1, as = a0 + a1;
      const Real t0 = n0*n0, t1 = n1_*n1_, t2 = n2*n2, t3 = n0*n1_, t4 = n0*n2, t5 = n1_*n2;
      J += as;
      K1 = fma(as, t1, K1); K2 = fma(as, t2, K2); K5 = fma(as, t5, K5);
      {   // (the way that has the axis' component > 0, and the other)
        const bool up = (n0 > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(n0);
        hp0 = fma(u, n, hp0); hm0 = fma(-d, n, hm0);
        p0 = fma(u, t0, p0); p1 = fma(u, t3, p1); p2 = fma(u, t4, p2);
        m0 = fma(d, t0, m0); m1 = fma(d, t3, m1); m2 = fma(d, t4, m2);
      }
      {
        const bool up = (n1_ > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(n1_);
        hp1 = fma(u, n, hp1); hm1 = fma(-d, n, hm1);
        p3 = fma(u, t3, p3); p4 = fma(u, t1, p4); p5 = fma(u, t5, p5);
      }
      {
        const bool up = (n2 > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(n2);
        hp2 = fma(u, n, hp2); hm2 = fma(-d, n, hm2);
        p6 = fma(u, t4, p6); p7 = fma(u, t5, p7); p8 = fma(u, t2, p8);
      }
      // (the mean S along the crossing less the cell's)
      const Real vx = 0.5*fma(g.xi[2] + g.xi[5], G.c, fma(g.xi[1] + g.xi[4], G.b,
                                                         (g.xi[0] + g.xi[3])*G.a));
      const Real vs = vx + x.s, ub = fma(n2, b.c, fma(n1_, b.b, n0*b.a));
      const Real g0 = fma(-ub, b.d, b.d), g1 = fma(ub, b.d, b.d);
      const Real r0 = TrkInv(g0*g0), r1 = TrkInv(g1*g1), y0 = r0*r0, y1 = r1*r1;
      // (C1: the light against the source of its own crossing: what a cell's S changes
      // across it is no distance from thermal light, an opaque cell on a steep S is thick)
      C1 = fma(L, Kokkos::fabs(fma(-vs, y0, i0)) + Kokkos::fabs(fma(-vs, y1, i1)), C1);
      X = fma(L*x.chi*vx, fma(g0, y0, g1*y1), X);   // (chi_l (S_l - S_c,l))
    }
    const Real m[TRK_F] = {J, K1, K2, K5, hp0, hp1, hp2, hm0, hm1, hm2, m0, m1, m2, p0, p1,
                           p2, p3, p4, p5, p6, p7, p8, C1, X};
    const int gk = pl.k + ce.sh(pl.i).u*k, gm = mp.Gid(pl.i, pl.j, gk);
    const int64_t ua = one ? c : mp.At(TRK_N, gm, pl.i, pl.j, gk);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int r = 0; r < TRK_F; ++r) {
      Real &y = u(ua + r*un);
      y = (add ? y : 0.0) + m[r];
    }
  });
  // the faces: a low one takes its two cells' exits, a high one that no cell above keeps
  // its own cell's (across a pole both)
  const int w0_ = D.wt[0], w1_ = D.wt[1];
  auto side = KOKKOS_LAMBDA(const int c, const int f, const int k, const bool out, Real *F) {
    Real D = 0.0, w = 0.0, h0 = 0.0, h1 = 0.0, h2 = 0.0;
    const unsigned e1 = off(ob + 6*static_cast<size_t>(c) + f + 1);
    for (unsigned e = off(ob + 6*static_cast<size_t>(c) + f); e < e1; ++e) {
      const unsigned id = en(e);
      const TrkSeg &g = sg(sb + id/2);
      const Real wq = lw(g.l);
      int a = k - (g.dk & kd);
      if (a < 0) {a += n3;}
      const TrkExit v = q.X(id, a);
      D = Kokkos::fma(wq, out ? v.d + (v.s - tp) : v.d, D);
      const Real wi = wq*(v.d + v.s), ws = (id & 1u) ? -wi : wi;
      w += wi;
      h0 = Kokkos::fma(ws, static_cast<Real>(g.n[0]), h0);
      h1 = Kokkos::fma(ws, static_cast<Real>(g.n[1]), h1);
      h2 = Kokkos::fma(ws, static_cast<Real>(g.n[2]), h2);
    }
    F[0] = D; F[1] = w; F[2] = h0; F[3] = h1; F[4] = h2;
    if (f > 1) {   // (into the face's frame)
      const int o = ce.sl(c).o;
      for (int r = 0; r < 3; ++r) {
        const int y = 9*(f - 2) + 3*r;
        F[2+r] = ro(y,o)*h0 + ro(y+1,o)*h1 + ro(y+2,o)*h2;
      }
    }
  };
  Kokkos::parallel_for("trk_bookf", Kokkos::RangePolicy<DevExeSpace>(0, nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;
    const TrkSlt pl = ce.sl(c);
    if (pl.i < ic) {return;}
    const TrkShell h = ce.sh(pl.i);
    const int gk = pl.k + h.u*k, gm = mp.Gid(pl.i, pl.j, gk);
    const int64_t ua = one ? c : mp.At(TRK_N, gm, pl.i, pl.j, gk);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int d = 0; d < 3; ++d) {
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, 2*d, k, false, F);
      const bool lo = (d == 0) ? (pl.i > 0 && ce.sh(pl.i-1).n2 == h.n2) :
                                 (d == 2 || pl.j > 0 || w0_ != 1);
      if (lo) {
        const TrkCol b = TrkAcross(pl.j - (d == 1), gk - (d == 2), h.n2, h.n3, w0_, w1_);
        const int64_t z = ce.At(pl.i - (d == 0), b.j, b.k);
        side(z/ce.n, 2*d + 1, one ? 0 : z % ce.n, false, L);
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = u(ua + (TRK_F+5*d+r)*un);
        y = (add ? y : 0.0) + ((r == 1) ? L[r] + F[r] : L[r] - F[r]);
      }
    }
  });
  {
    auto hc = D.hc;
    auto bu = D.bus[lv];
    const int nh = D.nbu - D.nct - D.nld, y0 = D.nct + D.nld;
    Kokkos::parallel_for("trk_bookh", Kokkos::RangePolicy<DevExeSpace>(0, nh*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3, c = hc(z) % nc;
      const bool th = (hc(z) >= nc);
      const TrkSlt pl = ce.sl(c);
      if (pl.i < ic - (th ? 0 : 1)) {return;}
      const TrkShell h = ce.sh(pl.i);
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, th ? 3 : 1, k, !th && pl.i == n1 - 1, F);
      if (th && w1_ == 2) {
        const TrkCol b = TrkAcross(h.n2, pl.k + h.u*k, h.n2, h.n3, w0_, w1_);
        const int64_t x = ce.At(pl.i, b.j, b.k);
        side(x/ce.n, 2, one ? 0 : x % ce.n, false, L);
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = bu(r,(y0 + z)*n3 + k);
        y = (add ? y : 0.0) + ((r == 1) ? F[r] + L[r] : F[r] - L[r]);
      }
    });
  }
  const int nct = D.nct;
  if (D.nld > 0) {   // the light that lands in the cells beside a coarser layer
    auto lof = D.lof, le = D.le;
    auto ldi = D.ldi;
    auto bu = D.bus[lv];
    const size_t ol = static_cast<size_t>(D.nld)*ib;
    Kokkos::parallel_for("trk_land", Kokkos::RangePolicy<DevExeSpace>(0, D.nld*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3;
      Real F[5] = {0.0};
      for (unsigned e = lof(ol+z); e < lof(ol+z+1) && ldi(z) >= ic - 1; ++e) {
        const unsigned id = le(e);
        const TrkSeg g = sg((id & 1u) ? sb + id/2 - 1 : sb + id/2 + 1);   // (where it enters)
        int a = k - (g.dk & kd);
        if (a < 0) {a += n3;}
        const TrkExit v = q.X(id, a);
        const TrkReal wq = lw(g.l), sn = (id & 1u) ? -1.0 : 1.0;
        F[0] += wq*v.d;
        const Real w = wq*(static_cast<Real>(v.d) + v.s);
        F[1] += w;
        for (int r = 0; r < 3; ++r) {F[2+r] += w*(sn*g.n[r]);}
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = bu(r,nct*n3 + t);
        y = (add ? y : 0.0) + F[r];
      }
    });
  }
  if (D.b1lf[ib] < 0 || ic > 0) {return;}
  const int bj = D.b1lf[ib]*nct;
  auto bo = D.boff, bent = D.bent;
  auto bdk = D.bdk;
  auto bwq = D.bwq;
  auto bf = D.bf;
  auto b0 = D.b0;
  auto bu = D.bus[lv];
  Kokkos::parallel_for("trk_bookcut", Kokkos::RangePolicy<DevExeSpace>(0, nct*n3),
  KOKKOS_LAMBDA(const int t) {
    const int j = t/n3, k = t % n3;
    Real F[5] = {0.0};
    for (unsigned e = bo(bj+j); e < bo(bj+j+1); ++e) {
      int a = k - (bdk(e) & kd);
      if (a < 0) {a += n3;}
      const TrkCell v = b0(static_cast<size_t>(bent(e))*n3 + a);
      F[0] += bwq(e)*v.chi;
      const Real w = bwq(e)*(static_cast<Real>(v.chi) + v.s);
      F[1] += w;
      for (int r = 0; r < 3; ++r) {F[2+r] += w*bf(e,r);}
    }
    for (int r = 0; r < 5; ++r) {bu(r,t) = F[r];}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkScratch
//! \brief the tallies and a batch's light, dead outside a build: over the mem_arena behind
//! the rays' sources (the solver's and the hydro's scratch, dead in a build), each in its
//! own memory where there is no room or no build is on (the lines' tallies of I = 1)

// the other ranks' parts (nv) lie in a sum that is free once the leaves are added: the
// second tally, or with one leaf a rank the batch's light, as large as the larger of both.
static bool TrkSecond(const TrkData &D) {return D.us.size() > 1 && D.nu >= D.nv;}
static int64_t TrkScratchLight(const TrkData &D) {
  return TrkSecond(D) ? D.nq : std::max(D.nq, D.nv);
}

static int64_t TrkAlign(const int64_t n) {return n + (64 - n % 64) % 64;}

// (the arena's Reals with it, from the arena's start)
int64_t RadiationVet::TrkScratchNeed() const {
  if (!vgd_trk || trk == nullptr) {return 0;}
  const int64_t nus = trk->us.size();
  return TrkAlign(marena_sw + MemArenaBuildNeed() + MemArenaTailNeed()) +
         nus*TrkAlign(trk->nu) + TrkAlign(TrkScratchLight(*trk));
}

// how much more lines from 16 shells further down take, as a share: with that room a cut on
// its way down makes the arena anew a few times in a run, not with every re-make
static Real TrkDeeper(const TrkData &D, const Mesh *pm) {
  int64_t c = 0;
  for (int i = std::max(D.i0 - 16, 0); i < D.i0; ++i) {
    const int f = pm->LayF(i/pm->mb_indcs.nx1);
    c += static_cast<int64_t>(pm->mesh_indcs.nx2/f)*(pm->mesh_indcs.nx3/f);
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
  D.ow.resize(D.us.size() + 1);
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
  const int64_t nl = TrkScratchLight(D);
  const DvceArray1D<Real> q = set(D.us.size(), "trk_q", nl);
  D.q = DvceArray1D<TrkReal>(reinterpret_cast<TrkReal *>(q.data()),
                             nl*sizeof(Real)/sizeof(TrkReal));
  for (size_t j = 0; j < D.us.size(); ++j) {D.us[j] = set(j, "trk_u", D.nu);}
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
  trk->rv = DvceArray1D<Real>();
  trk->ow.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLeaves
//! \brief the own batches, walked and booked, the leaves added as a tree: this rank's part
//! in us[0], bus[0]

void RadiationVet::TrkLeaves(TrkData &D, const Real top,
                             const std::function<void(int)> &walk) {
  std::vector<int> up;   // the open sums' heights
  for (int b = 0; b < D.nb; ++b) {
    TrkPhase(D.kd == 0 ? "ph:trk_shell" : "ph:trk_walk");
    if (b == 0 || !D.whole) {walk(b);}
    TrkPhase(D.kd == 0 ? "ph:trk_shell" : "ph:trk_book");
    TrkBook(D, b, top, up.size());
    if (D.b1lf[b] < 0) {continue;}
    TrkPhase(D.kd == 0 ? "ph:trk_shell" : "ph:trk_tree");
    int h = 0;
    for (; !up.empty() && up.back() == h; ++h) {
      up.pop_back();
      auto x = D.us[up.size()], y = D.us[up.size()+1];
      auto v = D.bus[up.size()], w = D.bus[up.size()+1];
      Kokkos::parallel_for("trk_leaf", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, x.size()),
      KOKKOS_LAMBDA(const int64_t t) {x(t) += y(t);});
      Kokkos::parallel_for("trk_leafb", Kokkos::RangePolicy<DevExeSpace>(0, v.extent(1)),
      KOKKOS_LAMBDA(const int t) {for (int r = 0; r < 5; ++r) {v(r,t) += w(r,t);}});
    }
    up.push_back(h);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Before a fresh
//! start's cut is known, and at an inner face below the lines, the isotropic light's

void RadiationVet::TrkHin() {
  const bool wait = (trk == nullptr && cln_rcut_on && cln_rcut < 0);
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
        kn ? w4*a0 : w4*bis(1,ce.At(0, gj, gk)/n3)/ar(gj).r0;
    hin(m,ks+k,js+j,4) = (b.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a1 : w4*bis(1,b.hr + ce.At(n1 - 1, gj, gk)/n3 - b.c0)/ar(b.r0 + gj).r1;
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::TrkBase
//! \brief the lines' first shell for the present cut

int RadiationVet::TrkBase() const {
  const int c = cln_rcut_on ? cln_rcut : 0;
  return std::max(0, c - 1 - std::max(cln_rcut_pad, 1));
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
  TrkLeaves(D, 0.0, [&](const int b) {
    const int64_t h0 = 2*static_cast<int64_t>(D.bs[b]);
    const int64_t nh = 2*static_cast<int64_t>(D.bs[b+1]) - h0;
    const TrkStore q = {D.q, n3};
    const TrkKept y = TrkKeep(x);
    Kokkos::parallel_for("trk_mean", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, nh*n3),
    KOKKOS_LAMBDA(const int64_t t) {
      const TrkReal v = static_cast<Real>(y(h0 + t/n3,t % n3));
      q.Put(t/n3, t % n3, TrkLight{v, 0.0, 0.0});
    });
  });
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
    int i, j, k;
    ce.Of(t, i, j, k);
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
        int i, j, k;
        ce.Of(t, i, j, k);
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
    const int nh = D.nh;
    TrkLeaves(M, 0.0, [&](const int b) {
      const int64_t h0 = 2*static_cast<int64_t>(M.bs[b]);
      const int64_t h1 = 2*static_cast<int64_t>(M.bs[b+1]);
      const TrkStore q = {M.q, 1};
      const TrkKept y = TrkKeep(x);
      Kokkos::parallel_for("trk_mean_m", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, h1 - h0),
      KOKKOS_LAMBDA(const int64_t t) {
        const TrkReal v = static_cast<Real>(y(h0 + t,nh - 1));
        q.Put(t, 0, TrkLight{v, 0.0, 0.0});
      });
    });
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
  int64_t sh = 0;   // (cell t here was t + sh)
  for (int i = std::min(i0, j0); i < std::max(i0, j0); ++i) {
    const int f = pmy_pack->pmesh->LayF(i/pmy_pack->pmesh->mb_indcs.nx1);
    const int64_t c = static_cast<int64_t>(pmy_pack->pmesh->mesh_indcs.nx2/f)*
                      (pmy_pack->pmesh->mesh_indcs.nx3/f);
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
        const int64_t e = 4*((l < n3) ? static_cast<int64_t>(g.c)*n3 + (l + g.dk) % n3 :
                                        static_cast<int64_t>(g.c));
        Real f[4];
        for (int b = 0; b < 4; ++b) {f[b] = (l < n3) ? c(e+b) : cm(e+b);}
        const Real w = (h & 1) ? -1.0 : 1.0;
        if (f[0] > 1.0e299) {
          x_(h,l) = f[1];
        } else if (f[0] != 0.0 || f[1] != 0.0 || f[2] != 0.0 || f[3] != 0.0) {
          x_(h,l) = static_cast<Real>(x_(h,l))*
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
    y(2*s,k) = static_cast<Real>(0.0);
    y(2*s+1,k) = static_cast<Real>(0.0);
  });
  const bool dop = ScDop();
  if (trk->mn != nullptr) {TrkShellStar(*trk, dop);}
  for (TrkData *d : {trk.get(), trk->mn.get()}) {
    if (d == nullptr) {continue;}
    d->w0 = c0;
    d->w1 = c1;
    d->wr = true;
    for (int b = 0; b < d->nb; ++b) {TrkWalkAs(*d, dop, false, b, true);}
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
    return;
  }
  if (trk->i0 != trk_0[0]) {
    if (trk_old != 0) {   // (static lines: no light that lies on the lines)
      trk_cur = RayArr5D();
      vgd_tdo = RayArr5D();
      vgd_tdohv = false;
      vgd_tdook = false;
    }
    trk = nullptr;
    TrkSetup(trk_0[0]);
  }
  TrkCut(*trk, trk_0[1]);
  if (cln_rcut_on) {
    vgd_tdb0_rst = trk->i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", trk->i0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::TrkPass() {
  if (trk == nullptr) {TrkFatal("no lines");}
  trk_inb = true;
  TrkPhase("ph:trk_setup");
  // (the cut near the lines' base, or far above it)
  const bool moved = (trk->i0 > 0 && vray_icut < trk->i0 + 2) ||
                     TrkBase() > trk->i0 + 2*std::max(cln_rcut_pad, 1);
  if (moved) {
    TrkMove(TrkBase());
  }
  TrkData &D = *trk;
  TrkScratch();
  TrkLoad();
  TrkPhase("ph:trk_setup");
  const int icl = vray_icut - D.i0;
  const int ic0 = D.ic;
  TrkCut(D, icl);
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
        o(2*s,k) = x(2*s,k);
        o(2*s+1,k) = x(2*s+1,k);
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
  D.nneg[0] = D.nneg[1] = D.nneg[2] = D.nneg[3] = 0.0;
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool dop = ScDop(), td = (vgd_tdq != 0.0 && trk_old != 0);
  auto walk = [&](const int b, const bool first) {TrkWalkAs(D, dop, td, b, first);};
  if (D.mir[0] || D.mir[1]) {   // passes until the mirrors' light stays, from S each time
    const int npm = 64;         // (so that a restart repeats them)
    const Real tol = 1.0e-10;
    Real d0 = 0.0;
    int np = 0;
    bool ok = false;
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
    D.nneg[0] = D.nneg[1] = D.nneg[2] = D.nneg[3] = 0.0;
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
  TrkPhase("ph:trk_shell");
  if (D.mn != nullptr) {   // the same lines through the shell-mean star (sc_trk_shell.cpp)
    TrkData &M = *D.mn;
    TrkShellStar(D, dop);
    M.wr = kept;
    // (one lane: all its lines at once, their light where the lanes' batches lay; a batch
    // of them is too few threads for a GPU)
    const DvceArray1D<TrkReal> mq = M.q;
    const size_t nl = 6*static_cast<size_t>(D.ns);
    M.whole = (nl <= D.nq*sizeof(Real)/sizeof(TrkReal));
    if (M.whole) {M.q = D.q;}
    TrkLeaves(M, top, [&](const int b) {TrkWalkAs(M, dop, td, b, false);});
    M.q = mq;
    M.whole = false;
    TrkShellTell(D, top);
    TrkSpent(D.rv);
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
  auto fb = D.rv;   // (the ranks' parts are summed)
  auto vs = vray_cs;
  TrkPhase("ph:trk_sides");
  if (D.nr > 1) {   // the light through every MeshBlock's low sides, to all ranks
    auto org_ = mp.org;
    const int g0 = mp.g0;
    par_for("trk_sides", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 2, 0, nf - 1,
    KOKKOS_LAMBDA(const int m, const int d, const int a) {
      const int g = m + g0, nq = (d == 2) ? nx2 : nx3, np = (d == 0) ? nx2 : nx1;
      const int p = a/nq, q = a % nq;
      if (p >= np) {return;}
      // (shells of the MeshBlock's own count: the first ones may lie below the lines)
      const int i = ((d == 0) ? 0 : p) - (nx1 - org_(g,3));
      if (i < 0) {return;}
      const int j = (d == 0) ? p : ((d == 1) ? 0 : q), k = (d == 2) ? 0 : q;
      const int64_t t = mp.At(TRK_N, g, org_(g,0) + i, org_(g,1) + j, org_(g,2) + k);
      for (int r = 0; r < 5; ++r) {
        fb(((static_cast<int64_t>(g)*3 + d)*5 + r)*nf + a) = u(t + (TRK_F+5*d+r)*mp.Num(g));
      }
    });
    std::vector<int64_t> o, ob;
    for (int q = 0; q < D.nr; ++q) {
      o.push_back(static_cast<int64_t>(pmy_pack->pmesh->gids_eachrank[q])*15*nf);
      ob.push_back(static_cast<int64_t>(q)*5*nbu*n3);
    }
    o.push_back(static_cast<int64_t>(pmy_pack->pmesh->nmb_total)*15*nf);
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
  const int w0 = D.wt[0], w1 = D.wt[1];
  const bool x0 = D.mir[0], x1 = D.mir[1];
  // the same faces of one lane's light: uniform, and the shell-mean star's
  const TrkEdges eg = {ce, ar, n1, nct, w0, w1, x0, x1};
  const TrkSide si = {eg, iso, bis};
  const bool kn = (D.mn != nullptr);
  const TrkSide sm = kn ? TrkSide{eg, D.kt, D.kb} : si;
  auto kf = D.kf;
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
    const int n2 = org(m,3), n3g = org(m,4);   // (the MeshBlock's layer)
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
      xn(m,k,j,i) = 0.0;
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the cells below (l) and above (r) the face
      const int il = gi - (dir == 0);
      const TrkCol ql = TrkAcross(gj - (dir == 1), gk - (dir == 2), n2, n3g, w0, w1);
      const TrkCol qr = TrkAcross(gj, gk, n2, n3g, w0, w1);
      const int jl = ql.j, kl = ql.k, jr = qr.j, kr = qr.k;
      // the MeshBlock's own cell beside the face, and the layer across it
      const int io = (dir == 0 && i == nx1) ? il : gi;
      const bool in = (dir == 0 && gi > 0 && gi < n1);
      const int no = in ? ce.sh(io == gi ? il : gi).n2 : n2;
      if (gi < ic) {   // (below the ray cut: of the isotropic cells beside the face)
        Real el, er;
        if (gi > 0 || i0 == 0) {
          auto of = [&](const int ii, const int jj, const int kk) {
            const int nn = ce.sh(ii).n2;
            if (nn == n2) {return static_cast<Real>(cs(ce.At(ii, jj, kk)).s);}
            if (nn < n2) {return static_cast<Real>(cs(ce.At(ii, jj*nn/n2, kk*nn/n2)).s);}
            const int q = nn/n2;
            Real a = 0.0;
            for (int b = 0; b < q*q; ++b) {a += cs(ce.At(ii, jj*q + b/q, kk*q + b % q)).s;}
            return a/(q*q);
          };
          er = of(gi, jr, kr);
          el = (dir == 0 && gi == 0) ? er : of(il, jl, kl);
        } else {   // (below the lines: the MeshBlock's own ghosts)
          const bool lo = (dir == 0 && gi == -i0) || (dir == 1 && gj == 0 && w0 != 0);
          const bool up = (dir == 1 && gj == n2 && w1 != 0);
          const int a = is + i, b = js + j, c = ks + k;
          er = exp(vs(m,1,c,up ? b - 1 : b,a));
          el = lo ? er : exp(vs(m,1,c-(dir == 2),b-(dir == 1),a-(dir == 0)));
        }
        const int n = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3);
        cl(m,n,ks+k,js+j,is+i) = 0.25*(el - er);
        for (int c = 0; c < 3; ++c) {
          cl(m,n+1+c,ks+k,js+j,is+i) = (c == dir) ? (el + er)/6.0 : 0.0;
        }
        continue;
      }
      if (no > n2) {   // (the coarser side: LayerBV::FixFlux, below)
        for (int c = 0; c < 4; ++c) {
          cl(m,((dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3))+c,ks+k,js+j,is+i) = 0.0;
        }
        continue;
      }
      Real f[5], o[5];
      si.Sum(dir, gi, gj, gk, io, 1.0, si, o);
      eg.Sum(dir, gi, gj, gk, io,
             [&](const int r, const int ci, const int cj, const int ck) {
               const int g = mp.Gid(ci, cj, ck);
               if (g >= mp.g0 && g < mp.g1) {
                 return u(mp.At(TRK_N, g, ci, cj, ck) + (TRK_F+5*dir+r)*mp.Num(g));
               }
               const int li = (ci + i0) % nx1, lj = cj % nx2, lk = ck % nx3;
               const int a = (dir == 0) ? lj*nx3 + lk : ((dir == 1) ? li*nx3 + lk : li*nx2 + lj);
               return fb(((static_cast<int64_t>(g)*3 + dir)*5 + r)*nf + a);
             },
             [&](const int r, const int y, const int64_t t) {
               return bu(r, static_cast<int64_t>(y)*n3 + t % n3);
             },
             [&](const int r, const int y) {return (r == 0) ? 0.0 : top*bis(r, y);}, f);
      const Real sf = eg.Area(dir, gi, gj, io);
      const int n = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3);
      const Real wa = (sf > 0.0) ? w4/sf : 0.0;   // (0: the axis)
      Real y[5];
      TrkFace(f, o, wa, dir, y);
      if (lb && dir == 0 && (i == 0 || i == nx1)) {raw(m,k,j,i == nx1) = y[0];}
      if (kn) {   // less what the lines add to the shell-mean star's light
        Real g[5], v[5];
        sm.Sum(dir, gi, gj, gk, io, top, si, g);
        TrkFace(g, o, wa, dir, v);
        if (v[1] > 0.0) {
          const int t = (dir == 0) ? 0 : 2, e = (dir == 0) ? gi : io;
          const Real b = TrkCommon(y[1], v[1]);
          y[0] -= b*(v[0] - kf(t,e));
          for (int c = 0; c < 3; ++c) {y[2+c] -= b*(v[2+c] - ((c == dir) ? kf(t+1,e) : 0.0));}
        }
      }
      cl(m,n,ks+k,js+j,is+i) = y[0];
      for (int c = 0; c < 3; ++c) {cl(m,n+1+c,ks+k,js+j,is+i) = y[2+c];}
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
  const size_t sb = D.bs[ib];
  auto sg = D.sg;
  auto s0 = D.s0;
  auto lw = D.lw;
  const TrkStore q = {D.q, n3};
  const TrkCells ce = D.ce;
  const DvceArray1D<Real> o = own;
  Kokkos::parallel_for("trk_layown", Kokkos::RangePolicy<DevExeSpace>(D.bl[ib]*n3,
                       D.bl[ib+1]*n3),
  KOKKOS_LAMBDA(const int t) {
    const int l = t/n3, a = t % n3;
    for (int64_t s = s0(l); s + 1 < s0(l+1); ++s) {
      const TrkSeg g = sg(s), h = sg(s+1);
      const int ig = ce.sl(g.c).i, ih = ce.sl(h.c).i;
      if (ig == ih || ce.sh(ig).n2 == ce.sh(ih).n2) {continue;}
      const bool gc = ce.sh(ig).n2 < ce.sh(ih).n2;   // (g is the coarse one)
      const TrkSeg c = gc ? g : h;
      const int side = (gc ? ih > ig : ig > ih) ? 1 : 0;
      const Real up = (ih > ig) ? 1.0 : -1.0;   // (the way from g to h)
      const Real f = q.X(2*(s - sb), a).d - q.X(2*(s + 1 - sb) + 1, a).d;
      const int64_t z = static_cast<int64_t>(c.c)*n3 + (a + c.dk) % n3;
      Kokkos::atomic_add(&o(2*z + side), up*lw(l)*f);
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
      const TrkArea A = ar(ce.sh(gi).r0 + gj);
      y = w4*sum(2*ce.At(gi, gj, gk) + s)/(s ? A.r1 : A.r0);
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
  const int kb = KpSlot(false);
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX);
  if (cln_verbose > 0) {
    Real nj = 0.0;
    Kokkos::parallel_reduce("trk_nj", Kokkos::RangePolicy<DevExeSpace>(D.hs[D.ic].c0*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a) {
      int i, j, k;
      ce.Of(t, i, j, k);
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
    Real q[CLN_N] = {0.0};
    for (int a = 0; a < 4; ++a) {
      q[CLN_F2+a] = cs(m,CLN_F2+a,k,j,i);
      q[CLN_FX+a] = cs(m,CLN_FX+a,k,j,i);
      q[CLN_F3+a] = cs(m,CLN_F3+a,k,j,i);
    }
    const Real en = iw_(m,VET_IW_EN,k,j,i);
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        q[CLN_HP+a] = 0.25*en;
        q[CLN_HM+a] = -0.25*en;
        q[kb+4*a] = en/6.0;
      }
      q[CLN_KMX] = en/6.0;
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      return;
    }
    const int gk = org(m,2) + k - id.ks, gm = m + mp.g0;
    const int64_t t = ce.At(gi, gj, gk);
    const int c = t/n3;
    const TrkArea A = ar(ce.sh(gi).r0 + gj);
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
      q[CLN_KMX+a] = mo(TRK_KM+a);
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
        q[CLN_KMX+a] = (a == 0) ? g/6.0 : w4*(ut(TRK_F+2+a) - g*iso(TRK_F+2+a,c))/A.r0;
      }
      const Real v = kn ? ke(TRK_F+2,c)/iso(TRK_F+2,c) : 0.0;
      if (v > 0.0) {
        q[CLN_HM] += b*w4*(ke(TRK_F+1,c)/A.r0 - a0);
        for (int a = 0; a < 3; ++a) {
          q[CLN_KMX+a] -= b*((a == 0) ? (v - b0)/6.0 :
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
  if (trk == nullptr) {TrkSetup();}   // (a redo of the start makes I^0 again)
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
    e(ce.At(org(m,0) + i - id.is, org(m,1) + j - id.js, org(m,2) + k - id.ks)) =
        fmax(u0_(m,VET_E,k,j,i), 0.0);
  });
  if (D.nr > 1) {   // (all ranks' cells)
    TrkScratch();
    auto g = D.rv;
    const TrkMap mp = D.mp;
    for (int q = 0; q < 2; ++q) {
      Kokkos::parallel_for("trk_e1", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        int i, j, k;
        ce.Of(t, i, j, k);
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
    KOKKOS_LAMBDA(const int64_t h) {ts(h,n3) = z(ce.sl(sg(h/2).c).i);});
  }
  Kokkos::parallel_for("trk_old0", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(2*ns)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int64_t h = t/n3;
    const int a = t % n3;
    const TrkSeg g = sg(h/2);
    ts(h,a) = e(static_cast<size_t>(g.c)*n3 + (a + g.dk) % n3);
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
  for (int q = 0; q < (two ? 2 : 1); ++q) {
    const RayArr5D &x = q ? vgd_tdo : vgd_tds;
    for (int64_t c = 0; c < nm; c += io) {
      const int64_t m = std::min(io, n - c);
      if (m <= 0) {f.PackFlush(); continue;}
      Kokkos::deep_copy(Kokkos::subview(b, std::make_pair(int64_t{0}, m)),
                        DvceArray1D<RayReal>(x.data() + c, m));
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
  HostArray1D<RayReal> b("trk_io", std::min(n, kTrkIo));
  for (int64_t c = 0; c < n; c += kTrkIo) {
    const int64_t m = std::min(kTrkIo, n - c);
    if (f.Read_bytes_at(b.data(), 1, m*z, trk_rsta + kTrkHd + (q*nt + s0 + c)*z,
                        trk_rst1) != m*z) {
      TrkFatal("the restart file's old light is not complete");
    }
    Kokkos::deep_copy(DvceArray1D<RayReal>(x.data() + c, m),
                      Kokkos::subview(b, std::make_pair(int64_t{0}, m)));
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
