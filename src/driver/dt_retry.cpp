//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file dt_retry.cpp
//! \brief the cycle checkpoint and the dt cut-and-retry (dt_retry.hpp)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "driver/driver.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "diffusion/resistivity.hpp"
#include "rad_vet/rad_vet.hpp"
#include "hydro/hydro_dtretry_visit.hpp"
#include "hydro/hydro_am.hpp"
#include "hydro/hydro_am_dtretry_visit.hpp"
#include "rad_vet/io/rad_vet_dtretry_visit.hpp"
#include "mhd/mhd_dtretry_visit.hpp"
#include "diffusion/resistivity_dtretry_visit.hpp"
#include "driver/dt_retry.hpp"
#include "utils/host_pump.hpp"
#include "utils/recipe.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace dtretry {

namespace {

// the evolving arrays of dt_retry_views = minimal: what a cycle reads from the cycle
// before (the restart file's set, plus the lagged closure/opacity inputs); every other
// View is scratch that a cycle rebuilds before reading it (dt_retry_poison checks that)
const char *kDtrMinimal[] = {
  // Hydro
  "hyd.u0", "hyd.w0", "hyd.wtemp", "hyd.wder", "hyd.eint_rst", "hyd.c2p_acc",
  "hyd.c2p_ref_e", "hyd.c2p_ref_d",
  // MHD, the hydro set plus the face fields b0 and their cell average bcc0
  // (both read by stage 1 before written); every clone is the whole View, ghosts
  // included, so the put-back is the cycle-start state with its halos (no exchange)
  "mhd.u0", "mhd.w0", "mhd.b0.x1f", "mhd.b0.x2f", "mhd.b0.x3f", "mhd.bcc0", "mhd.wtemp",
  "mhd.wder", "mhd.eint_rst", "mhd.c2p_acc", "mhd.c2p_ref_e", "mhd.c2p_ref_d",
  // <mhd> resistivity: eta_b (non-constant eta) is set from w0 by the C2P
  // (or after the RKG sub-steps) and read by the next cycle's stage 1
  "res.eta_b",
  // <hydro>/am_vector's spin reservoir (hydro::AmModule, persistent across
  // cycles) and the radiation's sdirk2 FSAL spin slope; empty/absent unless am_vector
  "am.am_spin", "vet.amk1",
  // RadiationVet
  "vet.u0", "vet.f0x1", "vet.f0x2", "vet.f0x3", "vet.ipred", "vet.t2k1",
  "vet.vet_prev",
  "vet.opac", "vet.vet_cell",
  // the face slip's change over the last step, which stage 1 replaces
  "vet.cln_slipd",
  "vet.vray_cs",
  // step 1 time2_face_fct: the face E flux of K1 (rotated with it)
  "vet.t2pf1",
  // esrc (the explicit energy source, OLD vector of E in every solve) is
  // rewritten by the pgen only when its ramp weight changes, at the first Heun stage; the
  // solves that run before it (the rotation correction) read last cycle's
  "vet.esrc",
  // the wall flux of the last solve, read by the next
  // stage-1 solve for the L_in history (lbath_l1); absent elsewhere (no entry matches)
  "vet.lbath_f",
  // (ry_per_accretor S5 per-column outer bath): the advective radiation
  // flux through the outer face of the last solve, read by the pgen's hydro-stage budget
  // accumulator like f0x1; absent (empty) elsewhere
  "vet.ibadv_x1max",
  // the x1 ends' bath inflow, made again where the lines change (LcHin)
  "vet.vgd_hin",
  // scheme = clean (not visited before: a retry read the failed attempt's): the face
  // arrays' clean_stag_fkin energy flux memory d and its slope K1 (CLF_N + 3, CLF_KD;
  // copied to cln_rstd, RadiationVet::FluxMemoryRetry), with cln_fref_set
  // (force_reference = clean recaptures).  The closure's extrap history is left
  // alone: its flags go with the handles the attempt swapped and, on a first cycle, with
  // cln_init. (cln_rstd itself is that checkpoint: written only by DtRetryQuiesce,
  // FluxMemoryRetry, so it needs no clone of its own)
  // (not visited before the generated visitor): the cumulative counters of the run
  // report
  "vet.cmi_cnt", "vet.fcd_cnt_d",
};

// the Views of kDtrMinimal that <rad_vet>/scheme = clean does not write
// (dt_retry_views = clean)
const char *kDtrNotClean[] = {
  "vet.ipred", "vet.cmi_cnt", "vet.fcd_cnt_d",
};

// the mem_arena's range at a put-back (a View the attempt bound into it, DtRetry::Retry)
const char *g_arena_lo = nullptr, *g_arena_hi = nullptr;
// and where it was at the checkpoint: a View in it goes to the same place of the present one
// (RadiationVet::MemArenaRemake)
const char *g_arena_l0 = nullptr, *g_arena_h0 = nullptr;

void ArenaRange(const radvet::RadiationVet *vet, const std::pair<const Real *,
                const Real *> &was) {
  g_arena_lo = reinterpret_cast<const char *>(vet->marena.data());
  g_arena_hi = g_arena_lo + vet->marena.span()*sizeof(Real);
  g_arena_l0 = reinterpret_cast<const char *>(was.first);
  g_arena_h0 = reinterpret_cast<const char *>(was.second);
}

// a View of the checkpoint as it is now: one in the mem_arena at its place in the present one.
// told: it was bound into the present one since (ArenaMoved).  The addresses do not say so: a
// grown arena is allocated after the old one is freed and may lie over its addresses
template <class V> V Present(const V &o, const bool told) {
  if (told) {return o;}
  if constexpr (std::is_same_v<typename V::non_const_value_type, Real> &&
                std::is_same_v<typename V::memory_space, DevMemSpace>) {
    const char *d = reinterpret_cast<const char *>(o.data());
    if (d != nullptr && g_arena_l0 != g_arena_lo && d >= g_arena_l0 && d < g_arena_h0) {
      return V(reinterpret_cast<typename V::pointer_type>(
               const_cast<char *>(g_arena_lo) + (d - g_arena_l0)), o.layout());
    }
  }
  return o;
}

// copy-assign anything, arrays element by element
template <class T> void Assign(T &a, const T &b) {
  if constexpr (std::is_array_v<T>) {
    for (std::size_t q = 0; q < std::extent_v<T>; ++q) {Assign(a[q], b[q]);}
  } else {
    a = b;
  }
}
template <class T> struct Holder {T x;};

// the arrays of a checkpointed struct that may lie in the mem_arena
template <class T, class = void> struct IsRag : std::false_type {};
template <class T>
struct IsRag<T, std::void_t<decltype(std::declval<T>().d.data()),
                            decltype(std::declval<T>().oos.data())>> : std::true_type {};
template <class T> void ArenaHandles(const T &x, std::vector<const void *> *h) {
  if constexpr (std::is_same_v<T, fluid::DualEnergy>) {
    h->push_back(x.pre.data());
  } else if constexpr (std::is_same_v<T, std::vector<DvceArray5D<Real>>>) {
    for (auto &a : x) {h->push_back(a.data());}
  } else if constexpr (IsRag<T>::value) {
    h->push_back(x.d.data());
  }
}

template <class T>
struct ValEntry : public Entry {
  T *p;
  Holder<T> c;
  bool told = false;   // (ArenaMoved since the checkpoint)
  explicit ValEntry(T *pp) : p(pp) {}
  void Save() override {
    Assign(c.x, *p);
    told = false;
  }
  void Restore() override {
    Assign(*p, c.x);
    if constexpr (std::is_same_v<T, fluid::DualEnergy>) {p->pre = Present(c.x.pre, told);}
  }
  void Handles(std::vector<const void *> *h) const override {ArenaHandles(*p, h);}
  bool Moved(const void *a) override {
    if constexpr (std::is_same_v<T, fluid::DualEnergy>) {
      if (a == &p->pre && c.x.pre.data() != nullptr) {
        c.x.pre = p->pre;
        told = true;
      }
    } else if constexpr (std::is_same_v<T, std::vector<DvceArray5D<Real>>>) {
      // (cln_mg)
      for (std::size_t q = 0; q < std::min(p->size(), c.x.size()); ++q) {
        if (a == &(*p)[q] && c.x[q].data() != nullptr) {c.x[q] = (*p)[q];}
      }
    } else if (a == p) {
      Save();
    }
    return a == p;
  }
};

// <time>/dt_retry_host: a View's clone may live in pinned HOST memory
// (Kokkos::SharedHostPinnedSpace): written once per cycle (device -> host), read only by
// a rejected cycle (host -> device). The same bytes are copied back: bitwise either way.
// (A host build has SharedHostPinnedSpace = HostSpace: the same path, no memory change.)
template <class T>
struct ViewEntry : public Entry {
  using Clone = Kokkos::View<typename T::non_const_data_type, typename T::array_layout,
                             typename T::memory_space>;
  using HClone = Kokkos::View<typename T::non_const_data_type, typename T::array_layout,
                              Kokkos::SharedHostPinnedSpace>;
  T *p;
  T orig;
  Clone clone;
  HClone hclone;
  bool deep, have = false;
  bool told = false;     // orig bound anew since the checkpoint (ArenaMoved)
  bool host = false;     // dt_retry_host
  bool onhost = false;   // this Save's copy is in hclone
  // a View with a write generation counter (every writer bumps it) skips
  // the host copy when nothing wrote it since the copy it holds (same bytes either way)
  const std::int64_t *gen = nullptr;
  std::int64_t gsaved = -1;
  const void *dsaved = nullptr;
  std::int64_t nskip = 0;
  const bool *skip = nullptr;   // a cycle that does not write it: no copy (SetSkip)
  // the View in which the step itself keeps U^n of this member, written once, from it,
  // before it changes (DtRetry::Registers); onreg: this checkpoint is there
  const T *reg = nullptr;
  bool onreg = false;
  hostpump::Pump *pump = nullptr;   // dt_retry_host: the copy goes behind the kernels
  ViewEntry(T *pp, bool d, bool h = false) : p(pp), deep(d), host(h) {
    is_view = true;
  }
  template <class C>
  bool Same(const T &a, const C &b) const {
    if (a.data() == nullptr || b.data() == nullptr) return false;
    for (int r = 0; r < static_cast<int>(T::rank); ++r) {
      if (a.extent(r) != b.extent(r)) return false;
    }
    return true;
  }
  void Save() override {
    told = false;
    onreg = (reg != nullptr && deep);
    if (onreg) {
      orig = *p;
      have = false;
      return;
    }
    Copy();
  }
  void SetPump(hostpump::Pump *q) override {pump = q;}
  void SaveReg(const bool ok) override {
    if (!onreg) {return;}
    onreg = ok && p->data() != nullptr && Same(*p, *reg);
    if (onreg) {
      clone = Clone();
      hclone = HClone();
    } else {
      Copy();
    }
  }
  void Copy() {
    orig = *p;
    have = false;
    // (the clones are kept for the next copy: no free and allocation per skipped cycle)
    if (skip != nullptr && *skip) {onhost = false; nskip += 1;}
    if (!deep || p->data() == nullptr || p->span() == 0 || (skip != nullptr && *skip)) {
      return;
    }
    // a non-contiguous View (none today) keeps its clone on the device
    const bool wasonhost = onhost;
    onhost = host && p->span_is_contiguous();
    if (onhost && wasonhost && gen != nullptr && *gen == gsaved && p->data() == dsaved &&
        Same(*p, hclone)) {
      nskip += 1;    // clean since the last copy: hclone already holds these bytes
      have = true;
      return;
    }
    if (onhost) {
      if (clone.data() != nullptr) {clone = Clone();}
      if (!Same(*p, hclone)) {
        hclone = HClone(Kokkos::view_alloc(std::string("dtrh:") + name,
                                           Kokkos::WithoutInitializing), p->layout());
      }
      if (pump != nullptr) {   // (orig holds the source)
        pump->Add(hclone.data(), p->data(),
                  p->span()*sizeof(typename T::non_const_value_type));
      } else {   // (async: DtRetry::Save fences once)
        Kokkos::deep_copy(DevExeSpace(), hclone, *p);
      }
      if (gen != nullptr) {gsaved = *gen; dsaved = p->data();}
    } else {
      if (!Same(*p, clone)) {
        clone = Clone(Kokkos::view_alloc(std::string("dtr:") + name,
                                         Kokkos::WithoutInitializing), p->layout());
      }
      Kokkos::deep_copy(clone, *p);
    }
    have = true;
  }
  void Restore() override {
    const T to = Present(orig, told);
    bool moved = (p->data() != to.data());
    for (int r = 0; r < static_cast<int>(T::rank) && !moved; ++r) {
      moved = (p->extent(r) != to.extent(r));
    }
    // (a View without storage at the checkpoint that the attempt bound into the mem_arena
    // keeps that binding: cycle 0's checkpoint precedes the first solve's bind, the arena
    // holds scratch, and a put-back to none would rebind it under unvisited Views)
    const char *d = reinterpret_cast<const char *>(p->data());
    if (moved && !(orig.data() == nullptr && d >= g_arena_lo
                   && d < g_arena_hi)) {*p = to;}
    if (onreg) {
      Kokkos::deep_copy(*p, *reg);
    } else if (have) {
      if (onhost) {
        Kokkos::deep_copy(*p, hclone);
      } else {
        Kokkos::deep_copy(*p, clone);
      }
    }
  }
  std::size_t Bytes() const override {
    if (!have) return 0;
    return (onhost ? hclone.span() : clone.span())*
           sizeof(typename T::non_const_value_type);
  }
  bool OnHost() const override {return have && onhost;}
  void Handles(std::vector<const void *> *h) const override {h->push_back(p->data());}
  bool Moved(const void *a) override {
    if (a == p && orig.data() != nullptr) {
      orig = *p;
      told = true;
    }
    return a == p;
  }
  void SetGen(const std::int64_t *g) override {gen = g;}
  void SetSkip(const bool *s) override {skip = s;}
  std::int64_t NSkip() const override {return nskip;}
  bool Differs() override {
    if (!have) return false;   // (the audit, dt_retry_views = all, has no registers)
    if (p->data() != orig.data()) return true;
    auto a = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), *p);
    auto b = onhost ? Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), hclone)
                    : Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), clone);
    return std::memcmp(a.data(), b.data(),
                       a.span()*sizeof(typename T::non_const_value_type)) != 0;
  }
  // dt_retry_poison (debug): PoisonPrepare runs BEFORE the put-back and stores the
  // clone with NaN in every element the failed attempt changed (dt_retry_poison = 1; = 2:
  // every element, the whole View); Poison, after the put-back, writes it.  An element
  // the attempt did not write (e.g. a ghost that no kernel ever fills, constant since the
  // allocation) is not poisoned by 1: it holds the same value in the straight run.
  using HMirror = typename T::HostMirror;
  HMirror pz;
  bool pz_have = false;
  void PoisonPrepare(bool whole) override {
    pz_have = false;
    if constexpr (std::is_floating_point_v<typename T::non_const_value_type>) {
      using V = typename T::non_const_value_type;
      if (!have || p->data() == nullptr || p->span() == 0 || !p->span_is_contiguous()) {
        return;
      }
      if (p->data() != orig.data()) return;   // reallocated: the put-back replaces it
      auto a = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), *p);
      pz = Kokkos::create_mirror(*p);   // (a mirror view is the View itself on a CPU)
      if (onhost) {
        Kokkos::deep_copy(pz, hclone);
      } else {
        auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), clone);
        std::memcpy(pz.data(), b.data(), b.span()*sizeof(V));
      }
      const V nan = std::numeric_limits<V>::quiet_NaN();
      const std::size_t ns = pz.span();
      for (std::size_t q = 0; q < ns; ++q) {
        if (whole || std::memcmp(&a.data()[q], &pz.data()[q], sizeof(V)) != 0) {
          pz.data()[q] = nan;
        }
      }
      pz_have = true;
    }
  }
  void Poison() override {
    if (!pz_have) return;
    Kokkos::deep_copy(*p, pz);
    pz = HMirror();
    pz_have = false;
  }
};

template <class T>
struct DualEntry : public Entry {
  T *p;
  T orig;
  ViewEntry<typename T::t_dev> d;
  ViewEntry<typename T::t_host> h;
  bool nsh = false, nsd = false;
  DualEntry(T *pp, bool deep, bool host = false)
      : p(pp), d(&pp->d_view, deep, host), h(&pp->h_view, deep) {
    is_view = true;
  }
  void Save() override {
    orig = *p;
    d.p = &p->d_view; h.p = &p->h_view;
    d.name = name + ".d"; h.name = name + ".h";
    d.Save(); h.Save();
    nsh = p->need_sync_host(); nsd = p->need_sync_device();
  }
  void Restore() override {
    if (p->d_view.data() != orig.d_view.data() ||
        p->h_view.data() != orig.h_view.data()) {
      *p = orig;
    }
    d.p = &p->d_view; h.p = &p->h_view;
    d.Restore(); h.Restore();
    p->clear_sync_state();
    if (nsd) {p->modify_host();}
    if (nsh) {p->modify_device();}
  }
  std::size_t Bytes() const override {return d.Bytes() + h.Bytes();}
  bool OnHost() const override {return d.OnHost();}
};

// each array of the checkpoint that lies in the mem_arena lies, once put back, at the place
// it had there: moved with the arena, and once (two arrays over each other spoil the step
// without a word).  Places: at the checkpoint; else: after a put-back
void ArenaPlaces(const std::vector<std::unique_ptr<Entry>> &ent, const char *lo,
                 const char *hi, const bool save) {
  static std::vector<const void *> h;
  for (auto &e : ent) {
    h.clear();
    e->Handles(&h);
    if (save) {e->at.assign(h.size(), -1);}
    for (std::size_t q = 0; q < h.size(); ++q) {
      const char *d = static_cast<const char *>(h[q]);
      if (save) {
        if (d != nullptr && d >= lo && d < hi) {e->at[q] = d - lo;}
      } else if (q < e->at.size() && e->at[q] >= 0 && d != lo + e->at[q]) {
        std::cout << "### FATAL ERROR: <time> dt_retry: " << e->name << " (" << q
                  << ") put back at byte " << (d - lo) << " of the mem_arena, not at "
                  << e->at[q] << " as at the checkpoint" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
  }
}

// the cycle checkpoint's members (DtRetry::Save), for ArenaMoved
std::vector<std::unique_ptr<Entry>> *g_ckpt = nullptr;

// the visitor that registers every member of one module (prefix "hyd." / "vet.")
struct Binder {
  std::vector<std::unique_ptr<Entry>> *ent;
  std::string pre;
  const std::set<std::string> *sel;
  bool all;
  bool host;   // dt_retry_host
  bool Deep(const std::string &n) const {
    return all || sel->count(pre + n) > 0;
  }
  template <class T> void value(const char *n, T &x) {
    auto e = std::make_unique<ValEntry<T>>(&x);
    e->name = pre + n;
    ent->push_back(std::move(e));
  }
  template <class T> void view(const char *n, T &x) {
    auto e = std::make_unique<ViewEntry<T>>(&x, Deep(n), host);
    e->name = pre + n;
    ent->push_back(std::move(e));
  }
  template <class T> void dual(const char *n, T &x) {
    auto e = std::make_unique<DualEntry<T>>(&x, Deep(n), host);
    e->name = pre + n;
    ent->push_back(std::move(e));
  }
};

}  // namespace

std::vector<std::unique_ptr<Entry>> &PgenEntries() {
  static std::vector<std::unique_ptr<Entry>> v;
  return v;
}

// the stage-loop copy of the pgen registers (see dt_retry.hpp)
std::vector<std::unique_ptr<Entry>> &PgenStageEntries() {
  static std::vector<std::unique_ptr<Entry>> v;
  return v;
}
void PgenStageSave() {
  for (auto &e : PgenStageEntries()) {e->Save();}
}
void PgenStageRestore() {
  for (auto &e : PgenStageEntries()) {e->Restore();}
}
void PgenStageClear() {
  PgenStageEntries().clear();
  PgenEntries().clear();   // (left here only when dt_retry is off: no copies, no Views)
}

void ArenaMoved(const void *a, const bool place) {
  if (g_ckpt == nullptr) return;
  for (auto &e : *g_ckpt) {
    if (e->Moved(a) && place) {e->at.clear();}   // (another place in it: ArenaPlaces)
  }
}

//----------------------------------------------------------------------------------------
DtRetry::~DtRetry() {
  if (g_ckpt == &ent_) {g_ckpt = nullptr;}
}

//----------------------------------------------------------------------------------------
DtRetry::DtRetry(ParameterInput *pin, Mesh *pm) {
  if (pin->DoesParameterExist("time", "dt_retry")) {
    on = pin->GetBoolean("time", "dt_retry");
  } else {
    // DEFAULT true, also on a restart whose input lacks the key
    on = pin->GetOrAddBoolean("time", "dt_retry", true);
    recipe::Log("<time>/dt_retry = true (default)");
  }
  if (!on) return;
  // the wiring covers Hydro or MHD + RadiationVet (the implicit scheme);
  // anything else: off
  auto *pk = pm->pmb_pack;
  if ((pk->phydro != nullptr && pk->pmhd != nullptr) || pk->prad != nullptr ||
      pk->pz4c != nullptr ||
      pk->padm != nullptr || pk->ppart != nullptr || pk->pturb != nullptr ||
      pk->pradvet == nullptr || pm->adaptive || pm->multilevel) {
    if (global_variable::my_rank == 0) {
      std::cout << "<time> dt_retry: not wired for this module set (wired: <hydro> + "
                << "<rad_vet> or <mhd> + <rad_vet>, no mesh refinement) "
                << "-> off" << std::endl;
    }
    on = false;
    pin->SetBoolean("time", "dt_retry", false);
    return;
  }
  integ_ = pin->GetString("time", "integrator");
  fac_ = pin->GetOrAddReal("time", "dt_retry_fac", 0.5);
  // (the regrowth is the same for fresh and restarted runs; the old keys
  // dt_retry_grow / dt_retry_ngood, which restart files store, are not read)
  for (const char *k : {"dt_retry_grow", "dt_retry_ngood"}) {
    if (pin->DoesParameterExist("time", k) && global_variable::my_rank == 0) {
      std::printf("CLEAN NOTE: <time>/%s is no longer read; the cap regrows by "
                  "dt_retry_regrow, dt_retry_regrow_slow after dt_retry_regrow_hold\n",
                  k);
    }
  }
  grow_ = pin->GetOrAddReal("time", "dt_retry_regrow", 2.0);
  grow_slow_ = pin->GetOrAddReal("time", "dt_retry_regrow_slow", 1.25);
  ngood_req_ = pin->GetOrAddInteger("time", "dt_retry_regrow_hold", 0);
  // <time>/dt_fixed is the driver's dt cap (read only when named); the grow
  // step and the recovery return the cap to it, never above it
  recipe::ReadNamed(pin, "time", "dt_fixed", fix_);
  pk->pradvet->dtr_maxcut = maxcut_;   // (vkick_be_retry bookkeeping)
  std::string vm = pin->GetOrAddString("time", "dt_retry_views", "minimal");
  // clean: the minimal list without the Views the clean scheme (<rad_vet>/scheme =
  // clean) does not write (the implicit solve's predictors and sources)
  all_views_ = (vm == "all");
  clean_views_ = (vm == "clean");
  if (!all_views_ && !clean_views_ && vm != "minimal") {
    std::cout << "### FATAL ERROR: <time>/dt_retry_views must be minimal, all or clean"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // all: the retried step differs from the first at a ray-set change on the cubed
  // sphere (6e-2), so it is refused there
  if (all_views_ && pm->use_cubed_sphere) {
    std::cout << "### FATAL ERROR: <time>/dt_retry_views = all is not supported on the "
              << "cubed sphere: use minimal or clean" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // <time>/dt_retry_host (read only when named; default false = bitwise the
  // old layout): the checkpoint clones of device Views live in pinned host memory
  // (SharedHostPinnedSpace) instead of device memory; the same bytes are copied back, so
  // a retried cycle is bitwise the device-clone one. Saves device memory = one copy of
  // the minimal list; costs a device -> host copy of it per cycle (PCIe on discrete
  // GPUs). No memory effect on a host-only build.  = m1: the radiation's clones only
  // (the hydro's stay on the device)
  if (pin->DoesParameterExist("time", "dt_retry_host")) {
    hvet_ = (pin->GetString("time", "dt_retry_host") == "m1");
    host_ = !hvet_ && pin->GetBoolean("time", "dt_retry_host");
  }
  // debug / audit keys, read only when named (the parameter dump is unchanged otherwise)
  if (pin->DoesParameterExist("time", "dt_retry_force_cycle")) {
    force_cycle_ = pin->GetInteger("time", "dt_retry_force_cycle");
    force_fac_ = pin->GetOrAddReal("time", "dt_retry_force_fac", 0.5);
    // dt_retry_force_redo (read only when named): the forced retry's redo is solved as
    // a failed step's (dtr_redo: clean strict), the twin of a real failure in the tests
    // dt_retry_force_n (read only when named): the cycle's first n attempts fail
    recipe::ReadNamed(pin, "time", "dt_retry_force_n", force_n_);
    // dt_retry_force_stage, _force_be (read only when named): ForceStage
    recipe::ReadNamed(pin, "time", "dt_retry_force_stage", force_stage_);
    recipe::ReadNamed(pin, "time", "dt_retry_force_be", force_be_);
    recipe::ReadNamed(pin, "time", "dt_retry_force_redo", force_redo_);
  }
  if (pin->DoesParameterExist("time", "dt_retry_poison")) {
    poison_ = pin->GetInteger("time", "dt_retry_poison");
    if (pin->DoesParameterExist("time", "dt_retry_poison_match")) {
      std::stringstream ss(pin->GetString("time", "dt_retry_poison_match"));
      std::string w;
      while (std::getline(ss, w, ',')) {if (!w.empty()) poison_match_.push_back(w);}
    }
    if (poison_ > 0 && !all_views_) {
      std::cout << "### FATAL ERROR: <time>/dt_retry_poison needs dt_retry_views = all"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // the cap and the good-cycle count of the straight run (a restart file's dump)
  recipe::ReadNamed(pin, "time", "dt_retry_cap", pm->dt_cap);
  recipe::ReadNamed(pin, "time", "dt_retry_ngood_now", ngood_);
  if (pin->DoesParameterExist("time", "dt_retry_count")) {
    g_nretry = pin->GetInteger("time", "dt_retry_count");
  }
  if (pin->DoesParameterExist("time", "dt_retry_slow_now")) {
    slow_ = pin->GetInteger("time", "dt_retry_slow_now") != 0;
  }
  if (pin->DoesParameterExist("time", "dt_retry_episode")) {
    std::istringstream is(pin->GetString("time", "dt_retry_episode"));
    is >> ep_dt_ >> ep_n_;
  }
  if (pin->DoesParameterExist("time", "dt_retry_ncap")) {
    g_ncap = pin->GetInteger("time", "dt_retry_ncap");
  }
  pk->pradvet->dtr_on = true;
  if (global_variable::my_rank == 0) {
    std::cout << "<time> dt_retry on: fac " << fac_ << " max " << maxcut_ << " ngood "
              << ngood_req_ << " grow " << grow_ << " views "
              << (all_views_ ? "all" : (clean_views_ ? "clean" : "minimal")) << " cap "
              << pm->dt_cap << std::endl;
  }
}

//----------------------------------------------------------------------------------------
void DtRetry::Build(Mesh *pm) {
  std::set<std::string> &sel = sel_;
  for (const char *s : kDtrMinimal) {sel.insert(s);}
  // (the clean solve writes none of them: their clones are never needed)
  for (const char *s : kDtrNotClean) {sel.erase(s);}
  auto *pk = pm->pmb_pack;
  if (pk->phydro != nullptr) {
    Binder b{&ent_, "hyd.", &sel, all_views_, host_};
    pk->phydro->DtRetryVisit(b);
  }
  // MHD (and its resistivity, when <mhd>/ohmic_resistivity is set)
  if (pk->pmhd != nullptr) {
    Binder b{&ent_, "mhd.", &sel, all_views_, host_};
    pk->pmhd->DtRetryVisit(b);
    if (pk->pmhd->presist != nullptr) {
      Binder br{&ent_, "res.", &sel, all_views_, host_};
      pk->pmhd->presist->DtRetryVisit(br);
    }
  }
  {
    auto *vet = pk->pradvet;
    // (the rays' source vray_cs, each build's, is written before it is read)
    sel.erase("vet.vray_cs");
    Binder b{&ent_, "vet.", &sel, all_views_, host_ || hvet_};
    vet->DtRetryVisit(b);
  }
  // the angular-momentum module (<hydro|mhd>/am_transport, am_vector,
  // frame_omega; exists only when one of its keys is named)
  if (hydro::AmModule *pam = hydro::AmModuleOf(pk)) {
    Binder b{&ent_, "am.", &sel, all_views_, host_};
    pam->DtRetryVisit(b);
  }
  // the problem generator's registered state (PgenEntries)
  for (auto &e : PgenEntries()) {ent_.push_back(std::move(e));}
  PgenEntries().clear();
  {
    auto e = std::make_unique<ValEntry<EventCounters>>(&(pm->ecounter));
    e->name = "mesh.ecounter";
    ent_.push_back(std::move(e));
  }
  Registers(pm);
  g_ckpt = &ent_;
  built_ = true;
}

//----------------------------------------------------------------------------------------
// the members whose U^n the step keeps anyway: the fluid's u1 (and b1; CopyCons, stage 1;
// not with super-steps before the stages, which change the state first) and,
// with the two sdirk2 stages, the radiation's u1 and t2f1-3 (Time2FormStage, stage 1),
// which Time2Restore puts back too.  No later stage writes them (rk4's does), and nothing
// may change the state between the checkpoint and them: no split source, no tracer drain
void DtRetry::Registers(Mesh *pm) {
  auto *pk = pm->pmb_pack;
  auto *vet = pk->pradvet;
  auto *ph = pk->phydro;
  auto *pmh = pk->pmhd;
  const bool sts = pmh != nullptr && pmh->presist != nullptr && pmh->presist->use_rkg_sts;
  if (all_views_ || (ph == nullptr && pmh == nullptr) || integ_ == "rk4" ||
      (pm->pgen->user_split_func != nullptr && !pm->pgen->user_split_once) ||
      (ph != nullptr ? ph->tracers.NTracer() : pmh->tracers.NTracer()) > 0) {
    return;
  }
  auto set = [&](const std::string &n, auto &r) {
    using T = std::remove_reference_t<decltype(r)>;
    for (auto &e : ent_) {
      auto *v = (e->name == n) ? dynamic_cast<ViewEntry<T>*>(e.get()) : nullptr;
      if (v != nullptr) {v->reg = &r;}
    }
  };
  if (ph != nullptr) {set("hyd.u0", ph->u1);}
  if (pmh != nullptr && !sts) {
    set("mhd.u0", pmh->u1);
    set("mhd.b0.x1f", pmh->b1.x1f);
    set("mhd.b0.x2f", pmh->b1.x2f);
    set("mhd.b0.x3f", pmh->b1.x3f);
  }
  set("vet.u0", vet->u1);
  set("vet.f0x1", vet->t2f1);
  if (vet->trans_on) {
    set("vet.f0x2", vet->t2f2);
    if (vet->trans_x3) {set("vet.f0x3", vet->t2f3);}
  }
  // dt_retry_host: the sources are first written after the fluxes of the gas's stage 1
  // (RKUpdate; a super-step before the stages writes the gas: then not in pieces) and by
  // the second stage's solve or a backward-Euler one (Time2FormStage, BackwardEuler);
  // those finish the copies
  for (auto &e : ent_) {
    for (const char *n : {"hyd.w0", "hyd.wtemp", "hyd.wder", "mhd.w0", "mhd.wtemp",
                          "mhd.wder", "vet.opac"}) {
      if (e->name == n && !(sts && n[0] == 'm')) {e->SetPump(&hostpump::early);}
    }
    for (const char *n : {"vet.t2k1", "vet.t2pf1"}) {
      if (e->name == n) {e->SetPump(&hostpump::late);}
    }
  }
}

//----------------------------------------------------------------------------------------
void DtRetry::Save(Mesh *pm) {
  if (!on) return;
  if (!built_) {Build(pm);}
  Kokkos::Timer t;
  pm->pmb_pack->pradvet->DtRetryQuiesce();
  pm->pmb_pack->pradvet->MemArenaSeal();   // no rebind after a checkpoint
  arena_ = pm->pmb_pack->pradvet->MemArenaRange();
  ArenaRange(pm->pmb_pack->pradvet, arena_);
  ArenaPlaces(ent_, g_arena_lo, g_arena_hi, true);
  for (auto &e : ent_) {e->Save();}
  Kokkos::fence();
  tsave_ += t.seconds();
  if (nsave_ == 0) {
    std::size_t b = 0, bh = 0;
    int nv = 0, nd = 0;
    for (auto &e : ent_) {
      b += e->Bytes();
      if (e->OnHost()) {bh += e->Bytes();}
      if (e->is_view) {nv += 1; if (e->Bytes() > 0) nd += 1;}
    }
    bytes_dev_ = b;
    bytes_host_ = bh;
    if (global_variable::my_rank == 0) {
      std::cout << "<time> dt_retry checkpoint: " << ent_.size() << " members, " << nv
                << " Views (" << nd << " copied, " << static_cast<double>(b)/1.0e6
                << " MB on rank 0";
      if (host_ || hvet_) {
        std::cout << ", dt_retry_host: " << static_cast<double>(bh)/1.0e6
                  << " MB of it in pinned host memory";
      }
      std::cout << "):";
      for (auto &e : ent_) {
        if (e->Bytes() > 0) {
          std::cout << " " << e->name << " " << static_cast<double>(e->Bytes())/1.0e6;
        }
      }
      std::cout << std::endl;
    }
  }
  nsave_ += 1;
}

//----------------------------------------------------------------------------------------
void DtRetry::SaveRest(const bool sd) {
  if (!on) return;
  for (auto &e : ent_) {   // (the fluid's always, the radiation's with its two stages)
    e->SaveReg(sd || e->name.rfind("vet.", 0) != 0);
  }
  if (!sd) {Kokkos::fence();}   // (the radiation's copies, as Save)
}

//----------------------------------------------------------------------------------------
void DtRetry::PutBack(const std::set<std::string> &names) {
  hostpump::Finish();
  g_arena_l0 = g_arena_h0 = nullptr;   // (none of these lies in the arena)
  for (auto &e : ent_) {
    if (names.count(e->name) > 0) {e->Restore();}
  }
  Kokkos::fence();
}

//----------------------------------------------------------------------------------------
int DtRetry::ForceStage(Mesh *pm, const int stage) {
  if (!on || force_stage_ != stage || forced_done_ || pm->ncycle != force_cycle_) {
    return 0;
  }
  forced_done_ = true;
  if (force_be_) return 2;
  pm->pmb_pack->pradvet->dtr_fail = true;
  pm->pmb_pack->pradvet->dtr_why = 9;
  return 1;
}

//----------------------------------------------------------------------------------------
bool DtRetry::Failed(Mesh *pm) {
  if (!on) return false;
  auto *vet = pm->pmb_pack->pradvet;
  if (force_cycle_ >= 0 && !forced_done_ && pm->ncycle == force_cycle_) {
    forced_done_ = ncut_ + 1 >= force_n_;
    vet->dtr_fail = true;
    vet->dtr_why = 9;
  }
  vet->JudgeEndGas();
  // (hrflux: the fresh start's step again with its end state's closure, ClosureRedo)
  if (!vet->dtr_fail && vet->ClosureRedo()) {
    vet->dtr_fail = true;
    vet->dtr_why = 10;
  }
  return vet->dtr_fail;
}

//----------------------------------------------------------------------------------------
bool DtRetry::Retry(Mesh *pm, Driver *pd) {
  auto *vet = pm->pmb_pack->pradvet;
  const int why = vet->dtr_why;
  const Real res = vet->dtr_resid;
  const Real dto = pm->dt;
  const Real f = (why == 9) ? force_fac_ : ((why == 10) ? 1.0 : fac_);
  ncut_ += (why != 10);
  nretry_ += 1;
  if (ncut_ > maxcut_) {
    if (global_variable::my_rank == 0) {
      std::cout << "### FATAL ERROR: <time> dt_retry: cycle " << pm->ncycle << " failed "
                << ncut_ << " times (max " << maxcut_ << "), dt " << dto
                << std::endl;
    }
    return false;
  }
  // dt_retry_poison: which Views did the failed attempt change (before the put-back)
  std::vector<Entry*> changed;
  if (poison_ > 0) {
    for (auto &e : ent_) {
      if (e->is_view && e->Differs()) {changed.push_back(e.get());}
    }
  }
  // dt_retry_poison: the candidates (changed, outside the minimal list, matching) are
  // prepared before the put-back (the attempt's values are needed), written after it
  std::vector<Entry*> pois;
  if (poison_ > 0 && why == 9) {
    for (auto *e : changed) {
      if (sel_.count(e->name) > 0) continue;
      bool hit = poison_match_.empty();
      for (auto &mt : poison_match_) {
        if (e->name.find(mt) != std::string::npos) {hit = true; break;}
      }
      if (hit) {e->PoisonPrepare(poison_ == 2); pois.push_back(e);}
    }
  }
  hostpump::Finish();
  ArenaRange(vet, arena_);
  for (auto &e : ent_) {e->Restore();}
  ArenaPlaces(ent_, g_arena_lo, g_arena_hi, false);
  Kokkos::fence();
  vet->DtRetryAfterRestore();
  // (vkick_be_retry bookkeeping); set after the put-back, which
  // (generated visitor) rolls dtr_ncut back to its cycle-start value
  vet->dtr_ncut = ncut_;
  // (a failed step, not a forced one)
  if ((why != 9 && why != 10) || force_redo_) vet->dtr_redo = true;
  vet->dtr_fail = false;
  vet->dtr_why = 0;
  vet->dtr_resid = 0.0;
  if (poison_ > 0 && why == 9) {
    // dt_retry_views = all: in every View the failed attempt changed that the minimal
    // list does NOT checkpoint, the elements the attempt wrote go to NaN after the
    // restore (dt_retry_poison = 2: the whole View); the retried cycle is bitwise the
    // straight one only if each of them is scratch (written before it is read).
    // an element no kernel writes (constant since the allocation) is read
    // alike by both
    int np = 0;
    for (auto *e : pois) {e->Poison(); np += 1;}
    Kokkos::fence();
    if (global_variable::my_rank == 0) {
      std::cout << "<time> dt_retry poison: " << np
                << " changed Views outside the minimal list set to NaN" << std::endl;
    }
  }
  Real dtn = f*dto;
  // a cycle that fails again within an episode (an earlier failure's regrowth): slow
  const bool again = ncut_ == 1 && why != 10 && ep_dt_ > 0.0 && !slow_;
  if (ncut_ == 1 && why != 10 && !(ep_dt_ > 0.0)) {ep_dt_ = dto; ep_n_ = 0;}
  if (again) {
    slow_ = true;
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d: dt_retry failed again within its episode (dt "
                  "%.6e, first %.6e): the cap now regrows by %.3g per cycle\n",
                  pm->ncycle, dto, ep_dt_, grow_slow_);
    }
  }
  if ((why != 9 && why != 10) || f != 1.0) {
    pm->dt_cap = dtn;
    ngood_ = 0;
  }
  pm->dt = dtn;
  // the words the production link scripts STOP on (DIVERGED, nan, NON-CONVERGED=) are not
  // used here: a retried cycle is not a failed run
  // (7: the Driver's floor_pay_retry)
  static const char *whys[] = {"?", "NON-CONVERGED", "resid>implicit_resid_fatal",
                               "masked_resid>implicit_resid_fatal_masked", "eint<=0",
                               "?", "vkick", "floor_pay_unpaid", "efloor_column",
                               "forced", "closure_redo", "gas_speed",
                               "write_back_closure"};
  // (10: ClosureRedo prints its own line; the step is not retried for a failure)
  if (global_variable::my_rank == 0 && why != 10) {
    std::cout << "DT_RETRY cycle=" << pm->ncycle << " t=" << pm->time << " dt " << dto
              << " -> " << dtn << " reason=" << whys[std::min(std::max(why, 0), 12)]
              << " resid=";
    if (std::isfinite(res)) {std::cout << res;} else {std::cout << "nonfinite";}
    std::cout << " cut " << ncut_ << std::endl;
    // (a step that failed; forced (9) is the test key's own, printed above)
    if (why != 9) {
      std::printf("CLEAN WARNING cycle %d: dt_retry takes the step again at dt %.6e (was "
                  "%.6e) for %s\n", pm->ncycle, dtn, dto,
                  whys[std::min(std::max(why, 0), 12)]);
    }
  }
  g_nretry += (why != 10);
  (void) pd;
  return true;
}

//----------------------------------------------------------------------------------------
void DtRetry::Accept(Mesh *pm) {
  if (!on) return;
  ncut_ = 0;
  pm->pmb_pack->pradvet->dtr_ncut = 0;
  pm->pmb_pack->pradvet->dtr_redo = false;
  if (pm->dt_cap > 0.0 && pm->dt_cap != fix_) {
    ngood_ += 1;
    if (ngood_ > ngood_req_) {pm->dt_cap *= slow_ ? grow_slow_ : grow_;}
    if (fix_ > 0.0) {pm->dt_cap = std::min(pm->dt_cap, fix_);}
  }
}

//----------------------------------------------------------------------------------------
void DtRetry::AfterNewDt(Mesh *pm, ParameterInput *pin) {
  if (!on) return;
  if (pm->dt_cap > 0.0 && pm->dt_cap != fix_ && pm->dt_cap >= pm->dt_uncapped) {
    if (global_variable::my_rank == 0) {
      std::cout << "DT_RETRY recovered cycle=" << pm->ncycle << " t=" << pm->time
                << " cap " << pm->dt_cap << " >= CFL dt " << pm->dt_uncapped
                << ": cap off" << std::endl;
    }
    pm->dt_cap = (fix_ > 0.0) ? fix_ : -1.0;
    ngood_ = 0;
  }
  // the episode ends once dt is back at its first failed dt, or 8 cycles after the cap
  if (ep_dt_ > 0.0 && !(pm->dt_cap > 0.0 && pm->dt_cap != fix_) &&
      (pm->dt >= ep_dt_ || ++ep_n_ > 8)) {
    ep_dt_ = -1.0;
    ep_n_ = 0;
    slow_ = false;
  }
  // a cycle under the cap: reported, never silent (the cap grows after ngood steps)
  if (pm->dt_cap > 0.0 && pm->dt_cap != fix_) {
    g_ncap += 1;
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN NOTE cycle %d: dt_retry cap %.6e CFL %.6e ngood %d/%d %s\n",
                  pm->ncycle, pm->dt_cap, pm->dt_uncapped, ngood_, ngood_req_,
                  slow_ ? "slow" : "fast");
    }
  }
  // recorded for a restart file (written after this) only while a cap is or was set
  if (pm->dt_cap > 0.0 || pin->DoesParameterExist("time", "dt_retry_cap")) {
    pin->SetReal("time", "dt_retry_cap", pm->dt_cap);
    pin->SetInteger("time", "dt_retry_ngood_now", ngood_);
    pin->SetInteger("time", "dt_retry_slow_now", slow_ ? 1 : 0);
  }
  if (ep_dt_ > 0.0 || pin->DoesParameterExist("time", "dt_retry_episode")) {
    char t[64];
    std::snprintf(t, sizeof(t), "%.17e %d", ep_dt_, ep_n_);
    pin->SetString("time", "dt_retry_episode", t);
  }
  if (g_nretry > 0) pin->SetInteger("time", "dt_retry_count", static_cast<int>(g_nretry));
  if (g_ncap > 0) pin->SetInteger("time", "dt_retry_ncap", static_cast<int>(g_ncap));
}

//----------------------------------------------------------------------------------------
void DtRetry::Report(Mesh *pm) {
  if (!on || global_variable::my_rank != 0) return;
  std::cout << "<time> dt_retry: " << nsave_ << " checkpoints (" << tsave_ << " s, "
            << static_cast<double>(bytes_dev_)/1.0e6 << " MB on rank 0), " << nretry_
            << " retries, cap " << pm->dt_cap << std::endl;
  std::int64_t ns = 0;
  for (auto &e : ent_) {ns += e->NSkip();}
  if (host_ || ns > 0) {
    std::cout << "<time> dt_retry: " << ns << " View copies skipped (unwritten since the "
              << "last copy, dt_retry_host; not written in the cycle, SetSkip)"
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
// CounterKeep (dt_retry.hpp)

namespace {
// floor_pay's energy paid from E_rad and left unpaid (this rank, hydro + MHD)
void FloorPaid(Mesh *pm, Real p[2]) {
  p[0] = p[1] = 0.0;
  for (const fluid::DualEnergy *d : {pm->pmb_pack->phydro ? &pm->pmb_pack->phydro->dual :
       nullptr, pm->pmb_pack->pmhd ? &pm->pmb_pack->pmhd->dual : nullptr}) {
    if (d == nullptr) continue;
    p[0] += d->hc[fluid::DC_PAID];
    p[1] += d->hc[fluid::DC_UNPAID];
  }
}
// the integer and the energy-type fields of Mesh::ecounter, in a fixed order
std::int64_t *EcInt(EventCounters &e, int q) {
  std::int64_t *p[9] = {&e.nfofc, &e.neos_dfloor, &e.neos_efloor, &e.neos_tfloor,
                        &e.neos_vceil, &e.neos_fail, &e.maxit_c2p, &e.neos_tclamp,
                        &e.neos_tset};
  return p[q];
}
Real *EcReal(EventCounters &e, int q) {
  Real *p[8] = {&e.efloor_de, &e.vceil_de, &e.dfloor_ke, &e.flr_dm_v, &e.flr_de_v,
                &e.flr_dn, &e.drv_dm, &e.drv_de};
  return p[q];
}
// the printed totals a discarded attempt adds to (a NaN would stay to the end of the run)
void Books(Mesh *pm, Real b[9], const bool save) {
  auto sw = [&](Real &x, Real &y) {
    if (save) {y = x;} else {x = y;}
  };
  auto dfl = [&](auto *f) {
    if (f == nullptr) return;
    sw(f->dfl_n, b[0]);
    for (int q = 0; q < 2; ++q) {sw(f->dfl_dp[q], b[1+q]);}
  };
  dfl(pm->pmb_pack->phydro);
  if (pm->pmb_pack->phydro == nullptr) {dfl(pm->pmb_pack->pmhd);}
  auto *v = pm->pmb_pack->pradvet;
  if (v == nullptr) return;
  for (int q = 0; q < 4; ++q) {sw(v->cln_fcn[q], b[4+q]);}
  sw(v->cln_wbk, b[8]);
}
// a device counter View into its slot clone (false = not allocated yet)
bool SnapView(const DvceArray1D<Real> &v, DvceArray1D<Real> &c) {
  if (v.data() == nullptr || v.extent(0) == 0) return false;
  if (c.extent(0) != v.extent(0)) {
    c = DvceArray1D<Real>(Kokkos::view_alloc(std::string("ctrkeep"),
                                             Kokkos::WithoutInitializing), v.extent(0));
  }
  Kokkos::deep_copy(c, v);
  return true;
}
void BackView(DvceArray1D<Real> v, const DvceArray1D<Real> &c, const bool had) {
  if (v.data() == nullptr || v.extent(0) == 0) return;
  if (had && c.extent(0) == v.extent(0)) {
    Kokkos::deep_copy(v, c);
  } else {
    Kokkos::deep_copy(v, 0.0);   // allocated (and zeroed) during the discarded attempt
  }
}
// the fluid's wb_guard count (hydro, else MHD; empty without a dynamic WB cache)
DvceArray1D<Real> WbgCount(Mesh *pm) {
  auto *ph = pm->pmb_pack->phydro;
  auto *pmh = pm->pmb_pack->pmhd;
  return (ph != nullptr) ? ph->wbg_cnt : ((pmh != nullptr) ? pmh->wbg_cnt
                                                         : DvceArray1D<Real>());
}
Real HostAt(const DvceArray1D<Real> &v, const int q) {
  if (v.data() == nullptr || static_cast<int>(v.extent(0)) <= q) return 0.0;
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), v);
  return h(q);
}
}  // namespace

CounterKeep::CounterKeep(ParameterInput *pin, Mesh *pm) {
  (void) pm;
  if (pin->DoesParameterExist("time", "counters_rollback")) {
    on = pin->GetBoolean("time", "counters_rollback");
  }
}

void CounterKeep::Save(Mesh *pm, int slot) {
  Snap &s = s_[slot];   // (also with counters_rollback off: Cycle reads slot 0)
  for (int q = 0; q < 9; ++q) {s.ni[q] = *EcInt(pm->ecounter, q);}
  for (int q = 0; q < 8; ++q) {s.ec[q] = *EcReal(pm->ecounter, q);}
  FloorPaid(pm, s.pay);
  Books(pm, s.bk, true);
  s.hwbg = SnapView(WbgCount(pm), s.wbg);
  auto *pvet = pm->pmb_pack->pradvet;
  if (pvet != nullptr) {
    s.hpos = SnapView(pvet->pos_cnt_d, s.pos);
    s.hacl = SnapView(pvet->acl_cnt_d, s.acl);
    s.hopn = SnapView(pvet->opn_nskip_d, s.opn);
    s.hfcp = SnapView(pvet->fcap_cnt.d_view, s.fcp);
    s.lz[0] = pvet->cln_lzl;
    s.lz[1] = pvet->cln_lzp;
    s.lz[2] = pvet->cln_lzr[0];
    s.lz[3] = pvet->cln_lzr[4];
    s.lz[4] = pvet->cln_lzi[0];
    s.lz[5] = pvet->cln_lzi[4];
    s.ffl = pvet->t2_ffct_left;
  }
  s.have = true;
}

void CounterKeep::Restore(Mesh *pm, int slot, int why) {
  if (!on || !s_[slot].have) return;
  Snap &s = s_[slot];
  dvc_[why] += static_cast<double>(pm->ecounter.vceil_de - s.ec[1]);
  for (int q = 0; q < 9; ++q) {*EcInt(pm->ecounter, q) = s.ni[q];}
  for (int q = 0; q < 8; ++q) {*EcReal(pm->ecounter, q) = s.ec[q];}
  BackView(WbgCount(pm), s.wbg, s.hwbg);
  Books(pm, s.bk, false);
  auto *pvet = pm->pmb_pack->pradvet;
  if (pvet != nullptr) {
    const Real un1 = HostAt(pvet->pos_cnt_d, radvet::VET_POS_FLR_UN);
    const Real un0 = s.hpos ? HostAt(s.pos, radvet::VET_POS_FLR_UN) : 0.0;
    dun_[why] += static_cast<double>(un1 - un0);
    pvet->pos_un_drop += un1 - un0;   // (the positivity report's discarded field)
    BackView(pvet->pos_cnt_d, s.pos, s.hpos);
    BackView(pvet->acl_cnt_d, s.acl, s.hacl);
    BackView(pvet->opn_nskip_d, s.opn, s.hopn);
    BackView(pvet->fcap_cnt.d_view, s.fcp, s.hfcp);
    pvet->cln_lzl = s.lz[0];   // (the discarded attempt's bookings, LzBook)
    pvet->cln_lzp = s.lz[1];
    pvet->cln_lzr[0] = s.lz[2];
    pvet->cln_lzr[4] = s.lz[3];
    pvet->cln_lzi[0] = s.lz[4];
    pvet->cln_lzi[4] = s.lz[5];
  }
  nrb_[why] += 1;
}

void CounterKeep::Report(Mesh *pm) {
  (void) pm;
  if (!on) return;
  double a[6] = {dun_[0], dun_[1], dun_[2], dvc_[0], dvc_[1], dvc_[2]};
#if MPI_PARALLEL_ENABLED
  double g[6];
  MPI_Allreduce(a, g, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  for (int q = 0; q < 6; ++q) {a[q] = g[q];}
#endif
  if (global_variable::my_rank != 0) return;
  std::cout << "<time> counters_rollback: event counters of discarded attempts dropped: "
            << "dt_retry " << nrb_[0] << ", backward-Euler redo " << nrb_[1]
            << ", sdirk2 helper solves " << nrb_[2] << "; E-floor created energy "
            << "dropped (vet_pos_un, x volume) " << a[0] << " / " << a[1] << " / " << a[2]
            << ", vceil_de dropped " << a[3] << " / " << a[4] << " / " << a[5]
            << std::endl;
}

//! \brief an accepted cycle's counted corrections (no silent fallbacks), from its
//! checkpoint slot 0: implicit_pos_gas raises (cells, the energy E paid), E floor raises
//! (cells, the energy the gas and the column paid), time2_face_fct's 'left' cells, a
//! time2_auto_be step, floorcap's |v| / T caps and the c2p density floor under
//! dfloor_flux_limit (active cells, and the mass x vol it created), floor_pay's energy
//! from E_rad (and unpaid) of the hydro / MHD floors.  One CLEAN FALLBACK
//! line when any fired (one reduction)

void CounterKeep::Cycle(Mesh *pm) {
  const Snap &s = s_[0];
  if (!s.have) return;
  auto *pvet = pm->pmb_pack->pradvet;
  auto *ph = pm->pmb_pack->phydro;
  Real d[17] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  if (pvet != nullptr && s.hpos) {
    using namespace radvet;   // NOLINT(build/namespaces)
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->pos_cnt_d);
    auto h0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), s.pos);
    const int q[5] = {VET_POS_GAS, VET_POS_GAS_DE, VET_POS_FLR, VET_POS_FLR_DE,
                      VET_POS_FLR_MV};
    for (int n = 0; n < 5; ++n) {d[n] = h(q[n]) - h0(q[n]);}
    d[14] = h(VET_POS_CONE) - h0(VET_POS_CONE);
    d[15] = h(VET_POS_CONE_DE) - h0(VET_POS_CONE_DE);
    d[16] = h(VET_POS_EOS) - h0(VET_POS_EOS);
  }
  if (pvet != nullptr && s.hfcp) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->fcap_cnt.d_view);
    auto h0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), s.fcp);
    for (int n = 0; n < 2; ++n) {d[5+n] = h(n) - h0(n);}
  }
  auto *pmh = pm->pmb_pack->pmhd;
  if ((ph != nullptr && ph->use_dfl) || (pmh != nullptr && pmh->use_dfl)) {   // (active)
    d[7] = pm->ecounter.flr_dn - s.ec[5];
    d[8] = pm->ecounter.flr_dm_v - s.ec[3];
  }
  Real p[2];   // (floor_pay)
  FloorPaid(pm, p);
  d[9] = p[0] - s.pay[0];
  d[10] = p[1] - s.pay[1];
  d[11] = pm->ecounter.flr_de_v - s.ec[4];   // (the C2P floors' energy, every mesh)
  if (s.hwbg) {
    d[12] = HostAt(WbgCount(pm), 0) - HostAt(s.wbg, 0);
    d[13] = HostAt(WbgCount(pm), 1) - HostAt(s.wbg, 1);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, d, 17, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  // (the face FCT's count and the auto-BE decision are the same on every rank)
  const Real fl = (pvet != nullptr) ? pvet->t2_ffct_left - s.ffl : 0.0;
  const int abe = (pvet != nullptr && pvet->t2_abe_now && !pvet->t2_beonly) ? 1 : 0;
  if (global_variable::my_rank != 0) return;
  if (!(d[0] > 0.0 || d[2] > 0.0 || d[5] > 0.0 || d[6] > 0.0 || d[7] > 0.0 ||
        d[9] != 0.0 || d[10] != 0.0 || d[11] != 0.0 || d[12] > 0.0 || d[13] > 0.0 ||
        fl > 0.0 || abe || d[14] > 0.0 || d[16] > 0.0)) return;
  std::printf("CLEAN FALLBACK cycle %d: pos_gas %.0f (from E %.3e) e_floor %.0f (from "
              "gas %.3e, column %.3e) ffct_left %.0f auto_be %d floorcap v %.0f T %.0f "
              "c2p_dfloor %.0f (mass %.3e) c2p_efloor %.3e floor_pay %.3e (unpaid %.3e) "
              "wb_guard %.0f (floor %.0f) cone_pay %.0f (E kept %.3e) "
              "eos_raise %.0f\n", pm->ncycle, d[0], d[1], d[2], d[3], d[4], fl, abe,
              d[5], d[6], d[7], d[8], d[11], d[9], d[10], d[12], d[13], d[14], d[15],
              d[16]);
}

}  // namespace dtretry

