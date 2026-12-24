#ifndef DRIVER_DT_RETRY_HPP_
#define DRIVER_DT_RETRY_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file dt_retry.hpp
//! \brief reject a failed cycle and take it again with a smaller dt.
//!
//! <time>/dt_retry (DEFAULT true): at the top of every cycle the
//! Driver checkpoints the evolving
//! state of the Hydro and the RadiationVet modules (DtRetry::Save).  A cycle in which a
//! module raises a failure (RadiationVet::dtr_fail: a Picard solve that ends DIVERGED, or
//! NON-CONVERGED outside a sdirk2 stage, whose own redo is the backward-Euler step) is
//! put back exactly (DtRetry::Restore) and taken again with dt x dt_retry_fac; the cut dt
//! becomes a cap that, after dt_retry_regrow_hold accepted cycles (default 0), grows by
//! dt_retry_regrow (2) per accepted cycle and is dropped once the CFL dt is below it.  A
//! cycle that fails again within the episode (until dt is back at the first failed dt,
//! or 8 cycles after the cap went off) caps that episode at dt_retry_regrow_slow (1.25)
//! per cycle instead (the guard against a retry loop).  Every capped cycle prints a
//! CLEAN NOTE.  The cap, the good-cycle count and the episode are kept in <time>/
//! dt_retry_cap, dt_retry_ngood_now, dt_retry_slow_now, dt_retry_episode (the parameter
//! dump of a restart file), so a restart takes the step the straight run took.
//! A run that never triggers it is bitwise the run without it (the checkpoint only
//! copies).
//!
//! The checkpoint is the member visitor generated from clang's AST (tools/dtretry_gen.py:
//! rad_vet/io/rad_vet_dtretry_visit.hpp, hydro/hydro_dtretry_visit.hpp): every non-View
//! member is copied by value, and every View member in the selected set is deep-copied
//! into a clone of the same layout and memory space (its handle is kept too, so a View
//! swapped or reallocated during the failed attempt is put back).  dt_retry_views =
//! minimal (default: the evolving arrays, kDtrMinimal in dt_retry.cpp) | all (every View:
//! memory x ~2, a debug and audit mode).

#include <cstdint>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "utils/host_pump.hpp"

class Mesh;
class Driver;
class ParameterInput;

namespace dtretry {

// one checkpointed member
struct Entry {
  std::string name;
  bool is_view = false;
  virtual ~Entry() = default;
  virtual void Save() = 0;
  virtual void Restore() = 0;
  virtual std::size_t Bytes() const {return 0;}
  virtual bool OnHost() const {return false;}   // copy in pinned host memory
  virtual void SetGen(const std::int64_t *g) {(void) g;}   // write counter
  virtual void SetSkip(const bool *s) {(void) s;}   // no copy while *s (not written)
  virtual std::int64_t NSkip() const {return 0;}
  // the step's register holds this member's checkpoint (Save takes no copy); ok = false:
  // it will not in this step, the copy is taken now
  virtual void SaveReg(const bool ok) {(void) ok;}
  virtual void SetPump(hostpump::Pump *q) {(void) q;}   // dt_retry_host: in pieces
  virtual bool Differs() {return false;}   // audit: changed since Save (Views only)
  virtual void PoisonPrepare(bool whole) {(void) whole;}   // audit: before the put-back
  virtual void Poison() {}                 // audit: NaN where the attempt wrote
  virtual void Moved(const void *a) {(void) a;}   // ArenaMoved
};

// the attempt has moved the scratch View at address a into the mem_arena (its old
// contents dead), or set the arena's mark at a: the cycle's checkpoint takes that member
// as it is now.  The first step then does not hold the old memory to its end, and a retry
// of it finds the scratch where every later step has it
void ArenaMoved(const void *a);

// file-scope state of a problem generator that a cycle reads from the cycle
// before (or that a once-per-cycle update guards with a cycle stamp) joins the
// checkpoint: the pgen registers it once at setup (RegisterValue / RegisterView, below)
// and DtRetry::Build adds it as "pgen.<name>" entries (Views always deep-copied).
// Without it a retried cycle keeps what the failed attempt left there (star_vet: the
// frozen-MLT ramp weight star_mw_ was already at w(t) on the retry, so esrc kept w(t)
// where the straight run's start-of-cycle solves still saw w(t - dt)).
std::vector<std::unique_ptr<Entry>> &PgenEntries();
// a second, independent copy of every registered pgen member (the dt_retry
// checkpoint above takes the PgenEntries list over at its Build).  The driver saves it
// at the start of the sdirk2 stage loop and puts it back with the backward-Euler redo
// (Time2Restore): the redo reruns the hydro stages from U^n, so the pgen registers that
// advance in every stage (ry_per_accretor acc0_/acc1_/stage_ctr_, tracer + L_z
// registers) must restart from their stage-loop values too, else the failed attempt is
// booked twice and the stage counter goes out of phase.  Nothing a kernel reads in a
// straight (no-redo) cycle is touched: the default path is unchanged.
std::vector<std::unique_ptr<Entry>> &PgenStageEntries();
void PgenStageSave();
void PgenStageRestore();
void PgenStageClear();   // the Driver drops the copies before Kokkos::finalize

template <class T>
struct PgenValEntry : public Entry {
  T *p;
  T c{};
  explicit PgenValEntry(T *pp) : p(pp) {}
  void Save() override {c = *p;}
  void Restore() override {*p = c;}
};

template <class V>
struct PgenViewEntry : public Entry {
  using Clone = Kokkos::View<typename V::non_const_data_type, typename V::array_layout,
                             typename V::memory_space>;
  V *p;
  V orig;
  Clone clone;
  bool have = false;
  explicit PgenViewEntry(V *pp) : p(pp) {is_view = true;}
  void Save() override {
    orig = *p;
    have = false;
    if (p->data() == nullptr || p->span() == 0) return;
    bool same = (clone.data() != nullptr);
    for (int r = 0; r < static_cast<int>(V::rank) && same; ++r) {
      same = (clone.extent(r) == p->extent(r));
    }
    if (!same) {
      clone = Clone(Kokkos::view_alloc(std::string("dtr:") + name,
                                       Kokkos::WithoutInitializing), p->layout());
    }
    Kokkos::deep_copy(clone, *p);
    have = true;
  }
  void Restore() override {
    if (p->data() != orig.data()) {*p = orig;}
    if (have) {Kokkos::deep_copy(*p, clone);}
  }
  std::size_t Bytes() const override {
    return have ? clone.span()*sizeof(typename V::non_const_value_type) : 0;
  }
};

template <class T>
void RegisterValue(const char *name, T *p) {
  auto e = std::make_unique<PgenValEntry<T>>(p);
  e->name = std::string("pgen.") + name;
  PgenEntries().push_back(std::move(e));
  auto f = std::make_unique<PgenValEntry<T>>(p);   // stage-loop copy
  f->name = std::string("pgen.") + name;
  PgenStageEntries().push_back(std::move(f));
}
template <class V>
void RegisterView(const char *name, V *p) {
  auto e = std::make_unique<PgenViewEntry<V>>(p);
  e->name = std::string("pgen.") + name;
  PgenEntries().push_back(std::move(e));
  auto f = std::make_unique<PgenViewEntry<V>>(p);  // stage-loop copy
  f->name = std::string("pgen.") + name;
  PgenStageEntries().push_back(std::move(f));
}

// the run's retried steps (not the closure redos), with a restart's: user.hst dt_retry
inline std::int64_t g_nretry = 0;
// the run's cycles taken under a dt_retry cap below the CFL dt: user.hst dt_capped
inline std::int64_t g_ncap = 0;

class DtRetry {
 public:
  DtRetry(ParameterInput *pin, Mesh *pm);
  ~DtRetry();
  bool on = false;
  // checkpoint at the top of a cycle (no-op when off)
  void Save(Mesh *pm);
  // before the stage loop of a cycle's first attempt: the members the step's own copies
  // of U^n hold (Registers); sd: the radiation's, only with the two sdirk2 stages
  void SaveRest(const bool sd);
  // a module raised a failure in this cycle (MPI-consistent: the flags are set after
  // reductions on every rank)
  bool Failed(Mesh *pm);
  // test keys: after the solve of stage force_stage_ of cycle dt_retry_force_cycle, once:
  // 1 the cycle fails (a retry), 2 the stage fails (the backward-Euler redo), 0 neither
  int ForceStage(Mesh *pm, const int stage);
  // put the checkpoint back and cut dt; false = no further cut allowed (caller stops)
  bool Retry(Mesh *pm, Driver *pd);
  // the named members as at the checkpoint (the backward-Euler redo of a failed stage)
  void PutBack(const std::set<std::string> &names);
  // an accepted cycle, before Mesh::NewTimeStep: the cap grows after ngood cycles
  void Accept(Mesh *pm);
  // after Mesh::NewTimeStep: the cap is dropped once the CFL dt is below it; recorded
  void AfterNewDt(Mesh *pm, ParameterInput *pin);
  // end of run: checkpoints, retries, checkpoint time
  void Report(Mesh *pm);

 private:
  void Build(Mesh *pm);
  void Registers(Mesh *pm);
  std::string integ_;     // <time>/integrator
  bool built_ = false;
  bool all_views_ = false;
  bool clean_views_ = false;   // dt_retry_views = clean
  bool host_ = false;      // <time>/dt_retry_host: clones in pinned host mem
  bool hvet_ = false;       // <time>/dt_retry_host = m1: the radiation's clones only
  int poison_ = 0;
  Real fac_ = 0.5, grow_ = 2.0, grow_slow_ = 1.25;
  bool slow_ = false;    // this episode failed again: grow_slow_
  Real ep_dt_ = -1.0;    // the episode's first failed dt (> 0 while the episode lasts)
  int ep_n_ = 0;         // its accepted cycles since the cap went off
  static constexpr int maxcut_ = 8;   // cuts of one cycle before the run stops
  int ngood_req_ = 0;
  int ngood_ = 0;        // accepted cycles since the last cut
  int ncut_ = 0;         // cuts of the current cycle
  int force_cycle_ = -1; // debug: raise a failure at this cycle (once)
  Real force_fac_ = 0.5;
  bool force_redo_ = false;   // debug: the forced retry is redone as a failed step
  Real fix_ = -1.0;        // <time>/dt_fixed (> 0): the cap never grows above it
  bool forced_done_ = false;
  int force_n_ = 1;            // debug: .. so many times in that cycle
  int force_stage_ = 0;        // debug: .. after this sdirk2 stage, not at its end
  bool force_be_ = false;      // debug: .. as a failed stage (no retry)
  std::set<std::string> sel_;
  std::vector<std::string> poison_match_;
  std::vector<std::unique_ptr<Entry>> ent_;
  std::pair<const Real *, const Real *> arena_ = {nullptr, nullptr};   // the mem_arena then
  std::size_t bytes_dev_ = 0;
  std::size_t bytes_host_ = 0;   // of bytes_dev_, the part on the host
  double tsave_ = 0.0;
  std::int64_t nsave_ = 0, nretry_ = 0;
};

// a whole-state copy of the fluid, radiation and angular-momentum modules (every visited
// member, all Views deep-copied) and Mesh::ecounter, taken and put back around a side
// computation that runs the module's own solves on another state (RadiationVet::
// FrefSetSolve: the reference force of a rotating set's new set).  Members the visitors
// skip (protocol counters, the rays' I^n vgd_td*) are the caller's; the problem
// generator's registered state is not in it (the side computation runs no pgen code).
class Snapshot {
 public:
  void Take(Mesh *pm);
  void PutBack(Mesh *pm);
  std::size_t Bytes() const;
 private:
  std::vector<std::unique_ptr<Entry>> ent_;
  std::pair<const Real *, const Real *> arena_ = {nullptr, nullptr};   // the mem_arena then
  bool built_ = false;
};

// the EVENT COUNTERS of an attempt the code throws away are thrown
// away with it, so the event log (and the m1 positivity totals) report what the state
// kept.  Discarded attempts: a dt_retry cycle (DtRetry::Retry puts the state back, but
// not Mesh::ecounter nor the <rad_vet> device counters pos_cnt_d / acl_cnt_d /
// opn_nskip_d), a sdirk2 step redone with backward Euler (Time2Restore: U^n back, the
// hydro stages run again).  Counters only: nothing a kernel reads is touched,
// so the evolution is bitwise the same with it on or off.  <time>/counters_rollback
// (default true; read only when named, the parameter dump is unchanged).  Slot 0 = the
// cycle checkpoint (dt_retry), slot 1 = the stage start (backward-Euler redo).  Cycle:
// the accepted cycle's counted corrections against slot 0 (taken every cycle), one
// CLEAN FALLBACK line when any fired (no silent fallbacks; one reduction).
class CounterKeep {
 public:
  CounterKeep(ParameterInput *pin, Mesh *pm);
  bool on = true;
  void Save(Mesh *pm, int slot);
  void Restore(Mesh *pm, int slot, int why);   // why: 0 dt_retry, 1 BE redo, 2 helper
  void Report(Mesh *pm);
  void Cycle(Mesh *pm);

 private:
  struct Snap {
    bool have = false;
    Real ec[8] = {};   // ecounter efloor_de, vceil_de, dfloor_ke, flr_*, drv_*
    std::int64_t ni[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};   // its integer counters
    DvceArray1D<Real> pos, acl, opn, fcp;   // (fcp: <rad_vet>/floorcap's fcap_cnt)
    bool hpos = false, hacl = false, hopn = false, hfcp = false;
    Real lz[6] = {0, 0, 0, 0, 0, 0};   // (<rad_vet>'s L_z ledger cln_lzl, its pending
                                       // cln_lzp; cln_lzr's, cln_lzi's)
    Real bk[9] = {};   // (Books: dfloor_flux_limit's, flux_cone's, clean_wb_fct's totals)
    Real ffl = 0;   // (<rad_vet>'s time2_face_fct 'left' cells, t2_ffct_left)
    Real pay[2] = {0, 0};   // (floor_pay's paid / unpaid, DualEnergy hc, hydro + MHD)
    DvceArray1D<Real> wbg;   // (the fluid's wb_guard count wbg_cnt)
    bool hwbg = false;
  };
  Snap s_[3];   // slot 2: the stage-1 start of a time2_posfix re-solve
  std::int64_t nrb_[3] = {0, 0, 0};
  double dun_[3] = {0.0, 0.0, 0.0};    // E-floor created energy discarded (m1 pos UN)
  double dvc_[3] = {0.0, 0.0, 0.0};    // vceil_de discarded
};

}  // namespace dtretry
#endif  // DRIVER_DT_RETRY_HPP_
