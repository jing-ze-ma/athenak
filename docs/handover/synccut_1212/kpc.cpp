// kpc.cpp: per-cycle census of Kokkos launches / fences / deep copies / allocations + PMPI call counts (IDLECUT-K).
// Load: KOKKOS_TOOLS_LIBS=/abs/libkpc.so and LD_PRELOAD=/abs/libkpc.so (same path -> one instance).
// env KPC_MARK (kernel-name substring, once per cycle), KPC_SKIP (default 2), KPC_OUT (dir, default .)
#include <mpi.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <execinfo.h>
#include <dlfcn.h>

struct SpaceHandle { char name[64]; };
struct Stat { double n = 0, bytes = 0; };
using Map = std::unordered_map<std::string, Stat>;
enum Cat { C_FOR, C_RED, C_SCAN, C_FENCE, C_COPY, C_ALLOC, C_DVSYNC, C_MPI, C_CTX, C_BT, NCAT };
static const char* catname[NCAT] = {"for", "reduce", "scan", "fence", "deep_copy", "alloc", "dv_sync", "mpi", "sync_ctx", "sync_bt"};
static Map cur[NCAT], tot[NCAT];
static std::vector<std::vector<double>> percyc;   // per committed cycle: totals per category
static const char* mark = nullptr;
static int skip = 2, cyc = 0, ncyc = 0;
static bool inited = false;
static uint64_t kid = 0;
static std::string k1 = "-", k2 = "-";   // the last two kernel launches (call-site context)
static std::map<const void*, bool> isexe;   // dli_fbase -> is the main executable
static char exe_path[4096] = "";
static bool in_exe(const Dl_info& d) {
  auto it = isexe.find(d.dli_fbase); if (it != isexe.end()) return it->second;
  if (!exe_path[0]) { if (!realpath("/proc/self/exe", exe_path)) strcpy(exe_path, "?"); }
  char rp[4096]; bool e = d.dli_fname && realpath(d.dli_fname, rp) && !strcmp(rp, exe_path);
  isexe[d.dli_fbase] = e; return e;
}
static std::string bt() {   // return addresses inside the main executable (non-PIE: absolute)
  void* f[40]; int n = backtrace(f, 40); std::string r; int k = 0;
  for (int i = 2; i < n && k < 10; i++) { Dl_info d; if (dladdr(f[i], &d) && in_exe(d)) { char b[24]; snprintf(b, sizeof b, " %p", (void*)((char*)f[i] - 1)); r += b; k++; } }
  return r;
}
static void ctx(const std::string& what) {
  Stat& s = cur[C_CTX][what + "  | after " + k2 + " > " + k1]; s.n += 1;
  if (getenv("KPC_BT")) { Stat& t = cur[C_BT][what + "  |" + bt()]; t.n += 1; }
}

static void init_env() {
  if (inited) return; inited = true;
  mark = getenv("KPC_MARK"); if (mark && !*mark) mark = nullptr;
  if (getenv("KPC_SKIP")) skip = atoi(getenv("KPC_SKIP"));
}
static void add(int c, const std::string& k, double b = 0) { init_env(); Stat& s = cur[c][k]; s.n += 1; s.bytes += b; }
static void commit() {
  if (cyc >= skip) {
    std::vector<double> v(NCAT, 0);
    for (int c = 0; c < NCAT; c++) for (auto& kv : cur[c]) { Stat& t = tot[c][kv.first]; t.n += kv.second.n; t.bytes += kv.second.bytes; v[c] += kv.second.n; }
    percyc.push_back(v); ncyc++;
  }
  for (int c = 0; c < NCAT; c++) cur[c].clear();
  cyc++;
}
static void kernel(int c, const char* name) {
  init_env();
  if (mark && strstr(name, mark)) commit();   // the marker kernel opens a new cycle
  add(c, name);
  k2 = k1; k1 = name;
}

extern "C" {
void kokkosp_init_library(const int, const uint64_t, const uint32_t, void*) { init_env(); }
struct ToolSettings { bool requires_global_fencing; bool padding[255]; };
void kokkosp_request_tool_settings(const uint32_t, ToolSettings* s) { s->requires_global_fencing = false; }   // no tool-induced fences
void kokkosp_begin_parallel_for(const char* n, const uint32_t, uint64_t* k) { kernel(C_FOR, n); *k = kid++; }
void kokkosp_end_parallel_for(const uint64_t) {}
void kokkosp_begin_parallel_reduce(const char* n, const uint32_t, uint64_t* k) { kernel(C_RED, n); if (getenv("KPC_BT")) { Stat& t = cur[C_BT][std::string("REDUCE ") + n + "  |" + bt()]; t.n += 1; } *k = kid++; }
void kokkosp_end_parallel_reduce(const uint64_t) {}
void kokkosp_begin_parallel_scan(const char* n, const uint32_t, uint64_t* k) { kernel(C_SCAN, n); *k = kid++; }
void kokkosp_end_parallel_scan(const uint64_t) {}
void kokkosp_begin_fence(const char* n, const uint32_t dev, uint64_t* k) { add(C_FENCE, std::string(n) + " [dev" + std::to_string(dev) + "]"); ctx(std::string("FENCE ") + n); *k = kid++; }
void kokkosp_end_fence(const uint64_t) {}
void kokkosp_begin_deep_copy(SpaceHandle ds, const char* dn, const void* dp, SpaceHandle ss, const char* sn, const void* sp, uint64_t size) {
  std::string k = std::string(ds.name) + "<-" + ss.name + " " + dn + "<-" + sn + (dp == sp ? " [same-ptr]" : "");
  add(C_COPY, k, (double)size); ctx("COPY " + k);
}
void kokkosp_end_deep_copy() {}
void kokkosp_allocate_data(SpaceHandle s, const char* n, const void*, uint64_t size) { add(C_ALLOC, std::string(s.name) + " " + n, (double)size); ctx(std::string("ALLOC ") + n); }
void kokkosp_deallocate_data(SpaceHandle, const char*, const void*, uint64_t) {}
void kokkosp_dual_view_sync(const char* n, const void*, bool to_dev) { add(C_DVSYNC, std::string(n) + (to_dev ? " ->dev" : " ->host")); }
void kokkosp_dual_view_modify(const char*, const void*, bool) {}

void kokkosp_finalize_library() {
  if (!mark) commit();   // discovery mode (KPC_SKIP=0): whole run = one "cycle"
  int rank = 0, fin = 0, ini = 0; MPI_Initialized(&ini); MPI_Finalized(&fin);
  if (ini && !fin) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  else if (getenv("OMPI_COMM_WORLD_RANK")) rank = atoi(getenv("OMPI_COMM_WORLD_RANK"));
  const char* od = getenv("KPC_OUT"); char fn[1024]; snprintf(fn, sizeof fn, "%s/kpc_r%d.txt", od ? od : ".", rank);
  FILE* f = fopen(fn, "w"); if (!f) return;
  double nc = ncyc > 0 ? ncyc : 1;
  fprintf(f, "# kpc rank %d mark '%s' skip %d marks_seen %d committed_cycles %d (per-cycle = total / committed)\n", rank, mark ? mark : "", skip, cyc, ncyc);
  fprintf(f, "# per-cycle totals by category:");
  for (int c = 0; c < NCAT; c++) fprintf(f, " %s", catname[c]); fprintf(f, "\n");
  for (size_t i = 0; i < percyc.size(); i++) { fprintf(f, "#  cyc %3zu:", i + skip); for (int c = 0; c < NCAT; c++) fprintf(f, " %8.0f", percyc[i][c]); fprintf(f, "\n"); }
  for (int c = 0; c < NCAT; c++) {
    std::vector<std::pair<std::string, Stat>> v(tot[c].begin(), tot[c].end());
    std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.second.n != b.second.n ? a.second.n > b.second.n : a.first < b.first; });
    double s = 0, sb = 0; for (auto& x : v) { s += x.second.n; sb += x.second.bytes; }
    fprintf(f, "\n== %s: %.2f per cycle, %zu names, %.4g bytes per cycle\n", catname[c], s / nc, v.size(), sb / nc);
    for (auto& x : v) fprintf(f, "%10.2f %12.4g  %s\n", x.second.n / nc, x.second.bytes / nc, x.first.c_str());
  }
  fclose(f);
}

// ---- PMPI wrappers (rank-local counts, same segmentation) ----
#define W(name) do { add(C_MPI, name); if (strcmp(name, "MPI_Isend") && strcmp(name, "MPI_Irecv")) ctx(name); } while (0)
int MPI_Allreduce(const void* a, void* b, int n, MPI_Datatype t, MPI_Op o, MPI_Comm c) { W("MPI_Allreduce"); return PMPI_Allreduce(a, b, n, t, o, c); }
int MPI_Iallreduce(const void* a, void* b, int n, MPI_Datatype t, MPI_Op o, MPI_Comm c, MPI_Request* r) { W("MPI_Iallreduce"); return PMPI_Iallreduce(a, b, n, t, o, c, r); }
int MPI_Reduce(const void* a, void* b, int n, MPI_Datatype t, MPI_Op o, int root, MPI_Comm c) { W("MPI_Reduce"); return PMPI_Reduce(a, b, n, t, o, root, c); }
int MPI_Bcast(void* a, int n, MPI_Datatype t, int root, MPI_Comm c) { W("MPI_Bcast"); return PMPI_Bcast(a, n, t, root, c); }
int MPI_Allgather(const void* a, int n, MPI_Datatype t, void* b, int m, MPI_Datatype u, MPI_Comm c) { W("MPI_Allgather"); return PMPI_Allgather(a, n, t, b, m, u, c); }
int MPI_Barrier(MPI_Comm c) { W("MPI_Barrier"); return PMPI_Barrier(c); }
int MPI_Wait(MPI_Request* r, MPI_Status* s) { W("MPI_Wait"); return PMPI_Wait(r, s); }
int MPI_Waitall(int n, MPI_Request* r, MPI_Status* s) { W("MPI_Waitall"); return PMPI_Waitall(n, r, s); }
int MPI_Waitany(int n, MPI_Request* r, int* i, MPI_Status* s) { W("MPI_Waitany"); return PMPI_Waitany(n, r, i, s); }
int MPI_Test(MPI_Request* r, int* fl, MPI_Status* s) { W("MPI_Test"); return PMPI_Test(r, fl, s); }
int MPI_Testall(int n, MPI_Request* r, int* fl, MPI_Status* s) { W("MPI_Testall"); return PMPI_Testall(n, r, fl, s); }
int MPI_Isend(const void* a, int n, MPI_Datatype t, int d, int tag, MPI_Comm c, MPI_Request* r) { W("MPI_Isend"); return PMPI_Isend(a, n, t, d, tag, c, r); }
int MPI_Irecv(void* a, int n, MPI_Datatype t, int d, int tag, MPI_Comm c, MPI_Request* r) { W("MPI_Irecv"); return PMPI_Irecv(a, n, t, d, tag, c, r); }
int MPI_Send(const void* a, int n, MPI_Datatype t, int d, int tag, MPI_Comm c) { W("MPI_Send"); return PMPI_Send(a, n, t, d, tag, c); }
int MPI_Recv(void* a, int n, MPI_Datatype t, int d, int tag, MPI_Comm c, MPI_Status* s) { W("MPI_Recv"); return PMPI_Recv(a, n, t, d, tag, c, s); }
}
