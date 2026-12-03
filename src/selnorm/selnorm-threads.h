// Synchronous row-parallel regions for the post-fit native code. R-free: the
// shared selection kernels include it as well as the R-facing batches.
//
// A region processes the rows [first, last) with a team of workers and returns
// only after every worker has finished. Rows are handed out one at a time, so
// uneven rows balance; worker ids are local to the region and 0 is the
// calling thread. Each participating worker builds its scratch once:
//
//   make_scratch(worker) -> Scratch
//   visit(worker, Scratch &, row)
//
// A region also names its call site, which only the development probe's
// participation evidence reads.
//
// Builds with OpenMP run the region as an OpenMP team (schedule(dynamic, 1));
// builds without it (CRAN's macOS builds) start standard C++ threads for the
// region and join them before it returns. No thread outlives a region and no
// pool is kept. Both launchers share the team size, the nesting and fork
// rules, the floating-point controls of the workers and the error handling:
// the first exception of any worker is captured, the other workers stop
// claiming rows, and the exception is rethrown on the caller after the join.
// Callers keep their results independent of the team by writing per-row slots
// and reducing them in row order afterwards.
#ifndef ROBMA_SELNORM_THREADS_H
#define ROBMA_SELNORM_THREADS_H

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif
#if defined(__x86_64__) || defined(__i386__)
#define ROBMA_THREADS_X86 1
#include <xmmintrin.h>
#else
#include <cfenv>
#endif
#if !defined(_WIN32)
#include <unistd.h>
#endif

namespace robma_threads {

// ---------------------------------------------------------------------------
// Floating-point controls. Rows must evaluate under the caller's controls
// whichever thread runs them: the x87 precision changes long double results
// (selnorm-expl.h) and the SSE flush-to-zero/denormals-are-zero bits change
// subnormal ones. A new thread does not reliably inherit them (MinGW starts
// OpenMP and standard threads from the process defaults), and fesetenv() does
// not carry FTZ/DAZ on MinGW, so x86 sets both control words explicitly.
// Other architectures copy the whole environment.
struct FloatControls {
#if defined(ROBMA_THREADS_X86)
  unsigned short x87;
  unsigned int mxcsr;
#else
  std::fenv_t environment;
#endif
};

inline FloatControls float_controls()
{
  FloatControls controls;
#if defined(ROBMA_THREADS_X86)
  __asm__ __volatile__("fnstcw %0" : "=m"(controls.x87) : : "memory");
  controls.mxcsr = _mm_getcsr();
#else
  std::fegetenv(&controls.environment);
#endif
  return controls;
}

// This thread's whole floating-point environment, controls and exception
// flags together (on x86 the x87 environment and MXCSR), saved when
// constructed and put back as a unit by restore(). Restoring returns the
// thread to exactly the state it saved, so it raises nothing that state did
// not already hold, whatever the thread did meanwhile: fldenv first delivers
// an unmasked x87 exception the thread left pending, so restore() clears the
// pending state (fnclex does not wait) immediately before loading.
class FloatEnvironment {
 public:
  FloatEnvironment()
  {
#if defined(ROBMA_THREADS_X86)
    // fnstenv masks every x87 exception after storing; the stored control
    // word is loaded again so that saving leaves the thread unchanged.
    __asm__ __volatile__("fnstenv %0" : "=m"(x87_) : : "memory");
    __asm__ __volatile__("fldcw %0" : : "m"(x87_.control) : "memory");
    mxcsr_ = _mm_getcsr();
#else
    std::fegetenv(&environment_);
#endif
  }
  void restore() const
  {
#if defined(ROBMA_THREADS_X86)
    _mm_setcsr(mxcsr_);
    __asm__ __volatile__("fnclex" : : : "memory");
    __asm__ __volatile__("fldenv %0" : : "m"(x87_) : "memory");
#else
    std::fesetenv(&environment_);
#endif
  }
 private:
#if defined(ROBMA_THREADS_X86)
  // The 28-byte x87 environment image of fnstenv/fldenv (32-bit format).
  struct X87Environment {
    unsigned short control, reserved_control, status, reserved_status;
    unsigned int rest[5];
  } x87_;
  unsigned int mxcsr_;
#else
  std::fenv_t environment_;
#endif
};

// Puts a worker under the caller's controls for its stay in a region and
// gives the worker its own environment back, as a unit, when it leaves
// (OpenMP reuses its threads). On x86 the worker enters with clean exception
// flags: a sticky x87 flag the worker holds would be raised at its next x87
// instruction once the caller's control word unmasks it, and MXCSR takes the
// caller's control bits without any flags. The caller's thread is never
// touched.
class WorkerFloatScope {
 public:
  explicit WorkerFloatScope(const FloatControls &caller)
  {
#if defined(ROBMA_THREADS_X86)
    __asm__ __volatile__("fnclex" : : : "memory");
    __asm__ __volatile__("fldcw %0" : : "m"(caller.x87) : "memory");
    _mm_setcsr(caller.mxcsr & ~0x3fu);
#else
    std::fesetenv(&caller.environment);
#endif
  }
  ~WorkerFloatScope() { own_.restore(); }
  WorkerFloatScope(const WorkerFloatScope &) = delete;
  WorkerFloatScope &operator=(const WorkerFloatScope &) = delete;
 private:
  FloatEnvironment own_;  // saved before the constructor body runs
};

// ---------------------------------------------------------------------------
// Region membership. Every participant of a region, the caller included, is
// marked for its stay; a region requested by a member runs inline on that
// member. The R boundary uses the same mark to refuse R API calls in workers.
// The mark is read once per region or protected R call, never in row loops.
inline thread_local bool in_team = false;

class TeamMember {
 public:
  TeamMember() : previous_(in_team) { in_team = true; }
  ~TeamMember() { in_team = previous_; }
  TeamMember(const TeamMember &) = delete;
  TeamMember &operator=(const TeamMember &) = delete;
 private:
  bool previous_;
};

inline bool in_region()
{
  if (in_team) return true;
#if defined(_OPENMP)
  return omp_in_parallel() != 0;
#else
  return false;
#endif
}

// ---------------------------------------------------------------------------
// Fork. A child forked from a process that has loaded the package (parallel's
// mclapply) runs its regions serially on both backends: threads of a runtime
// initialized before fork() are not safe to use in the child. The id is
// recorded when the package's native code is loaded (R_init_RoBMA).
inline std::atomic<long long> load_process_id{0};

inline void record_load_process()
{
#if !defined(_WIN32)
  load_process_id.store(static_cast<long long>(::getpid()), std::memory_order_relaxed);
#endif
}

inline bool forked_child()
{
#if !defined(_WIN32)
  const long long id = load_process_id.load(std::memory_order_relaxed);
  return id != 0 && id != static_cast<long long>(::getpid());
#else
  return false;
#endif
}

#if !defined(_OPENMP)
// ---------------------------------------------------------------------------
// Administrator ceilings of the standard launcher, read from the environment
// on the main thread when a top-level call resolves its budget (with OpenMP
// the runtime applies its own limits). An active _R_CHECK_LIMIT_CORES_ (set,
// non-empty and not "false" in any case, so "warn" counts; R CMD check
// --as-cran sets it) allows two threads, as CRAN's policy asks; a positive
// OMP_THREAD_LIMIT caps the team as it would an OpenMP team. Unset ceilings
// grant nothing: they never raise a budget.
inline int environment_thread_ceiling()
{
  int ceiling = std::numeric_limits<int>::max();
  const char *check = std::getenv("_R_CHECK_LIMIT_CORES_");
  if (check != nullptr && check[0] != '\0') {
    const char *inactive = "false";
    int index = 0;
    while (check[index] != '\0' && inactive[index] != '\0' &&
           (check[index] == inactive[index] || check[index] == inactive[index] - 'a' + 'A')) {
      ++index;
    }
    if (check[index] != '\0' || inactive[index] != '\0') ceiling = 2;
  }
  const char *limit = std::getenv("OMP_THREAD_LIMIT");
  if (limit != nullptr && limit[0] != '\0') {
    char *end = nullptr;
    errno = 0;
    const long value = std::strtol(limit, &end, 10);
    while (end != nullptr && (*end == ' ' || *end == '\t')) ++end;
    if (errno == 0 && end != limit && end != nullptr && *end == '\0' && value > 0) {
      ceiling = std::min<long>(ceiling, value);
    }
  }
  return ceiling;
}
#endif

// ---------------------------------------------------------------------------
// Development-probe settings (RoBMA_native_thread_probe). Off in production:
// a region reads one flag and copies the settings only when it is set. The
// probe changes them on the main thread while no region runs.
namespace detail {

struct ProbeSettings {
  // The standard launcher reports a failure to start this worker id.
  int launch_failure = 0;
  // Run on every worker other than the caller as it joins a region, before
  // it takes the caller's floating-point controls, and as it leaves, after
  // its own environment is back. They must not throw.
  void (*enter)(int worker) = nullptr;
  void (*leave)(int worker) = nullptr;
  // Participation evidence: every region records its call site, the team
  // that ran and the rows each worker did, and the caller waits (at most
  // five seconds) at its first row until another worker has started one, so
  // that a worker besides the caller takes part whenever the team can.
  bool record = false;
  // for_region() runs on the standard launcher also in builds with OpenMP.
  bool standard = false;
};

inline std::atomic<bool> probe_active{false};
inline ProbeSettings probe_settings;

inline ProbeSettings region_probe()
{
  return probe_active.load(std::memory_order_acquire) ? probe_settings : ProbeSettings();
}

// The regions recorded while 'record' is set, in the order they finished.
struct RegionRecord {
  std::string site;
  int team;
  std::vector<int> rows;  // rows done by each worker id
};
inline std::mutex recorded_mutex;
inline std::vector<RegionRecord> recorded_regions;

inline void record_region(const char *site, int team, std::vector<int> rows)
{
  std::lock_guard<std::mutex> lock(recorded_mutex);
  if (recorded_regions.size() < 100000) recorded_regions.push_back({site, team, std::move(rows)});
}

struct RegionState {
  RegionState(int first, int last, int team, const ProbeSettings &probe) :
    next(first), last(last), probe(probe), visited(probe.record ? team : 0, 0) {}
  std::atomic<long long> next;
  const long long last;
  const ProbeSettings probe;
  std::vector<int> visited;  // rows per worker, while recording
  std::atomic<bool> helped{false};
  std::atomic<bool> failed{false};
  std::mutex mutex;
  std::exception_ptr failure;

  void fail(std::exception_ptr exception)
  {
    {
      std::lock_guard<std::mutex> lock(mutex);
      if (!failure) failure = std::move(exception);
    }
    failed.store(true, std::memory_order_relaxed);
  }

  // A worker's first row: another worker than the caller marks the region
  // as helped; a caller told to hold waits for that, for a failure or for
  // five seconds.
  void first_row(int worker, bool hold)
  {
    if (worker != 0) {
      helped.store(true, std::memory_order_relaxed);
      return;
    }
    if (!hold) return;
    const auto start = std::chrono::steady_clock::now();
    while (!helped.load(std::memory_order_relaxed) && !failed.load(std::memory_order_relaxed) &&
           std::chrono::steady_clock::now() - start < std::chrono::seconds(5)) {
      std::this_thread::yield();
    }
  }

  void count(int worker, int rows)
  {
    if (worker >= 0 && static_cast<std::size_t>(worker) < visited.size()) visited[worker] = rows;
  }
};

// The probe's enter and leave hooks around a non-caller worker's stay.
class ProbeHooks {
 public:
  ProbeHooks(int worker, const ProbeSettings &probe) :
    worker_(worker), leave_(worker != 0 ? probe.leave : nullptr)
  {
    if (worker != 0 && probe.enter != nullptr) probe.enter(worker);
  }
  ~ProbeHooks() { if (leave_ != nullptr) leave_(worker_); }
  ProbeHooks(const ProbeHooks &) = delete;
  ProbeHooks &operator=(const ProbeHooks &) = delete;
 private:
  int worker_;
  void (*leave_)(int);
};

// A standard-thread worker's rows: claim rows until none remain or a worker
// has failed. Only a recording region (the development probe) counts the
// rows in 'visited' and marks the first one; the release loop only claims and
// visits.
template <bool Record, class Scratch, class Visit>
void standard_rows(int worker, RegionState &state, Scratch &scratch, Visit &visit, int &visited)
{
  while (!state.failed.load(std::memory_order_relaxed)) {
    const long long row = state.next.fetch_add(1, std::memory_order_relaxed);
    if (row >= state.last) break;
    if constexpr (Record) {
      if (visited++ == 0) state.first_row(worker, worker == 0);
    }
    visit(worker, scratch, static_cast<int>(row));
  }
}

// One participant of a standard-thread region. The recording flag is read
// once per region.
template <class MakeScratch, class Visit>
void standard_worker(int worker, RegionState &state, const FloatControls *controls,
                     MakeScratch &make_scratch, Visit &visit) noexcept
{
  TeamMember member;
  ProbeHooks hooks(worker, state.probe);
  std::optional<WorkerFloatScope> arithmetic;
  if (controls != nullptr) arithmetic.emplace(*controls);
  const bool record = state.probe.record;
  int visited = 0;
  try {
    auto scratch = make_scratch(worker);
    if (record) standard_rows<true>(worker, state, scratch, visit, visited);
    else standard_rows<false>(worker, state, scratch, visit, visited);
  } catch (...) {
    state.fail(std::current_exception());
  }
  if (record) state.count(worker, visited);
}

// Joins every launched thread when the launching scope ends, including when a
// later launch failed: a joinable std::thread destructor would terminate.
class JoinGuard {
 public:
  explicit JoinGuard(std::vector<std::thread> &threads) : threads_(threads) {}
  ~JoinGuard()
  {
    for (std::thread &thread : threads_) {
      if (thread.joinable()) thread.join();
    }
  }
  JoinGuard(const JoinGuard &) = delete;
  JoinGuard &operator=(const JoinGuard &) = delete;
 private:
  std::vector<std::thread> &threads_;
};

} // namespace detail

// The team a region of [first, last) runs with: at most one worker per row,
// and one when the caller is already a member of a region or a forked child.
inline int region_team(int first, int last, int max_threads)
{
  if (last - first < 2 || max_threads < 2) return 1;
  if (in_region() || forked_child()) return 1;
  return std::min(max_threads, last - first);
}

// The caller alone, in row order: a team of one, a nested request or a
// forked child. Exceptions propagate unchanged.
template <class MakeScratch, class Visit>
int run_inline(const char *site, int first, int last, MakeScratch &&make_scratch, Visit &&visit)
{
  auto scratch = make_scratch(0);
  for (int row = first; row < last; ++row) visit(0, scratch, row);
  if (detail::region_probe().record) detail::record_region(site, 1, {std::max(0, last - first)});
  return 1;
}

// Standard C++ threads: T - 1 joinable threads and the caller as worker 0,
// one region-local counter handing out the rows. Compiled on every build so
// the probe can exercise it next to OpenMP. 'site' names the call site in the
// probe's participation evidence.
template <class MakeScratch, class Visit>
int for_region_standard(const char *site, int first, int last, int max_threads,
                        MakeScratch &&make_scratch, Visit &&visit)
{
  const int team = region_team(first, last, max_threads);
  if (team <= 1) return run_inline(site, first, last, make_scratch, visit);
  detail::RegionState state(first, last, team, detail::region_probe());
  const FloatControls controls = float_controls();
  {
    std::vector<std::thread> threads;
    threads.reserve(static_cast<std::size_t>(team - 1));
    detail::JoinGuard join(threads);
    try {
      for (int worker = 1; worker < team; ++worker) {
        if (state.probe.launch_failure == worker) {
          throw std::system_error(std::make_error_code(std::errc::resource_unavailable_try_again),
                                  "injected launch failure");
        }
        threads.emplace_back([&state, &controls, &make_scratch, &visit, worker]() {
          detail::standard_worker(worker, state, &controls, make_scratch, visit);
        });
      }
    } catch (const std::exception &failure) {
      state.fail(std::make_exception_ptr(std::runtime_error(
        std::string("A native worker thread could not be started (") + failure.what() +
        "). Reduce 'native_threads' in RoBMA.options().")));
    }
    if (!state.failed.load(std::memory_order_relaxed)) {
      detail::standard_worker(0, state, nullptr, make_scratch, visit);
    }
  }
  if (state.probe.record) detail::record_region(site, team, state.visited);
  if (state.failure) std::rethrow_exception(state.failure);
  return team;
}

#if defined(_OPENMP)
namespace detail {

// An OpenMP worker's rows: the region's one worksharing loop, which every
// member reaches exactly once (all take the same Record branch), with its
// scratch or, when building that failed, without (it then only steps over its
// share). Only a recording region (the development probe) counts the rows and
// marks the first one; returns the rows counted.
template <bool Record, class Scratch, class Visit>
int openmp_rows(int worker, int first, int last, Scratch *scratch, RegionState &state,
                bool hold, Visit &visit) noexcept
{
  int visited = 0;
  #pragma omp for schedule(dynamic, 1)
  for (int row = first; row < last; ++row) {
    if (scratch == nullptr || state.failed.load(std::memory_order_relaxed)) continue;
    if constexpr (Record) {
      if (visited++ == 0) state.first_row(worker, hold);
    }
    try {
      visit(worker, *scratch, row);
    } catch (...) {
      state.fail(std::current_exception());
    }
  }
  return visited;
}

} // namespace detail

// OpenMP: the same contract on an OpenMP team. Each worker builds its scratch
// once, in place (a workspace without a move constructor would otherwise be
// copied again), and every thread reaches the worksharing loop even when its
// scratch failed.
template <class MakeScratch, class Visit>
int for_region_openmp(const char *site, int first, int last, int max_threads,
                      MakeScratch &&make_scratch, Visit &&visit)
{
  const int team = region_team(first, last, max_threads);
  if (team <= 1) return run_inline(site, first, last, make_scratch, visit);
  using Scratch = std::decay_t<decltype(make_scratch(0))>;
  detail::RegionState state(first, last, team, detail::region_probe());
  const FloatControls controls = float_controls();
  std::atomic<int> actual{1};
  #pragma omp parallel num_threads(team)
  {
    TeamMember member;
    const int worker = omp_get_thread_num();
    if (worker == 0) actual.store(omp_get_num_threads(), std::memory_order_relaxed);
    detail::ProbeHooks hooks(worker, state.probe);
    std::optional<WorkerFloatScope> arithmetic;
    if (worker != 0) arithmetic.emplace(controls);
    // The recording flag is read once per region.
    const bool record = state.probe.record;
    const bool hold = worker == 0 && record && omp_get_num_threads() > 1;
    const auto rows = [&](Scratch *scratch) {
      return record ? detail::openmp_rows<true>(worker, first, last, scratch, state, hold, visit) :
        detail::openmp_rows<false>(worker, first, last, scratch, state, hold, visit);
    };
    int visited = 0;
    bool built = false;
    try {
      auto scratch = make_scratch(worker);
      built = true;
      visited = rows(&scratch);
    } catch (...) {
      state.fail(std::current_exception());
    }
    if (!built) visited = rows(nullptr);
    if (record) state.count(worker, visited);
  }
  const int ran = actual.load(std::memory_order_relaxed);
  if (state.probe.record) {
    state.visited.resize(static_cast<std::size_t>(ran));
    detail::record_region(site, ran, state.visited);
  }
  if (state.failure) std::rethrow_exception(state.failure);
  return ran;
}
#endif

// The region of the build: OpenMP where the compiler provides it, standard
// threads otherwise (and when the probe asks for them). Returns the team size
// that ran. 'site' names the call site in the probe's participation evidence.
template <class MakeScratch, class Visit>
int for_region(const char *site, int first, int last, int max_threads,
               MakeScratch &&make_scratch, Visit &&visit)
{
#if defined(_OPENMP)
  if (!detail::region_probe().standard) {
    return for_region_openmp(site, first, last, max_threads, make_scratch, visit);
  }
#endif
  return for_region_standard(site, first, last, max_threads, make_scratch, visit);
}

inline const char *backend()
{
#if defined(_OPENMP)
  return "openmp";
#else
  return "standard";
#endif
}

} // namespace robma_threads

#endif
