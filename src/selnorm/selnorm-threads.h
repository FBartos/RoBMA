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

inline void set_float_controls(const FloatControls &controls)
{
#if defined(ROBMA_THREADS_X86)
  __asm__ __volatile__("fldcw %0" : : "m"(controls.x87) : "memory");
  // The control bits only; the sticky exception flags stay this thread's.
  _mm_setcsr((controls.mxcsr & ~0x3fu) | (_mm_getcsr() & 0x3fu));
#else
  std::fesetenv(&controls.environment);
#endif
}

// Installs the caller's controls for a worker's stay in a region and puts the
// worker's own controls back when it leaves (OpenMP reuses its threads).
class FloatControlScope {
 public:
  explicit FloatControlScope(const FloatControls &controls) : own_(float_controls())
  {
    set_float_controls(controls);
  }
  ~FloatControlScope() { set_float_controls(own_); }
  FloatControlScope(const FloatControlScope &) = delete;
  FloatControlScope &operator=(const FloatControlScope &) = delete;
 private:
  FloatControls own_;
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

// ---------------------------------------------------------------------------
// Administrator ceilings, read from the environment on the main thread when a
// top-level call resolves its budget. An active _R_CHECK_LIMIT_CORES_ (set,
// non-empty and not "false" in any case, so "warn" counts; R CMD check
// --as-cran sets it) allows two threads, as CRAN's policy asks; a positive
// OMP_THREAD_LIMIT caps the team on both backends. Unset ceilings grant
// nothing: they never raise a budget.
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

// ---------------------------------------------------------------------------
// Test hooks of the development probe; zero disables them.
namespace detail {
// The standard launcher reports a failure to start this worker id.
inline std::atomic<int> injected_launch_failure{0};
}

namespace detail {

struct RegionState {
  RegionState(int first, int last) : next(first), last(last) {}
  std::atomic<long long> next;
  const long long last;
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
};

// One participant of a standard-thread region: claim rows until none remain
// or a worker has failed.
template <class MakeScratch, class Visit>
void standard_worker(int worker, RegionState &state, const FloatControls *controls,
                     MakeScratch &make_scratch, Visit &visit) noexcept
{
  TeamMember member;
  std::optional<FloatControlScope> arithmetic;
  if (controls != nullptr) arithmetic.emplace(*controls);
  try {
    auto scratch = make_scratch(worker);
    while (!state.failed.load(std::memory_order_relaxed)) {
      const long long row = state.next.fetch_add(1, std::memory_order_relaxed);
      if (row >= state.last) break;
      visit(worker, scratch, static_cast<int>(row));
    }
  } catch (...) {
    state.fail(std::current_exception());
  }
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
int run_inline(int first, int last, MakeScratch &&make_scratch, Visit &&visit)
{
  auto scratch = make_scratch(0);
  for (int row = first; row < last; ++row) visit(0, scratch, row);
  return 1;
}

// Standard C++ threads: T - 1 joinable threads and the caller as worker 0,
// one region-local counter handing out the rows. Compiled on every build so
// the probe can exercise it next to OpenMP.
template <class MakeScratch, class Visit>
int for_region_standard(int first, int last, int max_threads,
                        MakeScratch &&make_scratch, Visit &&visit)
{
  const int team = region_team(first, last, max_threads);
  if (team <= 1) return run_inline(first, last, make_scratch, visit);
  detail::RegionState state(first, last);
  const FloatControls controls = float_controls();
  {
    std::vector<std::thread> threads;
    threads.reserve(static_cast<std::size_t>(team - 1));
    detail::JoinGuard join(threads);
    try {
      for (int worker = 1; worker < team; ++worker) {
        if (detail::injected_launch_failure.load(std::memory_order_relaxed) == worker) {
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
  if (state.failure) std::rethrow_exception(state.failure);
  return team;
}

#if defined(_OPENMP)
// OpenMP: the same contract on an OpenMP team. Every thread reaches the
// worksharing loop even when its scratch failed.
template <class MakeScratch, class Visit>
int for_region_openmp(int first, int last, int max_threads,
                      MakeScratch &&make_scratch, Visit &&visit)
{
  const int team = region_team(first, last, max_threads);
  if (team <= 1) return run_inline(first, last, make_scratch, visit);
  using Scratch = std::decay_t<decltype(make_scratch(0))>;
  detail::RegionState state(first, last);
  const FloatControls controls = float_controls();
  std::atomic<int> actual{1};
  #pragma omp parallel num_threads(team)
  {
    TeamMember member;
    const int worker = omp_get_thread_num();
    if (worker == 0) actual.store(omp_get_num_threads(), std::memory_order_relaxed);
    std::optional<FloatControlScope> arithmetic;
    if (worker != 0) arithmetic.emplace(controls);
    std::optional<Scratch> scratch;
    try {
      scratch.emplace(make_scratch(worker));
    } catch (...) {
      state.fail(std::current_exception());
    }
    #pragma omp for schedule(dynamic, 1)
    for (int row = first; row < last; ++row) {
      if (state.failed.load(std::memory_order_relaxed)) continue;
      try {
        visit(worker, *scratch, row);
      } catch (...) {
        state.fail(std::current_exception());
      }
    }
  }
  if (state.failure) std::rethrow_exception(state.failure);
  return actual.load(std::memory_order_relaxed);
}
#endif

// The region of the build: OpenMP where the compiler provides it, standard
// threads otherwise. Returns the team size that ran.
template <class MakeScratch, class Visit>
int for_region(int first, int last, int max_threads,
               MakeScratch &&make_scratch, Visit &&visit)
{
#if defined(_OPENMP)
  return for_region_openmp(first, last, max_threads, make_scratch, visit);
#else
  return for_region_standard(first, last, max_threads, make_scratch, visit);
#endif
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
