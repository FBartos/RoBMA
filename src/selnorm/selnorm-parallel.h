// Row-parallel execution helpers for the R-facing selection batches.
//
// These helpers parallelize independent posterior rows of the post-fit batch
// kernels. Every row keeps its deterministic serial arithmetic: rows only
// write to their own output slots and read call-common inputs, so results are
// identical to the serial evaluation regardless of the thread count and of the
// threading backend (selnorm-threads.h). The R API is never called from worker
// threads; interrupts are checked between chunks on the main thread and
// per-row validation happens before the parallel region. JAGS-side
// single-state evaluations never enter this path.
#ifndef ROBMA_SELNORM_PARALLEL_H
#define ROBMA_SELNORM_PARALLEL_H

#include <Rinternals.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <utility>
#include "../r-native-boundary.h"
#include "selnorm-threads.h"

// Process-wide row budget shared by the R-facing selection batches. The value
// is owned by the R option 'native_threads' and is applied from the main
// thread; batch code only reads it. A fresh process starts serial, matching
// the option's NA default: post-fit calls thread only after the R side
// resolves a budget for them. The R side always stores a positive budget;
// zero, which only a direct .Call() can store, means the OpenMP default count
// (within its thread limit) with OpenMP and one thread without it.
inline std::atomic<int> &robma_native_threads_value()
{
  static std::atomic<int> value{1};
  return value;
}

// Installs a new budget and returns the one it replaces, so a scoped caller
// can restore what it found rather than a fixed value.
inline int robma_set_native_threads(int threads)
{
  return robma_native_threads_value().exchange(threads < 1 ? 0 : threads,
                                               std::memory_order_relaxed);
}

// The threads a top-level call may use, resolved on the main thread: the
// stored budget, clamped with OpenMP by the runtime's own limits alone (OpenMP
// applies its environment itself; libgomp's omp_get_max_threads() ignores
// OMP_THREAD_LIMIT, so its thread limit is a second clamp), and without OpenMP
// by the administrator ceilings of the environment (selnorm-threads.h). A
// nested request or a forked child gets one thread. No core count is
// detected: without a budget above one nothing threads.
inline int robma_thread_budget()
{
  if (robma_threads::in_region() || robma_threads::forked_child()) return 1;
  int budget = robma_native_threads_value().load(std::memory_order_relaxed);
#if defined(_OPENMP)
  const int available = std::max(1, std::min(omp_get_max_threads(), omp_get_thread_limit()));
  if (budget <= 0) budget = available;
  return std::max(1, std::min(budget, available));
#else
  if (budget <= 1) return 1;
  return std::max(1, std::min(budget, robma_threads::environment_thread_ceiling()));
#endif
}

// Thread count for a batch of 'rows' independent rows. Small batches stay
// serial: the per-row work does not amortize the parallel-region overhead.
inline int robma_batch_threads(int rows, int minimum_rows = 16)
{
  if (rows < minimum_rows) return 1;
  const int budget = robma_thread_budget();
  if (budget <= 1) return 1;
  return std::max(1, std::min(budget, rows));
}

// How a batch of independent rows is distributed. 'chunk_rows' is the number of
// rows one parallel region covers; the remaining rows follow in further
// regions, between which the main thread checks for an interrupt.
struct RobmaRowSchedule {
  int threads;
  int chunk_rows;
};

// Row count alone does not say whether threads pay for themselves: a batch of
// many rows that each evaluate the kernel a handful of times spends more on
// opening parallel regions than it saves. Callers therefore state the work one
// row carries in kernel evaluations - observations, times grid points, times
// selection bins where the kernel walks them - and these two constants turn
// that into a thread count and a region size.
//
// ROBMA_WORK_PER_THREAD is the work a thread must be handed before it is worth
// waking; ROBMA_WORK_PER_THREAD_REGION is how much work each thread gets inside
// one parallel region, which bounds both the region-spawn overhead per unit of
// work and how long the main thread waits before its next interrupt check.
// Both are calibrated over the shapes the post-fit batches use; see
// tests/testthat/test-00-selection-kernel-threads.R for the invariance the
// choice must preserve.
#define ROBMA_WORK_PER_THREAD 2.0e4
#define ROBMA_WORK_PER_THREAD_REGION 1.0e6

inline int robma_serial_chunk_rows(int rows, double work_per_row)
{
  if (rows <= 0 || !(work_per_row > 0.0)) return rows;
  const double chunk = std::floor(ROBMA_WORK_PER_THREAD_REGION / work_per_row);
  return chunk >= static_cast<double>(rows) ? rows :
    std::max(1, static_cast<int>(chunk));
}

inline RobmaRowSchedule robma_row_schedule(int rows, double work_per_row)
{
  RobmaRowSchedule schedule;
  schedule.threads = 1;
  schedule.chunk_rows = robma_serial_chunk_rows(rows, work_per_row);
  if (rows < 2 || !(work_per_row > 0.0)) return schedule;
  const int budget = std::min(robma_thread_budget(), rows);
  if (budget <= 1) return schedule;
  const double total = static_cast<double>(rows) * work_per_row;
  const double affordable = std::floor(total / ROBMA_WORK_PER_THREAD);
  if (!(affordable >= 2.0)) return schedule;
  schedule.threads = affordable >= static_cast<double>(budget) ?
    budget : static_cast<int>(affordable);
  const double region = ROBMA_WORK_PER_THREAD_REGION *
    static_cast<double>(schedule.threads) / work_per_row;
  const double capped = std::min(static_cast<double>(rows), std::ceil(region));
  schedule.chunk_rows = std::max(schedule.threads,
    capped >= 1.0 ? static_cast<int>(capped) : 1);
  return schedule;
}

// The same gate for a batch whose parallel region the caller opens itself.
inline int robma_work_threads(int rows, double work_per_row)
{
  return robma_row_schedule(rows, work_per_row).threads;
}

namespace robma_parallel {

// Main-thread bypasses and large individual rows account for their actual
// work without a protected R call per element. Each row owns its counter;
// parallel row bodies disable it and never enter the R API.
class SerialWork {
 public:
  explicit SerialWork(bool enabled = true) : enabled_(enabled) {}
  void add(double work = 1.0) {
    if (!enabled_) return;
    remaining_ -= std::max(1.0, work);
    if (remaining_ <= 0.0) {
      robma_native::check_interrupt();
      remaining_ = ROBMA_WORK_PER_THREAD_REGION;
    }
  }
 private:
  bool enabled_;
  double remaining_ = ROBMA_WORK_PER_THREAD_REGION;
};

struct NoScratch {};

// Rows requested from inside a region run inline on that worker, without
// preparing R inputs or checking interrupts.
template <typename Body>
bool nested_rows(int rows, Body &body)
{
  if (!robma_threads::in_region()) return false;
  for (int s = 0; s < rows; ++s) body(s);
  return true;
}

// Applies 'body(s)' to every row in [0, rows). With more than one thread the
// rows are split into chunks, each processed by one region
// (selnorm-threads.h); 'body' must not call the R API and must not fail
// (validate inputs beforehand). A C++ exception escaping 'body' in any worker
// is re-raised on the main thread once its region has joined, mirroring the
// serial behaviour. 'chunk_rows' of zero keeps the row-count-only default
// chunking.
template <typename Body>
void for_rows(int rows, int threads, int chunk_rows, Body &&body)
{
  if (rows <= 0 || nested_rows(rows, body)) return;
  if (threads <= 1) {
    for (int s = 0; s < rows; ++s) {
      body(s);
      robma_native::check_interrupt();
    }
    return;
  }
  robma_native::prepare_workers();
  // Chunks keep interrupt responsiveness and bound region-spawn overhead.
  // Without a work-aware chunk size each chunk carries at least eight rows
  // per worker of useful work.
  const long long default_step = static_cast<long long>(rows) / (8LL * threads);
  const int step = chunk_rows > 0 ? chunk_rows :
    static_cast<int>(std::max<long long>(8, default_step));
  for (int start = 0; start < rows;) {
    robma_native::check_interrupt();
    const int end = start + std::min(step, rows - start);
    robma_threads::for_region("for_rows", start, end, threads,
      [](int) { return NoScratch(); },
      [&body](int, NoScratch &, int s) { body(s); });
    start = end;
  }
}

template <typename Body>
void for_rows(int rows, int threads, Body &&body)
{
  for_rows(rows, threads, 0, std::forward<Body>(body));
}

// Runs 'body(s)' over the rows with the thread count and region size the
// schedule chose. Serial chunks use the same work budget whatever the
// threading backend and preserve the original row access order.
template <typename Body>
void for_rows(int rows, const RobmaRowSchedule &schedule, Body &&body)
{
  if (rows <= 0 || nested_rows(rows, body)) return;
  if (schedule.threads <= 1) {
    const int step = std::max(1, schedule.chunk_rows);
    for (int start = 0; start < rows;) {
      robma_native::check_interrupt();
      const int end = start + std::min(step, rows - start);
      for (int s = start; s < end; ++s) body(s);
      start = end;
    }
    return;
  }
  for_rows(rows, schedule.threads, schedule.chunk_rows, std::forward<Body>(body));
}

}

#endif
