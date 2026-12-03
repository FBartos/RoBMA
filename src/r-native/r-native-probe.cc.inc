// Registered development probes exercise the same boundary as real kernels.
// Their counters belong only to probe-owned workspaces, not model evaluation.
namespace {
std::atomic<int> native_probe_alive{0};
std::atomic<int> native_probe_destroyed{0};

struct NativeProbeWorkspace {
  std::vector<double> values;
  NativeProbeWorkspace() : values(2048, 1.0) { ++native_probe_alive; }
  NativeProbeWorkspace(const NativeProbeWorkspace &other) : values(other.values) { ++native_probe_alive; }
  ~NativeProbeWorkspace() { --native_probe_alive; ++native_probe_destroyed; }
};
}

extern "C" SEXP RoBMA_native_unwind_probe(SEXP action, SEXP callback, SEXP threads)
{
  // Observe prior state before this entry installs its own context. These
  // nonallocating comparisons never dereference a possibly stale pointer.
  const bool prior_context = robma_native::active_context != nullptr;
  const bool prior_rng_owner = robma_native::rng_owner != nullptr;
  const bool prior_context_is_owner = prior_context &&
    robma_native::active_context == robma_native::rng_owner;
  ROBMA_NATIVE_BEGIN(action, callback, threads)
  if (TYPEOF(action) != STRSXP || XLENGTH(action) != 1 ||
      TYPEOF(threads) != INTSXP || XLENGTH(threads) != 1 ||
      INTEGER(threads)[0] < 1 || INTEGER(threads)[0] > 2) {
    Rf_error("Invalid native unwind probe arguments.");
  }
  const char *mode = CHAR(STRING_ELT(action, 0));
  if (std::strcmp(mode, "state") == 0) {
    SEXP state = PROTECT(Rf_allocVector(LGLSXP, 3));
    LOGICAL(state)[0] = prior_context;
    LOGICAL(state)[1] = prior_rng_owner;
    LOGICAL(state)[2] = prior_context_is_owner;
    UNPROTECT(1);
    return state;
  }
  if (std::strcmp(mode, "counts") == 0) {
    SEXP counts = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(counts)[0] = native_probe_alive.load();
    INTEGER(counts)[1] = native_probe_destroyed.load();
    UNPROTECT(1);
    return counts;
  }
  if (std::strcmp(mode, "openmp") == 0) {
#if defined(_OPENMP)
    return Rf_ScalarLogical(TRUE);
#else
    return Rf_ScalarLogical(FALSE);
#endif
  }
  if (std::strcmp(mode, "fused_multiply_add") == 0) {
    // Whether this build contracts a * b + c into one rounding: the exact
    // product is 1 - 2^-60, which rounds to 1 on its own.
    volatile double left = 1.0 + 0x1p-30, right = 1.0 - 0x1p-30, minus_one = -1.0;
    const double sum = left * right + minus_one;
    return Rf_ScalarLogical(sum != 0.0);
  }
  NativeProbeWorkspace outer;
  {
    NativeProbeWorkspace inner;
    if (std::strcmp(mode, "rank_one_rounding") == 0) {
      return Rf_ScalarInteger(cpp_selnorm_rank_one_rounding_probe());
    }
    if (std::strcmp(mode, "rank_one_poll") == 0) {
      const int rows = 64;
      std::vector<double> values(rows, 0.0), means(rows), sd(rows), se(rows), loading(rows);
      std::vector<int> bins(rows, 1);
      for (int row = 0; row < rows; ++row) {
        const int j = row + 1;
        const double x = (j - (rows + 1) / 2.0) / rows;
        means[row] = 2 * x + .15 * std::sin(j);
        sd[row] = .03 + .02 * (j % 4);
        se[row] = .5 + .25 * (j % 5);
        loading[row] = (j % 3 == 1 ? -1.0 : 1.0) * (.5 + .1 * (j % 7));
      }
      const double omega[] = {.4, 1.0, .4};
      const double lower[] = {1.0, -1.0, -std::numeric_limits<double>::infinity()};
      const double upper[] = {std::numeric_limits<double>::infinity(), 1.0, -1.0};
      double mcse, change;
      const auto failure = +[]() { throw std::runtime_error("native rank-one poll"); };
      // No QMC data are read on rank-one PRODUCT fallback. The unchanged
      // scalar-work poll threshold must throw through the real entry boundary.
      cpp_selnorm_factor_step_lpdf(values.data(), means.data(), sd.data(), loading.data(),
        rows, 1, se.data(), omega, 3, lower, upper, bins.data(), 1, true, SELKERNEL_STEP,
        nullptr, nullptr, nullptr, 0, nullptr, 4, 8192, 8, 1e-12,
        &mcse, &change, nullptr, SELVECTOR_PRODUCT, nullptr, nullptr, nullptr, failure);
      Rf_error("The rank-one work poll was not reached.");
    }
    if (std::strncmp(mode, "projection_", 11) == 0) {
      std::vector<double> grid(64), means(1024, 0.0), logs(1024, -std::log(1024.0));
      std::vector<long double> density(64);
      for (int i = 0; i < 64; ++i) grid[i] = (i - 32) / 8.0;
      const bool disabled = std::strcmp(mode, "projection_disabled") == 0;
      const bool checked = std::strcmp(mode, "projection_checked") == 0;
      const bool constructor = std::strcmp(mode, "projection_constructor") == 0;
      const bool zero = std::strcmp(mode, "projection_zero") == 0;
      if (zero) std::fill(logs.begin(), logs.end(), -std::numeric_limits<double>::infinity());
      const auto quiet = +[]() {};
      const auto failure = +[]() { throw std::runtime_error("native projection poll"); };
      // No hook argument at all on the default-disabled path. The other
      // modes exercise actual construction, recurrence and zero components.
      std::unique_ptr<SelNormNormalProjectionWorkspace> projection;
      if (disabled) projection.reset(new SelNormNormalProjectionWorkspace(grid.data(), 64));
      else projection.reset(new SelNormNormalProjectionWorkspace(grid.data(), 64,
        checked ? quiet : failure, constructor || checked ? 1 : 512));
      if (!projection->density(means.data(), 1024, 1.0, 1.0, logs.data(), density.data())) {
        Rf_error("Native projection probe could not evaluate its regular grid.");
      }
      SEXP out = PROTECT(Rf_allocVector(REALSXP, 64));
      for (int i = 0; i < 64; ++i) REAL(out)[i] = static_cast<double>(density[i]);
      UNPROTECT(1);
      return out;
    }
    const bool nil_length = std::strcmp(mode, "nil_length") == 0;
    const bool nil_xlength = std::strcmp(mode, "nil_xlength") == 0;
    int nil_size = -1;
    if (nil_length || nil_xlength) {
      GetRNGstate();
      unif_rand();
      nil_size = nil_length ? Rf_length(R_NilValue) :
        static_cast<int>(XLENGTH(R_NilValue));
    }
    if (std::strcmp(mode, "cpp") == 0) throw std::runtime_error("native probe C++ failure");
    if (std::strcmp(mode, "bad_alloc") == 0) throw std::bad_alloc();
    if (std::strcmp(mode, "allocation") == 0) return Rf_allocVector(REALSXP, -1);
    if (std::strcmp(mode, "malformed_data") == 0) return Rf_ScalarReal(REAL(callback)[0]);
    if (std::strcmp(mode, "protect_stack") == 0) {
      for (int i = 0; i < 1000000; ++i) PROTECT(R_NilValue);
      UNPROTECT(1000000);
      Rf_error("Native probe did not reach the protection-stack limit.");
    }
    if (std::strcmp(mode, "warning") == 0) {
      robma_native::call(Rf_warning, "native probe warning");
    }
    if (std::strcmp(mode, "r_error") == 0) Rf_error("native probe validation failure");
    if (std::strcmp(mode, "altrep") == 0) {
      if (TYPEOF(callback) != REALSXP || XLENGTH(callback) != 16) Rf_error("Expected 16 numeric values.");
      SEXP out = PROTECT(Rf_allocVector(REALSXP, 16));
      robma_parallel::for_rows(16, INTEGER(threads)[0], 4, [&](int row) {
        REAL(out)[row] = REAL(callback)[row] + 1.0;
      });
      UNPROTECT(1);
      return out;
    }
    if (std::strcmp(mode, "rng_success") == 0) {
      GetRNGstate();
      unif_rand();
    }
    if (std::strcmp(mode, "callback") == 0 || std::strcmp(mode, "rng_callback") == 0 ||
        std::strcmp(mode, "time_limit") == 0 ||
        ((nil_length || nil_xlength) && callback != R_NilValue)) {
      if (std::strcmp(mode, "rng_callback") == 0) {
        GetRNGstate();
        unif_rand();
      }
      robma_native::Context *const parent = robma_native::active_context;
      robma_native::Context *const owner = robma_native::rng_owner;
      SEXP invocation = PROTECT(robma_native::call(Rf_lang1, callback));
      robma_native::call(Rf_eval, invocation, R_GlobalEnv);
      UNPROTECT(1);
      if (robma_native::active_context != parent || robma_native::rng_owner != owner) {
        Rf_error("Native probe callback did not restore its parent context and RNG owner.");
      }
      if (std::strcmp(mode, "time_limit") == 0) {
        // The R callback installs a short time limit. This bounded fallback
        // fails the test instead of hanging if interrupts stop being checked.
        const auto start = std::chrono::steady_clock::now();
        while (std::chrono::steady_clock::now() - start < std::chrono::seconds(2)) {
          R_CheckUserInterrupt();
        }
        Rf_error("Native interrupt probe did not observe its time limit.");
      }
    }
    if (nil_length || nil_xlength) return Rf_ScalarInteger(nil_size);
    if (std::strcmp(mode, "worker") == 0 || std::strcmp(mode, "worker_api") == 0) {
      const bool api = std::strcmp(mode, "worker_api") == 0;
      robma_parallel::for_rows(16, INTEGER(threads)[0], 4, [&](int row) {
        NativeProbeWorkspace worker;
        if (row == 2) {
          if (api) robma_native::call(&(Rf_allocVector), REALSXP, 1);
          else throw std::runtime_error("native probe worker failure");
        }
      });
    }
  }
  return Rf_ScalarInteger(42);
  ROBMA_NATIVE_END
}

// ---------------------------------------------------------------------------
// Thread-region probe (development and CI only): the backend, the budget a
// top-level call resolves, the team a region ran with and the workers that did
// its rows, the workers' floating-point controls and stack, and the failure
// paths of both launchers. A requested thread count of zero takes the budget.
#if defined(_WIN32)
extern "C" __declspec(dllimport) void __stdcall GetCurrentThreadStackLimits(
  unsigned long long *low, unsigned long long *high);
#endif

namespace {

// The arithmetic controls as numbers: the x87 control word and the MXCSR
// control bits on x86, FPCR on AArch64, the rounding mode elsewhere.
std::vector<double> native_probe_float_words()
{
#if defined(__x86_64__) || defined(__i386__)
  const robma_threads::FloatControls controls = robma_threads::float_controls();
  return {static_cast<double>(controls.x87), static_cast<double>(controls.mxcsr & ~0x3fu)};
#elif defined(__aarch64__)
  std::uint64_t fpcr = 0;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
  return {static_cast<double>(fpcr)};
#else
  return {static_cast<double>(std::fegetround())};
#endif
}

// Their effect on this thread: whether long double keeps 1 + 2^-60 (x87
// extended precision) and whether a subnormal survives (no FTZ/DAZ).
std::vector<double> native_probe_float_effects()
{
  volatile long double one = 1.0L, tiny = 0x1p-60L;
  volatile double subnormal = 0x1p-1074, two = 2.0;
  return {(one + tiny) != one ? 1.0 : 0.0, subnormal * two != 0.0 ? 1.0 : 0.0};
}

#if defined(__x86_64__) || defined(__i386__)
unsigned short native_probe_x87_control()
{
  unsigned short word;
  __asm__ __volatile__("fnstcw %0" : "=m"(word) : : "memory");
  return word;
}

unsigned short native_probe_x87_status()
{
  unsigned short word;
  __asm__ __volatile__("fnstsw %0" : "=m"(word) : : "memory");
  return word;
}

void native_probe_x87_load_control(unsigned short word)
{
  __asm__ __volatile__("fldcw %0" : : "m"(word) : "memory");
}
#endif

// Controls no thread starts with: 53-bit x87 precision with flush-to-zero and
// denormals-are-zero on x86, flush-to-zero on AArch64, rounding toward zero
// elsewhere. Only the precision changes on the x87 side, so no exception is
// unmasked.
void native_probe_perturb_float_controls()
{
#if defined(__x86_64__) || defined(__i386__)
  native_probe_x87_load_control(
    static_cast<unsigned short>((native_probe_x87_control() & ~0x300u) | 0x200u));
  _mm_setcsr(_mm_getcsr() | 0x8040u);
#elif defined(__aarch64__)
  std::uint64_t fpcr = 0;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
  fpcr |= static_cast<std::uint64_t>(1) << 24;
  __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr));
#else
  std::fesetround(FE_TOWARDZERO);
#endif
}

// The stack size of the calling thread where the platform reports it, -1
// otherwise.
double native_probe_stack_size()
{
#if defined(__APPLE__)
  return static_cast<double>(pthread_get_stacksize_np(pthread_self()));
#elif defined(__linux__)
  pthread_attr_t attributes;
  if (pthread_getattr_np(pthread_self(), &attributes) != 0) return -1.0;
  std::size_t size = 0;
  const int status = pthread_attr_getstacksize(&attributes, &size);
  pthread_attr_destroy(&attributes);
  return status == 0 ? static_cast<double>(size) : -1.0;
#elif defined(_WIN32)
  unsigned long long low = 0, high = 0;
  GetCurrentThreadStackLimits(&low, &high);
  return static_cast<double>(high - low);
#else
  return -1.0;
#endif
}

// One row as a worker saw it.
struct NativeProbeRow {
  int worker = -1;
  std::vector<double> words, effects;
  double stack = -1.0;
  int inner_team = 0, inner_budget = 0, in_worker = 0, inner_foreign = 0;
};

enum class NativeProbeRegionMode { region, standard, scratch_failure, row_failure, launch_failure, nested };

// Installs the launchers' probe settings for one probe call and clears them
// when it returns or fails.
class NativeProbeSettingsScope {
 public:
  explicit NativeProbeSettingsScope(const robma_threads::detail::ProbeSettings &settings)
  {
    robma_threads::detail::probe_settings = settings;
    robma_threads::detail::probe_active.store(true, std::memory_order_release);
  }
  ~NativeProbeSettingsScope()
  {
    robma_threads::detail::probe_active.store(false, std::memory_order_release);
    robma_threads::detail::probe_settings = robma_threads::detail::ProbeSettings();
  }
  NativeProbeSettingsScope(const NativeProbeSettingsScope &) = delete;
  NativeProbeSettingsScope &operator=(const NativeProbeSettingsScope &) = delete;
};

// The order of events in the last failing region, on one clock: when each
// worker other than the caller joined and left, and when the caller saw the
// failure. A worker leaves only after a delay, so a launcher that reported
// the failure before joining all its workers would report first.
std::atomic<int> native_probe_clock{0}, native_probe_reported{0};
std::atomic<int> native_probe_joined[64], native_probe_left[64];

void native_probe_trace_reset()
{
  native_probe_clock.store(0);
  native_probe_reported.store(0);
  for (int worker = 0; worker < 64; ++worker) {
    native_probe_joined[worker].store(0);
    native_probe_left[worker].store(0);
  }
}

void native_probe_trace_enter(int worker)
{
  if (worker >= 0 && worker < 64) native_probe_joined[worker].store(++native_probe_clock);
}

void native_probe_trace_leave(int worker)
{
  std::this_thread::sleep_for(std::chrono::milliseconds(200));
  if (worker >= 0 && worker < 64) native_probe_left[worker].store(++native_probe_clock);
}

// Waits (at most five seconds) until 'others' workers besides the caller
// have joined, so a failure is raised while all of them are running.
void native_probe_wait_joined(int others)
{
  const auto start = std::chrono::steady_clock::now();
  const auto joined = [others]() {
    int count = 0;
    for (int worker = 1; worker < 64; ++worker) count += native_probe_joined[worker].load() > 0;
    return count >= others;
  };
  while (!joined() && std::chrono::steady_clock::now() - start < std::chrono::seconds(5)) {
    std::this_thread::yield();
  }
}

SEXP native_probe_failure_trace()
{
  SEXP joined = PROTECT(Rf_allocVector(INTSXP, 64));
  SEXP left = PROTECT(Rf_allocVector(INTSXP, 64));
  for (int worker = 0; worker < 64; ++worker) {
    INTEGER(joined)[worker] = native_probe_joined[worker].load();
    INTEGER(left)[worker] = native_probe_left[worker].load();
  }
  const char *labels[] = {"joined", "left", "reported"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
  for (int i = 0; i < 3; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  SET_VECTOR_ELT(out, 0, joined);
  SET_VECTOR_ELT(out, 1, left);
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(native_probe_reported.load()));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(4);
  return out;
}

// Runs one region over 'rows' rows. With a team of two or more the first row
// waits (at most five seconds) until another worker has done a row, so a
// worker other than the caller always takes part. The failure modes trace
// their workers (native_probe_failure_trace) and fail only once every other
// worker of the team that starts has joined.
SEXP native_probe_region(NativeProbeRegionMode mode, int rows, int requested)
{
  const int expected = robma_threads::region_team(0, rows, requested);
  const bool failing = mode == NativeProbeRegionMode::scratch_failure ||
    mode == NativeProbeRegionMode::row_failure || mode == NativeProbeRegionMode::launch_failure;
  const bool wait = expected > 1 && mode != NativeProbeRegionMode::scratch_failure &&
    mode != NativeProbeRegionMode::launch_failure;
  std::vector<NativeProbeRow> record(static_cast<std::size_t>(rows));
  std::atomic<unsigned> participants{0};
  std::atomic<int> completed{0};
  std::atomic<bool> timed_out{false};
  const auto make_scratch = [mode, expected](int worker) {
    if (mode == NativeProbeRegionMode::scratch_failure && worker == 1) {
      native_probe_wait_joined(expected - 1);
      throw std::runtime_error("native probe scratch failure");
    }
    return NativeProbeWorkspace();
  };
  const auto visit = [&](int worker, NativeProbeWorkspace &, int row) {
    NativeProbeRow &entry = record[static_cast<std::size_t>(row)];
    entry.worker = worker;
    if (worker < 32) participants.fetch_or(1u << worker);
    entry.words = native_probe_float_words();
    entry.effects = native_probe_float_effects();
    entry.stack = native_probe_stack_size();
    if (row == 0 && wait) {
      const auto start = std::chrono::steady_clock::now();
      const unsigned own = worker < 32 ? 1u << worker : 0u;
      while ((participants.load() & ~own) == 0) {
        if (std::chrono::steady_clock::now() - start > std::chrono::seconds(5)) {
          timed_out.store(true);
          break;
        }
        std::this_thread::yield();
      }
    }
    if (mode == NativeProbeRegionMode::row_failure && worker != 0) {
      native_probe_wait_joined(expected - 1);
      throw std::runtime_error("native probe row failure");
    }
    if (mode == NativeProbeRegionMode::nested) {
      // A member's request runs inline: one thread, its own worker id 0.
      entry.inner_team = robma_threads::for_region("probe_nested", 0, 4, 4, [](int) { return 0; },
        [&entry](int inner, int &, int) { if (inner != 0) entry.inner_foreign = 1; });
      entry.inner_budget = robma_thread_budget();
      entry.in_worker = robma_native::in_worker() ? 1 : 0;
    }
    ++completed;
  };
  int team = 0;
  {
    robma_threads::detail::ProbeSettings settings;
    // The last worker fails to start after the others are running.
    if (mode == NativeProbeRegionMode::launch_failure) settings.launch_failure = std::max(1, expected - 1);
    if (failing) {
      native_probe_trace_reset();
      settings.enter = native_probe_trace_enter;
      settings.leave = native_probe_trace_leave;
    }
    NativeProbeSettingsScope probe(settings);
    try {
      team = mode == NativeProbeRegionMode::standard || mode == NativeProbeRegionMode::launch_failure ?
        robma_threads::for_region_standard("probe", 0, rows, requested, make_scratch, visit) :
        robma_threads::for_region("probe", 0, rows, requested, make_scratch, visit);
    } catch (...) {
      native_probe_reported.store(++native_probe_clock);
      throw;
    }
  }
  const int words = rows > 0 ? static_cast<int>(record[0].words.size()) : 0;
  SEXP worker = PROTECT(Rf_allocVector(INTSXP, rows));
  SEXP controls = PROTECT(Rf_allocMatrix(REALSXP, rows, words + 2));
  SEXP stack = PROTECT(Rf_allocVector(REALSXP, rows));
  SEXP inner = PROTECT(Rf_allocMatrix(INTSXP, rows, 4));
  for (int row = 0; row < rows; ++row) {
    const NativeProbeRow &entry = record[static_cast<std::size_t>(row)];
    INTEGER(worker)[row] = entry.worker;
    for (int column = 0; column < words + 2; ++column) {
      const std::vector<double> &source = column < words ? entry.words : entry.effects;
      const std::size_t index = static_cast<std::size_t>(column < words ? column : column - words);
      REAL(controls)[row + rows * column] = index < source.size() ? source[index] : NA_REAL;
    }
    REAL(stack)[row] = entry.stack >= 0 ? entry.stack : NA_REAL;
    INTEGER(inner)[row] = entry.inner_team;
    INTEGER(inner)[row + rows] = entry.inner_budget;
    INTEGER(inner)[row + 2 * rows] = entry.in_worker;
    INTEGER(inner)[row + 3 * rows] = entry.inner_foreign;
  }
  const char *labels[] = {"backend", "requested", "expected", "team", "worker", "completed",
    "timed_out", "controls", "stack", "nested"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 10));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 10));
  for (int i = 0; i < 10; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  SET_VECTOR_ELT(out, 0, Rf_mkString(mode == NativeProbeRegionMode::standard ? "standard" :
    robma_threads::backend()));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(requested));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(expected));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(team));
  SET_VECTOR_ELT(out, 4, worker);
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(completed.load()));
  SET_VECTOR_ELT(out, 6, Rf_ScalarLogical(timed_out.load() ? TRUE : FALSE));
  SET_VECTOR_ELT(out, 7, controls);
  SET_VECTOR_ELT(out, 8, stack);
  SET_VECTOR_ELT(out, 9, inner);
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(6);
  return out;
}

SEXP native_probe_numbers(const std::vector<double> &values)
{
  SEXP out = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(values.size())));
  std::copy(values.begin(), values.end(), REAL(out));
  UNPROTECT(1);
  return out;
}

// The controls and their effects on the caller, on a thread started directly,
// on an OpenMP worker started directly (NULL without OpenMP or without a
// second OpenMP thread) and in the rows of a region of each launcher.
SEXP native_probe_float_state(int threads)
{
  std::vector<double> raw_thread, raw_thread_effects, raw_openmp, raw_openmp_effects;
  std::thread([&]() {
    raw_thread = native_probe_float_words();
    raw_thread_effects = native_probe_float_effects();
  }).join();
#if defined(_OPENMP)
  #pragma omp parallel num_threads(2)
  {
    if (omp_get_thread_num() == 1) {
      raw_openmp = native_probe_float_words();
      raw_openmp_effects = native_probe_float_effects();
    }
  }
#endif
  const char *labels[] = {"main", "main_effects", "thread", "thread_effects", "openmp",
    "openmp_effects", "region", "region_standard"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 8));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 8));
  for (int i = 0; i < 8; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  SET_VECTOR_ELT(out, 0, native_probe_numbers(native_probe_float_words()));
  SET_VECTOR_ELT(out, 1, native_probe_numbers(native_probe_float_effects()));
  SET_VECTOR_ELT(out, 2, native_probe_numbers(raw_thread));
  SET_VECTOR_ELT(out, 3, native_probe_numbers(raw_thread_effects));
  if (!raw_openmp.empty()) {
    SET_VECTOR_ELT(out, 4, native_probe_numbers(raw_openmp));
    SET_VECTOR_ELT(out, 5, native_probe_numbers(raw_openmp_effects));
  }
  SET_VECTOR_ELT(out, 6, native_probe_region(NativeProbeRegionMode::region, 8, threads));
  SET_VECTOR_ELT(out, 7, native_probe_region(NativeProbeRegionMode::standard, 8, threads));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

#if defined(__x86_64__) || defined(__i386__)
// x87 exception state across a region (x86 only). In the 'entry' case every
// worker other than the caller joins holding a masked invalid-operation flag
// while the caller's control word unmasks that exception; in the 'restore'
// case each such worker's own control word unmasks it while its rows raise
// the flag under the caller's masks. A worker that carried the flag over a
// control word unmasking it would trap at its next x87 instruction: in its
// scratch, its rows or the leave hook, which all wait on one (fwait). In the
// 'pending' cases the caller unmasks the exception and each such worker
// raises it in its first row, where it stays pending because no waiting x87
// instruction follows, and then returns ('pending') or throws
// ('pending_throw'): loading the worker's own environment as it leaves must
// not deliver it.
enum class NativeProbeX87Case { entry, restore, pending, pending_throw };

std::atomic<int> native_probe_x87_case{0};
// Per worker: its control word before the hook changed it, and its own
// control and status words as it joined (after the hook) and as it left
// (after the region gave it its environment back).
std::atomic<int> native_probe_x87_original[64], native_probe_x87_own[64][2],
  native_probe_x87_left[64][2];

void native_probe_x87_invalid()
{
  __asm__ __volatile__("fldz\n\tfldz\n\tfdivp\n\tfstp %%st(0)" : : : "memory", "st");
}

// The same operation under a control word that unmasks it, left pending: the
// quotient stays on the x87 stack because popping it would wait and deliver
// the exception. Loading the thread's saved environment empties the stack.
void native_probe_x87_pending_invalid()
{
  __asm__ __volatile__("fldz\n\tfldz\n\tfdivp" : : : "memory", "st", "st(1)");
}

void native_probe_x87_enter(int worker)
{
  if (worker < 0 || worker >= 64) return;
  const unsigned short original = native_probe_x87_control();
  native_probe_x87_original[worker].store(original);
  __asm__ __volatile__("fnclex" : : : "memory");
  const int which = native_probe_x87_case.load();
  if (which == static_cast<int>(NativeProbeX87Case::entry)) {
    // Masked here, so the invalid operation only sets its sticky flag.
    native_probe_x87_load_control(static_cast<unsigned short>(original | 0x3fu));
    native_probe_x87_invalid();
  } else if (which == static_cast<int>(NativeProbeX87Case::restore)) {
    native_probe_x87_load_control(static_cast<unsigned short>(original & ~0x1u));
  }
  native_probe_x87_own[worker][0].store(native_probe_x87_control());
  native_probe_x87_own[worker][1].store(native_probe_x87_status());
}

void native_probe_x87_leave(int worker)
{
  if (worker < 0 || worker >= 64) return;
  __asm__ __volatile__("fwait" : : : "memory");
  native_probe_x87_left[worker][0].store(native_probe_x87_control());
  native_probe_x87_left[worker][1].store(native_probe_x87_status());
  // The thread's own state as it came (OpenMP keeps its threads).
  __asm__ __volatile__("fnclex" : : : "memory");
  native_probe_x87_load_control(static_cast<unsigned short>(native_probe_x87_original[worker].load()));
}

// Runs the case on a region of 'rows' rows with up to 'threads' workers on
// the build's launcher or the standard one. Returns the caller's x87 control
// and status words and MXCSR before and after the region, the words the
// scratch and each row saw, and each worker's own words as it joined and
// left, and the message of an error the region raised (NA without one).
SEXP native_probe_x87_region(NativeProbeX87Case which, bool standard, int rows, int threads)
{
  for (int worker = 0; worker < 64; ++worker) {
    native_probe_x87_original[worker].store(-1);
    for (int word = 0; word < 2; ++word) {
      native_probe_x87_own[worker][word].store(-1);
      native_probe_x87_left[worker][word].store(-1);
    }
  }
  native_probe_x87_case.store(static_cast<int>(which));
  robma_threads::FloatEnvironment caller_environment;
  struct RestoreCaller {
    const robma_threads::FloatEnvironment &saved;
    ~RestoreCaller() { saved.restore(); }
  } restore_caller{caller_environment};
  // The caller starts clean; it masks invalid operations in the restore case
  // and unmasks them otherwise.
  const bool pending = which == NativeProbeX87Case::pending ||
    which == NativeProbeX87Case::pending_throw;
  __asm__ __volatile__("fnclex" : : : "memory");
  const unsigned short control = native_probe_x87_control();
  native_probe_x87_load_control(static_cast<unsigned short>(
    which == NativeProbeX87Case::restore ? control | 0x1u : control & ~0x1u));
  const double before[] = {static_cast<double>(native_probe_x87_control()),
    static_cast<double>(native_probe_x87_status()), static_cast<double>(_mm_getcsr())};

  struct Words {
    int worker = -1, control = -1, status = -1;
  };
  struct Scratch {
    Words words;
    bool raised = false;
  };
  std::vector<Words> scratch_words(64), row_words(static_cast<std::size_t>(rows));
  const auto make_scratch = [&scratch_words](int worker) {
    Scratch scratch;
    scratch.words = {worker, native_probe_x87_control(), native_probe_x87_status()};
    __asm__ __volatile__("fwait" : : : "memory");
    if (worker >= 0 && worker < 64) scratch_words[static_cast<std::size_t>(worker)] = scratch.words;
    return scratch;
  };
  const auto visit = [&row_words, which, pending](int worker, Scratch &scratch, int row) {
    if (pending) {
      // A worker besides the caller raises the exception once, in its first
      // row; its rows record their words (no-wait) after that, and nothing
      // waits on an x87 instruction until the worker has left.
      const bool raise = worker != 0 && !scratch.raised;
      if (raise) {
        native_probe_x87_pending_invalid();
        scratch.raised = true;
      }
      row_words[static_cast<std::size_t>(row)] = {worker, native_probe_x87_control(),
        native_probe_x87_status()};
      if (raise && which == NativeProbeX87Case::pending_throw) {
        throw std::runtime_error("native probe x87 pending row failure");
      }
      return;
    }
    row_words[static_cast<std::size_t>(row)] = {worker, native_probe_x87_control(),
      native_probe_x87_status()};
    __asm__ __volatile__("fwait" : : : "memory");
    // Raised under the caller's masks by the workers only: the caller's own
    // flags stay as they were.
    if (which == NativeProbeX87Case::restore && worker != 0) native_probe_x87_invalid();
  };
  int team = 0;
  std::string error;
  {
    robma_threads::detail::ProbeSettings settings;
    settings.enter = native_probe_x87_enter;
    settings.leave = native_probe_x87_leave;
    // The caller holds its first row until another worker has started one, so
    // a worker besides the caller raises the pending exception.
    settings.record = pending;
    NativeProbeSettingsScope probe(settings);
    try {
      team = standard ? robma_threads::for_region_standard("probe_x87", 0, rows, threads, make_scratch, visit) :
        robma_threads::for_region("probe_x87", 0, rows, threads, make_scratch, visit);
    } catch (const std::runtime_error &failure) {
      if (which != NativeProbeX87Case::pending_throw) throw;
      error = failure.what();
      // The team that took part: the caller and every worker that joined.
      team = 1;
      while (team < 64 && native_probe_x87_own[team][0].load() >= 0) ++team;
    }
  }
  const double after[] = {static_cast<double>(native_probe_x87_control()),
    static_cast<double>(native_probe_x87_status()), static_cast<double>(_mm_getcsr())};
  caller_environment.restore();

  SEXP caller = PROTECT(Rf_allocMatrix(REALSXP, 2, 3));
  for (int column = 0; column < 3; ++column) {
    REAL(caller)[2 * column] = before[column];
    REAL(caller)[2 * column + 1] = after[column];
  }
  SEXP row_matrix = PROTECT(Rf_allocMatrix(INTSXP, rows, 3));
  for (int row = 0; row < rows; ++row) {
    const Words &words = row_words[static_cast<std::size_t>(row)];
    INTEGER(row_matrix)[row] = words.worker;
    INTEGER(row_matrix)[row + rows] = words.control;
    INTEGER(row_matrix)[row + 2 * rows] = words.status;
  }
  // One row per worker of the team: its scratch words, and its own words as
  // it joined and left (NA for the caller, which has no hooks).
  SEXP workers = PROTECT(Rf_allocMatrix(INTSXP, team, 7));
  for (int worker = 0; worker < team; ++worker) {
    const auto value = [](int word) { return word < 0 ? NA_INTEGER : word; };
    const Words &words = scratch_words[static_cast<std::size_t>(worker)];
    const int columns[] = {worker, value(words.control), value(words.status),
      value(native_probe_x87_own[worker][0].load()), value(native_probe_x87_own[worker][1].load()),
      value(native_probe_x87_left[worker][0].load()), value(native_probe_x87_left[worker][1].load())};
    for (int column = 0; column < 7; ++column) INTEGER(workers)[worker + team * column] = columns[column];
  }
  const char *labels[] = {"team", "caller", "rows", "workers", "error"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 5));
  for (int i = 0; i < 5; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(team));
  SET_VECTOR_ELT(out, 1, caller);
  SET_VECTOR_ELT(out, 2, row_matrix);
  SET_VECTOR_ELT(out, 3, workers);
  SET_VECTOR_ELT(out, 4, error.empty() ? Rf_ScalarString(NA_STRING) : Rf_mkString(error.c_str()));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(5);
  return out;
}
#endif

} // namespace

extern "C" SEXP RoBMA_native_thread_probe(SEXP action, SEXP rows, SEXP threads)
{
  ROBMA_NATIVE_BEGIN(action, rows, threads)
  if (TYPEOF(action) != STRSXP || XLENGTH(action) != 1 || TYPEOF(rows) != INTSXP ||
      XLENGTH(rows) != 1 || TYPEOF(threads) != INTSXP || XLENGTH(threads) != 1 ||
      INTEGER(rows)[0] < 0 || INTEGER(rows)[0] > 1000000 ||
      INTEGER(threads)[0] < 0 || INTEGER(threads)[0] > 64) {
    Rf_error("Invalid native thread probe arguments.");
  }
  const std::string mode = CHAR(STRING_ELT(action, 0));
  const int row_count = INTEGER(rows)[0];
  const int requested = INTEGER(threads)[0] == 0 ? robma_thread_budget() : INTEGER(threads)[0];
  if (mode == "backend") return Rf_mkString(robma_threads::backend());
  if (mode == "budget") return Rf_ScalarInteger(robma_thread_budget());
  if (mode == "failure_trace") return native_probe_failure_trace();
  if (mode == "stack") return Rf_ScalarReal(native_probe_stack_size());
  if (mode == "float_controls" || mode == "float_controls_perturbed") {
    // The caller's own environment comes back on every exit.
    const robma_threads::FloatEnvironment saved;
    struct Restore {
      const robma_threads::FloatEnvironment &saved;
      ~Restore() { saved.restore(); }
    } restore{saved};
    if (mode == "float_controls_perturbed") native_probe_perturb_float_controls();
    return native_probe_float_state(requested);
  }
  if (mode.compare(0, 4, "x87_") == 0) {
    // NULL where there is no x87 unit.
#if defined(__x86_64__) || defined(__i386__)
    // x87_<case>, or x87_<case>_standard for the standard launcher.
    const std::string suffix = "_standard";
    const bool standard = mode.size() > suffix.size() &&
      mode.compare(mode.size() - suffix.size(), suffix.size(), suffix) == 0;
    const std::string name = mode.substr(4, mode.size() - 4 - (standard ? suffix.size() : 0));
    const NativeProbeX87Case cases[] = {NativeProbeX87Case::entry, NativeProbeX87Case::restore,
      NativeProbeX87Case::pending, NativeProbeX87Case::pending_throw};
    const char *case_names[] = {"entry", "restore", "pending", "pending_throw"};
    for (int index = 0; index < 4; ++index) {
      if (name == case_names[index]) {
        return native_probe_x87_region(cases[index], standard, row_count, requested);
      }
    }
    Rf_error("Unknown native thread probe action.");
#else
    return R_NilValue;
#endif
  }
  if (mode == "participation_start" || mode == "participation_start_standard") {
    // Production calls until the stop record their regions; the standard
    // variant runs them on the standard launcher also with OpenMP.
    robma_threads::detail::ProbeSettings settings;
    settings.record = true;
    settings.standard = mode == "participation_start_standard";
    {
      std::lock_guard<std::mutex> lock(robma_threads::detail::recorded_mutex);
      robma_threads::detail::recorded_regions.clear();
    }
    robma_threads::detail::probe_settings = settings;
    robma_threads::detail::probe_active.store(true, std::memory_order_release);
    return R_NilValue;
  }
  if (mode == "participation_stop") {
    // The recorded regions: call site, team and rows per worker id.
    robma_threads::detail::probe_active.store(false, std::memory_order_release);
    robma_threads::detail::probe_settings = robma_threads::detail::ProbeSettings();
    std::vector<robma_threads::detail::RegionRecord> regions;
    {
      std::lock_guard<std::mutex> lock(robma_threads::detail::recorded_mutex);
      regions.swap(robma_threads::detail::recorded_regions);
    }
    const R_xlen_t count = static_cast<R_xlen_t>(regions.size());
    SEXP out = PROTECT(Rf_allocVector(VECSXP, count));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, Rf_mkChar("site"));
    SET_STRING_ELT(names, 1, Rf_mkChar("team"));
    SET_STRING_ELT(names, 2, Rf_mkChar("rows"));
    for (R_xlen_t index = 0; index < count; ++index) {
      const robma_threads::detail::RegionRecord &record = regions[static_cast<std::size_t>(index)];
      SEXP entry = Rf_allocVector(VECSXP, 3);
      SET_VECTOR_ELT(out, index, entry);
      SET_VECTOR_ELT(entry, 0, Rf_mkString(record.site.c_str()));
      SET_VECTOR_ELT(entry, 1, Rf_ScalarInteger(record.team));
      SEXP rows_by_worker = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(record.rows.size()));
      SET_VECTOR_ELT(entry, 2, rows_by_worker);
      std::copy(record.rows.begin(), record.rows.end(), INTEGER(rows_by_worker));
      Rf_setAttrib(entry, R_NamesSymbol, names);
    }
    UNPROTECT(2);
    return out;
  }
  NativeProbeRegionMode region = NativeProbeRegionMode::region;
  if (mode == "region") region = NativeProbeRegionMode::region;
  else if (mode == "region_standard") region = NativeProbeRegionMode::standard;
  else if (mode == "scratch_failure") region = NativeProbeRegionMode::scratch_failure;
  else if (mode == "row_failure") region = NativeProbeRegionMode::row_failure;
  else if (mode == "launch_failure") region = NativeProbeRegionMode::launch_failure;
  else if (mode == "nested") region = NativeProbeRegionMode::nested;
  else Rf_error("Unknown native thread probe action.");
  return native_probe_region(region, row_count, requested);
  ROBMA_NATIVE_END
}
