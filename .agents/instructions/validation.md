# Validation: RoBMA specifics

The shared [validation policy](../../../.agents/instructions/validation.md) owns
the three layers, the evidence rules and the runtime expectations. This guide
adds only what is specific to this package's native code, and the runners are
documented in [testing](testing.md) and [scenarios](scenarios.md).

## R native error boundaries

R-facing C++ entry points use `ROBMA_NATIVE_BEGIN`/`ROBMA_NATIVE_END` and include
`r-native-api.h` after external headers. Individual allocating/error-capable R
calls need the protected adapter; wrapping an entire C++ computation in
`R_UnwindProtect` would still skip its destructors. Evaluate native expressions
before entering the adapter, and preserve R continuation conditions separately
from ordinary C++ exceptions. Keep destructors nonthrowing.

Workers consume pointers and scalars resolved on the main thread (nested list
members included) and never touch R objects or call error-capable R APIs;
`Rf_pnorm5`/`Rf_dnorm4` remain as pure math. The row executor materializes
ALTREP views on the main thread after validation and transports worker
exceptions to the outer boundary. Shared JAGS kernels do not include the R API
remapping. Changes to this boundary require the focused native-unwind tests as
well as the relevant numerical checks.
Serial selection batches and their direct RNG/reduction paths check interrupts
on the main thread in roughly one-million-work chunks. Large individual grid
rows also account for work internally; workers never enter those checks.

## Native threads

Every post-fit row region goes through `robma_threads::for_region()`
(`src/selnorm/selnorm-threads.h`): an OpenMP team where the build has OpenMP,
standard C++ threads joined before the region returns otherwise (CRAN's macOS
builds). Both share the budget (`robma_thread_budget()`), chunks and work gates,
and results must be bitwise identical for every thread count and both backends.
Threads stay opt-in and no core count is detected: a stored budget of zero is
the OpenMP default with OpenMP and one thread without. With OpenMP, the
smaller of `omp_get_max_threads()` and `omp_get_thread_limit()` is the only
clamp (the runtime applies its own environment; libgomp's maximum ignores
`OMP_THREAD_LIMIT`); without it, a positive `OMP_THREAD_LIMIT` caps the budget
and an active `_R_CHECK_LIMIT_CORES_` caps it at two. Every participant, the caller
included, is marked for its stay (`in_worker()`); nested requests and forked
children run inline. Workers run under the caller's floating-point controls
and get their own environment back as a unit when they leave; on x86 they
enter with clean exception flags (a sticky x87 flag under an unmasking control
word traps), take the x87 control word and MXCSR explicitly, and clear a
pending x87 exception before `fldenv` restores their own (`fldenv` would
deliver it). The caller's thread is never touched. Test threading changes on a
normal build and on one whose user Makevars empties `SHLIB_OPENMP_CXXFLAGS` and
`SHLIB_OPENMP_CFLAGS`;
`RoBMA_native_thread_probe` reports the backend, team, participating workers,
floating-point controls and worker stack size, and records the call site, team
and rows per worker of production regions; tests use that evidence to require
a worker besides the caller at every converted site, on both launchers.
The serial retained-context zcurve owner also polls its Chebyshev setup and
projection topology/recurrence work. Its private per-instance projection hook
defaults to disabled for shared, JAGS and worker workspaces; callbacks may throw
through ordinary C++ cleanup. This does not bound allocation or scalar-kernel
latency for arbitrary native-only requests.

The registered scalar `RoBMA_known_v_covariance_plan_conditional_loglik` entry
is retained as a scalar conditional-score oracle for native tests. The
production batch entry and precision-refinement routes keep their separate
output and unavailability contracts.

## Performance investigation

### The Poisson GLMM AGHQ layout collision

`tools/bench-glmm-aghq.R` is the check to run after **any** native change (a
source edit under `src/`, a `Makevars` edit, a compiler or Rtools change, an
object added to or removed from `OBJECTS`):

```
Rscript tools/bench-glmm-aghq.R                       # all three fits, 5 reps
Rscript tools/bench-glmm-aghq.R --fits=fit_BMA --reps=3
Rscript tools/bench-glmm-aghq.R --root=<other tree>   # a comparison tree
```

**What it detects.** Historical builds of the Poisson AGHQ kernel `run_poisson`
(`src/glmm-aghq.cc`, reached through `.Call("RoBMA_glmm_pois_aghq", ...)`) differed
by about 2.2x in runtime despite a byte-identical compiled object and unchanged
computation and entry address. The statically linked mingw libm functions it
calls (`exp`, `log`, `lgamma`) moved relative to it; linked call and data-reference
operands therefore differed. These experiments establish a code-placement
effect. A specific CPU predictor/cache mechanism remains unproven.

The measured builds returned bit-identical numbers, so numerical tests,
snapshots and scenario fingerprints did not detect the slowdown. Every native
relink can change placement. Tested function alignment, page offsets and moving
`glmm-aghq.o` to the end of the link order did not reliably prevent the slowdown.

**Link order.** `glmm-aghq.o` is linked first in `OBJECTS`
since 4.1.0 (maintainer decision 2026-10-20), because that placement
restored the base speed of the binomial kernel. With the object after
`selnorm/selnorm.o`, an unrelated edit to `selnorm.o` made the same object code
run the binomial probe (`.glmm_binom_aghq()`, S = 600, K = 8) up to about 45%
slower than 4.1.0.229 (CPU seconds for Beta(1,1) / (2,5) / (50,50) / (.5,.5): 5.6-5.8 /
3.9-4.0 / 1.3-1.4 / 5.8-6.1 against 4.1-4.5 / 3.2-3.9 / 0.9-1.1 / 4.7-4.9); linked
first, the build ran 4.0-4.2 / 3.3-3.4 / 1.1 / 4.8-5.0 in the same session with
bit-identical values. This is a measured placement, not a guarantee: the layout
can move again, so run `tools/bench-glmm-aghq.R` after native changes as above.

**Reading it.** The tool prints a median per cached fit. On the development
machine (AMD Ryzen 9 9950X, R 4.6.0 UCRT, Rtools45 g++ 14.2.0, one thread)
the historical `fit_BMA` runs clustered near 12.7 s and 28 s in fast and slow
layouts. Absolute seconds are machine-specific:
measure the tree you compare against in the same session, on the same machine,
and compare the medians.

**What to do with a slow reading.** Report the measured build and comparison.
Past experiments restored speed by changing code placement; the link order above
is the only placement change shipped, and no padding or alignment workaround is.
Keep the numerical implementation and settings unchanged; any further placement
change needs evidence for that linked image and a maintainer decision.

The Windows and Unix makefiles get JAGS flags from rjags. Their shared
`src/Makevars.common` owns the object list and link order.
