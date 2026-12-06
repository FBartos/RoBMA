# The deterministic star projection behind the zplot controllers first tries
# a double-precision path (src/selnorm/selnorm-star-lean.cc.inc) and falls back
# to the original log-scale path. These tests compare the two paths, check the
# double path against an independent finite-rule oracle in plain R, and check
# that every guard reaches the original path. `attr(nodes, "lean") <- FALSE`
# is the internal switch to the original path; the result's `lean_rows`
# attribute reports each row's evaluator (1 linear plan, 2 original row
# evaluator, 0 none), RoBMA_selnorm_star_lanes caps the star kernels' lanes,
# RoBMA_selnorm_star_requirements evaluates their CPU requirements,
# RoBMA_selnorm_star_grid, RoBMA_selnorm_star_normalizers, RoBMA_selnorm_star_emit
# and RoBMA_selnorm_star_ordinates run the grid, step-normalizer, emission and
# ordinate kernels in a chosen lane (RoBMA_selnorm_linear_plan the planner under
# the cap), each reporting the lane whose body ran, RoBMA_selnorm_star_node_cache
# makes and reads a node cache (attr(nodes, "node_cache")) as the native
# controller keeps one per draw.

.star_lean_covariance <- function(sei, groups, within = .6, between = .3) {

  k <- length(sei)
  type <- integer(k)
  for (g in seq_along(groups)) type[groups[[g]]] <- g
  correlation <- matrix(between, k, k)
  correlation[outer(type, type, "==")] <- within
  diag(correlation) <- 1
  correlation * tcrossprod(sei)
}


.star_lean_case <- function(sei, groups, means, context_weights, omega, z_lower, z_upper,
                            sign = 1L, order = 15L, z = seq(-4, 6, length.out = 121L),
                            within = .6, between = .3) {

  covariance <- .star_lean_covariance(sei, groups, within, between)
  list(means = means, covariance = covariance, sei = sei, omega = omega,
    z_lower = z_lower, z_upper = z_upper, sign = as.integer(sign),
    context_log_weights = log(context_weights), rule = .gauss_hermite_nodes(order), z = z)
}


.star_lean_call <- function(case, log_D = NULL, allowance = 0, lean = TRUE, bounded = FALSE,
                            telescope = TRUE, budget = NULL, cache = NULL) {

  nodes <- as.double(case$rule$nodes)
  attr(nodes, "bounded_cdf") <- bounded
  attr(nodes, "lean") <- lean
  if (!is.null(cache)) attr(nodes, "node_cache") <- cache
  if (!is.null(budget)) attr(nodes, "context_rule_cache_budget") <- as.double(budget)
  covariance <- case$covariance
  .Call("RoBMA_selnorm_context_star_zplot", case$means,
    as.double(covariance[lower.tri(covariance, diag = TRUE)]), as.double(case$sei),
    as.double(case$omega), as.double(case$z_lower), as.double(case$z_upper),
    as.integer(case$sign), telescope, if (is.null(log_D)) NULL else as.double(log_D),
    as.double(case$context_log_weights), nodes, as.double(case$rule$log_weights),
    as.double(case$z), as.double(allowance), PACKAGE = "RoBMA")
}


# The finite rule in plain R: step normalizers from pnorm, products, integrals
# over the common and child nodes, leave-one-row-out companions, and the
# selected Gaussian components evaluated with dnorm on the grid.
.star_lean_oracle <- function(case, log_D = NULL) {

  covariance <- case$covariance
  geometry <- .Call("RoBMA_selnorm_covariance_envelope_components",
    as.double(covariance[lower.tri(covariance, diag = TRUE)]), as.double(case$sei), FALSE,
    PACKAGE = "RoBMA")
  k <- length(case$sei)
  sd <- geometry$residual_sd
  common <- geometry$loading[, 1L]
  G <- geometry$groups
  type <- geometry$type_index
  child <- if (G == 1L) rep(0, k) else vapply(seq_len(k), function(j) geometry$loading[j, type[j] + 1L], 0)
  size <- tabulate(type, G)
  nodes <- case$rule$nodes
  w <- exp(case$rule$log_weights)
  n <- length(nodes)
  sign <- case$sign
  normalizer <- function(m, j) {
    value <- 0
    for (b in seq_along(case$omega)) {
      upper <- stats::pnorm((case$z_upper[b] * case$sei[j] - sign * m) / sd[j])
      lower <- stats::pnorm((case$z_lower[b] * case$sei[j] - sign * m) / sd[j])
      value <- value + case$omega[b] * (upper - lower)
    }
    value
  }
  grid_weight <- vapply(case$z, function(point) {
    bin <- which(sign * point >= case$z_lower & sign * point <= case$z_upper)[1L]
    case$omega[bin]
  }, 0)
  density <- numeric(length(case$z))
  log_A <- numeric(nrow(case$means))
  coefficient_mass <- numeric(nrow(case$means))
  mass <- 0
  for (context in seq_len(nrow(case$means))) {
    m <- case$means[context, ]
    component_mean <- vector("list", k)
    component_coefficient <- vector("list", k)
    if (G == 1L) {
      P <- vapply(seq_len(k), function(j) normalizer(m[j] + common[j] * nodes, j), numeric(n))
      H <- apply(P, 1L, prod)
      A <- sum(w * H)
      for (i in seq_len(k)) {
        component_mean[[i]] <- m[i] + common[i] * nodes
        component_coefficient[[i]] <- w * H / P[, i]
      }
    } else {
      integral <- matrix(1, n, G)
      parts <- vector("list", G)
      for (g in seq_len(G)) {
        rows <- which(type == g)
        if (size[g] == 1L) {
          integral[, g] <- normalizer(m[rows] + common[rows] * nodes, rows)
          next
        }
        P <- array(0, c(n, n, length(rows)))
        for (jj in seq_along(rows)) {
          j <- rows[jj]
          P[, , jj] <- normalizer(outer(m[j] + common[j] * nodes, child[j] * nodes, `+`), j)
        }
        H <- apply(P, c(1L, 2L), prod)
        integral[, g] <- as.numeric(H %*% w)
        parts[[g]] <- list(P = P, H = H)
      }
      R <- apply(integral, 1L, prod)
      A <- sum(w * R)
      for (g in seq_len(G)) {
        rows <- which(type == g)
        other <- R / integral[, g]
        if (size[g] == 1L) {
          component_mean[[rows]] <- m[rows] + common[rows] * nodes
          component_coefficient[[rows]] <- w * other
          next
        }
        for (jj in seq_along(rows)) {
          j <- rows[jj]
          component_mean[[j]] <- as.numeric(outer(m[j] + common[j] * nodes, child[j] * nodes, `+`))
          component_coefficient[[j]] <- as.numeric((w * other) *
            t(w * t(parts[[g]]$H / parts[[g]]$P[, , jj])))
        }
      }
    }
    log_A[context] <- log(A)
    if (!is.finite(case$context_log_weights[context])) next
    denominator <- if (is.null(log_D)) log(A) else log_D[context]
    scale <- exp(case$context_log_weights[context] - denominator) / k
    coefficient_mass[context] <- scale * sum(unlist(component_coefficient))
    mass <- mass + exp(case$context_log_weights[context]) * exp(log(A) - denominator)
    for (i in seq_len(k)) {
      gaussian <- stats::dnorm(outer(case$z * case$sei[i], component_mean[[i]], `-`) / sd[i]) / sd[i]
      density <- density + scale * case$sei[i] * grid_weight * as.numeric(gaussian %*% component_coefficient[[i]])
    }
  }
  list(density = density, log_A = log_A, mass = mass, groups = G, sizes = size,
    coefficient_mass = coefficient_mass)
}


.star_lean_cases <- function() {

  sei <- c(.3, .4, .35, .5, .45, .3)
  contexts <- rbind(c(.1, .2, -.1, .3, 0, .2), c(-.2, .1, .3, .1, .2, -.1),
    c(.4, -.3, .2, -.2, .1, .3), c(0, 0, 0, 0, 0, 0))
  weights <- c(.4, .3, .2, .1)
  list(
    # One group (equal correlations), two bins, positive direction.
    one_group = .star_lean_case(sei[1:4], list(1:4), contexts[, 1:4], weights,
      c(1, .25), c(1.959964, -Inf), c(Inf, 1.959964), within = .5, between = .5),
    # A singleton child, three bins, one context without weight.
    singleton = .star_lean_case(sei, list(1:3, 4:5, 6), contexts, c(.5, .3, .2, 0),
      c(1, .6, .2), c(1.959964, 0, -Inf), c(Inf, 1.959964, 0)),
    # Two nonsingleton groups, four bins, negative direction, a repeated row.
    negative = .star_lean_case(c(sei[1:4], sei[4], sei[6]), list(1:3, 4:6),
      cbind(contexts[, 1:4], contexts[, 4], contexts[, 6]), weights,
      c(1, .7, .4, .15), c(2.326348, 1.644854, 0, -Inf), c(Inf, 2.326348, 1.644854, 0), sign = -1L),
    # A grid below the cutoff: the largest weight is not on the grid.
    excluded = .star_lean_case(sei, list(1:3, 4:5, 6), contexts, weights,
      c(1, .3), c(1.959964, -Inf), c(Inf, 1.959964), z = seq(-3.5, 1.5, length.out = 101L))
  )
}


.star_lean_drop <- function(x) {

  attr(x, "lean_status") <- NULL
  attr(x, "lean_rows") <- NULL
  x
}


# Each row's evaluator on the double path.
.star_lean_rows <- function(x) attr(x, "lean_rows")


# Sets the lane cap of the star kernels (0 automatic, 1 no AVX-512 (the same in
# clang builds, which have no AVX-512 lane; NEON on AArch64 at both), 2 scalar)
# and returns the previous one, with the lanes this CPU and build support and
# the lane a star call used under it ("lane": 3 NEON, 2 AVX-512, 1 AVX2, 0
# scalar).
.star_lean_lanes <- function(cap = NULL) {

  .Call("RoBMA_selnorm_star_lanes", if (is.null(cap)) NULL else as.integer(cap), PACKAGE = "RoBMA")
}


# The star lanes this CPU and build can run (the scalar lane 0 always).
.star_lean_supported <- function() {

  lanes <- .star_lean_lanes()
  c(0L, if (isTRUE(attr(lanes, "avx2"))) 1L, if (isTRUE(attr(lanes, "avx512"))) 2L,
    if (isTRUE(attr(lanes, "neon"))) 3L)
}


# Whether the older tail helpers (upper_tail_affine, behind the likelihood's
# step normalizers and the original batch routine
# step_normalizer_batch_telescoping) have a vector lane in this build on this
# CPU, as the build reports it. They have one only in GCC builds on x86-64 (not
# under clang, not on AArch64), and it evaluates the same tail kernel as the
# star AVX2 and AVX-512 lanes.
.star_lean_tail_vector <- function() {

  isTRUE(.Call("RoBMA_selnorm_tail_lanes_check", 0, 0, -1, .1, .9, PACKAGE = "RoBMA")$avx2_available)
}


# fma(a, b, c) rounded once, in plain double arithmetic: Dekker's exact product
# (Veltkamp splitting) and Knuth's exact sum, then the sum of the three parts
# (correctly rounded unless that sum lies within 2^-106 of a rounding boundary).
.star_lean_exact_fma <- function(a, b, c) {

  split <- function(x) {
    y <- 134217729 * x
    high <- y - (y - x)
    c(high, x - high)
  }
  product <- a * b
  x <- split(a)
  y <- split(b)
  product_error <- ((x[1L] * y[1L] - product) + x[1L] * y[2L] + x[2L] * y[1L]) + x[2L] * y[2L]
  sum <- product + c
  back <- sum - product
  sum_error <- (product - (sum - back)) + (c - back)
  sum + (sum_error + product_error)
}


# Whether R runs on AArch64, where GCC and clang builds for a target with
# Advanced SIMD (every target unless a build disables it) have the NEON lane.
.star_lean_aarch64 <- function() R.version$arch %in% c("aarch64", "arm64")


# At the end of a lane test: an explicit skip naming the vector lanes of this
# architecture that the CPU or build lacks (x86-64: AVX2, AVX-512, which clang
# builds do not compile; AArch64: NEON), whose expectations could not run.
.star_lean_skip_missing <- function(supported) {

  vector <- if (.star_lean_aarch64()) c(NEON = 3L) else c(AVX2 = 1L, `AVX-512` = 2L)
  missing <- names(vector)[!vector %in% supported]
  if (length(missing)) {
    testthat::skip(paste0("no ", paste(missing, collapse = " or "),
      " star lane on this CPU or build (clang builds have no AVX-512 star lane);",
      " only the lanes it has were compared"))
  }
}


test_that("the synthetic covariances give the intended envelope groups", {

  cases <- .star_lean_cases()
  expect_identical(.star_lean_oracle(cases$one_group)$groups, 1L)
  expect_identical(.star_lean_oracle(cases$singleton)$sizes, c(3L, 2L, 1L))
  expect_identical(.star_lean_oracle(cases$negative)$sizes, c(3L, 3L))
})


test_that("the double path reproduces an independent finite-rule oracle", {

  for (case in .star_lean_cases()) {
    oracle <- .star_lean_oracle(case)
    # Unequal supplied denominators across contexts.
    log_D <- oracle$log_A + c(0, .3, -.2, .1)
    supplied <- .star_lean_oracle(case, log_D)
    for (mode in c("own", "supplied")) {
      reference <- if (mode == "own") oracle else supplied
      exact <- .star_lean_call(case, if (mode == "own") NULL else log_D, allowance = 0)
      expect_identical(attr(exact, "lean_status"), 0L)
      # A zero allowance evaluates every row with the original row evaluator.
      expect_identical(.star_lean_rows(exact), rep(2L, ncol(case$means)))
      expect_true(exact$available)
      peak <- max(reference$density)
      expect_lt(max(abs(exact$density - reference$density)) / peak, 1e-10)
      expect_lt(max(abs(as.double(exact$compact_log_normalizers) - oracle$log_A)), 1e-12)
      expect_lt(abs(exact$mass / reference$mass - 1), 1e-12)
      # A compressed evaluation stays within its reported error of the exact rule.
      allowance <- 1e-5 * peak
      compressed <- .star_lean_call(case, if (mode == "own") NULL else log_D, allowance = allowance)
      expect_identical(attr(compressed, "lean_status"), 0L)
      # The bound below is the linear plan's: every row used it.
      expect_identical(.star_lean_rows(compressed), rep(1L, ncol(case$means)))
      error <- as.double(compressed$compression_error)
      expect_gt(error, 0)
      expect_lte(error, allowance)
      expect_lte(max(abs(compressed$density - reference$density)), error + 1e-11 * peak)
      expect_lte(max(abs(compressed$density - exact$density)),
        error + as.double(exact$compression_error))
    }
  }
})


test_that("the double path agrees with the original path", {

  for (case in .star_lean_cases()) {
    log_D <- as.double(.star_lean_call(case)$compact_log_normalizers) + c(0, .3, -.2, .1)
    bins <- length(case$omega)
    for (bounded in if (bins == 2L) c(FALSE, TRUE) else FALSE) {
      for (supplied in c(FALSE, TRUE)) {
        D <- if (supplied) log_D else NULL
        legacy <- .star_lean_call(case, D, allowance = 0, lean = FALSE, bounded = bounded)
        peak <- max(legacy$density)
        for (allowance in c(0, 1e-6 * peak)) {
          lean <- .star_lean_call(case, D, allowance = allowance, bounded = bounded)
          original <- .star_lean_call(case, D, allowance = allowance, lean = FALSE, bounded = bounded)
          expect_identical(attr(lean, "lean_status"), 0L)
          expect_identical(attr(original, "lean_status"), 1L)
          expect_identical(.star_lean_rows(lean), rep(if (allowance > 0) 1L else 2L, ncol(case$means)))
          expect_identical(.star_lean_rows(original), rep(0L, ncol(case$means)))
          expect_lt(max(abs(lean$density - original$density)) / peak, 1e-9)
          expect_lt(max(abs(as.double(lean$compact_log_normalizers) -
            as.double(original$compact_log_normalizers))), 1e-12)
          expect_lt(abs(lean$mass / original$mass - 1), 1e-12)
          expect_identical(lean$mixture_components, original$mixture_components)
          expect_identical(attributes(lean$compact_log_normalizers),
            attributes(original$compact_log_normalizers))
          omitted <- c(attr(lean$compression_error, "omitted_mass_error"),
            attr(original$compression_error, "omitted_mass_error"))
          expect_lte(abs(omitted[[1L]] - omitted[[2L]]), 1e-9 * max(omitted))
        }
      }
    }
  }
})


test_that("mass-only calls return the same raw normalizers on both paths", {

  for (case in .star_lean_cases()) {
    case$context_log_weights[] <- -Inf
    lean <- .star_lean_call(case)
    original <- .star_lean_call(case, lean = FALSE)
    expect_identical(attr(lean, "lean_status"), 0L)
    expect_identical(.star_lean_rows(lean), rep(0L, ncol(case$means)))
    expect_false(lean$available)
    expect_identical(lean$mass, 0)
    expect_identical(as.double(lean$compression_error), 0)
    expect_identical(lean$mixture_components, 0)
    expect_lt(max(abs(as.double(lean$compact_log_normalizers) -
      as.double(original$compact_log_normalizers))), 1e-12)
  }
})


test_that("the double path is invariant to row order, outcome units and thread count", {

  previous <- RoBMA.get_option("native_threads")
  on.exit(RoBMA.options(native_threads = previous), add = TRUE)
  RoBMA.options(native_threads = 1L)
  case <- .star_lean_cases()$singleton
  base <- .star_lean_call(case, allowance = 1e-6)
  peak <- max(base$density)
  # A row permutation.
  order <- c(5L, 2L, 6L, 1L, 4L, 3L)
  permuted <- case
  permuted$means <- case$means[, order]
  permuted$covariance <- case$covariance[order, order]
  permuted$sei <- case$sei[order]
  out <- .star_lean_call(permuted, allowance = 1e-6)
  expect_lt(max(abs(out$density - base$density)) / peak, 1e-9)
  expect_lt(max(abs(as.double(out$compact_log_normalizers) - as.double(base$compact_log_normalizers))), 1e-12)
  # Outcome units: means, covariance and standard errors rescaled together.
  scaled <- case
  scaled$means <- 2.5 * case$means
  scaled$covariance <- 2.5^2 * case$covariance
  scaled$sei <- 2.5 * case$sei
  out <- .star_lean_call(scaled, allowance = 1e-6)
  expect_lt(max(abs(out$density - base$density)) / peak, 1e-9)
  expect_lt(max(abs(as.double(out$compact_log_normalizers) - as.double(base$compact_log_normalizers))), 1e-12)
  expect_lt(abs(out$mass / base$mass - 1), 1e-12)
  # Contexts and rows run in parallel; the reduction keeps their order.
  for (threads in 2:4) {
    RoBMA.options(native_threads = threads)
    threaded <- .star_lean_call(case, allowance = 1e-6)
    expect_identical(threaded, base)
    expect_true(identical(threaded, base, num.eq = FALSE, single.NA = FALSE))
  }
})


test_that("the double path and its fallback are identical at every thread count", {

  previous <- RoBMA.get_option("native_threads")
  on.exit(RoBMA.options(native_threads = previous), add = TRUE)
  cases <- .star_lean_cases()
  run <- function(threads) {
    RoBMA.options(native_threads = threads)
    lapply(cases, function(case) list(
      lean     = .star_lean_call(case, allowance = 1e-6),
      bounded  = .star_lean_call(case, allowance = 1e-6, bounded = TRUE),
      fallback = .star_lean_call(case, allowance = 1e-6, lean = FALSE)
    ))
  }
  serial <- run(1L)
  # Both evaluators run: the double path succeeds, the forced original path
  # reports the fallback.
  for (name in names(cases)) {
    expect_identical(attr(serial[[name]]$lean, "lean_status"), 0L, info = name)
    expect_identical(attr(serial[[name]]$fallback, "lean_status"), 1L, info = name)
  }
  for (threads in 2:4) {
    threaded <- run(threads)
    expect_identical(threaded, serial, info = paste(threads, "threads"))
    expect_true(identical(threaded, serial, num.eq = FALSE, single.NA = FALSE),
      info = paste(threads, "threads, bitwise"))
  }
})


test_that("both star paths run their contexts and rows on a worker besides the caller", {

  skip_on_cran()
  # In a fresh four-thread worker, on the build's launcher and on standard
  # threads: the double path's context and row regions and the original
  # path's (forced) ones each run with a worker besides the caller and give
  # the serial values bit for bit. 'one_group' (4 rows, 4 contexts, 15
  # nodes) stays below the star work gate and runs serially.
  call <- .star_lean_call
  environment(call) <- baseenv()
  eval(bquote(.with_kernel_thread_worker({
    cases <- .(.star_lean_cases()[c("singleton", "negative", "excluded")])
    call  <- .(call)
    for (standard in c(FALSE, TRUE)) {
      for (name in names(cases)) {
        label <- paste(name, if (standard) "on standard threads" else "on the build's launcher")
        RoBMA.options(native_threads = 1L)
        serial_lean     <- call(cases[[name]], allowance = 1e-6)
        serial_fallback <- call(cases[[name]], allowance = 1e-6, lean = FALSE)
        RoBMA.options(native_threads = 4L)
        lean <- .region_participation(call(cases[[name]], allowance = 1e-6), standard)
        expect_identical(attr(lean[["value"]], "lean_status"), 0L, info = label)
        .expect_participation(lean[["regions"]], "star_lean_contexts", label = label)
        .expect_participation(lean[["regions"]], "star_lean_rows", label = label)
        expect_true(.identical_bits(lean[["value"]], serial_lean), info = label)
        fallback <- .region_participation(call(cases[[name]], allowance = 1e-6, lean = FALSE), standard)
        expect_identical(attr(fallback[["value"]], "lean_status"), 1L, info = label)
        .expect_participation(fallback[["regions"]], "envelope_contexts", label = label)
        .expect_participation(fallback[["regions"]], "gaussian_mixture_rows", label = label)
        expect_true(.identical_bits(fallback[["value"]], serial_fallback), info = label)
      }
    }
  })))
})


test_that("every guard of the double path reaches the original path", {

  cases <- .star_lean_cases()
  check <- function(case, status, ...) {
    lean <- .star_lean_call(case, ...)
    original <- .star_lean_call(case, lean = FALSE, ...)
    expect_identical(attr(lean, "lean_status"), status)
    expect_identical(.star_lean_rows(lean), rep(0L, ncol(case$means)))
    expect_identical(.star_lean_drop(lean), .star_lean_drop(original))
    original
  }
  case <- cases$one_group
  # Extreme positive weight scales.
  for (scale in c(1e300, 1e-300)) {
    extreme <- case
    extreme$omega <- case$omega * scale
    check(extreme, 4L, allowance = 1e-6)
  }
  # A zero weight.
  zero <- case
  zero$omega <- c(1, 0)
  check(zero, 4L, allowance = 1e-6)
  # Not a telescoped step product rule.
  check(case, 3L, allowance = 1e-6, telescope = FALSE)
  # A raw-rule cache.
  check(cases$singleton, 2L, allowance = 1e-6, budget = 1e6)
  # Quadrature weights below the double range.
  wide <- case
  wide$rule <- .gauss_hermite_nodes(511L)
  check(wide, 5L, allowance = 1e-6)
  # A step normalizer without a direct value (cancelling weights).
  cancelling <- cases$singleton
  cancelling$omega <- c(1e-10, 1, 1e-10)
  check(cancelling, 7L, allowance = 1e-6)
  # A context scale outside the double range.
  check(case, 8L, log_D = rep(-800, nrow(case$means)), allowance = 1e-6)
  # Every context scale far below the working range (supplied denominators far
  # above the raw A): the original path keeps small positive values, which the
  # double path would zero in absolute units.
  raw <- as.double(.star_lean_call(case)$compact_log_normalizers)
  tiny <- check(case, 8L, log_D = raw + 700, allowance = 0)
  expect_true(all(tiny$density > 0))
  check(case, 8L, log_D = raw + 700, allowance = 1e-310)
  # A failure after row evaluation: with residual SD 2^-500 and context weight
  # 2^600 the double path's error bound overflows in the final checks, while
  # the original path returns an available result. The retry must return that
  # result complete (omission and compression attributes included).
  late <- list(means = matrix(0, 1L, 2L), covariance = diag(2^-1000, 2L), sei = c(1, 1),
    omega = 1, z_lower = -Inf, z_upper = Inf, sign = 1L, context_log_weights = 600 * log(2),
    rule = list(nodes = 0, log_weights = 0), z = 1)
  late_original <- check(late, 9L, log_D = 0)
  expect_true(late_original$available)
})


test_that("rows the double planner declines use the original row evaluator", {

  case <- .star_lean_cases()$negative
  original <- .star_lean_call(case, allowance = 1e-6, lean = FALSE)
  peak <- max(original$density)
  # A grid shorter than 16 points and a zero allowance take the original
  # evaluator for every row, from the double coefficients.
  for (grid in list(seq(-2, 3, length.out = 10L), case$z)) {
    short <- case
    short$z <- grid
    lean <- .star_lean_call(short, allowance = if (length(grid) < 16L) 1e-6 else 0)
    legacy <- .star_lean_call(short, allowance = if (length(grid) < 16L) 1e-6 else 0, lean = FALSE)
    expect_identical(attr(lean, "lean_status"), 0L)
    expect_identical(.star_lean_rows(lean), rep(2L, ncol(case$means)))
    expect_lt(max(abs(lean$density - legacy$density)) / peak, 1e-12)
    expect_gte(as.double(lean$compression_error), as.double(legacy$compression_error))
  }
  # The same grid with an allowance takes the linear plan.
  planned <- .star_lean_call(case, allowance = 1e-6)
  expect_identical(.star_lean_rows(planned), rep(1L, ncol(case$means)))
})


test_that("the step normalizers keep the original path's batches", {

  # The original path routes the normalizers of each common node as one batch;
  # here one batch fails the direct telescoped check (cancelling weights at an
  # extreme cutoff) and only that batch moves to the per-node form. Batching
  # every node of a row together would move the whole row and change the rule.
  case <- .star_lean_cases()$singleton
  case$means <- matrix(c(0x1.10d9316ebfffep+51, 0x1.6bcc41e8ffff6p+51, 0x1.3e52b9abdfff8p+51,
    0x1.c6bf52633fff4p+51, 0x1.9945ca261fff5p+51, 0x1.10d9316ebfff9p+51), 1L)
  case$context_log_weights <- 0
  case$omega <- c(0x1.0607016110df5p-26, 1)
  center <- 8e15
  case$z_lower <- c(center, -Inf)
  case$z_upper <- c(Inf, center)
  case$z <- center + seq(-2, 8, length.out = 41L)
  case$z <- case$z[case$z >= center]
  lean <- .star_lean_call(case)
  legacy <- .star_lean_call(case, lean = FALSE)
  expect_identical(attr(lean, "lean_status"), 0L)
  expect_true(lean$available)
  expect_lt(max(abs(lean$density - legacy$density)), 1e-12 * max(legacy$density))
  expect_lt(abs(as.double(lean$compact_log_normalizers) - as.double(legacy$compact_log_normalizers)), 1e-13)
})


test_that("small selection weights keep the positive grid values of the original path", {

  # Equal weights of 2^-200: the grid weight multiplies the point's sum once,
  # in extended precision, so terms of order 2^-1000 survive to a normal result.
  case <- .star_lean_cases()$one_group
  case$omega[] <- 2^-200
  case$means <- matrix(0, 128L, length(case$sei))
  case$means[128L, ] <- 3 * case$sei
  case$context_log_weights <- rep(-log(128), 128L)
  case$rule <- list(nodes = 0, log_weights = 0)
  case$covariance <- diag(case$sei^2)
  case$z <- seq(40.4, 41.5, length.out = 30L)
  lean <- .star_lean_call(case, allowance = 1e-9)
  legacy <- .star_lean_call(case, allowance = 1e-9, lean = FALSE)
  exact <- .star_lean_call(case, allowance = 0, lean = FALSE)
  expect_identical(attr(lean, "lean_status"), 0L)
  expect_identical(.star_lean_rows(lean), rep(1L, length(case$sei)))
  expect_gt(sum(legacy$density > 0), 0L)
  expect_identical(lean$density > 0, legacy$density > 0)
  error <- as.double(lean$compression_error)
  expect_lte(max(abs(lean$density - legacy$density)), error)
  expect_lte(max(abs(lean$density - exact$density)), error)
})


test_that("underflowed coefficients on the original row evaluator are charged as omitted mass", {

  # The second context's weight puts its coefficients below 2^-1000; with a
  # zero allowance every row uses the original evaluator, which receives them
  # as zeros. Their mass and density must be covered by the reported bounds.
  case <- .star_lean_cases()$one_group
  case$context_log_weights <- c(0, -700, -Inf, -Inf)
  case$means[1L, ] <- 45
  case$means[2L, ] <- 0
  case$z <- 0
  lean <- .star_lean_call(case)
  legacy <- .star_lean_call(case, lean = FALSE)
  oracle <- .star_lean_oracle(case)
  expect_identical(attr(lean, "lean_status"), 0L)
  expect_identical(.star_lean_rows(lean), rep(2L, length(case$sei)))
  expect_gt(legacy$density, 0)
  dropped <- oracle$coefficient_mass[2L] * max(case$omega)
  expect_gt(dropped, 0)
  expect_gte(attr(lean$compression_error, "omitted_mass_error"), dropped)
  expect_identical(attr(legacy$compression_error, "omitted_mass_error"), 0)
  expect_lte(abs(lean$density - legacy$density), as.double(lean$compression_error))
})


test_that("the kernels' lanes give the same plans and components", {

  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  caps <- c(0L, 1L, 2L)
  # The reviewer's planner boundary: 97 equal means and coefficients from
  # std::mt19937_64(128) as 0.1 + (draw %% 1e7) * 1e-7.
  draws <- c(7268880, 5329942, 6764201, 9590953, 1961225, 9688901, 3718774, 155094, 2973475,
    3131257, 4311293, 5882855, 3666695, 1762085, 3570154, 3409717, 7007040, 6218103, 6907999,
    4653293, 8814930, 4429866, 3187693, 1083042, 8424046, 2644495, 6431470, 7219983, 385556,
    3251494, 1128412, 2100420, 6396241, 1919782, 3631919, 5014369, 2408892, 7705069, 4564919,
    638590, 9404408, 4725695, 1129199, 751134, 8369249, 7313238, 9004894, 4793143, 124054,
    8927149, 1029760, 7056692, 1422119, 1698265, 3497004, 559644, 9066593, 3898083, 2311461,
    4345672, 5320587, 9443535, 343578, 1156157, 615296, 8214617, 4921193, 988824, 9168640,
    2164743, 3274277, 826518, 6988368, 1759952, 4371811, 2654035, 2931076, 3557420, 7111139,
    7953623, 6684140, 2568028, 3369676, 9844655, 9635527, 2191227, 467922, 4591315, 7602574,
    640665, 9618821, 9252980, 2567579, 2143139, 6057968, 2853920, 6194489)
  coefficient <- 0.1 + draws * 1e-7
  mean <- rep(0, length(coefficient))
  # The plan under the current cap, after checking that its moment runs ran in
  # the body of the cap's lane (`lanes`, set by the bodies that ran).
  plan <- function(allowance) {
    result <- .Call("RoBMA_selnorm_linear_plan", mean, coefficient, c(1, allowance, 4e-15, 2^-999),
      PACKAGE = "RoBMA")
    expect_identical(attr(result, "lanes"), attr(.star_lean_lanes(), "lane"))
    as.vector(result)
  }
  across <- function(allowance) {
    lapply(caps, function(cap) {
      .star_lean_lanes(cap)
      plan(allowance)
    })
  }
  for (allowance in 1.53413177208916195e-11 * c(1 - 2^-52, 1, 1 + 2^-52)) {
    plans <- across(allowance)
    for (other in plans[-1L]) expect_identical(other, plans[[1L]])
  }
  # The scalar lane's own boundary, by bisection, decides the same in every lane.
  .star_lean_lanes(2L)
  low <- 0
  high <- 1e-6
  repeat {
    middle <- (low + high) / 2
    if (middle <= low || middle >= high) break
    if (plan(middle)[[1L]] == 1) high <- middle else low <- middle
  }
  expect_identical(vapply(across(low), `[[`, 0, 1L), c(0, 0, 0))
  expect_identical(vapply(across(high), `[[`, 0, 1L), c(1, 1, 1))
  # The star fixtures: one evaluator per row, the same components and curves.
  for (case in .star_lean_cases()) {
    for (bounded in if (length(case$omega) == 2L) c(FALSE, TRUE) else FALSE) {
      .star_lean_lanes(0L)
      peak <- max(.star_lean_call(case, bounded = bounded)$density)
      for (allowance in c(0, 1e-6 * peak)) {
        runs <- lapply(caps, function(cap) {
          .star_lean_lanes(cap)
          .star_lean_call(case, allowance = allowance, bounded = bounded)
        })
        for (run in runs) {
          expect_identical(attr(run, "lean_status"), 0L)
          expect_identical(.star_lean_rows(run), .star_lean_rows(runs[[1L]]))
          expect_identical(run$mixture_components, runs[[1L]]$mixture_components)
          expect_lt(max(abs(run$density - runs[[1L]]$density)), 1e-13 * peak)
        }
      }
    }
  }
})


test_that("child locations round as the original path's in every lane", {

  # The original path forms a child location as mean + loading * node, which a
  # contracting build (FMA) fuses; each lane must form the same double. With a
  # node of 1e16 (mean = -loading * node) or a nearly singular covariance, one
  # unit in the last place of a location moves the curve visibly.
  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  for (inputs in list(c(.6, 1e16), c(1 - 2^-49, pi))) {
    rho <- inputs[1L]
    node <- inputs[2L]
    geometry <- .Call("RoBMA_selnorm_covariance_envelope_components", c(1, rho, 1), c(1, 1), FALSE,
      PACKAGE = "RoBMA")
    expect_identical(geometry$groups, 1L)
    case <- list(means = matrix(-geometry$loading[, 1L] * node, 1L),
      covariance = matrix(c(1, rho, rho, 1), 2L), sei = c(1, 1), omega = 1, z_lower = -Inf,
      z_upper = Inf, sign = 1L, context_log_weights = 0, rule = list(nodes = node, log_weights = 0),
      z = c(-1, 0, 1) * geometry$residual_sd[1L])
    original <- .star_lean_call(case, lean = FALSE)
    peak <- max(original$density)
    for (cap in c(0L, 2L)) {
      .star_lean_lanes(cap)
      lean <- .star_lean_call(case)
      expect_identical(attr(lean, "lean_status"), 0L)
      expect_lt(max(abs(lean$density - original$density)), 1e-12 * peak)
    }
  }
})


test_that("the star lanes require every CPU feature their kernels use", {

  features <- c("avx512f", "avx512dq", "avx512vl", "avx2", "fma")
  requirements <- function(flags) {
    stats::setNames(.Call("RoBMA_selnorm_star_requirements", flags, PACKAGE = "RoBMA"),
      c("avx512", "avx2"))
  }
  all <- stats::setNames(rep(TRUE, length(features)), features)
  expect_identical(requirements(all), c(avx512 = TRUE, avx2 = TRUE))
  for (feature in features) {
    flags <- all
    flags[feature] <- FALSE
    expect_identical(requirements(flags),
      c(avx512 = FALSE, avx2 = !feature %in% c("avx2", "fma")))
  }
  expect_identical(requirements(stats::setNames(rep(FALSE, length(features)), features)),
    c(avx512 = FALSE, avx2 = FALSE))
})


test_that("the lane cap changes only the star kernels", {

  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  # The older tail helper behind the likelihood's step normalizers
  # (SelNormDoubleProducts), on central scores where its scalar and vector
  # lanes round differently (unless the build fuses the scalar lane's Horner
  # steps too), keeps the CPU's lane at every cap.
  x <- seq(-.65, .65, length.out = 25001L)
  tail <- function(scalar = FALSE) .Call("RoBMA_selnorm_normal_upper_tail", x, scalar, PACKAGE = "RoBMA")
  .star_lean_lanes(0L)
  automatic <- tail()
  if (.star_lean_tail_vector() && !.test_fused_multiply_add()) {
    expect_false(identical(tail(scalar = TRUE), automatic))
  }
  for (cap in 1:2) {
    .star_lean_lanes(cap)
    expect_identical(tail(), automatic)
  }
  # The setter takes one plain number and leaves the cap unchanged otherwise.
  .star_lean_lanes(1L)
  for (bad in list(factor("2"), structure(2, class = "cap"), 3L, -1, .5, NA_real_, c(1L, 2L), "0", TRUE)) {
    expect_error(.Call("RoBMA_selnorm_star_lanes", bad, PACKAGE = "RoBMA"), "must be one of")
    expect_identical(as.integer(.star_lean_lanes()), 1L)
  }
})


test_that("the lane cap selects the star lanes of the build's architecture", {

  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  # The lane a star call uses under `cap`: set it, then restore the cap it replaced.
  lane_at <- function(cap) attr(.star_lean_lanes(.star_lean_lanes(cap)), "lane")
  lanes <- vapply(0:2, lane_at, 0L)
  # The build reports whether its target is AArch64 with Advanced SIMD (the
  # compiler's macros, apart from the lane guards). Such a build (GCC or clang)
  # has the NEON lane, used at caps 0 and 1; an AArch64 target without
  # Advanced SIMD uses the scalar lane. x86-64 builds have no NEON lane and use
  # AVX-512 (GCC builds only), AVX2 or scalar by the CPU; a clang build reports
  # no AVX-512 lane on any CPU.
  simd <- attr(previous, "advanced_simd")
  expect_type(simd, "logical")
  expect_identical(isTRUE(attr(previous, "neon")), simd)
  if (simd) expect_true(.star_lean_aarch64())
  if (.star_lean_aarch64()) {
    expect_false(isTRUE(attr(previous, "avx2")) || isTRUE(attr(previous, "avx512")))
    expect_identical(lanes, if (simd) c(3L, 3L, 0L) else c(0L, 0L, 0L))
  } else {
    avx2 <- isTRUE(attr(previous, "avx2"))
    automatic <- if (isTRUE(attr(previous, "avx512"))) 2L else if (avx2) 1L else 0L
    expect_identical(lanes, c(automatic, if (avx2) 1L else 0L, 0L))
  }
})


test_that("the shared grid kernel evaluates the same points in every lane", {

  supported <- .star_lean_supported()
  sei <- .7
  sd <- .45
  grid <- function(z, weight, first, last, center, coefficient, lane, accum = numeric(length(z))) {
    .Call("RoBMA_selnorm_star_grid", as.double(z), as.double(weight), c(first, last, sei, center, sd),
      as.double(coefficient), as.double(accum), as.integer(lane), PACKAGE = "RoBMA")
  }
  # A point's value in plain R: the polynomial in Horner form times exp(-t^2/2).
  # Its scale for the comparison: the same with absolute coefficients and |t|.
  reference <- function(z, center, coefficient, absolute = FALSE) {
    t <- (z * sei - center) / sd
    if (absolute) {
      t <- abs(t)
      coefficient <- abs(coefficient)
    }
    value <- coefficient[8L]
    for (k in 7:1) value <- value * t + coefficient[k]
    value * exp(-t^2 / 2)
  }
  center <- .8
  # 37 points leave a short last pack in every vector width; every third point
  # has no weight and is neither evaluated nor listed.
  z <- seq(-3, 9, length.out = 37L)
  weight <- rep(c(1, .25, 0), length.out = length(z))
  start <- seq(-1, 1, length.out = length(z))
  cases <- list(
    # A positive polynomial with one point at t = 0: every weighted point is evaluated.
    positive = list(z = c(z[-1L], center / sei), coefficient = c(1, .2, .3, .05, .02, 4e-3, 1e-3, 1e-5)),
    # A polynomial negative on part of the grid: those points are listed.
    negative = list(z = z, coefficient = c(.1, -1, 1, 0, 0, 0, 0, 0)),
    # Beyond the Cephes range of the ordinate (|t| > 37.5193): a tail-only grid.
    tail = list(z = seq(30, 40, length.out = 37L), coefficient = c(1, .2, .3, .05, .02, 4e-3, 1e-3, 1e-5)),
    # A subnormal leading coefficient: no Horner step is normal.
    subnormal = list(z = z, coefficient = c(1, 0, 0, 0, 0, 0, 0, 1e-310))
  )
  for (case in cases) {
    runs <- lapply(supported, function(lane) grid(case$z, weight, 0, length(case$z), center,
      case$coefficient, lane, accum = start))
    # Each call ran the kernel body of the lane it asked for.
    expect_identical(lapply(runs, `[[`, "lanes"), as.list(supported))
    scalar <- runs[[1L]]
    weighted <- which(weight > 0) - 1L
    # Every weighted point is either added or listed, never both.
    fresh <- grid(case$z, weight, 0, length(case$z), center, case$coefficient, 0L)
    expect_identical(fresh$pending, scalar$pending)
    added <- which(fresh$accum != 0) - 1L
    expect_setequal(c(added, scalar$pending), weighted)
    expect_length(intersect(added, scalar$pending), 0L)
    expect_identical(scalar$accum[weight == 0], start[weight == 0])
    expect_identical(scalar$accum[scalar$pending + 1L], start[scalar$pending + 1L])
    value <- reference(case$z, center, case$coefficient)
    envelope <- reference(case$z, center, case$coefficient, absolute = TRUE)
    if (length(added)) {
      expect_lt(max(abs((fresh$accum - value)[added + 1L]) / envelope[added + 1L]), 1e-13)
    }
    # A score is fma(z, sei, -center) / sd: correctly rounded in the vector
    # lanes (hardware FMA) and in the scalar lane where its std::fma is (glibc,
    # Apple's libm, hardware FMA; not MinGW's software fma, whose error the
    # cancellation in z * sei - center amplifies: at these points the scalar
    # scores stay within 2^-51 relative, but no bound in ulps holds in general,
    # see the routing fixtures below).
    scores <- vapply(case$z, function(x) .star_lean_exact_fma(x, sei, -center), 0) / sd
    exact_fma <- identical(scalar$scores, scores)
    expect_true(exact_fma || .Platform$OS.type == "windows")
    for (run in runs[-1L]) {
      # Every lane then forms the same scores and, away from the guards'
      # thresholds (pinned below), routes the same points: the same points
      # added (nonzero increments) and the same pending points.
      # Only the sums differ, in the last bits, through the Gaussian ordinate (a
      # compensated square in the vector lanes, Cody's split in the scalar one).
      expect_identical(run$scores, scores)
      if (exact_fma) {
        expect_identical(run$scores, scalar$scores)
      } else {
        expect_lt(max(abs(run$scores - scalar$scores) / pmax(abs(scores), 2^-1022)), 2^-51)
      }
      expect_identical(run$pending, scalar$pending)
      added_here <- grid(case$z, weight, 0, length(case$z), center, case$coefficient, run$lanes)$accum != 0
      expect_identical(which(added_here) - 1L, added)
      expect_lt(max(abs(run$accum - scalar$accum) / pmax(abs(scalar$accum), 1)), 1e-14)
      expect_identical(run[c("accum", "pending", "scores")], runs[[length(runs)]][c("accum", "pending", "scores")])
    }
    # A point's result does not depend on the pack it falls in.
    for (lane in seq_along(supported)) {
      for (split in c(1L, 3L, 5L, 18L, 36L)) {
        left <- grid(case$z, weight, 0, split, center, case$coefficient, supported[lane], accum = start)
        both <- grid(case$z, weight, split, length(case$z), center, case$coefficient, supported[lane],
          accum = left$accum)
        expect_identical(both$accum, runs[[lane]]$accum)
        expect_identical(c(left$pending, both$pending), runs[[lane]]$pending)
        expect_identical(c(left$lanes, both$lanes), rep(supported[lane], 2L))
      }
    }
  }
  expect_length(grid(cases$tail$z, weight, 0, 37, center, cases$tail$coefficient, 0L)$pending, 25L)
  expect_length(grid(cases$subnormal$z, weight, 0, 37, center, cases$subnormal$coefficient, 0L)$pending, 25L)
  expect_gt(length(grid(cases$negative$z, weight, 0, 37, center, cases$negative$coefficient, 0L)$pending), 0L)
  expect_length(grid(cases$positive$z, weight, 0, 37, center, cases$positive$coefficient, 0L)$pending, 0L)

  # Routing at a guard's threshold, where a last-bit difference between lanes
  # can move a point. One weighted point, the constant polynomial c0: the point
  # is either added (accum becomes c0 times the lane's ordinate) or pending
  # (listed for the scalar evaluation, accum unchanged).
  route <- function(z, scale, shift, divisor, c0, lane) {
    .Call("RoBMA_selnorm_star_grid", z, 1, c(0, 1, scale, shift, divisor), c(c0, rep(0, 7)), 0,
      as.integer(lane), PACKAGE = "RoBMA")
  }
  ordinate <- function(z, scale, shift, divisor, lane) {
    .Call("RoBMA_selnorm_star_ordinates", z, c(scale, shift, divisor), as.integer(lane), PACKAGE = "RoBMA")
  }
  # The score guard (|t| <= 37.5193) after an affine cancellation: z * sei
  # nearly cancels center, and sd scales the remainder to the cut. The
  # correctly rounded score, -0x1.2c27902362b6bp+5 (-37.519318), is beyond the
  # cut: the vector lanes, whose hardware FMA gives it, list the point.
  z_cut <- 0x1.0fb88fd255388p+3
  sei_cut <- 0x1.ba8f22fe9de15p+2
  center_cut <- 0x1.d5bc958e416d2p+5
  sd_cut <- 0x1.67cec65646a39p-60
  score_cut <- .star_lean_exact_fma(z_cut, sei_cut, -center_cut) / sd_cut
  expect_identical(score_cut, -0x1.2c27902362b6bp+5)
  runs <- lapply(supported, function(lane) route(z_cut, sei_cut, center_cut, sd_cut, 1, lane))
  expect_identical(lapply(runs, `[[`, "lanes"), as.list(supported))
  for (run in runs[-1L]) {
    expect_identical(run$scores, score_cut)
    expect_identical(run$pending, 0L)
    expect_identical(run$accum, 0)
  }
  # The scalar lane's score is its std::fma's. The scalar ordinate entry forms
  # the same score outside the grid kernel: the grid's scalar score must equal
  # it, and the expected route follows from that independent value, not from
  # the output under test.
  scalar <- runs[[1L]]
  scalar_ordinate <- ordinate(z_cut, sei_cut, center_cut, sd_cut, 0L)
  expect_identical(scalar$scores, scalar_ordinate$t)
  exact_fma <- identical(scalar_ordinate$t, score_cut)
  expect_true(exact_fma || .Platform$OS.type == "windows")
  if (!exact_fma) {
    # MinGW's library fma (Rtools 4.5, a build without FMA in its target)
    # splits both factors into 26-bit halves and rounds -center plus the high
    # product and the sum of the cross products separately. The cancellation
    # amplifies that rounding to 4.6e-6 of the score: -0x1.2c2735113e75p+5
    # (-37.519144), inside the cut.
    expect_identical(scalar_ordinate$t, -0x1.2c2735113e75p+5)
  }
  if (abs(scalar_ordinate$t) <= 37.5193) {
    # Inside the cut the scalar lane adds the point (c0 times its own
    # ordinate there) that the vector lanes list.
    expect_identical(scalar$pending, integer())
    expect_gt(scalar$accum, 0)
    expect_identical(scalar$accum, scalar_ordinate$ordinate)
  } else {
    # Beyond it (a correctly rounded std::fma) it lists the point as well.
    expect_identical(scalar$pending, 0L)
    expect_identical(scalar$accum, 0)
  }
  # The same fixture with the divisor times 32 puts every lane's score inside
  # the cut (-1.17, at |z * sei| / sd = 1.5e18), where each lane adds the point
  # with its own ordinate. Every vector lane forms the correctly rounded score.
  # The scalar lane forms it where its std::fma is correctly rounded. A Windows
  # build that does not contract (no FMA in its target, R's default there)
  # calls MinGW's library fma, whose score error plotting.md bounds by
  # 6u|t| + 2^-23 u |z * sei| / sd: the scalar score must lie within that bound
  # and beyond 6u|t| (the amplified term is present), so this fails if that fma
  # becomes correctly rounded and the contract needs revising. The sums are not
  # compared: the scores differ.
  sd_interior <- 32 * sd_cut
  score_interior <- .star_lean_exact_fma(z_cut, sei_cut, -center_cut) / sd_interior
  expect_identical(score_interior, -0x1.2c27902362b6bp+0)
  for (lane in supported) {
    run <- route(z_cut, sei_cut, center_cut, sd_interior, 1, lane)
    lane_ordinate <- ordinate(z_cut, sei_cut, center_cut, sd_interior, lane)
    expect_identical(run$lanes, lane)
    expect_identical(run$scores, lane_ordinate$t)
    expect_identical(run$pending, integer())
    expect_identical(run$accum, lane_ordinate$ordinate)
    if (lane != 0L) expect_identical(run$scores, score_interior)
  }
  scalar_interior <- ordinate(z_cut, sei_cut, center_cut, sd_interior, 0L)$t
  if (.Platform$OS.type == "windows" && !.test_fused_multiply_add()) {
    u <- 2^-53
    miss <- abs(scalar_interior - score_interior)
    expect_gt(miss, 6 * u * abs(score_interior))
    expect_lte(miss, 6 * u * abs(score_interior) + 2^-23 * u * abs(z_cut * sei_cut) / sd_interior)
  } else {
    expect_identical(scalar_interior, score_interior)
  }
  # The final product guard (c0 times the ordinate positive and finite) at
  # identical scores: t = 0x1.499999999999ap+3 exactly in every lane (sei 1,
  # center 0, sd 1) and c0 = 0x1.71126dfc8a486p-999, whose product with the
  # ordinate lies within 2e-16 relative of 2^-1075, the midpoint between zero
  # and the smallest subnormal. The scalar lane's ordinate (Cody's split; the
  # same bits unfused, contracted within expressions as clang does and across
  # statements as GCC with FMA does) is 0x1.6323aec475cfbp-77: the product
  # rounds to zero and the point is pending. The vector lanes' ordinate (the
  # compensated square with explicit fused operations) is one ulp larger: the
  # product rounds to 2^-1074 and the point is added. NEON performs the same
  # operations as AVX2, so it is expected to add the point as well.
  t_floor <- 0x1.499999999999ap+3
  c0_floor <- 0x1.71126dfc8a486p-999
  for (lane in supported) {
    run <- route(t_floor, 1, 0, 1, c0_floor, lane)
    expect_identical(run$lanes, lane)
    expect_identical(run$scores, t_floor)
    if (lane == 0L) {
      expect_identical(ordinate(t_floor, 1, 0, 1, lane)$ordinate, 0x1.6323aec475cfbp-77)
      expect_identical(run$pending, 0L)
      expect_identical(run$accum, 0)
    } else {
      expect_identical(ordinate(t_floor, 1, 0, 1, lane)$ordinate, 0x1.6323aec475cfcp-77)
      expect_identical(run$pending, integer())
      expect_identical(run$accum, 2^-1074)
    }
  }
  .star_lean_skip_missing(supported)
})


test_that("coefficient emission and Gaussian ordinates run the requested lane's body", {

  supported <- .star_lean_supported()
  emit <- function(scale, product, factor, lane) {
    .Call("RoBMA_selnorm_star_emit", as.double(scale), as.double(product), as.double(factor), as.integer(lane),
      PACKAGE = "RoBMA")
  }
  # Thirteen coefficients leave a short last pack in every vector width; five
  # fall below the double path's underflow limit (2^-1000: two products of
  # order 2^-1009, 5e-305, an exact zero) or are not a number, and become
  # counted zeros. The emitted value is the same two IEEE operations in R.
  scale <- c(1, .5, 2^-990, 3, 1e-300, 1, .25, 7, 1, 2, NaN, 1, 2^-500)
  product <- c(.3, .7, 2^-20, .1, 1e-5, 0, .9, .2, .4, .6, 1, .8, 2^-510)
  factor <- c(.6, .7, .5, .3, .2, .1, .9, .4, .8, .5, .5, .3, .5)
  expected <- scale * (product / factor)
  kept <- !is.na(expected) & expected >= 2^-1000
  expect_identical(sum(!kept), 5L)
  for (lane in supported) {
    out <- emit(scale, product, factor, lane)
    expect_identical(out$lanes, lane)
    expect_identical(out$target, ifelse(kept, expected, 0))
    expect_identical(out$small, as.double(sum(!kept)))
    for (split in c(1L, 5L, 9L)) {
      expect_identical(emit(scale[1:split], product[1:split], factor[1:split], lane)$target, out$target[1:split])
    }
  }
  # Ordinates exp(-t^2 / 2) at t = fma(z, 0.7, -0.8) / 0.45: across the
  # ordinate's range, beyond its Cephes cut (|t| > 37.5193: the library
  # exponential, a normal value at t = 37.6 and zeros farther out) and at
  # t = 0. The scores are correctly rounded in the vector lanes and in the
  # scalar lane where its std::fma is (see the grid test); every lane keeps the
  # ordinate within 16 unit roundoffs, so two lanes differ by at most 32.
  ordinates <- function(z, lane) {
    .Call("RoBMA_selnorm_star_ordinates", as.double(z), c(.7, .8, .45), as.integer(lane), PACKAGE = "RoBMA")
  }
  z <- c(seq(-3, 9, length.out = 30L), 25, (37.6 * .45 + .8) / .7, 26, -24, 40, .8 / .7, 1e3)
  scores <- vapply(z, function(x) .star_lean_exact_fma(x, .7, -.8), 0) / .45
  runs <- lapply(supported, function(lane) ordinates(z, lane))
  expect_identical(lapply(runs, `[[`, "lanes"), as.list(supported))
  exact_fma <- identical(runs[[1L]]$t, scores)
  expect_true(exact_fma || .Platform$OS.type == "windows")
  inside <- abs(scores) <= 37.5193
  expect_identical(which(!inside), c(32:35, 37L))
  expect_gt(runs[[1L]]$ordinate[[32L]], 0)
  expect_identical(runs[[1L]]$ordinate[c(33:35, 37L)], c(0, 0, 0, 0))
  for (i in seq_along(supported)) {
    run <- runs[[i]]
    if (supported[i] > 0L || exact_fma) expect_identical(run$t, scores)
    expect_lt(max(abs(run$ordinate / exp(-scores^2 / 2) - 1)[inside & abs(scores) < 4]), 1e-14)
    expect_lt(max(abs(run$ordinate / runs[[1L]]$ordinate - 1)[inside]), 32 * 2^-53 * if (exact_fma) 1 else 2^10)
    for (split in c(1L, 3L, 30L)) {
      expect_identical(ordinates(z[1:split], supported[i])$ordinate, run$ordinate[1:split])
    }
  }
  for (run in runs[-1L]) expect_identical(run, utils::modifyList(runs[[length(runs)]], list(lanes = run$lanes)))
  .star_lean_skip_missing(supported)
})


test_that("the row normalizer kernel gives the original batch values in every lane", {

  supported <- .star_lean_supported()
  run <- function(nodes, case, lane) {
    .Call("RoBMA_selnorm_star_normalizers", as.double(nodes),
      as.double(c(case$base, case$loading, case$sd, case$sei, case$sign, case$bounded)), as.double(case$omega),
      as.double(case$lower), as.double(case$upper), as.integer(lane), PACKAGE = "RoBMA")
  }
  two <- list(omega = c(1, .4), lower = c(1.959964, -Inf), upper = c(Inf, 1.959964))
  four <- list(omega = c(1, .7, .5, .3), lower = c(2.326348, 1.959964, 1.644854, -Inf),
    upper = c(Inf, 2.326348, 1.959964, 1.644854))
  row <- list(base = .3, loading = .1, sd = .2, sei = .15, sign = 1, bounded = 1)
  cases <- list(
    # The CDF table interior of the bounded two-bin route.
    table = c(two, row),
    # Scores beyond the table (|score| < 8: the ordinary tail) and |score| >= 8 (step values).
    wide = c(two, utils::modifyList(row, list(loading = 1))),
    # The larger weight below the cutoff, and a negative effect direction.
    reversed = c(utils::modifyList(two, list(omega = c(.4, 1))), utils::modifyList(row, list(loading = .6))),
    negative = c(two, utils::modifyList(row, list(sign = -1, base = -.3, loading = .6))),
    # The telescoped batch: two bins without the bounded CDF, and four bins.
    unbounded = c(two, utils::modifyList(row, list(bounded = 0, loading = .6))),
    multi = c(four, utils::modifyList(row, list(bounded = 0, loading = .6)))
  )
  fused <- .test_fused_multiply_add()
  for (order in c(7L, 15L, 31L)) {
    nodes <- .gauss_hermite_nodes(order)$nodes
    for (case in cases) {
      runs <- lapply(supported, function(lane) run(nodes, case, lane))
      # Each call ran the kernel body of the lane it asked for.
      expect_identical(lapply(runs, `[[`, "lanes"), as.list(supported))
      scalar <- runs[[1L]]
      expect_false(is.null(scalar$star))
      expect_false(is.null(scalar$original))
      # The original path's location expression; a contracting build fuses it.
      if (!fused) expect_identical(scalar$location, case$base + case$loading * nodes)
      # The scalar lane is the original routine's arithmetic (a contracting build
      # may fuse the original's table Horner steps, which every star lane rounds).
      if (fused) {
        expect_lt(max(abs(scalar$star / scalar$original - 1)), 1e-14)
      } else {
        expect_identical(scalar$star, scalar$original)
      }
      for (other in runs[-1L]) {
        expect_identical(other$location, scalar$location)
        # The vector lanes' rational tail stands for the library erfc outside the table.
        expect_lt(max(abs(other$star / scalar$star - 1)), 1e-14)
        expect_identical(other$star, runs[[length(runs)]]$star)
      }
      # A node's value does not depend on the batch around it.
      for (lane in seq_along(supported)) {
        part <- run(nodes[1:5], case, supported[lane])
        expect_identical(part$star, runs[[lane]]$star[1:5])
        expect_identical(part$lanes, supported[lane])
      }
      # A vector pack with a non-finite location goes to the scalar body.
      if (case$bounded == 1) {
        for (lane in supported[-1L]) {
          broken <- run(c(nodes, NaN), case, lane)
          expect_null(broken$star)
          expect_identical(broken$lanes, c(0L, lane))
        }
      }
    }
  }
  # A route without a direct value fails in both routines.
  none <- run(.gauss_hermite_nodes(7L)$nodes, utils::modifyList(cases$multi, list(omega = c(1e-10, 1, 1e-10, 1e-10))),
    0L)
  expect_identical(is.null(none$star), is.null(none$original))
  .star_lean_skip_missing(supported)
})


test_that("the star normalizer lanes are identical where their primitives are", {

  # The bounded two-bin route evaluates the CDF table (|score| < 6) and, under
  # its weight guard, the step value (|score| >= 8) with the same operations in
  # every lane. The telescoped
  # batch evaluates the older rational tail, whose scalar and vector
  # instantiations round differently (separately rounded or fused Horner steps,
  # Cody's split or the compensated square), so there AVX2 and AVX-512 agree bit
  # for bit and the scalar lane only to a few units in the last place.
  supported <- .star_lean_supported()
  run <- function(x, lane, bounded, last) {
    .Call("RoBMA_selnorm_star_normalizers", x, c(0, 1, 1, 1, 1, bounded), c(1, last), c(0, -Inf), c(Inf, 0),
      as.integer(lane), PACKAGE = "RoBMA")
  }
  # Scores -x: the central region of the rational tail densely, then the whole range.
  x <- c(seq(-.65, .65, length.out = 25001L), seq(-40, 40, length.out = 8001L))
  shared <- abs(x) < 6 | abs(x) >= 8
  for (last in c(.2, 1e-8)) {
    bounded <- lapply(supported, function(lane) run(x, lane, 1, last))
    telescoped <- lapply(supported, function(lane) run(x, lane, 0, last))
    expect_identical(lapply(bounded, `[[`, "lanes"), as.list(supported))
    expect_identical(lapply(telescoped, `[[`, "lanes"), as.list(supported))
    for (i in seq_along(supported)) {
      expect_true(telescoped[[i]]$accepted)
      expect_identical(bounded[[i]]$star[shared], bounded[[1L]]$star[shared])
      expect_lt(max(abs(telescoped[[i]]$star / telescoped[[1L]]$star - 1)), 1e-14)
    }
    if (all(1:2 %in% supported)) {
      expect_identical(bounded[[3L]]$star, bounded[[2L]]$star)
      expect_identical(telescoped[[3L]]$star, telescoped[[2L]]$star)
    }
  }
  # The step value's weight guard: with the smaller weight exactly the smallest
  # normal the |score| >= 8 step value is off, so every score outside the table
  # takes the lane's ordinary tail (the scalar lane's library erfc, the vector
  # lanes' rational tail), and the lanes differ in the last bits. Beyond the
  # rational tail's range (score 37.6, 38) its tail is zero: the vector lanes'
  # normalizer equals the smallest normal and fails its check, while the scalar
  # lane, as the original routine, accepts that plus erfc's subnormal tail.
  at_floor <- function(score, lane) run(-score, lane, 1, .Machine$double.xmin)
  for (score in c(8, 22, 37.5, 37.6, 38)) {
    scalar <- at_floor(score, 0L)
    expect_identical(scalar$lanes, 0L)
    expect_identical(scalar$star, scalar$original)
    expect_gt(scalar$star, .Machine$double.xmin)
    for (lane in supported[-1L]) {
      vector <- at_floor(score, lane)
      expect_identical(vector$lanes, lane)
      if (score < 37.6) {
        expect_lt(abs(vector$star / scalar$star - 1), 1e-12)
      } else {
        expect_null(vector$star)
      }
    }
  }
  .star_lean_skip_missing(supported)
})


test_that("the telescoped batch rounds and decides as the original batch routine in every lane", {

  # A build that contracts the original routine's normalizer sum into a fused
  # multiply-add (clang with -ffp-contract=fast and FMA) must fuse the star
  # lanes' sum alike, or a batch at the 1e-8 magnitude check can flip between
  # accepted and moved to the per-node form. Per lane, the star kernel gives the
  # values and the decision of step_normalizer_batch_telescoping in this build.
  supported <- .star_lean_supported()
  run <- function(nodes, omega, lower, lane, loading = 1) {
    .Call("RoBMA_selnorm_star_normalizers", as.double(nodes), c(0, loading, 1, 1, 1, 0), as.double(omega),
      as.double(lower), as.double(c(Inf, lower[-length(lower)])), as.integer(lane), PACKAGE = "RoBMA")
  }
  # A retried batch takes the per-node form, as the original routine does when
  # its own batch declines (its tails are the CPU's vector lane, so lane 0 of a
  # vector CPU can differ there). For lane 0 the original batch runs scalar
  # tails, otherwise the older helpers' vector tails where this build has them
  # (GCC on x86-64: the star AVX2 and AVX-512 lanes' tails, bit for bit) and
  # their scalar tails where it has none (clang on x86-64, AArch64). Where the
  # tails differ from the star lane's in the last bits (Cody's split against
  # the compensated square, separately rounded or fused Horner steps), the
  # values match bit for bit only where a tail is 1 - Q(x) rounded near one
  # (scores near -5.75: Q's last-bit differences, about 1e-24, vanish in that
  # rounding; `exact`), and to 1e-14 elsewhere, with the same decision
  # everywhere. There a vector lane keeps a batch only when every value exceeds
  # 2^-10 of its magnitude and hands every other batch to the scalar body (the
  # original routine): the fixtures near the 1e-8 check are then the original
  # computation bit for bit, and both bodies appear in the trace.
  same_tails <- function(lane) lane == 0L || (lane %in% 1:2 && .star_lean_tail_vector())
  screened <- function(lane) !same_tails(lane)
  # A whole sweep of results is compared at once, every cell as the scalar
  # checks did: the values by one exact comparison of the lists, the bounded
  # relative differences by their largest one.
  field <- function(results, name) lapply(results, `[[`, name)
  same_as_batch <- function(results, lane, exact = TRUE) {
    accepted <- vapply(results, `[[`, NA, "accepted")
    expect_false(anyNA(accepted))
    expect_identical(!vapply(results, function(result) is.null(result[["batch"]]), NA), accepted)
    rerun <- screened(lane) & vapply(results, function(result) {
      identical(result[["lanes"]], c(0L, lane))
    }, NA)
    exactly <- which(accepted & (exact | same_tails(lane) | rerun))
    expect_identical(field(results[exactly], "star"), field(results[exactly], "batch"))
    rounded <- which(accepted & !(exact | same_tails(lane) | rerun))
    if (length(rounded)) {
      expect_lt(max(vapply(results[rounded], function(result) {
        max(abs(result[["star"]] / result[["batch"]] - 1))
      }, 0)), 1e-14)
    }
    if (lane > 0L) {
      declined <- which(!accepted)
      expect_identical(field(results[declined], "star"), field(results[declined], "original"))
    }
  }
  near_check <- function(lane) if (screened(lane)) c(0L, lane) else lane
  two <- c(0, -Inf)
  four <- c(2.326348, 1.959964, 1.644854, -Inf)
  decisions <- logical()
  for (lane in supported) {
    # The reviewer's fixtures: eight locations 5.75, cutoff 0, sd = sei = 1.
    fixtures <- lapply(c(0x1.0af0168000000p-26, 0x1.0af016a000000p-26), function(weight) {
      run(rep(5.75, 8L), c(weight, 1), two, lane)
    })
    expect_identical(field(fixtures, "lanes"), rep(list(near_check(lane)), length(fixtures)))
    same_as_batch(fixtures, lane)
    decisions <- c(decisions, vapply(fixtures, `[[`, NA, "accepted"))
    # Weights across the check's boundary (a rounding of the sum moves it by
    # about 2^-53), full and short packs: every one of the 81 x 2 cells runs,
    # as the step at which the decision flips depends on the build's fusing.
    sweep <- list()
    for (step in -40:40) {
      weight <- 0x1.0af0168000000p-26 + step * 2^-58
      for (nodes in list(rep(5.75, 8L), seq(5.74, 5.76, length.out = 11L))) {
        sweep[[length(sweep) + 1L]] <- run(nodes, c(weight, 1), two, lane)
      }
    }
    expect_identical(field(sweep, "lanes"), rep(list(near_check(lane)), length(sweep)))
    same_as_batch(sweep, lane)
    # Ordinary batches of two and four bins: every lane keeps its own values.
    ordinary <- list()
    for (loading in c(.3, 1, 3)) {
      ordinary <- c(ordinary, list(
        run(seq(-3, 3, length.out = 37L), c(1, .4), two, lane, loading),
        run(seq(-3, 3, length.out = 37L), c(1, .7, .5, .3), four, lane, loading)))
    }
    expect_identical(field(ordinary, "lanes"), rep(list(lane), length(ordinary)))
    same_as_batch(ordinary, lane, exact = FALSE)
  }
  # Without contraction the first fixture fails the check; a fused sum passes it.
  fused <- run(5.75, c(1, 1), two, 0L)$fused_step
  expect_identical(decisions[seq(1L, length(decisions), by = 2L)], rep(fused, length(supported)))
  expect_identical(decisions[seq(2L, length(decisions), by = 2L)], rep(TRUE, length(supported)))
  .star_lean_skip_missing(supported)
})


test_that("a cancelling telescoped batch keeps the original routine's values in every lane", {

  # The reviewer's fixture: a middle bin of width about 2^-31 at z = -0.78 with
  # weight about 6e7 between bins of weight one. The normalizer (about 1.009)
  # is about 1e-8 of its magnitude (about 1e8), so the cancellation amplifies
  # a last-bit difference of the tails a hundred million times. Where the
  # original routine runs the star lane's tails (the scalar lane; GCC x86-64:
  # the vector lanes too) a lane's values are that routine's; where it does not
  # (`screened`: a vector lane under clang or on AArch64) the lane hands such a
  # batch to the scalar body, so every lane gives the original values.
  supported <- .star_lean_supported()
  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  screened <- function(lane) lane > 0L && !.star_lean_tail_vector()
  cuts <- c(-0x1.8f5c28f5c28f7p-1, -0x1.8f5c28f9c28f4p-1)
  omega <- c(1, 0x1.ebee92ca8c98fp+25, 1)
  run <- function(omega, lane) {
    .Call("RoBMA_selnorm_star_normalizers", rep(0, 3L), c(0, 1, 1, 1, 1, 0), as.double(omega),
      c(cuts, -Inf), c(Inf, cuts), as.integer(lane), PACKAGE = "RoBMA")
  }
  # Each lane against the original routine (step_normalizer_product: its batch
  # with this build's tails, else the per-node form; NULL when neither has a
  # direct value), except the scalar lane of a build whose original batch runs
  # vector tails, which matches the batch routine run with scalar tails. A
  # batch a screened lane keeps matches to 2^10 times the tails' difference.
  # A list of results is checked at once, every one as the scalar check did: the
  # values by one exact comparison of the lists, the bounded relative
  # differences by their largest one.
  field <- function(results, name) lapply(results, `[[`, name)
  check <- function(results, lane, kept = FALSE) {
    if (!length(results)) return(invisible())
    accepted <- vapply(results, `[[`, NA, "accepted")
    expect_false(anyNA(accepted))
    expect_identical(!vapply(results, function(result) is.null(result[["batch"]]), NA), accepted)
    if (lane == 0L && .star_lean_tail_vector()) {
      matching <- which(accepted)
      expect_identical(field(results[matching], "star"), field(results[matching], "batch"))
    } else if (kept) {
      expect_true(all(accepted))
      expect_lt(max(vapply(results, function(result) {
        max(abs(result[["star"]] / result[["original"]] - 1))
      }, 0)), 2^10 * 2e-15)
    } else {
      expect_identical(field(results, "star"), field(results, "original"))
    }
  }
  fixture <- lapply(supported, function(lane) run(omega, lane))
  for (i in seq_along(supported)) {
    lane <- supported[i]
    check(fixture[i], lane)
    expect_true(fixture[[i]]$accepted)
    expect_false(is.null(fixture[[i]]$star))
    # An ordinary batch stays in its lane; this one goes to the scalar body
    # where the lane is screened.
    expect_identical(fixture[[i]]$lanes, if (screened(lane)) c(0L, lane) else lane)
    expect_identical(run(c(1, 2, 1), lane)$lanes, lane)
  }
  # The density of the projection, as in the review: two independent rows, a
  # one-point rule repeated 17 times, the narrow bin's midpoint on the grid.
  z <- sort(c(seq(-3, 3, length.out = 41L), mean(cuts)))
  case <- list(means = matrix(0, 1L, 2L), covariance = diag(2L), sei = c(1, 1), omega = omega,
    z_lower = c(cuts, -Inf), z_upper = c(Inf, cuts), sign = 1L, context_log_weights = 0,
    rule = list(nodes = rep(0, 17L), log_weights = rep(log(1 / 17), 17L)), z = z)
  original <- .star_lean_call(case, allowance = 1e-4, lean = FALSE)
  peak <- max(original$density)
  # The lane under `cap`: set it, then restore the cap it replaced.
  lane_at <- function(cap) attr(.star_lean_lanes(.star_lean_lanes(cap)), "lane")
  for (cap in 0:2) {
    .star_lean_lanes(cap)
    lean <- .star_lean_call(case, allowance = 1e-4)
    expect_identical(attr(lean, "lean_status"), 0L)
    # The scalar lane of a build whose original batch runs vector tails differs
    # from it by the amplified tail difference (cap 2, a test and timing switch).
    if (lane_at(cap) == 0L && .star_lean_tail_vector()) next
    # Without the screen a vector lane differs by 7e-9 of peak; the double
    # path's own rounding and the lanes' Gaussian ordinates give 4e-16 here.
    expect_lt(max(abs(lean$density - original$density)), 1e-13 * peak)
  }
  # Sweeps of the middle weight across the 1e-8 check (the review's search:
  # 1 / (1e-8 * (q1 + q2) - (q2 - q1)) for upper tail probabilities q of the
  # cuts, times 1 + d) and across the 2^-10 screen: the original decisions,
  # a kept screened batch within 2^10 times the tails' difference of the
  # original values, and both sides of the check and of the screen reached.
  q <- stats::pnorm(cuts, lower.tail = FALSE)
  limit <- function(ratio) 1 + (1 - ratio) / (ratio * sum(q) - (q[2L] - q[1L]))
  # All 92 steps run in every lane; their results are collected (one list of
  # the lanes' results per step) and checked together below.
  sweep <- list()
  for (ratio in c(1e-8, 2^-10)) {
    # Steps of 2.5e-9 near the check: the amplified tail difference is about
    # 1e-8 of the value there, and pnorm places the limit to about 1e-8.
    steps <- if (ratio == 1e-8) c(-1e-6, seq(-1e-7, 1e-7, by = 2.5e-9), 1e-6) else
      c(-1e-6, -2^-24, -2^-36, -2^-44, 0, 2^-44, 2^-36, 2^-24, 1e-6)
    for (d in steps) {
      weight <- limit(ratio) * (1 + d)
      sweep[[length(sweep) + 1L]] <- lapply(supported, function(lane) run(c(1, weight, 1), lane))
    }
    if (ratio == 1e-8) check_steps <- length(sweep)
  }
  # Every lane that gives the original routine's values decides as it does
  # (all lanes but the scalar one of a build with vector original tails).
  decisions <- lapply(sweep, function(results) {
    vapply(results, `[[`, NA, "accepted")[!(supported == 0L & .star_lean_tail_vector())]
  })
  expect_identical(decisions, lapply(decisions, function(decision) rep(decision[[1L]], length(decision))))
  decided <- vapply(decisions[seq_len(check_steps)], `[[`, NA, 1L)
  kept <- rerun <- 0L
  for (i in seq_along(supported)) {
    lane <- supported[i]
    results <- lapply(sweep, `[[`, i)
    if (!screened(lane)) {
      expect_identical(field(results, "lanes"), rep(list(lane), length(results)))
      check(results, lane)
    } else {
      # A screened lane hands a batch to the scalar body (the lanes `c(0, lane)`
      # of a rerun) or keeps it in its own lane.
      reran <- vapply(results, function(result) identical(result[["lanes"]], c(0L, lane)), NA)
      rerun <- rerun + sum(reran)
      check(results[reran], lane)
      expect_identical(field(results[reran], "star"), field(lapply(sweep[reran], `[[`, 1L), "star"))
      kept <- kept + sum(!reran)
      expect_identical(field(results[!reran], "lanes"), rep(list(lane), sum(!reran)))
      check(results[!reran], lane, kept = TRUE)
    }
  }
  # The first sweep crosses the check; the second crosses the screen.
  expect_true(any(decided) && !all(decided))
  if (any(vapply(supported, screened, NA))) {
    expect_gt(kept, 0L)
    expect_gt(rerun, 0L)
  }
  .star_lean_skip_missing(supported)
})


test_that("the node cache gives a collecting call exactly the node work of a mass-only call", {

  previous <- .star_lean_lanes()
  on.exit(.star_lean_lanes(previous), add = TRUE)
  threads <- RoBMA.get_option("native_threads")
  on.exit(RoBMA.options(native_threads = threads), add = TRUE)
  RoBMA.options(native_threads = 1L)
  cache_new <- function(budget = 2^26) .Call("RoBMA_selnorm_star_node_cache", budget, PACKAGE = "RoBMA")
  # entries, bytes, hits, stores, refusals
  stats <- function(cache) .Call("RoBMA_selnorm_star_node_cache", cache, PACKAGE = "RoBMA")
  for (name in names(.star_lean_cases())) {
    case <- .star_lean_cases()[[name]]
    bounded <- length(case$omega) == 2L
    mass <- case
    mass$context_log_weights[] <- -Inf
    cache <- cache_new()
    stored <- .star_lean_call(mass, bounded = bounded, cache = cache)
    expect_identical(stored, .star_lean_call(mass, bounded = bounded))
    expect_identical(stats(cache)[c(1L, 4L)], c(1, 1))
    peak <- max(.star_lean_call(case, bounded = bounded)$density)
    log_D <- as.double(stored$compact_log_normalizers) + c(0, .3, -.2, .1)
    hits <- 0
    for (D in list(NULL, log_D)) {
      for (allowance in c(0, 1e-6 * peak)) {
        expect_identical(.star_lean_call(case, D, allowance, bounded = bounded, cache = cache),
          .star_lean_call(case, D, allowance, bounded = bounded))
        hits <- hits + 1
        expect_identical(stats(cache)[3L], hits)
      }
    }
    # Every input of the key in turn: a changed value misses and recomputes.
    nudge <- function(x, i = 1L) {
      x[i] <- x[i] * (1 + 2^-52) + (x[i] == 0) * 2^-1074
      x
    }
    changed <- list(
      means = within(case, means <- nudge(means)),
      covariance = within(case, covariance[2L, 1L] <- covariance[1L, 2L] <- covariance[1L, 2L] * (1 + 2^-40)),
      sei = within(case, sei <- nudge(sei)),
      omega = within(case, omega <- nudge(omega, length(omega))),
      cutoff = within(case, { z_lower <- nudge(z_lower); z_upper[2L] <- z_lower[1L] }),
      sign = within(case, sign <- -sign),
      nodes = within(case, rule$nodes <- nudge(rule$nodes, 2L)),
      weights = within(case, rule$log_weights <- nudge(rule$log_weights, 2L)),
      order = within(case, rule <- .gauss_hermite_nodes(length(rule$nodes) + 2L))
    )
    for (other in changed) {
      expect_identical(.star_lean_call(other, allowance = 1e-6 * peak, bounded = bounded, cache = cache),
        .star_lean_call(other, allowance = 1e-6 * peak, bounded = bounded))
      expect_identical(stats(cache)[3L], hits)
    }
    if (bounded) {
      expect_identical(.star_lean_call(case, allowance = 1e-6 * peak, cache = cache),
        .star_lean_call(case, allowance = 1e-6 * peak))
      expect_identical(stats(cache)[3L], hits)
    }
    # Another lane is another primitive: a miss (on AArch64 the scalar lane
    # against NEON). Where no other lane exists (a scalar-only CPU or build),
    # the same lane hits.
    # The lane under `cap`: set it, then restore the cap it replaced.
    lane_at <- function(cap) attr(.star_lean_lanes(.star_lean_lanes(cap)), "lane")
    current <- lane_at(previous)
    other <- Filter(function(cap) lane_at(cap) != current, 0:2)
    .star_lean_lanes(if (length(other)) other[[1L]] else previous)
    expect_identical(.star_lean_call(case, allowance = 1e-6 * peak, bounded = bounded, cache = cache),
      .star_lean_call(case, allowance = 1e-6 * peak, bounded = bounded))
    .star_lean_lanes(previous)
    if (!length(other)) hits <- hits + 1
    expect_identical(stats(cache)[3L], hits)
    # Threads change neither a hit nor its result.
    base <- .star_lean_call(case, allowance = 1e-6 * peak, bounded = bounded)
    for (count in c(2L, 4L)) {
      RoBMA.options(native_threads = count)
      expect_identical(.star_lean_call(case, allowance = 1e-6 * peak, bounded = bounded, cache = cache), base)
    }
    RoBMA.options(native_threads = 1L)
    expect_identical(stats(cache)[3L], hits + 2)
    # A full cache stores nothing, and the collecting call recomputes.
    full <- cache_new(1)
    expect_identical(.star_lean_call(mass, bounded = bounded, cache = full),
      .star_lean_call(mass, bounded = bounded))
    expect_identical(stats(full), c(0, 0, 0, 0, 1))
    expect_identical(.star_lean_call(case, allowance = 1e-6 * peak, bounded = bounded, cache = full), base)
  }
  # The budget counts everything an entry keeps, beyond its numeric payload: in
  # the one-group case (k = 4, four contexts, N = 15) 4 x (4 x 15 + 15) doubles
  # and 4 long doubles of node work and a key of 82 doubles.
  mass <- .star_lean_cases()$one_group
  mass$context_log_weights[] <- -Inf
  cache <- cache_new()
  .star_lean_call(mass, bounded = TRUE, cache = cache)
  bytes <- stats(cache)[2L]
  expect_gt(bytes, 4 * ((4 * 15 + 15) * 8 + .Machine$sizeof.longdouble) + 82 * 8)
  for (budget in bytes + c(-1, 0)) {
    exact <- cache_new(budget)
    .star_lean_call(mass, bounded = TRUE, cache = exact)
    expect_identical(stats(exact)[c(1L, 5L)], if (budget < bytes) c(0, 1) else c(1, 0))
  }
  # A budget is a whole number of bytes that size_t holds.
  for (bad in list(1.5, 2^64, .Machine$double.xmax, -1, NA_real_, Inf, factor("2"), c(1, 2), "1")) {
    expect_error(cache_new(bad), "budget in bytes")
  }
  expect_identical(typeof(cache_new(2^53)), "externalptr")
})
