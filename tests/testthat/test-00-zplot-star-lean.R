# The deterministic star projection behind the zplot controllers first tries
# a double-precision path (src/selnorm/selnorm-star-lean.cc.inc) and falls back
# to the original log-scale path. These tests compare the two paths, check the
# double path against an independent finite-rule oracle in plain R, and check
# that every guard reaches the original path. `attr(nodes, "lean") <- FALSE`
# is the internal switch to the original path.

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
                            telescope = TRUE, budget = NULL) {

  nodes <- as.double(case$rule$nodes)
  attr(nodes, "bounded_cdf") <- bounded
  attr(nodes, "lean") <- lean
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
    mass <- mass + exp(case$context_log_weights[context]) * exp(log(A) - denominator)
    for (i in seq_len(k)) {
      gaussian <- stats::dnorm(outer(case$z * case$sei[i], component_mean[[i]], `-`) / sd[i]) / sd[i]
      density <- density + scale * case$sei[i] * grid_weight * as.numeric(gaussian %*% component_coefficient[[i]])
    }
  }
  list(density = density, log_A = log_A, mass = mass, groups = G, sizes = size)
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
  x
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
      expect_true(exact$available)
      peak <- max(reference$density)
      expect_lt(max(abs(exact$density - reference$density)) / peak, 1e-10)
      expect_lt(max(abs(as.double(exact$compact_log_normalizers) - oracle$log_A)), 1e-12)
      expect_lt(abs(exact$mass / reference$mass - 1), 1e-12)
      # A compressed evaluation stays within its reported error of the exact rule.
      allowance <- 1e-5 * peak
      compressed <- .star_lean_call(case, if (mode == "own") NULL else log_D, allowance = allowance)
      expect_identical(attr(compressed, "lean_status"), 0L)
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
  for (threads in c(2L, 4L)) {
    RoBMA.options(native_threads = threads)
    expect_identical(.star_lean_call(case, allowance = 1e-6), base)
  }
})


test_that("every guard of the double path reaches the original path", {

  cases <- .star_lean_cases()
  check <- function(case, status, ...) {
    lean <- .star_lean_call(case, ...)
    original <- .star_lean_call(case, lean = FALSE, ...)
    expect_identical(attr(lean, "lean_status"), status)
    expect_identical(.star_lean_drop(lean), .star_lean_drop(original))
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
    expect_lt(max(abs(lean$density - legacy$density)) / peak, 1e-12)
    expect_gte(as.double(lean$compression_error), as.double(legacy$compression_error))
  }
})
