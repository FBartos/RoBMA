# In a Cholesky representation the correlation of axes i and j, i > j,
# is affine in the final partial correlation cpc(i,j) when earlier
# partial correlations are held fixed. The same coefficient expression
# used in the fitted covariance supplies its two conditional endpoints.
.cpc_labels <- function(plan) {
  if (length(plan$units)) return(character())
  if (!identical(plan$type, "us") || !is.null(plan$cor_id) || nrow(plan$pairs) < 2L) return(character())
  labels <- plan$labels
  cells <- plan$pairs
  off <- cells[, 1L] != cells[, 2L]
  setNames(which(off), paste0("rho(", labels[cells[off, 2L]], ",", labels[cells[off, 1L]], ")"))
}

.cpc_target <- function(a, label, standardized,
                        rows = .structured_correlation_event(a, label)) {
  plan <- a$mv$structure
  index <- .cpc_labels(plan)[[label]]
  pair <- plan$pairs[index, ]
  if (!standardized && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)
    for (j in pair) if (any(basis[j, -j] != 0)) {
      .density_stop("The requested correlation mixes random axes. Use standardized_coefficients = TRUE.", kind = "method")
    }
  }
  id <- paste0("cpc", pair[1L], "x", pair[2L])
  endpoint <- function(value) {
    draws <- a$draws
    draws[, id] <- value
    BayesTools::bt_covariance_at(plan, draws)$cor[, index]
  }
  lower <- endpoint(0)
  upper <- endpoint(1)
  if (any(lower >= upper)) .density_stop("A conditional correlation interval cannot be resolved.")
  s <- .scalar_case(id, a$priors[[id]], rows, 1)
  # Exchangeability gives every pair the same marginal as the first pair.
  s$correlation <- list(lower = lower, upper = upper, marginal = a$priors$cpc2x1)
  list(weights = setNames(1, label), gate = label, term = label, component = "random",
       cases = list(s), power = 1L, offset = 0)
}

# Let u be the variance share of the fitted intercept, r its correlation
# with the fitted slope, and c the centering coefficient. In original
# units the intercept is proportional to b0 + c*b1, so that
# rho = (r + c*sqrt((1-u)/u)) / sqrt(1-r^2 + (r+c*sqrt((1-u)/u))^2).
# At fixed r this is monotone in u. Working on u keeps the normalization
# regular even when the transformed conditional support is very narrow.
.rotation_labels <- function(a) {
  plan <- a$mv$structure
  if (length(plan$units) || !identical(plan$type, "us") || length(plan$labels) != 2L || is.null(plan$design)) return(character())
  basis <- .random_basis(plan$design)
  if (basis[1L, 2L] == 0 || basis[2L, 1L] != 0 || any(diag(basis) <= 0)) return(character())
  unique(c("rho", "correlation", plan$cor_label, names(.cpc_labels(plan))))
}

.rotated_correlation <- function(a, label, standardized) {
  if (standardized || !label %in% .rotation_labels(a)) return(NULL)
  plan <- a$mv$structure
  basis <- .random_basis(plan$design)
  partial <- is.null(plan$cor_id)
  id <- if (partial) "cpc2x1" else plan$cor_id
  source <- list(id = id, law = a$priors[[id]], slope = if (partial) 2 else 1,
                 shift = if (partial) -1 else 0, c = basis[1L, 2L] / basis[1L, 1L])
  eligible <- if (!is.null(a$draws)) .structured_correlation_event(a, label)
  if (length(plan$axis_ids)) {
    split <- .independent_share(a, plan, 1L)
    if (is.null(split) || !isTRUE(split$independent)) {
      .density_stop("A rotated correlation with these SD priors needs the fitted basis. Use standardized_coefficients = TRUE.", kind = "method")
    }
    state <- .scalar_case(split$id, split$law, eligible, 1)
    state$allocation <- split
  } else state <- .scalar_case("share1", a$priors$share1, eligible, 1)
  state$rotation <- source
  list(weights = setNames(1, label), gate = label, term = label, component = "random",
       cases = list(state), power = 1L, offset = 0)
}

.rotation_inverse <- function(z, r, c) {
  ok <- abs(z) < 1 & if (c > 0) z > r else z < r
  u <- rep(1, length(ok))
  jac <- rep(-Inf, length(ok))
  if (any(ok)) {
    y <- rep_len(z, length(ok))[ok]
    rho <- rep_len(r, length(ok))[ok]
    ratio <- (y * sqrt((1 - rho^2) / (1 - y^2)) - rho) / c
    if (any(!is.finite(ratio) | ratio <= 0)) .density_stop("The correlation inverse is numerically unresolved.")
    u[ok] <- 1 / (1 + ratio^2)
    jac[ok] <- log(2 * ratio / abs(c)) + 2 * log(u[ok]) +
      .5 * log1p(-rho^2) - 1.5 * log1p(-y^2)
  }
  list(value = u, log_jacobian = jac)
}

.condition_on_share <- function(source) abs(source$c) < .05 && source$law$distribution != "point"

# With very weak centering a share-based quadrature has a narrow peak in
# the correlation integral. Condition on the share instead. For fixed
# t = c * sqrt((1-u)/u), the equation for r has one increasing branch
# and a second, decreasing branch only when abs(t) > 1.
.correlation_root <- function(y, t, positive = TRUE) {
  y <- rep_len(y, length(t))
  increasing <- rep_len(positive, length(t))
  gap <- 1 - y^2
  discriminant <- 1 - t^2 * gap
  support <- gap > 0 & discriminant > 0 & (abs(t) < 1 | sign(y) == sign(t))
  available <- support & (increasing | abs(t) > 1)
  r <- rep(0, length(t))
  jac <- rep(-Inf, length(t))
  if (any(available)) {
    j <- which(available)
    sign_root <- ifelse(increasing[j], 1, -1)
    root <- sqrt(discriminant[j])
    r[j] <- y[j] * sign_root * root - t[j] * gap[j]
    jac[j] <- 2 * log(abs(sign_root * root + t[j] * y[j])) - log(root)
  }
  list(value = r, log_jacobian = jac)
}

.rotation_over_shares <- function(state, at) {
  source <- state$rotation
  v <- source$c^2
  # The first threshold marks the double root. Above the second only
  # the increasing branch remains. Split the integral at both.
  cuts <- v * c(1 - at^2, 1)
  limits <- BayesTools::bt_cdf(state$law, cuts / (1 + cuts))
  same <- sign(source$c) == sign(at)
  density <- 0
  below <- if (source$c > 0) 0 else limits[2L]
  segment <- function(low, high, increasing, statistic) {
    if (high == low) return(0)
    width <- high - low
    f <- function(x) {
      p <- low + width * x^2
      u <- BayesTools::bt_quantile(state$law, p)
      t <- source$c * sqrt((1 - u) / u)
      root <- .correlation_root(at, t, increasing)
      law <- BayesTools::bt_law_probability(source$law, root$value, source$slope, source$shift)
      value <- if (statistic == "density") law$density * exp(root$log_jacobian) else law$below
      value * 2 * x * width
    }
    tryCatch(stats::integrate(f, 0, 1, rel.tol = 1e-7, abs.tol = 1e-11)$value,
             error = function(e) .density_stop("The conditional correlation integral is unresolved.", kind = "method"))
  }
  density <- segment(limits[2L], 1, TRUE, "density")
  below <- below + segment(limits[2L], 1, TRUE, "below")
  if (same) {
    for (up in c(TRUE, FALSE)) {
      density <- density + segment(limits[1L], limits[2L], up, "density")
      delta <- segment(limits[1L], limits[2L], up, "below")
      below <- below + if (up) delta else -delta
    }
  }
  list(density = density, below = below, above = 1 - below, atom = 0)
}

.rotation_probability <- function(state, at) {
  rot <- state$rotation
  if (at <= -1 || at >= 1) {
    return(list(density = 0, below = as.numeric(at >= 1), above = as.numeric(at <= -1), atom = 0))
  }
  if (.condition_on_share(rot)) return(.rotation_over_shares(state, at))
  law <- rot$law
  threshold <- (at - rot$shift) / rot$slope
  fraction <- BayesTools::bt_cdf(law, threshold)
  lo <- if (rot$c < 0) fraction else 0
  hi <- if (rot$c < 0) 1 else fraction
  integrate <- function(key) {
    if (lo == hi) return(0)
    f <- function(p) {
      r <- rot$shift + rot$slope * BayesTools::bt_quantile(law, p)
      inv <- .rotation_inverse(at, r, rot$c)
      if (key == "density") {
        return(exp(BayesTools::bt_log_density(state$law, inv$value) + inv$log_jacobian))
      }
      probability <- BayesTools::bt_law_probability(state$law, inv$value)
      if (rot$c < 0) probability$below else probability$above
    }
    tryCatch(stats::integrate(f, lo, hi, rel.tol = 1e-7, abs.tol = 1e-10)$value,
             error = function(e) .density_stop("The correlation prior integral is unresolved.", kind = "method"))
  }
  below <- lo + integrate("below")
  list(density = integrate("density"), below = below, above = 1 - below, atom = 0)
}

