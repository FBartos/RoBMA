# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior probability coordinate of a variance share
#'
#' Uses the share of the requested child for integration and inversion.
#'
#' @section Model and estimand of an oriented share:
#' For continuous prior fraction \eqn{R} on \eqn{[l,h]} with CDF
#' \eqn{F}, use \eqn{U=R} or, for `reverse`, \eqn{U=1-R}.
#' The integration coordinate is \eqn{q=F_U(U)}, uniform on \eqn{[0,1]}.
#'
#' @section Derivation:
#' 1. Reversal maps support to \eqn{[1-h,1-l]} with absolute derivative
#'    one. Substitution in \eqn{r^{a-1}(1-r)^{b-1}} interchanges the Beta
#'    shapes. Rebuild that law with the reversed truncation limits.
#' 2. Otherwise `.split_cdf()` and `.split_quantile()` use
#'    \eqn{F_U(u)=1-F(1-u)} and \eqn{F_U^{-1}(q)=1-F^{-1}(1-q)}
#'    for reversed shares. Pass the corresponding bounded arguments to
#'    `BayesTools::bt_cdf()` and `BayesTools::bt_quantile()`. Forward
#'    shares use those functions directly.
#'
#' @section What must not change:
#' Use the same orientation for the draw, inverse and support.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R`.
#' @noRd
.split_oriented_law <- function(split) {
  law <- split$law
  if (!isTRUE(split$reverse)) return(list(law = law, flip = FALSE))
  if (identical(law$distribution, "beta")) {
    return(list(
      law = prior("beta", list(law$parameters$beta, law$parameters$alpha),
                  list(1 - law$upper, 1 - law$lower)),
      flip = FALSE
    ))
  }
  list(law = law, flip = TRUE)
}

# Model and estimand in .split_oriented_law().
.split_cdf <- function(split, u) {
  spec <- .split_oriented_law(split)
  if (!spec$flip) {
    val <- BayesTools::bt_cdf(spec$law, pmin(spec$law$upper, pmax(spec$law$lower, u)))
  } else {
    u_raw <- pmin(spec$law$upper, pmax(spec$law$lower, 1 - u))
    val <- 1 - BayesTools::bt_cdf(spec$law, u_raw)
  }
  pmin(1, pmax(0, val))
}

# Model and estimand in .split_oriented_law().
.split_quantile <- function(split, q) {
  q <- pmin(1, pmax(0, q))
  spec <- .split_oriented_law(split)
  if (!spec$flip) {
    u <- BayesTools::bt_quantile(spec$law, q)
  } else {
    u <- 1 - BayesTools::bt_quantile(spec$law, 1 - q)
  }
  limits <- if (isTRUE(split$reverse)) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  pmin(limits[2L], pmax(limits[1L], u))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Jacobian from a component size to a prior probability
#'
#' Combines the share density and the inverse derivative before taking
#' endpoint limits.
#'
#' @section Model and estimand of the share Jacobian:
#' Given the other factors, let `total` be \eqn{B>0} on the requested
#' scale. For oriented variance fraction \eqn{U} with density \eqn{f},
#' the size is \eqn{Y=B\sqrt U} for an SD or \eqn{Y=BU} for variance.
#' Return \eqn{\log|dq/dy|} for \eqn{q=F_U(U)}, with zero density
#' outside the mapped support.
#'
#' @section Derivation:
#' 1. For \eqn{r=y/B}, `p` is \eqn{r^2} or \eqn{r}. Differentiating gives
#'    \deqn{J_{\rm SD}=\frac{2r}{B} f(r^2),\qquad J_{\rm var}=\frac{1}{B}f(r).}
#'    `.split_law()` supplies the oriented density for regular products.
#' 2. Write \eqn{f(u)=C u^{a-1}h(u)}. For oriented Beta shapes
#'    \eqn{a,b}, \eqn{h(u)=(1-u)^{b-1}} and
#'    \eqn{C^{-1}=\mathrm B(a,b)\Pr(l\le U_0\le h_0)}
#'    for the untruncated oriented law \eqn{U_0} and oriented limits
#'    \eqn{l,h_0}. For forward Gamma shape \eqn{a} and rate \eqn{\lambda},
#'    \eqn{h(u)=e^{-\lambda u}} and the corresponding denominator is
#'    \eqn{\Gamma(a)\Pr(l\le U_0\le h_0)/\lambda^a}.
#'    Recover `log_c` by subtracting the original log kernel from
#'    `BayesTools::bt_log_density()` at the original midpoint `x0`.
#' 3. Collect like powers before evaluating `t1` and `t2`:
#'    \deqn{J_{\rm SD}=(2C/B)r^{2a-1}h(r^2),\qquad J_{\rm var}=(C/B)r^{a-1}h(r).}
#'    A zero exponent gives log factor zero even at the boundary.
#'    A forward beta-prime share of scale \eqn{s} has
#'    \eqn{h(u)=(1+u/s)^{-a-b}}.
#'
#' @section What must not change:
#' Keep the truncation probability and combine cancelling powers before
#' evaluating at zero. A singular share density can give finite SD density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-scalar-tests.wl`, `maths/checks/density-m10-variance.wl`,
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-maths-scalar-tests-variance.R`.
#' @noRd
.split_log_density_combined <- function(split, value, total, variance_scale = FALSE) {
  law <- split$law
  rev_flag <- isTRUE(split$reverse)
  limits <- if (rev_flag) 1 - c(law$upper, law$lower) else c(law$lower, law$upper)
  p <- if (variance_scale) value / total else (value / total)^2
  out <- rep(-Inf, length(value))
  in_dom <- is.finite(p) & p >= limits[1L] & p <= limits[2L] & value >= 0
  if (!any(in_dom)) return(out)
  if (identical(law$distribution, "beta")) {
    a <- if (rev_flag) law$parameters$beta else law$parameters$alpha
    b <- if (rev_flag) law$parameters$alpha else law$parameters$beta
    x0 <- 0.5 * (law$lower + law$upper)
    log_c <- BayesTools::bt_log_density(law, x0) -
      (law$parameters$alpha - 1) * log(x0) - (law$parameters$beta - 1) * log1p(-x0)
    if (variance_scale) {
      u <- p[in_dom]
      t1 <- if (abs(a - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 0, if (a > 1) -Inf else Inf, (a - 1) * log(u))
      t2 <- if (abs(b - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 1, if (b > 1) -Inf else Inf, (b - 1) * log1p(-u))
      out[in_dom] <- log_c + t1 + t2 - log(total[in_dom])
    } else {
      r <- value[in_dom] / total[in_dom]
      t1 <- if (abs(2 * a - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 0, if (2 * a > 1) -Inf else Inf, (2 * a - 1) * log(r))
      t2 <- if (abs(b - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 1, if (b > 1) -Inf else Inf, (b - 1) * log1p(-r^2))
      out[in_dom] <- log_c + log(2 / total[in_dom]) + t1 + t2
    }
    return(out)
  }
  if (law$distribution %in% c("gamma", "betaprime") && !rev_flag) {
    # The log density without its power at zero
    if (law$distribution == "gamma") {
      a <- law$parameters$shape
      kernel <- function(u) -law$parameters$rate * u
    } else {
      a <- law$parameters$alpha
      kernel <- function(u) -(a + law$parameters$beta) * log1p(u / law$parameters$scale)
    }
    x0 <- 0.5 * (law$lower + law$upper)
    log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) - kernel(x0)
    if (variance_scale) {
      u <- p[in_dom]
      t1 <- if (abs(a - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 0, if (a > 1) -Inf else Inf, (a - 1) * log(u))
      out[in_dom] <- log_c + t1 + kernel(u) - log(total[in_dom])
    } else {
      r <- value[in_dom] / total[in_dom]
      t1 <- if (abs(2 * a - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 0, if (2 * a > 1) -Inf else Inf, (2 * a - 1) * log(r))
      out[in_dom] <- log_c + log(2 / total[in_dom]) + t1 + kernel(r^2)
    }
    return(out)
  }
  if (variance_scale) {
    out[in_dom] <- log(.split_law(split, p[in_dom])$density) - log(total[in_dom])
  } else {
    out[in_dom] <- log(.split_law(split, p[in_dom])$density) + log(2 * value[in_dom] / total[in_dom]^2)
  }
  out
}

# Choose which split coordinate (1..length(splits), or 0 for the root) should
# serve as the conditional replacement coordinate for qCMDE/IWMDE. When testing
# at zero, pick the factor that supplies the unique leading exponent = 1 so the
# conditional ordinate captures the exact marginal limit.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Choice of coordinate at a zero endpoint
#'
#' Identifies a share that determines a finite nonzero limit.
#'
#' @section Model and estimand of the zero endpoint coordinate:
#' For a nonnegative root \eqn{T} and independent prior fractions
#' \eqn{U_j}, consider \eqn{Y=T^p\prod_j U_j^{p/2}}, with \eqn{p=1}
#' for SD and \eqn{p=2} for variance. At zero, seek a conditional
#' coordinate whose density represents the right limit of the marginal.
#'
#' @section Derivation:
#' 1. If a positive variable has density proportional near zero to
#'    \eqn{x^{a-1}}, raising it to power \eqn{b>0} changes its order
#'    to \eqn{a/b} by the inverse derivative. `BayesTools::bt_zero_order()` and
#'    `.split_zero_asymptotic()` give the initial orders. Hence compare
#'    root order \eqn{a_T/p} and share orders \eqn{2a_j/p}.
#' 2. As in `.multi_split_zero_density()`, a unique order one with
#'    all others larger gives the finite nonzero product limit.
#'    For a zero request return that share index when it supplies the
#'    limit. Otherwise use the moving root (index zero) or the first
#'    share for a fixed root. Without shares use the root.
#' 3. At a finite upper endpoint reached only when two continuous
#'    factors are maximal, fixing either below its maximum gives zero
#'    on every row of that branch even when its marginal left limit is positive.
#'
#' @section What must not change:
#' Conditioning on a strictly positive draw of the sole order-one
#' factor can give a conditional density of zero on every row.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-astra-final-fixes.R` and `tests/testthat/test-maths-scalar-tests.R`.
#' @noRd
.select_varying_split <- function(s, at, variance_scale) {
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  if (!length(splits)) return(0L)
  at_zero <- !is.null(at) && length(at) == 1L && isTRUE(at == 0)
  if (s$slope == 0) {
    if (at_zero && length(splits) > 1L) {
      exps <- vapply(splits, function(sp) {
        ord <- .split_zero_asymptotic(sp)$order
        if (variance_scale) ord else 2 * ord
      }, 0)
      hit <- which(abs(exps - 1) <= 1e-12)
      if (length(hit) == 1L && all(exps[-hit] > 1)) return(hit)
    }
    return(1L)
  }
  if (at_zero && is.null(s$correlation) && is.null(s$scale_shift) && is.null(s$rotation)) {
    a_T <- if (s$shift == 0) BayesTools::bt_zero_order(s$law) else {
      r0 <- -s$shift / s$slope
      if (r0 < s$law$lower || r0 > s$law$upper) Inf
      else if (is.finite(BayesTools::bt_log_density(s$law, r0))) 1 else Inf
    }
    root_exp <- if (variance_scale) a_T / 2 else a_T
    sp_exps <- vapply(splits, function(sp) {
      ord <- .split_zero_asymptotic(sp)$order
      if (variance_scale) ord else 2 * ord
    }, 0)
    hit <- which(abs(sp_exps - 1) <= 1e-12)
    if (length(hit) == 1L && root_exp > 1 && all(sp_exps[-hit] > 1)) return(hit)
  }
  0L
}

# Condition on all nuisance draws, including allocations shared across
# coefficients. A fixed SD with a random share is sampled through the
# allocation. When evaluating a finite zero-endpoint ordinate driven by a share,
# vary that share while retaining the root and other shares. Otherwise vary the
# SD, retaining the realized shares.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional posterior coordinates for a scalar test
#'
#' Changes one primitive per continuous branch and updates every affected
#' likelihood term.
#'
#' @section Model and estimand of the scalar conditional density:
#' Under the fitted likelihood and prior, condition on the branch and
#' all retained nuisance draws \eqn{H}. A component SD is a positive
#' root times square roots of its variance shares. Other targets include
#' affine parameters, correlations and SDs at a shifted predictor origin.
#' For integration coordinate \eqn{X}, conditional kernel \eqn{K} and
#' inverse \eqn{X=g(Y,H)}, the reported conditional ordinate is
#' \deqn{f_Y(y\mid H)=\frac{K(g(y,H))|\partial g/\partial y|}{\int_L^U K(x)\,dx}.}
#' `.ordinate_result()` averages over retained rows. Positive variance
#' tests normally use an SD ordinate. `variance_scale` requests the
#' variance coordinate itself at zero.
#'
#' @section Derivation:
#' 1. For primitive \eqn{R} with density \eqn{p_R}, write the raw value
#'    as \eqn{S=b+mR} with `shift` \eqn{b} and `scale` \eqn{m}.
#'    Retained square roots of shares multiply the slope alone here,
#'    so a nonzero root offset would miss those factors. A scale
#'    regression multiplies the slope by the exponential shift.
#'    For a conditional correlation interval
#'    use its lower endpoint and width. Map prior endpoints to obtain
#'    `lower` and `upper`. With `candidate` \eqn{x} the inverse and prior
#'    factor for the SD or affine coordinate are
#'    \deqn{R=(x-b)/m,\qquad p_X(x)=p_R(R)/|m|.}
#'    For \eqn{X=S^2} require nonnegative support and use
#'    \deqn{R=(\sqrt x-b)/m,\qquad p_X(x)=p_R(R)/(2|m|\sqrt x),\quad x>0.}
#'    `BayesTools::bt_log_density()` takes the branch law and `raw`
#'    inverse. At zero with zero shift use `.law_variance_zero_density()`.
#' 2. If `.select_varying_split()` chooses a share, `shift` now stores
#'    the product of the other factors in the requested units. Replace
#'    `x` by `.split_cdf()` of the sampled share. Since
#'    \eqn{dq=f_U(u)\,du}, the prior log density is zero on the unit
#'    interval. `.split_quantile()` recovers shares at integration nodes.
#'    At the requested point use `p_at` directly in `.replace_share()`
#'    and attach `.split_log_density_combined()` as log Jacobian.
#' 3. If all active branches have fixed intercepts \eqn{B>0}
#'    and moving log shifts \eqn{X},
#'    \eqn{Y=B e^X} gives \eqn{g(y)=\log y-\log B} and log Jacobian
#'    \eqn{-\log y}. `.ordinate_plan()` normalizes the shift.
#'    Mixing fixed and moving intercepts sends the fixed rows through
#'    the affine inverse with zero slope, leaving their bounds undefined.
#' 4. For a rotated correlation let \eqn{r} be fitted correlation,
#'    \eqn{u} intercept share and \eqn{t=c\sqrt{(1-u)/u}}. As in
#'    `.rotation_probability()`, the displayed value is
#'    \deqn{y=(r+t)/\sqrt{1+2rt+t^2},\qquad \frac{\partial y}{\partial r}=\frac{1+rt}{(1+2rt+t^2)^{3/2}}.}
#'    When `.condition_on_share()` holds, restrict support to the sampled
#'    side of \eqn{-1/t} if \eqn{|t|>1}. Normalize each branch separately
#'    and use `.correlation_root()` for its inverse and log derivative.
#'    Otherwise hold \eqn{r} fixed and use `.rotation_inverse()` for
#'    the share and its log derivative.
#' 5. Update `selected` on the original rows. `.replace_share()` preserves
#'    sibling ratios and group total. `eval_loglik` updates `.study_scales()`
#'    and, for moving modifiers, the predictor from
#'    `BayesTools::bt_contributions()` on those draws. Add
#'    `.conditional_loglik()` or `.shared_sd_likelihood()` to the log
#'    prior factor. `.robma_ordinate_plan()` receives this `kernel`,
#'    support, inverse and, for IWMDE, unchanged prior and bias columns.
#' 6. With `.total_division()` a moved root SD changes the joint prior of the
#'    moderators and the SD. `BayesTools::bt_total_budget_plan()` moves \eqn{\tau}
#'    by \eqn{1/m} per unit. `.division_plan()` moves the total or the share.
#'    A share or slope that changes the unit variance adds `.division_density()`.
#' 7. In original units \eqn{m} contains the exponential shift, whose terms differ
#'    between models of the scale. A model with few draws can have most of the
#'    density at a small SD. `.scale_strata()` makes these models strata, so that
#'    `BayesTools::bt_ordinate()` uses draws of each and its error shows how few they are.
#'    A proposal fitted within such a stratum has too few draws and shifts the density,
#'    so that IWMDE averages normalized conditional densities, as qCMDE does.
#'
#' @section What must not change:
#' Keep `display` on the raw target scale. Do not recover a physical
#' evaluation share by inverting a rounded tail probability. Normalize
#' in the sampled coordinate and apply the reporting Jacobian once.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
#' `tests/testthat/test-density.R` and `tests/testthat/test-astra-final-fixes.R`.
#' @noRd
.scalar_plan <- function(a, projection, rows, method, variance_scale = FALSE, at = NULL) {
  if (any(vapply(projection$branches, function(s) !is.null(s$projected) || isTRUE(s$share), logical(1)))) {
    .density_stop("This quantity has no single conditional coordinate. Use 'density_method = \"KDE\"'.",
                  kind = "method")
  }
  draws <- a$draws[rows, , drop = FALSE]
  n <- length(rows)
  index <- projection$index[rows]
  division <- projection$branches[[index[1L]]]$division
  if (!is.null(division)) return(.division_plan(a, division, rows))
  x <- projection$raw[!as.logical(projection$atom)]
  branches <- projection$branches
  active <- branches[unique(index)]
  if (all(vapply(active, function(s) s$fixed && !is.null(s$scale_shift), logical(1)))) {
    # With a positive fixed intercept the entire moving coordinate is
    # the affine log-SD shift. Normalize it directly on the log scale.
    plan <- .ordinate_plan(a, active[[1L]]$scale_shift$weights, rows, method)
    intercept <- log(vapply(branches, function(s) s$shift, 0)[index])
    plan$inverse <- function(i, at) {
      use <- at > 0
      jac <- rep(-Inf, length(at))
      jac[use] <- -log(at[use])
      list(value = -jac - intercept[i], log_jacobian = jac)
    }
    plan$display <- x
    return(plan)
  }
  inverse <- NULL
  if (length(branches) == 1L && !is.null(branches[[1L]]$rotation)) {
    rot <- branches[[1L]]$rotation
    r <- rot$shift + rot$slope * draws[, rot$id]
    x <- if (is.null(branches[[1L]]$allocation)) draws[, branches[[1L]]$id] else {
      .split_values(branches[[1L]]$allocation, draws)
    }
    if (.condition_on_share(rot)) {
      # Condition on the monotone branch in addition to the retained
      # variance share. Each restricted kernel is normalized separately.
      t <- rot$c * sqrt((1 - x) / x)
      increasing <- 1 + t * r >= 0
      alternative <- projection
      alternative$branches <- list(.scalar_case(rot$id, rot$law, rep(TRUE, n), 1,
                                               slope = rot$slope, shift = rot$shift))
      alternative$raw <- r
      alternative$atom <- matrix(FALSE, n, 1L)
      plan <- .scalar_plan(a, alternative, rows, method)
      lower <- abs(t) > 1 & (increasing == (t > 0))
      upper <- abs(t) > 1 & !lower
      plan$lower[lower] <- pmax(plan$lower[lower], -1 / t[lower])
      plan$upper[upper] <- pmin(plan$upper[upper], -1 / t[upper])
      plan$inverse <- function(i, at) .correlation_root(at, t[i], increasing[i])
      plan$display <- projection$raw[!as.logical(projection$atom)]
      return(plan)
    }
    inverse <- function(i, at) .rotation_inverse(at, r[i], rot$c)
  }
  lower <- upper <- numeric(n)
  moving <- character()
  shift <- scale <- numeric(n)
  vary_splits <- vector("list", length(branches))
  for (j in unique(index)) {
    s <- branches[[j]]
    use <- index == j
    splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
    v_idx <- .select_varying_split(s, at, variance_scale)
    if (v_idx > 0L) {
      if (!is.null(s$scale_shift)) .density_stop("A fixed scale with stochastic slopes needs a slope-coordinate density. Use KDE.", kind = "method")
      sp <- splits[[v_idx]]
      vary_splits[[j]] <- sp
      id <- sp$id
      other <- if (s$slope == 0) rep(s$shift, sum(use)) else (s$shift + s$slope * draws[use, s$id])
      for (k in seq_along(splits)) {
        if (k != v_idx) other <- other * sqrt(.split_values(splits[[k]], draws[use, , drop = FALSE]))
      }
      # Normalize in the exact prior-CDF chart q = F_U(U) in [0, 1], where the
      # share prior density is identically 1. This eliminates both lower (a < 1)
      # and upper (b < 1) boundary singularities as well as per-row total scaling.
      shift[use] <- if (variance_scale) other^2 else abs(other)
      lower[use] <- 0
      upper[use] <- 1
      x[use] <- .split_cdf(sp, .split_values(sp, draws[use, , drop = FALSE]))
    } else {
      secondary <- if (is.null(s$secondary)) 1 else {
        sqrt(.split_values(s$secondary, draws[use, , drop = FALSE]))
      }
      for (extra in s$additional) secondary <- secondary * sqrt(.split_values(extra, draws[use, , drop = FALSE]))
      id <- s$id
      shift[use] <- s$shift
      scale[use] <- s$slope
      if (!is.null(s$correlation)) {
        shift[use] <- s$correlation$lower[rows[use]]
        scale[use] <- s$correlation$upper[rows[use]] - shift[use]
      }
      if (!is.null(s$split)) {
        scale[use] <- s$slope * sqrt(.split_values(s$split, draws[use, , drop = FALSE]))
      }
      if (!is.null(s$scale_shift)) scale[use] <- scale[use] * s$scale_shift$multiplier[rows[use]]
      scale[use] <- scale[use] * secondary
      bounds <- sort(s$slope * c(s$law$lower, s$law$upper))
      lo_sd <- shift[use] + bounds[1L] * (scale[use] / s$slope)
      hi_sd <- shift[use] + bounds[2L] * (scale[use] / s$slope)
      if (variance_scale) {
        if (any(lo_sd < 0)) .density_stop("Variance-coordinate evaluation requires nonnegative SD support.", kind = "method")
        lower[use] <- lo_sd^2
        upper[use] <- hi_sd^2
      } else {
        lower[use] <- lo_sd
        upper[use] <- hi_sd
      }
    }
    moving <- c(moving, id)
  }
  if (variance_scale) {
    non_vary <- vapply(index, function(j) is.null(vary_splits[[j]]), logical(1))
    if (any(non_vary)) x[non_vary] <- x[non_vary]^2
  }
  shared <- .shared_sd_axes(a, moving)
  location <- if (is.null(shared)) .location(a)[rows, , drop = FALSE]
  eval_loglik <- function(sel, row_idx) {
    if (!is.null(shared)) return(.shared_sd_likelihood(a, sel, shared))
    eta <- location[row_idx, , drop = FALSE]
    if (any(moving %in% unlist(Filter(is.character, a$model$modifiers), use.names = FALSE))) {
      eta <- BayesTools::bt_contributions(a$model, sel) %*% t(a$design$matrix)
    }
    value <- .conditional_loglik(a, rows[row_idx], eta, .study_scales(a, sel), draws = sel)
    use <- is.finite(value)
    if (!"tau" %in% moving && .moves_unit(a, moving) && any(use)) {
      value[use] <- value[use] + .division_density(a, rows[row_idx[use]], sel[use, , drop = FALSE])
    }
    value
  }
  kernel <- function(i, candidate) {
    selected <- draws[i, , drop = FALSE]
    log_density <- numeric(length(i))
    for (j in unique(index[i])) {
      s <- branches[[j]]
      use <- which(index[i] == j)
      value <- candidate[use]
      sp <- vary_splits[[j]]
      if (is.null(sp) && .improper_law(s$law)) value <- .positive_scale(a, value, if (variance_scale) 2 else 1)
      if (!is.null(sp)) {
        p <- .split_quantile(sp, value)
        selected <- .replace_share(selected, use, sp, p)
        log_density[use] <- 0
      } else if (variance_scale) {
        multiplier <- scale[i[use]]
        sd_val <- sqrt(pmax(0, value))
        raw <- (sd_val - shift[i[use]]) / multiplier
        if (!is.null(s$allocation)) {
          selected <- .replace_share(selected, use, s$allocation, raw)
        } else selected[use, s$id] <- raw
        ld <- rep(-Inf, length(value))
        pos <- value > 0
        if (any(pos)) {
          ld[pos] <- BayesTools::bt_log_density(s$law, raw[pos]) - log(2 * abs(multiplier[pos]) * sd_val[pos])
        }
        zero_pt <- value == 0
        if (any(zero_pt)) {
          if (all(shift[i[use]][zero_pt] == 0)) {
            fv0 <- vapply(abs(multiplier[zero_pt]), function(m) .law_variance_zero_density(s$law, m), 0)
            ld[zero_pt] <- log(fv0)
          }
        }
        log_density[use] <- ld
      } else {
        multiplier <- scale[i[use]]
        raw <- (value - shift[i[use]]) / multiplier
        if (!is.null(s$allocation)) {
          selected <- .replace_share(selected, use, s$allocation, raw)
        } else selected[use, s$id] <- raw
        log_density[use] <- BayesTools::bt_log_density(s$law, raw) - log(abs(multiplier))
      }
    }
    log_density + eval_loglik(selected, i)
  }
  if (any(vapply(vary_splits, Negate(is.null), logical(1)))) {
    # Evaluate the likelihood directly at the exact requested physical share p_at
    # without round-tripping through q = F_U(p_at) -> F_U^{-1}(q), preventing
    # tail probabilities that round to 1 from snapping interior shares to 1.
    inverse <- function(i, at) {
      val <- at
      ljac <- numeric(length(i))
      lk <- rep(-Inf, length(i))
      for (j in unique(index[i])) {
        use <- which(index[i] == j)
        sp <- vary_splits[[j]]
        if (is.null(sp)) {
          lk[use] <- kernel(i[use], at[use])
          next
        }
        total <- shift[i[use]]
        t_u <- at[use]
        lj <- .split_log_density_combined(sp, t_u, total, variance_scale)
        p_at <- if (variance_scale) t_u / total else (t_u / total)^2
        q_at <- rep(0.5, length(use))
        ok <- is.finite(lj)
        if (any(ok)) {
          q_at[ok] <- .split_cdf(sp, p_at[ok])
          sel <- draws[i[use[ok]], , drop = FALSE]
          sel <- .replace_share(sel, seq_len(sum(ok)), sp, p_at[ok])
          lk[use[ok]] <- eval_loglik(sel, i[use[ok]])
        }
        val[use] <- q_at
        ljac[use] <- lj
      }
      list(value = val, log_jacobian = ljac, log_kernel = lk)
    }
  }
  nuisance <- if (method == "IWMDE") {
    stable <- setdiff(names(a$priors), c(moving, shared))
    out_n <- draws[, stable, drop = FALSE]
    bias_cols <- .iwmde_bias_nuisance(a, rows, c(moving, shared))
    if (ncol(bias_cols)) out_n <- cbind(out_n, bias_cols)
    out_n
  }
  strata <- .scale_strata(a, rows, active)
  if (!is.null(a$budget) && a$budget$id %in% moving) {
    # The prior of the residual depends on the coefficients of the moderators.
    along <- matrix(0, n, length(a$budget$ids), dimnames = list(NULL, a$budget$ids))
    along[, a$budget$id] <- 1 / scale
    return(BayesTools::bt_total_budget_plan(
      a$budget, x, draws, along, .division_states(a, rows), lower = lower, upper = upper,
      log_kernel = function(i, value) {
        moved <- draws[i, , drop = FALSE]
        moved[, a$budget$id] <- value / scale[i]
        eval_loglik(moved, i)
      }, stratum = strata
    ))
  }
  .robma_ordinate_plan(x = x, log_kernel = kernel, gaussian = NULL, lower = lower, upper = upper,
                       nuisance = nuisance, inverse = inverse, stratum = strata,
                       display = projection$raw[!as.logical(projection$atom)], proposal = is.null(strata))
}

# Models with different terms of the scale, of those that move its origin. The
# scale at the original origin can differ by orders of magnitude between them.
# Model and estimand in .scalar_plan().
.scale_strata <- function(a, rows, branches) {
  ids <- unique(unlist(lapply(branches, function(s) names(s$scale_shift$weights))))
  gates <- intersect(unlist(a$model$groups[ids]), colnames(a$events))
  if (!length(gates)) return(NULL)
  key <- do.call(paste, unname(as.data.frame(a$events[rows, gates, drop = FALSE] + 0L)))
  if (length(unique(key)) > 1L) match(key, unique(key))
}

# The conditional density of the total heterogeneity or of the share of the
# moderators, which move the coefficients of the moderators and tau together
# Model and estimand in .scalar_plan().
.division_plan <- function(a, part, rows) {
  draws <- a$draws[rows, , drop = FALSE]
  ids <- a$budget$ids
  BayesTools::bt_total_budget_polar(a$budget, part, draws, .division_states(a, rows), log_likelihood = function(i, moved) {
    selected <- draws[i, , drop = FALSE]
    selected[, ids] <- moved[, ids]
    location <- BayesTools::bt_contributions(a$model, selected) %*% t(a$design$matrix)
    .conditional_loglik(a, rows[i], location, .study_scales(a, selected), draws = selected)
  })
}

