# The change of the coefficients that moves a linear combination by one. Any
# change is valid. The one with the largest posterior variance given the other
# coefficients gives the most precise density in the tails, also if the estimates
# inform the coefficients differently. It differs between the components of the
# priors ('state'). The limits of the priors ('lower', 'upper') can exclude the
# values 'at' for too many draws. The next best directions ignore the limits, use
# the draws, and are the default 'direction', which also remains if no other is
# known. The precision of the other components does not show that
# this one is imprecise, so that it is reported as "unverified", also if none of
# its draws covers a value that its priors allow.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Direction for a conditional contrast
#'
#' Selects a line within each prior state for `.ordinate_plan()`.
#'
#' @section Model and estimand of the conditional direction:
#' Let \eqn{z} be the moving coefficients in one state, \eqn{w} their
#' contrast weights and \eqn{X=b+w^\top z} with fixed offset \eqn{b}.
#' Any fixed direction \eqn{v} with \eqn{w^\top v=1} gives the same
#' marginal target after averaging conditionals given \eqn{z-vX}.
#' For an unbounded Normal reference with precision \eqn{P}, seek the
#' largest conditional variance along such a line.
#'
#' @section Derivation:
#' 1. Substitution of \eqn{z+v(t-X)} in the quadratic form gives precision
#'    \eqn{v^\top Pv}. The stationary equation \eqn{Pv=\lambda w} gives
#'    \deqn{v=\frac{P^{-1}w}{w^\top P^{-1}w},\qquad (v^\top Pv)^{-1}=w^\top P^{-1}w.}
#' 2. At the median heterogeneity draw, `.normal_change()` solves for the
#'    numerator. For design `X` the reference precision is
#'    \deqn{P=X^\top D X+\operatorname{diag}(\mathrm{prior}).}
#'    Location uses diagonal entries \eqn{h_i/(s_i^2+\tau_{wi}^2)} for
#'    powers \eqn{h_i}, sampling SDs \eqn{s_i} and within SDs \eqn{\tau_{wi}}.
#'    The dense route whitens by the Cholesky factor of `V` plus
#'    `.latent_cov()`. For log SD the independent Normal information is
#'    \eqn{h_i(\partial\log(s_i^2+\tau_i^2)/\partial\log\tau_i)^2/2}
#'    or \eqn{2h_i(\tau_i^2/(s_i^2+\tau_i^2))^2}.
#' 3. `.law_precision()` uses inverse squared prior SD or scale when
#'    available, zero otherwise. The width-adjusted candidate takes at
#'    least \eqn{12/\mathrm{width}^2}, the inverse uniform variance.
#'    The empirical candidate uses \eqn{R^\top Rw}, with `residual` \eqn{R}
#'    after regression on the other predictors' coefficients and a constant
#'    (also log heterogeneity for scale). The covariance divisor cancels.
#' 4. With at least two moving coefficients, try the Normal direction for
#'    a location contrast without selection or when the state has fewer
#'    than ten rows per column of `cbind(z, others)`. With at least that
#'    many rows, try the empirical direction if any moving bound is finite
#'    or no Normal direction is available. If no candidate survives,
#'    keep the original direction and mark it unverified.
#' 5. Normalize each `change` by its inner product with `weights`. For
#'    bounded laws, `covered` counts feasible lines at each requested
#'    central point (all points if none central), taking the minimum.
#'    Include the original direction and take the first reaching a quarter
#'    of the best count, capped at one twentieth of the state size for
#'    single-point IWMDE. `reachable` checks the full moving box when
#'    all counts vanish.
#'
#' @section What must not change:
#' Keep the direction fixed within a state. The reference precision
#' only selects coordinates. Use the actual likelihood and support to
#' normalize. Propagate `unverified` when the search flags poor coverage.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-density.R`.
#' @noRd
.posterior_direction <- function(a, rows, z, moving, state, lower, upper, weights, direction, at, laws, method) {
  own <- Filter(function(ids) all(names(weights) %in% ids), list(a$design$ids, a$scale$ids))
  if (!length(own)) return(direction)
  scale <- identical(own[[1L]], a$scale$ids)
  # the intercept of the scale is the logarithm of tau
  others <- a$draws[rows, intersect(setdiff(own[[1L]], names(weights)), colnames(a$draws)), drop = FALSE]
  tau <- if ("tau" %in% setdiff(colnames(a$draws), names(weights))) a$draws[rows, "tau"] else rep(1, length(rows))
  if (scale) others <- cbind(others, log(pmax(tau, .Machine$double.xmin)))
  x <- drop(z %*% weights)
  if (is.null(at)) at <- stats::quantile(x, seq(.05, .95, .1), names = FALSE)
  covered <- function(use, j, change) {
    low <- rep(-Inf, sum(use))
    high <- rep(Inf, sum(use))
    for (m in which(change != 0)) {
      first <- x[use] + (lower[use, j[m]] - z[use, j[m]]) / change[m]
      last <- x[use] + (upper[use, j[m]] - z[use, j[m]]) / change[m]
      low <- pmax(low, pmin(first, last))
      high <- pmin(high, pmax(first, last))
    }
    bulk <- stats::quantile(x[use], c(.05, .95), names = FALSE)
    inner <- at[at >= bulk[1L] & at <= bulk[2L]]
    min(vapply(if (length(inner)) inner else at, function(value) sum(low <= value & value <= high), 0))
  }
  # do the priors allow the value for the draws of the other coefficients?
  reachable <- function(use, j) {
    fixed <- x[use] - drop(z[use, j, drop = FALSE] %*% weights[j])
    first <- sweep(lower[use, j, drop = FALSE], 2L, weights[j], "*")
    last <- sweep(upper[use, j, drop = FALSE], 2L, weights[j], "*")
    low <- fixed + rowSums(pmin(first, last))
    high <- fixed + rowSums(pmax(first, last))
    any(vapply(at, function(value) any(low <= value & value <= high), NA))
  }
  exact <- !scale && !.selected(a) && is.null(a$selection)
  unverified <- FALSE
  for (group in unique(state)) {
    use <- state == group
    j <- which(moving[use, , drop = FALSE][1L, ])
    if (length(j) < 2L) next
    few <- sum(use) < 10L * ncol(cbind(z, others))
    # the draw with the median heterogeneity
    typical <- which(use)[order(tau[use])[ceiling(sum(use) / 2)]]
    limited <- any(is.finite(c(lower[use, j], upper[use, j])))
    changes <- if (exact || few) lapply(if (limited) list(upper[typical, j] - lower[typical, j], Inf) else list(Inf), function(width) {
      .normal_change(a, rows[typical], names(weights)[j], weights[j], scale, .law_precision(laws, typical, j, width))
    })
    if (!few && (limited || !length(Filter(Negate(is.null), changes)))) {
      residual <- qr.resid(qr(cbind(1, others[use, , drop = FALSE])), z[use, j, drop = FALSE])
      changes <- c(changes, list(drop(crossprod(residual, residual %*% weights[j]))))
    }
    changes <- lapply(Filter(Negate(is.null), changes), function(change) change / sum(change * weights[j]))
    changes <- Filter(function(change) all(is.finite(change)) && sum(change^2) > 0, changes)
    if (!length(changes)) {
      unverified <- TRUE
      next
    }
    best <- 1L
    if (limited) {
      count <- vapply(c(changes, list(direction[use, , drop = FALSE][1L, j])), function(change) covered(use, j, change), 0)
      # the ratios of IWMDE vary less in the first directions, if a twentieth of the draws contributes
      enough <- min(max(count) / 4, if (method == "IWMDE" && length(at) == 1L) sum(use) / 20)
      best <- which(count >= enough)[1L]
      if (best > length(changes) || max(count) == 0 && reachable(use, j)) unverified <- TRUE
      if (best > length(changes)) next
    }
    direction[use, j] <- rep(changes[[best]], each = sum(use))
  }
  structure(direction, unverified = unverified)
}

# The precision of the priors of the coefficients 'j' in a draw, at least the one
# of a uniform distribution over the 'width' between their limits
# Model and estimand in .posterior_direction().
.law_precision <- function(laws, row, j, width) {
  precision <- vapply(j, function(column) {
    law <- Filter(function(component) component$column == column && component$use[row], laws)[[1L]]
    sd <- if (!is.null(law$sd)) law$sd[row] else law$law$parameters$sd
    if (is.null(sd)) sd <- law$law$parameters$scale
    if (is.numeric(sd) && length(sd) == 1L && is.finite(sd) && sd > 0) 1 / sd^2 else 0
  }, 0)
  pmax(precision, 12 / width^2)
}

# The covariance of the coefficients of a normal model times 'weights', given the
# variances and the other coefficients of a draw. The slopes of the scale use the
# expected information of independent estimates.
# Model and estimand in .posterior_direction().
.normal_change <- function(a, row, ids, weights, scale, prior) {
  if (!identical(a$family, "normal") || !is.null(a$component_scale) || any(ids %in% unlist(c(names(a$model$modifiers), Filter(is.character, a$model$modifiers))))) return(NULL)
  one <- if (is.environment(a)) as.list.environment(a, all.names = TRUE) else a
  one$draws <- a$draws[row, , drop = FALSE]
  X <- if (scale) a$scale$matrix[, ids, drop = FALSE] else a$design$matrix[, ids, drop = FALSE]
  variance <- if (is.null(a$V)) a$se^2 else diag(a$V)
  tau <- .tau_draws(one)[1L, ]
  if (is.null(a$V) || scale || .selected(a)) {
    information <- 1 / (variance + .within(one, one$draws, .tau_draws(one))[1L, ]^2)
    if (scale) information <- 2 * (tau^2 / (variance + tau^2))^2
    if (!is.null(a$weights)) information <- information * a$weights
    precision <- crossprod(X, information * X)
  } else {
    precision <- tryCatch(crossprod(forwardsolve(t(chol(a$V + .latent_cov(one, 1L))), X)), error = function(e) NULL)
    if (is.null(precision)) return(NULL)
  }
  precision <- precision + diag(prior, length(ids))
  tryCatch(solve(precision, weights), error = function(e) NULL)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional posterior of a linear or ordered contrast
#'
#' Builds the row kernels for `.ordinate_result()`. The fitted likelihood,
#' gates and prior components determine the conditional law.
#'
#' @section Model and estimand of a contrast ordinate:
#' In one continuous posterior row let \eqn{z} contain coefficients and
#' ordered totals. Condition on the model, prior components, retained
#' scales, shares and remaining nuisance coordinates. The tested value
#' is \eqn{X=w^\top z}. For ordered increments \eqn{T_j P_{jk}} with
#' simplex shares \eqn{P_j} and contrast coefficients \eqn{c_j}, the weight
#' of total \eqn{T_j} is \eqn{S_j=c_j^\top P_j}. The target is the density
#' of the contrast in the selected posterior population. On each line
#' with fixed nuisance state \eqn{H} its conditional density is
#' \deqn{f(t\mid H,y)=\frac{K(t)}{\int_L^U K(u)\,du},\qquad K(t)=p(y\mid z(t),H)\prod_j p_j(z_j(t)\mid H).}
#' The product uses the moving prior laws. Separate rows can instead
#' condition on a total or integrate over shares as described below.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_linear_coordinates()` takes the fitted model and
#'    contrast and returns primitive weights, laws, groups and ordered
#'    units. `.ordered_contrast_info()` identifies random shares.
#'    A contrast depending on crossed ordered shares requires KDE or
#'    a test of the total.
#'    `.ordered_unit_proj()` supplies their row weights in `W_row`.
#'    Resolve `active` and mixture choices, keeping point coordinates
#'    fixed. With \eqn{m} the weights masked by `moving`, set
#'    \deqn{x=w^\top z,\qquad v=m/(m^\top m),\qquad z(t)=z+v\delta,\qquad \delta=t-x.}
#'    `.posterior_direction()` can replace `direction` \eqn{v} while
#'    preserving \eqn{w^\top v=1}. Holding \eqn{z-vx} fixed gives
#'    \eqn{w^\top z(t)=t}. Dropping a residual coordinate with
#'    \eqn{w_j\ne0} gives constant absolute Jacobian \eqn{1/|w_j|}
#'    by solving for \eqn{z_j}. It cancels within the row.
#' 2. Each nonzero \eqn{v_j} maps the prior endpoints \eqn{a_j,b_j} to
#'    \eqn{x+(a_j-z_j)/v_j} and \eqn{x+(b_j-z_j)/v_j}. Intersect the
#'    sorted intervals for `left` and `right`. A sole moving term uses
#'    the fixed offset plus its weighted endpoints directly.
#' 3. For location, `theta` is the design times the direction including
#'    retained multipliers and every ordered increment rate \eqn{v_j P_{jk}}.
#'    Add \eqn{\delta\,\mathrm{theta}} to location. For log SD, the
#'    analogous `time` multiplies the SD by \eqn{\exp(\delta\,\mathrm{time})}.
#'    A root SD becomes \eqn{t/w_1}, rescaling its regression by the new
#'    to old root ratio. Rebuild changed modifiers with
#'    `BayesTools::bt_contributions()` on proposed draws, component scales
#'    with `.study_scales()` and shared axes with `.shared_sd_likelihood()`.
#' 4. `ordinary_likelihood` uses `.conditional_loglik()` or its cached
#'    Normal implementation. Keep the candidate-dependent selection
#'    normalizer, likelihood powers and any Jeffreys correction. Independent
#'    selection blocks with zero location change cancel. `log_kernel` adds
#'    `BayesTools::bt_log_density()` at each changed primitive or the
#'    centered Normal log density with the sampled ridge SD times its
#'    multiplier. Only factors constant in \eqn{t} cancel.
#' 5. For Normal location rows write \eqn{r=y-\mathrm{mean\_y}} after
#'    cluster and bias terms, \eqn{d=\mathrm{theta}} and \eqn{D} for
#'    response precision. Independent observations use
#'    \eqn{D_{ii}=h_i/(s_i^2+\tau_{wi}^2)}. Correlated observations use
#'    \eqn{D=(V+\Sigma_{\rm latent})^{-1}} through `.rank_one_solve()`,
#'    block normal equations or Cholesky whitening. With Normal prior
#'    centers \eqn{\mu_j} and SDs \eqn{\sigma_j}, expand the squares
#'    \eqn{(r-d\delta)^\top D(r-d\delta)} and
#'    \eqn{(z_j+v_j\delta-\mu_j)^2/\sigma_j^2} to obtain
#'    \deqn{G=d^\top Dr+\sum_j v_j(\mu_j-z_j)/\sigma_j^2,\qquad Q=d^\top Dd+\sum_j v_j^2/\sigma_j^2.}
#'    Thus \eqn{\log K(t)-\log K(x)=G\delta-Q\delta^2/2}. Completing
#'    the square gives `gaussian` mean \eqn{M=x+G/Q} and SD
#'    \eqn{S=1/\sqrt Q} from `gradient` and `precision`. On support,
#'    with standard Normal density and CDF \eqn{\varphi,\Phi}, the result is
#'    \deqn{\frac{\varphi((t-M)/S)}{S\{\Phi((U-M)/S)-\Phi((L-M)/S)\}}.}
#' 6. For eligible intercept-only selection rows in qCMDE, retain
#'    \eqn{c_g x+b_g e_g} in each group of one context block, where
#'    \eqn{e_g} is a standard Normal draw and \eqn{b_g>0} its SD multiplier.
#'    Then \eqn{e_g(t)=e_g-\delta c_g/b_g}. The change is a shear
#'    with unit determinant. Both data density and selection probability
#'    stay fixed. Replace their varying part by
#'    \deqn{-\tfrac12\sum_g(e_g-\delta c_g/b_g)^2.}
#'    This adds \eqn{\sum_g e_gc_g/b_g} and \eqn{\sum_g(c_g/b_g)^2}
#'    to prior gradient and precision, or enters `retained_loc` directly.
#'    The latter sum must be positive and at most
#'    \eqn{d^\top V_{\rm sampling}^{-1}d}. Zero scales keep the ordinary law.
#' 7. For fixed scalar offset \eqn{b}, `BayesTools::bt_exact_sum_prods()`
#'    evaluates the fixed weighted sum. `.exact_offset_residual()` gives
#'    \eqn{y_*=t-b}. With one unit, or shared shares and
#'    \eqn{c_j=k_j c}, write \eqn{X=b+WS}, \eqn{W=\sum_j k_j T_j},
#'    \eqn{S=c^\top P}. For \eqn{S\ne0} the inverse on the total chart
#'    is \eqn{W=y_*/S} with log Jacobian \eqn{-\log|S|}. For fixed totals
#'    on one simplex use `.ordered_share_chart_plan()` with coefficients
#'    \eqn{\sum_j T_j c_j}. For one unit the four products of the total
#'    endpoints and extreme coefficients bound \eqn{y_*}. Exterior
#'    single points have zero density. At finite corners with two or three
#'    distinct weights, test the endpoint residual exactly and integrate
#'    the total and shares jointly.
#' 8. At \eqn{y_*=0}, let \eqn{U} sum the shares of columns used by any
#'    unit. With unused columns, Dirichlet aggregation gives
#'    \eqn{U\sim\mathrm{Beta}(A,B)} with concentrations summed over used
#'    and unused columns respectively. For \eqn{A>1}, \eqn{E[1/U]} exists.
#'    `.ordered_joint_wu_zero_eval()` integrates \eqn{U} and the total
#'    weighted by the relative shares of used columns. For several units
#'    sharing a simplex with moving totals, the proportional fallback
#'    refuses a share contrast reaching zero outside this regime.
#' 9. For a single unit let \eqn{r} be the moving total's order from
#'    `.ordered_law_zero_order()`. When \eqn{r>1}, the inverse absolute
#'    moment exists. For one-signed weights touching zero with \eqn{A=1},
#'    evaluate at \eqn{U=0}. For two distinct
#'    weights \eqn{l<0<h}, the share on \eqn{h} must equal \eqn{-l/(h-l)}.
#'    In both cases with \eqn{1<r\le 2.5}, `.ordered_joint_tu_plan()`
#'    integrates the total and share jointly. For \eqn{r>2.5} vary the
#'    share given the total. For three or more distinct mixed-sign weights
#'    and \eqn{r>1}, `.ordered_joint_uv_zero_plan()` uses the nonzero share
#'    and the positive fraction within it.
#' 10. With `.total_division()` the prior of moved moderators is that of
#'    `BayesTools::bt_total_budget_plan()`, joint with the SD and the other moderators, in
#'    place of independent primitive laws. The direction leaves \eqn{\tau} fixed.
#'    A moved scale slope changes the unit variance and adds `.division_density()`.
#' 11. `.merge_ordinate_plans()` and `.merge_plan_list()` restore source
#'    order across states. For IWMDE, `nuisance` may include fixed draws,
#'    retained shares, all but the first column of \eqn{z-vx},
#'    bias columns from `.iwmde_bias_nuisance()` and block means of latent
#'    effects. `.robma_ordinate_plan()` passes the sampled coordinate, bounds,
#'    kernel, Normal parameters and proposal predictors to BayesTools.
#'
#' @section What must not change:
#' A proposal predictor must stay fixed when the tested coordinate moves.
#' Only exact quadratic rows admit the Normal shortcut. Keep offsets,
#' branch identity and all shared increments together. An inverse
#' Jacobian acts on the normalized density, never on a structural mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
#' `tests/testthat/test-density.R`, `tests/testthat/test-ordered-levels.R`
#' and `tests/testthat/test-shared-sd-density.R`.
#' @noRd
.ordinate_plan <- function(a, weights, rows, method, at = NULL) {
  .density_check_family(a, method)
  raw_n_weights <- length(weights)
  model <- a$fit$model
  ord_info <- .ordered_contrast_info(model, weights)
  if (isTRUE(ord_info$crossed)) {
    .density_stop("The contrast depends on the shares of an interaction of ordered factors. Use KDE or test its total.", kind = "method")
  }
  n <- length(rows)
  at_z <- if (!is.null(at) && length(at) == 1L) at[1L] else NULL
  W_row <- NULL
  extra_nuisance_ids <- character()
  if (!is.null(ord_info)) {
    sc_chart <- if (length(ord_info$scalar_w)) {
      BayesTools::bt_linear_coordinates(model, ord_info$scalar_w)
    } else {
      list(weights = numeric(0), groups = character(0), priors = list(), nulls = list(),
           ordered = list(), scale_ids = character(0), multipliers = numeric(0),
           null_scale_ids = character(0), null_multipliers = numeric(0))
    }
    # Determine per-row whether ANY scalar coordinate is in a non-point branch,
    # resolving bt_mixture components through a$fit$choices.
    has_mv_sc <- rep(FALSE, n)
    if (length(sc_chart$weights)) {
      for (sid in names(sc_chart$weights)) {
        rl_s <- .coordinate_row_laws(a, rows, sid, sc_chart$groups[[sid]],
                                     sc_chart$priors[[sid]], sc_chart$nulls[[sid]])
        has_mv_sc <- has_mv_sc | rl_s$moving
      }
    }
    # Mixed BMA branch: merge moving-scalar rows and ordered-only rows in ONE
    # bt_ordinate() call so combined MCSE, ESS, active_mass, ids, and budget are exact.
    if (any(has_mv_sc) && any(!has_mv_sc)) {
      idx_gn <- which(has_mv_sc)
      idx_ord <- which(!has_mv_sc)
      plan_gn <- .ordinate_plan(a, weights, rows[idx_gn], method, at = at)
      plan_ord <- .ordinate_plan(a, weights, rows[idx_ord], method, at = at)
      return(.merge_ordinate_plans(plan_gn, idx_gn, plan_ord, idx_ord, n, at_zero = at_z))
    }
    sc_all_point <- !any(has_mv_sc)

    if (sc_all_point) {
      sc_w <- unname(sc_chart$weights)
      sc_mat <- if (length(sc_w)) {
        a$draws[rows, names(sc_chart$weights), drop = FALSE]
      } else matrix(numeric(0), n, 0L)
      # Partition distinct deterministic scalar realizations so each branch evaluates
      # its exact compensated residual cleanly.
      off_grp <- .group_deterministic_scalars(sc_mat)
      u_off <- unique(off_grp)
      if (length(u_off) > 1L) {
        idx_list <- lapply(u_off, function(g) which(off_grp == g))
        plans <- lapply(idx_list, function(ix) .ordinate_plan(a, weights, rows[ix], method, at = at))
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }
      sc_x <- if (length(sc_w)) as.numeric(sc_mat[1L, ]) else numeric(0)
      offset_vec <- if (length(sc_w)) {
        rep(BayesTools::bt_exact_sum_prods(sc_w, sc_x), n)
      } else numeric(n)
      res_at <- if (!is.null(at) && length(at) > 0L) {
        vapply(at, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
      } else numeric(0)

      # For multi-unit contrasts, partition by structurally active ordered units
      # (dropping units gated off at point zero so each branch gets its exact geometry).
      if (length(ord_info$rand_units) >= 2L) {
        entries <- ord_info$rand_units
        draws_sub <- a$draws[rows, , drop = FALSE]
        foc_totals <- vapply(entries, function(e) e$unit$total, "")
        moving_w <- matrix(FALSE, n, length(entries))
        T_mat <- matrix(0, n, length(entries))
        for (ei in seq_along(entries)) {
          u_e <- entries[[ei]]$unit
          l_on <- u_e$law$total
          l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
          moving_w[, ei] <- .coordinate_row_laws(a, rows, u_e$total, u_e$term, l_on, l_off)$moving
          T_mat[, ei] <- draws_sub[, foc_totals[ei]]
        }
        active_e <- moving_w | (T_mat != 0)
        pat_keys <- apply(active_e, 1L, function(v) paste(which(v), collapse = ","))
        u_pat <- unique(pat_keys)
        make_sub_weights <- function(active_idx) {
          parts <- c(
            list(ord_info$scalar_w),
            lapply(entries[active_idx], function(e) {
              nz <- e$c_vec != 0
              setNames(e$c_vec[nz], e$unit$ids[nz])
            })
          )
          w_out <- unlist(parts, use.names = TRUE)
          w_out[w_out != 0]
        }
        if (length(u_pat) > 1L) {
          idx_list <- lapply(u_pat, function(pk) which(pat_keys == pk))
          plans <- lapply(seq_along(u_pat), function(j) {
            ix <- idx_list[[j]]
            a_idx <- which(active_e[ix[1L], ])
            if (!length(a_idx)) .density_stop("Invalid continuous projection.")
            w_sub <- if (length(a_idx) < length(entries)) make_sub_weights(a_idx) else weights
            .ordinate_plan(a, w_sub, rows[ix], method, at = at)
          })
          return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
        }
        a_idx <- which(active_e[1L, ])
        if (length(a_idx) > 0L && length(a_idx) < length(entries)) {
          return(.ordinate_plan(a, make_sub_weights(a_idx), rows, method, at = at))
        }
      }
    }

    # Multi-unit contrast on ONE shared simplex with no moving scalars:
    # handles (1) shared fixed totals (P2.7), (2) proportional/nonproportional
    # common zero-allocation rows I0 with A > 1 (P1.2B / P1.1B).
    if (length(ord_info$rand_units) >= 2L && sc_all_point &&
        length(unique(vapply(ord_info$rand_units, function(e) e$unit$split, ""))) == 1L) {
      entries <- ord_info$rand_units
      unit0 <- entries[[1L]]$unit
      alpha <- entries[[1L]]$alpha
      draws_sub <- a$draws[rows, , drop = FALSE]
      foc_totals <- vapply(entries, function(e) e$unit$total, "")

      # Per-row check whether any focal ordered total is moving.
      moving_w <- matrix(FALSE, n, length(entries))
      for (ei in seq_along(entries)) {
        u_e <- entries[[ei]]$unit
        l_on <- u_e$law$total
        l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
        moving_w[, ei] <- .coordinate_row_laws(a, rows, u_e$total, u_e$term, l_on, l_off)$moving
      }
      has_mv_t <- rowSums(moving_w) > 0L
      if (any(has_mv_t) && any(!has_mv_t)) {
        idx_mv <- which(has_mv_t)
        idx_fx <- which(!has_mv_t)
        return(.merge_ordinate_plans(
          .ordinate_plan(a, weights, rows[idx_mv], method, at = at), idx_mv,
          .ordinate_plan(a, weights, rows[idx_fx], method, at = at), idx_fx, n, at_zero = at_z
        ))
      }
      if (!any(has_mv_t)) {
        # All active focal ordered totals are fixed on these rows: collapse into c_eff_mat.
        c_eff_mat <- matrix(0, n, length(unit0$ids))
        for (ei in seq_along(entries)) {
          c_eff_mat <- c_eff_mat + outer(draws_sub[, foc_totals[ei]], entries[[ei]]$c_vec)
        }
        # Group rows by their minimum-index set I0 if multiple fixed gate patterns occur.
        i0_keys <- apply(c_eff_mat, 1L, function(v) paste(which(v == min(v)), collapse = ","))
        u_keys <- unique(i0_keys)
        if (length(u_keys) == 1L) {
          return(.ordered_share_chart_plan(a, unit0, entries[[1L]]$c_vec, alpha, offset_vec,
                                           rows, method, mode = "fixed_total", c_eff_mat = c_eff_mat))
        }
        idx_list <- lapply(u_keys, function(uk) which(i0_keys == uk))
        plans <- lapply(idx_list, function(ix) {
          .ordered_share_chart_plan(a, unit0, entries[[1L]]$c_vec, alpha, offset_vec[ix],
                                     rows[ix], method, mode = "fixed_total",
                                     c_eff_mat = c_eff_mat[ix, , drop = FALSE])
        })
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }

      # Moving totals on one shared simplex: detect common zero-allocation coordinates I0.
      c_mat <- do.call(rbind, lapply(entries, `[[`, "c_vec"))
      I0 <- which(colSums(c_mat != 0) == 0L)
      I1 <- which(colSums(c_mat != 0) > 0L)
      A <- if (length(I1)) sum(alpha[I1]) else 0
      B <- if (length(I0)) sum(alpha[I0]) else 0
      has_common_zero_gt1 <- length(I0) >= 1L && length(I1) >= 1L && A > 1 + 1e-12
      all_at_zero <- has_common_zero_gt1 && length(res_at) > 0L && all(res_at == 0)

      # Direct 2D (W, U) zero plan when all requested points are at the zero boundary
      # (covers both proportional and nonproportional contrasts cleanly for qCMDE and IWMDE).
      if (all_at_zero) {
        disp_v <- offset_vec
        for (ei in seq_along(entries)) {
          disp_v <- disp_v + draws_sub[, foc_totals[ei]] * .ordered_unit_proj(draws_sub, unit0, entries[[ei]]$c_vec)$s
        }
        inverse_wu <- function(i, t_vec) {
          m <- length(i)
          res <- .ordered_joint_wu_zero_eval(a, rows[i], entries, alpha, I1, I0, A, B)
          list(value = numeric(m), log_jacobian = numeric(m),
               log_density = res$log_density, quadrature_error = res$quadrature_error)
        }
        return(.robma_ordinate_plan(x = disp_v, direct = TRUE, inverse = inverse_wu, display = disp_v))
      }

      # Check proportional case for interior + zero mixed grids.
      base_c <- entries[[1L]]$c_vec
      nz_b <- which(base_c != 0)
      scales <- numeric(length(entries)); scales[1L] <- 1
      prop_ok <- length(nz_b) > 0L
      if (prop_ok) {
        for (ei in 2L:length(entries)) {
          cv <- entries[[ei]]$c_vec; nz <- which(cv != 0)
          if (!identical(nz, nz_b)) { prop_ok <- FALSE; break }
          rat <- cv[nz] / base_c[nz]; r0 <- rat[1L]
          if (max(abs(rat - r0)) > 1e-12 * max(1, abs(r0))) { prop_ok <- FALSE; break }
          scales[ei] <- r0
        }
      }
      if (prop_ok) {
        vals <- sort(unique(base_c))
        weights_W <- unlist(lapply(seq_along(entries), function(k) {
          setNames(rep(scales[k], length(entries[[k]]$unit$ids)), entries[[k]]$unit$ids)
        }))
        base_plan <- .ordinate_plan(a, weights_W, rows, method)
        if (method == "IWMDE") {
          sh_ids <- if (!is.null(unit0$logits) && all(unit0$logits %in% colnames(a$draws))) {
            unit0$logits
          } else unit0$shares[-length(unit0$shares)]
          sh_ids <- setdiff(intersect(sh_ids, colnames(a$draws)), colnames(base_plan$nuisance))
          if (length(sh_ids)) base_plan$nuisance <- cbind(base_plan$nuisance, draws_sub[, sh_ids, drop = FALSE])
        }
        proj <- .ordered_unit_proj(draws_sub, unit0, base_c)
        W_cur <- as.numeric(draws_sub[, foc_totals, drop = FALSE] %*% scales)
        base_plan$display <- offset_vec + W_cur * proj$s
        base_plan$inverse <- function(i, t_vec) {
          m <- length(i)
          val <- numeric(m); lj <- rep(-Inf, m); ld <- rep(NA_real_, m); qerr <- 0
          diff_i <- vapply(t_vec, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
          is_zero <- diff_i == 0
          if (any(is_zero)) {
            if (has_common_zero_gt1) {
              idx_z <- which(is_zero)
              res_z <- .ordered_joint_wu_zero_eval(a, rows[i[idx_z]], entries, alpha, I1, I0, A, B)
              lj[idx_z] <- 0
              ld[idx_z] <- res_z$log_density
              qerr <- max(qerr, res_z$quadrature_error, na.rm = TRUE)
            } else if (min(vals) > 0 || max(vals) < 0) {
              s_z <- proj$s[i[is_zero]]; ls_z <- proj$log_abs_s[i[is_zero]]
              ok_z <- is.finite(ls_z) & s_z != 0
              if (any(ok_z)) {
                idx_z <- which(is_zero)[ok_z]
                val[idx_z] <- 0; lj[idx_z] <- -ls_z[ok_z]
              }
            } else {
              .density_stop("The shared ordered contrast zero ordinate requires a bounded or regular share regime.", kind = "method")
            }
          }
          nz <- !is_zero
          if (any(nz)) {
            s_nz <- proj$s[i[nz]]; ls_nz <- proj$log_abs_s[i[nz]]
            ok_nz <- is.finite(ls_nz) & s_nz != 0
            if (any(ok_nz)) {
              idx_nz <- which(nz)[ok_nz]
              val[idx_nz] <- diff_i[idx_nz] / s_nz[ok_nz]; lj[idx_nz] <- -ls_nz[ok_nz]
            }
          }
          list(value = val, log_jacobian = lj,
               log_density = if (any(!is.na(ld))) ld else NULL,
               quadrature_error = qerr)
        }
        return(base_plan)
      }
    }

    if (length(ord_info$rand_units) == 1L && sc_all_point) {
      entry <- ord_info$rand_units[[1L]]
      unit <- entry$unit
      c_vec <- entry$c_vec
      alpha <- entry$alpha
      offset_const <- TRUE
      vals <- sort(unique(c_vec))
      l_on <- unit$law$total
      l_off <- if (unit$ids[1L] %in% names(model$nulls)) model$nulls[[unit$ids[1L]]] else NULL
      rl_t <- .coordinate_row_laws(a, rows, unit$total, unit$term, l_on, l_off)
      t_mv <- rl_t$moving
      if (!any(t_mv)) {
        return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "fixed_total"))
      }
      if (any(t_mv) && any(!t_mv)) {
        idx_mv <- which(t_mv); idx_fx <- which(!t_mv)
        return(.merge_ordinate_plans(
          .ordinate_plan(a, weights, rows[idx_mv], method, at = at), idx_mv,
          .ordinate_plan(a, weights, rows[idx_fx], method, at = at), idx_fx, n, at_zero = at_z
        ))
      }
      u_lk <- unique(rl_t$law_key)
      if (length(u_lk) > 1L) {
        idx_list <- lapply(u_lk, function(lk) which(rl_t$law_key == lk))
        plans <- lapply(idx_list, function(ix) .ordinate_plan(a, weights, rows[ix], method, at = at))
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }
      law_T <- rl_t$laws[[u_lk[1L]]]
      onesign_zero <- (0 %in% vals) && (all(vals >= 0) || all(vals <= 0)) && length(vals) >= 2L
      mixed_beta <- length(vals) == 2L && vals[1L] < 0 && vals[2L] > 0
      mixed_multi <- length(vals) >= 3L && min(vals) < 0 && max(vals) > 0
      I1 <- which(c_vec != 0); I0 <- which(c_vec == 0)
      A <- if (onesign_zero) sum(alpha[I1]) else NA_real_
      B <- if (onesign_zero) sum(alpha[I0]) else NA_real_
      at_d <- length(res_at) > 0L && all(res_at == 0)

      # Refuse single-point targets within floating-point rounding of a genuine
      # zero singularity/boundary or finite endpoint/knot rather than snapping.
      if (!is.null(at) && length(at) == 1L && is.finite(at[1L]) &&
          length(res_at) == 1L && is.finite(res_at[1L])) {
        y_t1 <- res_at[1L]
        t_lo_v <- law_T$lower; t_hi_v <- law_T$upper
        t_sc_b <- max(abs(vals)) * max(abs(stats::median(a$draws[rows, unit$total], na.rm = TRUE)),
                                       if (is.finite(t_hi_v)) abs(t_hi_v) else 0,
                                       if (is.finite(t_lo_v)) abs(t_lo_v) else 0)
        if (!(t_sc_b > 0)) t_sc_b <- max(1, abs(vals))
        lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
        lap_in <- is.finite(lap_loc) && lap_loc > t_lo_v && lap_loc < t_hi_v
        zero_in_t <- (t_lo_v <= 0 && t_hi_v >= 0)
        zero_in_w <- (min(vals) <= 0 && max(vals) >= 0)
        has_zero_crit <- (t_lo_v == 0) || (t_hi_v == 0) || any(vals == 0) ||
          (zero_in_t && zero_in_w) ||
          (lap_in && lap_loc == 0)
        near_fp <- has_zero_crit && y_t1 != 0 && abs(y_t1) <= 1e-12 * t_sc_b
        if (!near_fp) {
          t_ends <- unique(c(
            if (is.finite(t_lo_v) && t_lo_v != 0) t_lo_v,
            if (is.finite(t_hi_v) && t_hi_v != 0) t_hi_v,
            if (lap_in && lap_loc != 0) lap_loc
          ))
          for (te in t_ends) {
            for (vv in vals[vals != 0]) {
              d_kp <- abs(.exact_endpoint_residual(sc_w, sc_x, vv, te, at[1L]))
              if (d_kp > 0 && d_kp <= 1e-12 * max(abs(te * vv), t_sc_b)) {
                near_fp <- TRUE
                break
              }
            }
            if (near_fp) break
          }
        }
        if (near_fp) {
          .density_stop(
            "The requested ordered-contrast ordinate lies within floating-point rounding of a support boundary or interior knot. Evaluate the exact boundary or a distinct interior point.",
            kind = "ordinate"
          )
        }
      }

      # Exact outer support boundary check for single-point evaluation: strictly exterior
      # targets yield exact zero density (matching BayesTools' exact binary64 residuals).
      if (!is.null(at) && length(at) == 1L && is.finite(at[1L])) {
        s_min_v <- vals[1L]; s_max_v <- vals[length(vals)]
        t_lo_v <- law_T$lower; t_hi_v <- law_T$upper
        pb_fn <- function(tb, sb) if (tb == 0 || sb == 0) 0 else tb * sb
        cp_v <- c(pb_fn(t_lo_v, s_min_v), pb_fn(t_lo_v, s_max_v),
                  pb_fn(t_hi_v, s_min_v), pb_fn(t_hi_v, s_max_v))
        y_min_v <- min(cp_v); y_max_v <- max(cp_v)
        c_pairs <- list(c(t_lo_v, s_min_v), c(t_lo_v, s_max_v),
                        c(t_hi_v, s_min_v), c(t_hi_v, s_max_v))
        out_hi <- is.finite(y_max_v) && (if (y_max_v == 0) {
          res_at[1L] > 0
        } else {
          any(vapply(c_pairs, function(cp) {
            is.finite(cp[1L]) && cp[1L] != 0 && cp[2L] != 0 &&
              abs(cp[1L] * cp[2L] - y_max_v) <= 1e-14 * max(1, abs(y_max_v)) &&
              .exact_endpoint_residual(sc_w, sc_x, cp[2L], cp[1L], at[1L]) > 0
          }, logical(1)))
        })
        out_lo <- is.finite(y_min_v) && (if (y_min_v == 0) {
          res_at[1L] < 0
        } else {
          any(vapply(c_pairs, function(cp) {
            is.finite(cp[1L]) && cp[1L] != 0 && cp[2L] != 0 &&
              abs(cp[1L] * cp[2L] - y_min_v) <= 1e-14 * max(1, abs(y_min_v)) &&
              .exact_endpoint_residual(sc_w, sc_x, cp[2L], cp[1L], at[1L]) < 0
          }, logical(1)))
        })
        if (out_hi || out_lo) {
          draws_sub <- a$draws[rows, , drop = FALSE]
          disp_v <- offset_vec + draws_sub[, unit$total] * .ordered_unit_proj(draws_sub, unit, c_vec)$s
          return(.robma_ordinate_plan(
            x = disp_v, direct = TRUE,
            inverse = function(i, t_vec) {
              list(value = numeric(length(i)), log_jacobian = numeric(length(i)),
                   log_density = rep(-Inf, length(i)), quadrature_error = 0)
            },
            display = disp_v
          ))
        }
      }

      # Bounded 2-value product endpoints (scaled, affine, or mixed-sign): exact joint (T, U) corner limit.
      # Note: strictly exterior single-point targets have already returned -Inf above, so any
      # remaining corner with |residual| <= 1e-14 * scale is either exact or float64-collapsed inside.
      if (length(vals) == 2L && !is.null(at) && length(at) > 0L) {
        corners <- .ordered_2val_endpoint_corners(vals, alpha, c_vec, law_T)
        if (length(corners)) {
          single_at <- length(at) == 1L
          hit_c <- Filter(function(cs) {
            all(vapply(at, function(tv) .exact_endpoint_residual(sc_w, sc_x, cs$s_end, cs$t_end, tv) == 0, logical(1)))
          }, corners)
          if (length(hit_c)) {
            if (any(vapply(hit_c, function(cs) isTRUE(cs$inf), logical(1)))) {
              .density_stop("The ordered product endpoint ordinate is infinite.", kind = "method")
            }
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "endpoint", end_corners = hit_c, law_T = law_T))
          }
        }
      }

      # Bounded 3-value product endpoints: exact 3D joint (T, U, V) corner limit.
      if (length(vals) == 3L && !is.null(at) && length(at) > 0L) {
        corners3 <- .ordered_3val_endpoint_corners(vals, alpha, c_vec, law_T)
        if (length(corners3)) {
          single_at <- length(at) == 1L
          hit_c3 <- Filter(function(cs) {
            all(vapply(at, function(tv) .exact_endpoint_residual(sc_w, sc_x, cs$s_end, cs$t_end, tv) == 0, logical(1)))
          }, corners3)
          if (length(hit_c3)) {
            if (any(vapply(hit_c3, function(cs) isTRUE(cs$inf), logical(1)))) {
              .density_stop("The ordered product endpoint ordinate is infinite.", kind = "method")
            }
            return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                               mode = "endpoint", end_corners = hit_c3, law_T = law_T))
          }
        }
      }

      # Near-zero or near-boundary strictly interior single-point target on a 2-value unit:
      # integrate (T, U) jointly so narrow share regions (e.g. y = 1e-17 from decimal rescaling)
      # are resolved without relying on MCMC draws of U landing in [y, 100*y].
      if (length(vals) == 2L && length(res_at) == 1L && is.finite(res_at[1L]) && res_at[1L] != 0) {
        y_t1 <- res_at[1L]
        t_sc <- max(1, abs(vals[1L]), abs(vals[2L])) *
          max(1, abs(stats::median(a$draws[rows, unit$total], na.rm = TRUE)),
              if (is.finite(law_T$upper)) abs(law_T$upper) else 0,
              if (is.finite(law_T$lower)) abs(law_T$lower) else 0)
        near_zero_2 <- (onesign_zero || mixed_beta) && abs(y_t1) <= 1e-2 * t_sc
        near_end_2 <- FALSE
        if (is.finite(law_T$upper) && law_T$upper != 0) {
          near_end_2 <- near_end_2 || any(abs(y_t1 - law_T$upper * vals[vals != 0]) <= 1e-2 * t_sc)
        }
        if (is.finite(law_T$lower) && law_T$lower != 0) {
          near_end_2 <- near_end_2 || any(abs(y_t1 - law_T$lower * vals[vals != 0]) <= 1e-2 * t_sc)
        }
        if (near_zero_2 || near_end_2) {
          return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                        mode = "target", y_target = y_t1, law_T = law_T))
        }
      }

      # Strictly interior single-point target on a mixed-sign 3+-value unit with total
      # bounded away from 0: compare posterior support hits between direct share
      # integration (V / (U, V) given T) and sampled-share inversion (T = y / S),
      # avoiding arbitrary cutoffs and sampled-share misses on concentrated totals.
      if (mixed_multi && length(res_at) == 1L && is.finite(res_at[1L]) && res_at[1L] != 0 &&
          (law_T$lower > 0 || law_T$upper < 0)) {
        split_units_m <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit$split),
                                a$fit$model$structured$units)
        if (!any(vapply(split_units_m, function(u) length(u$component) > 0L, logical(1)))) {
          T_dr <- a$draws[rows, unit$total]
          w_dr <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
          I_p <- which(c_vec > 0); I_n <- which(c_vec < 0)
          sp_sum <- rowSums(w_dr[, I_p, drop = FALSE])
          sn_sum <- rowSums(w_dr[, I_n, drop = FALSE])
          sp_dr <- ifelse(sp_sum > 0, as.numeric(w_dr[, I_p, drop = FALSE] %*% c_vec[I_p]) / sp_sum, min(c_vec[I_p]))
          sn_dr <- ifelse(sn_sum > 0, as.numeric(w_dr[, I_n, drop = FALSE] %*% (-c_vec[I_n])) / sn_sum, min(-c_vec[I_n]))
          s_tar_dr <- res_at[1L] / T_dr
          n_uv <- sum(is.finite(s_tar_dr) & s_tar_dr > -sn_dr & s_tar_dr < sp_dr)
          s_cur_dr <- as.numeric(w_dr %*% c_vec)
          t_inv_dr <- ifelse(s_cur_dr != 0, res_at[1L] / s_cur_dr, NA_real_)
          t_fin <- T_dr[is.finite(T_dr)]
          n_t_bulk <- if (length(t_fin)) {
            t_rng <- range(t_fin)
            sum(is.finite(t_inv_dr) & t_inv_dr >= t_rng[1L] & t_inv_dr <= t_rng[2L])
          } else 0L
          if (n_uv > 0L && n_uv >= n_t_bulk) {
            return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                               mode = "target", y_target = res_at[1L], law_T = law_T))
          }
        }
      }

      if (at_d && (onesign_zero || mixed_beta || mixed_multi)) {
        if (onesign_zero && A > 1 + 1e-12) {
          draws_sub <- a$draws[rows, , drop = FALSE]
          disp_v <- offset_vec + draws_sub[, unit$total] * .ordered_unit_proj(draws_sub, unit, c_vec)$s
          inverse_wu <- function(i, t_vec) {
            m <- length(i)
            res <- .ordered_joint_wu_zero_eval(a, rows[i], list(entry), alpha, I1, I0, A, B)
            list(value = numeric(m), log_jacobian = numeric(m),
                 log_density = res$log_density, quadrature_error = res$quadrature_error)
          }
          return(.robma_ordinate_plan(x = disp_v, direct = TRUE, inverse = inverse_wu, display = disp_v))
        }
        r_ord <- .ordered_law_zero_order(law_T)
        if (onesign_zero && abs(A - 1) <= 1e-12 && r_ord > 1 + 1e-12) {
          if (is.finite(r_ord) && r_ord <= 2.5) {
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "zero", u_eval = 0, signed_direction = TRUE, law_T = law_T))
          }
          return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "zero"))
        }
        if (mixed_beta && r_ord > 1 + 1e-12) {
          u_zero <- -vals[1L] / (vals[2L] - vals[1L])
          if (is.finite(r_ord) && r_ord <= 2.5) {
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "zero", u_eval = u_zero, signed_direction = FALSE, law_T = law_T))
          }
          return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "fixed_total"))
        }
        if (mixed_multi && r_ord > 1 + 1e-12) {
          return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method, law_T = law_T))
        }
      }

      weights_T <- setNames(rep(1, length(unit$ids)), unit$ids)
      base_plan <- .ordinate_plan(a, weights_T, rows, method)
      if (method == "IWMDE") {
        sh_ids <- if (!is.null(unit$logits) && all(unit$logits %in% colnames(a$draws))) {
          unit$logits
        } else unit$shares[-length(unit$shares)]
        sh_ids <- setdiff(intersect(sh_ids, colnames(a$draws)), colnames(base_plan$nuisance))
        if (length(sh_ids)) base_plan$nuisance <- cbind(base_plan$nuisance, a$draws[rows, sh_ids, drop = FALSE])
      }
      proj <- .ordered_unit_proj(a$draws[rows, , drop = FALSE], unit, c_vec)
      base_plan$display <- offset_vec + a$draws[rows, unit$total] * proj$s
      base_plan$inverse <- function(i, t_vec) {
        m <- length(i)
        val <- numeric(m); lj <- rep(-Inf, m); ld <- rep(NA_real_, m); qerr <- 0
        diff_i <- vapply(t_vec, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
        is_zero <- diff_i == 0
        if (any(is_zero)) {
          if (onesign_zero && A > 1) {
            idx_z <- which(is_zero)
            res_z <- .ordered_joint_wu_zero_eval(a, rows[i[idx_z]], list(entry), alpha, I1, I0, A, B)
            lj[idx_z] <- 0
            ld[idx_z] <- res_z$log_density
            qerr <- max(qerr, res_z$quadrature_error, na.rm = TRUE)
          } else if (min(vals) > 0 || max(vals) < 0) {
            s_z <- proj$s[i[is_zero]]
            ls_z <- proj$log_abs_s[i[is_zero]]
            ok_z <- is.finite(ls_z) & s_z != 0
            if (any(ok_z)) {
              idx_z <- which(is_zero)[ok_z]
              val[idx_z] <- 0
              lj[idx_z] <- -ls_z[ok_z]
            }
          } else {
            .density_stop("The ordered contrast zero ordinate requires a bounded or regular share regime.", kind = "method")
          }
        }
        nz <- !is_zero
        if (any(nz)) {
          s_nz <- proj$s[i[nz]]
          ls_nz <- proj$log_abs_s[i[nz]]
          ok_nz <- is.finite(ls_nz) & s_nz != 0
          if (any(ok_nz)) {
            idx_nz <- which(nz)[ok_nz]
            val[idx_nz] <- diff_i[idx_nz] / s_nz[ok_nz]
            lj[idx_nz] <- -ls_nz[ok_nz]
          }
        }
        list(value = val, log_jacobian = lj,
             log_density = if (any(!is.na(ld))) ld else NULL,
             quadrature_error = qerr)
      }
      return(base_plan)
    }

    # General contrast with scalar + random-share ordered units (e.g. marginal_means):
    # build per-row weight matrix W_row over (scalar_ids, ordered_total_ids).
    ord_ids <- vapply(ord_info$rand_units, function(e) e$unit$total, "")
    ord_groups <- setNames(vapply(ord_info$rand_units, function(e) e$unit$term, ""), ord_ids)
    ord_priors <- setNames(lapply(ord_info$rand_units, function(e) e$unit$law$total), ord_ids)
    ord_nulls <- list()
    ord_map <- setNames(lapply(ord_info$rand_units, `[[`, "unit"), ord_ids)
    for (e in ord_info$rand_units) {
      first_id <- e$unit$ids[1L]
      if (first_id %in% names(model$nulls)) ord_nulls[[e$unit$total]] <- model$nulls[[first_id]]
      sh_ids <- if (!is.null(e$unit$logits) && all(e$unit$logits %in% colnames(a$draws))) {
        e$unit$logits
      } else e$unit$shares[-length(e$unit$shares)]
      extra_nuisance_ids <- unique(c(extra_nuisance_ids, sh_ids))
    }
    ids <- c(names(sc_chart$weights), ord_ids)
    chart <- list(
      weights = setNames(rep(1, length(ids)), ids),
      groups = c(sc_chart$groups, ord_groups),
      priors = c(sc_chart$priors, ord_priors),
      nulls = c(sc_chart$nulls, ord_nulls),
      ordered = c(sc_chart$ordered, ord_map),
      scale_ids = sc_chart$scale_ids,
      multipliers = sc_chart$multipliers,
      null_scale_ids = sc_chart$null_scale_ids,
      null_multipliers = sc_chart$null_multipliers
    )
    W_row <- matrix(0, n, length(ids), dimnames = list(NULL, ids))
    if (length(sc_chart$weights)) {
      W_row[, names(sc_chart$weights)] <- matrix(sc_chart$weights, n, length(sc_chart$weights), byrow = TRUE)
    }
    draws_sub <- a$draws[rows, , drop = FALSE]
    for (e in ord_info$rand_units) {
      W_row[, e$unit$total] <- .ordered_unit_proj(draws_sub, e$unit, e$c_vec)$s
    }
    weights <- chart$weights
  } else {
    chart <- BayesTools::bt_linear_coordinates(model, weights)
    weights <- chart$weights
    ids <- names(weights)
  }
  shared <- .shared_sd_axes(a, ids)
  z <- a$draws[rows, ids, drop = FALSE]
  x <- if (is.null(W_row)) drop(z %*% weights) else rowSums(z * W_row)
  active <- a$fit$events[rows, chart$groups[ids], drop = FALSE]
  moving <- matrix(FALSE, n, length(ids))
  lower <- matrix(-Inf, n, length(ids))
  upper <- matrix(Inf, n, length(ids))
  branch <- matrix("", n, length(ids))
  laws <- list()
  for (j in seq_along(ids)) {
    for (state in c(TRUE, FALSE)) {
      use <- active[, j] == state
      if (!any(use)) next
      law <- if (state) chart$priors[[ids[j]]] else chart$nulls[[ids[j]]]
      # A moderator without a gate is zero when the total heterogeneity is.
      if (is.null(law) && ids[j] %in% a$budget$ids) next
      indicator <- a$fit$choices[[ids[j]]][[if (state) "on" else "off"]]
      components <- if (inherits(law,"bt_mixture")) law$laws else list(law)
      selected <- use
      for (k in seq_along(components)) {
        law <- components[[k]]
        if (length(indicator)) use <- selected & indicator[rows]==k
        if (!any(use)) next
        if (inherits(law, "structured_law") && !inherits(law, "budget_law")) {
          .density_stop("The active shrinkage law requires joint prior integration.", kind = "method")
        }
        if (law$distribution != "point") {
          moving[use, j] <- TRUE
          lower[use, j] <- law$lower
          upper[use, j] <- law$upper
          branch[use, j] <- paste(state, k)
          monitors <- if (state) chart$scale_ids else chart$null_scale_ids
          multiplier <- if (state) chart$multipliers else chart$null_multipliers
          conditional_sd <- if (ids[j] %in% names(monitors)) {
            a$draws[rows, monitors[[ids[j]]]] * multiplier[[ids[j]]]
          }
          laws[[length(laws) + 1L]] <- list(column = j, use = use, law = law, sd = conditional_sd)
        }
      }
    }
  }
  coefficients <- if (is.null(W_row)) sweep(moving, 2L, weights, "*") else moving * W_row
  divisor <- rowSums(coefficients^2)
  if (any(divisor <= 0 | !is.finite(divisor))) .density_stop("Invalid continuous projection.")
  direction <- coefficients / divisor
  state <- apply(branch, 1L, paste, collapse = ",")
  if ("tau" %in% setdiff(colnames(a$draws), ids)) state <- paste(state, a$draws[rows, "tau"] == 0)
  if (is.null(W_row) && is.null(shared) && !length(chart$ordered) && length(ids) > 1L) {
    direction <- .posterior_direction(a, rows, z, moving, state, lower, upper,
                                      weights, direction, at, laws, method)
  }
  left <- rep(-Inf, n)
  right <- rep(Inf, n)
  gradient <- precision <- numeric(n)
  normal <- rep(TRUE, n)
  for (component in laws) {
    use <- component$use
    law <- component$law
    j <- component$column
    v <- direction[use, j]
    from <- z[use, j]
    nz_v <- v != 0
    if (any(nz_v)) {
      u_nz <- which(use)[nz_v]
      v_nz <- v[nz_v]
      f_nz <- from[nz_v]
      low <- x[u_nz] + (law$lower - f_nz) / v_nz
      high <- x[u_nz] + (law$upper - f_nz) / v_nz
      left[u_nz] <- pmax(left[u_nz], pmin(low, high))
      right[u_nz] <- pmin(right[u_nz], pmax(low, high))
    }
    if (!is.null(component$sd)) {
      var <- component$sd[use]^2
      gradient[use] <- gradient[use] - from * v / var
      precision[use] <- precision[use] + v^2 / var
    } else if (law$distribution == "normal") {
      p <- law$parameters
      gradient[use] <- gradient[use] + (p$mean - from) * v / p$sd^2
      precision[use] <- precision[use] + (v / p$sd)^2
    } else normal[use & (direction[, j] != 0)] <- FALSE
  }
  # For one moving coordinate with constant weight the endpoints are fixed exactly,
  # avoiding a tiny numerical displacement of a tested boundary such as tau = 0.
  if (is.null(W_row)) {
    single <- rowSums(moving) == 1L
    for (component in laws) {
      j <- component$column
      use <- component$use & single
      offset <- drop(z[use, -j, drop = FALSE] %*% weights[-j])
      bounds <- sort(c(component$law$lower, component$law$upper) * weights[j])
      left[use] <- offset + bounds[1L]
      right[use] <- offset + bounds[2L]
    }
  }
  theta <- time <- NULL
  change_tau <- identical(ids, "tau") && is.null(W_row)
  component_slope <- all(ids %in% unlist(lapply(a$component_scale$roots, "[[", "ids"), use.names = FALSE))
  random <- length(ids) == 1L && is.null(W_row) && ids %in% c("rho", a$mv$structure$cor_id)
  ordinary <- setdiff(ids, names(chart$ordered))
  ord_loc <- all(!vapply(chart$ordered, function(u) isTRUE(u$scale_component), logical(1)))
  ord_sc <- length(chart$ordered) > 0L && all(vapply(chart$ordered, function(u) {
    isTRUE(u$scale_component) && !length(u$component)
  }, logical(1)))
  if (!is.null(shared)) {
    # The covariance varies along this chart. The fixed-variance Gaussian
    # shortcut does not apply, even if every moving prior is Normal.
    normal[] <- FALSE
  } else if (ord_loc && all(ordinary %in% a$design$ids)) {
    X <- a$design$matrix
    rate <- direction[, match(ordinary, ids), drop = FALSE]
    for (id in intersect(ordinary, names(model$modifiers))) {
      multiplier <- model$modifiers[[id]]
      if (is.character(multiplier)) multiplier <- a$draws[rows, multiplier]
      k <- match(id, ordinary)
      rate[, k] <- rate[, k] * multiplier
    }
    theta <- if (length(ordinary)) rate %*% t(X[, ordinary, drop = FALSE]) else matrix(0, n, nrow(X))
    # A total changes every increment in its slice in the retained share
    # proportions. Shared allocation coordinates are never re-sampled.
    for (unit in chart$ordered) {
      shares <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
      effect <- shares %*% t(X[, unit$ids, drop = FALSE])
      theta <- theta + direction[, match(unit$total, ids)] * effect
    }
  } else if (!change_tau && !is.null(a$scale) && all(ordinary %in% a$scale$ids) &&
             (!length(chart$ordered) || ord_sc)) {
    X_s <- a$scale$matrix
    time <- if (length(ordinary)) {
      direction[, match(ordinary, ids), drop = FALSE] %*% t(X_s[, ordinary, drop = FALSE])
    } else matrix(0, n, nrow(X_s))
    for (unit in chart$ordered) {
      shares <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
      effect <- shares %*% t(X_s[, unit$ids, drop = FALSE])
      time <- time + direction[, match(unit$total, ids)] * effect
    }
  } else if (!change_tau && !random && !component_slope) {
    .density_stop("Unsupported replacement coordinate.", kind = "method")
  }

  if (is.null(shared)) {
    location <- .location(a)[rows, , drop = FALSE]
    tau <- .tau_draws(a)[rows, , drop = FALSE]
  }
  has_modifier_id <- any(ids %in% unlist(Filter(is.character, model$modifiers), use.names = FALSE))
  gaussian <- matrix(NA_real_, n, 2L)
  retained_loc <- NULL
  if (identical(method, "qCMDE") && is.null(shared) && identical(a$family, "normal") &&
      !is.null(a$selection) && !isTRUE(a$selection$sampling) && !is.null(theta) &&
      raw_n_weights == 1L && ncol(a$design$matrix) == 1L &&
      is.null(a$scale) && is.null(a$weights) && !has_modifier_id) {
    # Exact Gaussian retained-location conditioning for qCMDE on intercept-only
    # models: hold u_g = c_g x + b_g fixed across a retained pure-intercept
    # block so the observation predictor and selection normalizer are invariant
    # in x. Restricted to single-column designs so moderator collinearity cannot
    # make the conditional variance much narrower than the marginal posterior.
    s_plan <- a$selection
    draws_r <- a$draws[rows, , drop = FALSE]
    scales_r <- if (!is.null(a$component_scale)) .component_scales(a, draws_r) else NULL
    w_r <- if (is.null(a$mv)) {
      if (!is.null(a$cluster)) cbind(1 - draws_r[, "rho"], draws_r[, "rho"]) else matrix(1, n, 1L)
    } else .mv_weights(a, draws_r)
    cand_j <- integer(0)
    cand_G <- integer(0)
    for (j in seq_along(s_plan$keys)) {
      if (!identical(s_plan$source_roles[[j]], "condition")) next
      grp <- s_plan$membership[[j]]
      cols_j <- which(s_plan$owner == j)
      if (is.null(grp) || length(cols_j) != 1L) next
      G_j <- max(grp)
      if (G_j < 1L || !identical(sort(unique(as.integer(grp))), seq_len(G_j))) next
      first_j <- match(seq_len(G_j), grp)
      if (!all(theta == theta[, first_j[grp], drop = FALSE])) next
      ctx_ids <- .auxiliary_names(a, paste0("context", j))
      if (length(ctx_ids) != G_j || !all(ctx_ids %in% colnames(draws_r))) next
      sc_j <- if (is.null(scales_r)) tau else scales_r[[j]]
      sd_obs <- sc_j * sqrt(w_r[, cols_j])
      if (!all(sd_obs == sd_obs[, first_j[grp], drop = FALSE])) next
      cand_j <- c(cand_j, j)
      cand_G <- c(cand_G, G_j)
    }
    if (length(cand_j)) {
      j_use <- cand_j[which.min(cand_G)]
      grp <- s_plan$membership[[j_use]]
      G_j <- max(grp)
      first_j <- match(seq_len(G_j), grp)
      cols_j <- which(s_plan$owner == j_use)
      sc_j <- if (is.null(scales_r)) tau else scales_r[[j_use]]
      sd_g <- (sc_j * sqrt(w_r[, cols_j]))[, first_j, drop = FALSE]
      c_g <- theta[, first_j, drop = FALSE]
      ctx_g <- draws_r[, .auxiliary_names(a, paste0("context", j_use)), drop = FALSE]
      V_root <- tryCatch(chol(.sampling_cov(a)), error = function(e) NULL)
      if (!is.null(V_root)) {
        wh_th <- forwardsolve(t(V_root), t(theta))
        # Use the retained-location chart only on draws whose retained-block
        # likelihood information does not exceed the fixed sampling information
        # (depends only on sd_g, never on x or context), avoiding tiny-tau
        # precision spikes while keeping the conditioning chart statistically valid.
        cap <- colSums(wh_th^2)
        min_sd <- apply(sd_g, 1L, min)
        ratio_g <- matrix(0, n, G_j)
        pos_sd <- min_sd > 0
        if (any(pos_sd)) {
          ratio_g[pos_sd, ] <- c_g[pos_sd, , drop = FALSE] / sd_g[pos_sd, , drop = FALSE]
        }
        info <- rowSums(ratio_g^2)
        ok <- pos_sd & is.finite(info) & info > 0 & is.finite(cap) & cap > 0 & info <= cap
        if (any(ok)) {
          ok_norm <- ok & normal
          if (any(ok_norm)) {
            idx_rn <- which(ok_norm)
            prec_rn <- precision[idx_rn] + info[idx_rn]
            grad_rn <- gradient[idx_rn] + rowSums(ratio_g[idx_rn, , drop = FALSE] * ctx_g[idx_rn, , drop = FALSE])
            gaussian[idx_rn, 1L] <- x[idx_rn] + grad_rn / prec_rn
            gaussian[idx_rn, 2L] <- 1 / sqrt(prec_rn)
          }
          if (any(ok & !normal)) {
            retained_loc <- list(ok = ok, ctx = ctx_g, ratio = ratio_g)
          }
        }
      }
    }
  }
  if (identical(a$family, "normal") && !is.null(theta) && is.null(a$selection)) {
    if (!is.null(a$bias)) {
      mechanism <- a$bias$kind[a$draws[rows, "bias_indicator"]]
      normal <- normal & mechanism != "selection"
    }
    # Complete the square in the focal coordinate using the realized
    # regression slope, response variance and declared prior precision.
    draws <- a$draws[rows, , drop = FALSE]
    mean_y <- .bias_shift(a, draws, .cluster_location(a, draws, location, tau))
    residual <- -sweep(mean_y, 2L, a$y, "-")
    if (is.null(a$V) || .selected(a)) {
      inv <- 1 / sweep(.within(a, draws, tau)^2, 2L, a$se^2, "+")
      if (!is.null(a$weights)) inv <- sweep(inv, 2L, a$weights, "*")
      precision <- precision + rowSums(theta^2 * inv)
      gradient <- gradient + rowSums(residual * theta * inv)
    } else if (!is.null(a$mv$rank_one)) {
      # Solve against the same one-factor covariance as the joint likelihood.
      slope <- t(.rank_one_solve(a$mv$rank_one, t(tau), t(theta)))
      precision <- precision + rowSums(theta * slope)
      gradient <- gradient + rowSums(residual * slope)
    } else if (!is.null(a$mv) && !isTRUE(a$multilevel)) {
      # The full response covariance changes by draw. Whiten residual and
      # replacement slope block-by-block across the MV partition in C++.
      idx_n <- which(normal)
      if (length(idx_n)) {
        draws_n <- draws[idx_n, , drop = FALSE]
        tau_n <- if (!is.null(a$component_scale)) .component_scales(a, draws_n) else tau[idx_n, , drop = FALSE]
        weights_n <- .mv_weights(a, draws_n)
        theta_n <- theta[idx_n, , drop = FALSE]
        resid_n <- residual[idx_n, , drop = FALSE]
        storage.mode(theta_n) <- "double"
        storage.mode(resid_n) <- "double"
        storage.mode(weights_n) <- "double"
        if (!is.list(tau_n)) storage.mode(tau_n) <- "double"
        owner_n <- if (is.list(tau_n)) as.integer(.block_owner(a)) else NULL
        part_n <- lapply(a$mv$partition, as.integer)
        neq <- .Call(
          C_rm_mv_gaussian_normal_eq,
          theta_n, resid_n, a$V, a$mv$kernel, weights_n, tau_n, owner_n, part_n
        )
        if (is.list(neq) && !is.null(neq$error)) {
          .invalid("The marginal covariance is singular.")
        }
        precision[idx_n] <- precision[idx_n] + neq[, 1L]
        gradient[idx_n] <- gradient[idx_n] + neq[, 2L]
      }
    } else {
      for (i in which(normal)) {
        covariance <- a$V + .latent_cov(a, rows[i])
        whitened <- forwardsolve(t(chol(covariance)), cbind(theta[i, ], residual[i, ]))
        precision[i] <- precision[i] + sum(whitened[, 1L]^2)
        gradient[i] <- gradient[i] + sum(whitened[, 1L] * whitened[, 2L])
      }
    }
    gaussian[normal, 1L] <- x[normal] + gradient[normal] / precision[normal]
    gaussian[normal, 2L] <- 1 / sqrt(precision[normal])
  }

  fast_normal_lik <- is.null(shared) && identical(a$family, "normal") && is.null(a$selection) &&
    (is.null(a$V) || .selected(a)) && !random && !component_slope && !has_modifier_id &&
    ((!a$multilevel && !.jeffreys_tau(a)) || (!change_tau && is.null(time)))
  fast_cache <- NULL
  if (fast_normal_lik) {
    draws_sub <- a$draws[rows, , drop = FALSE]
    base_loc <- .bias_shift(a, draws_sub, .cluster_location(a, draws_sub, location, tau))
    base_within <- .within(a, draws_sub, tau)
    storage.mode(base_loc) <- "double"
    storage.mode(base_within) <- "double"
    has_sel <- .selected(a)
    base_omega <- if (has_sel) {
      om <- draws_sub[, sprintf("omega[%d]", seq_len(length(a$bias$cuts) - 1L)), drop = FALSE]
      storage.mode(om) <- "double"
      om
    } else NULL
    mode <- if (change_tau) {
      if (is.null(a$scale)) 1L else 2L
    } else if (!is.null(time)) {
      3L
    } else {
      0L
    }
    shift_mat <- if (mode == 0L) theta else if (mode == 3L) time else NULL
    if (!is.null(shift_mat)) storage.mode(shift_mat) <- "double"
    fast_cache <- list(
      y = as.double(a$y),
      se = as.double(a$se),
      base_loc = base_loc,
      base_within = base_within,
      shift = shift_mat,
      mode = mode,
      z_cuts = if (has_sel) as.double(a$bias$z) else NULL,
      sign = if (has_sel) as.double(a$bias$sign) else NULL,
      exempt = if (has_sel) as.logical(a$bias$exempt) else NULL,
      region = if (has_sel) as.integer(a$bias$region) else NULL,
      omega = base_omega,
      obs_w = if (is.null(a$weights)) NULL else as.double(a$weights)
    )
  }

  # For location-only charts on partitioned selection models, independent blocks
  # with identically zero slope theta[, j] are constant in the focal coordinate
  # and cancel exactly from both qCMDE and IWMDE ordinate ratios.
  sel_active_blocks <- NULL
  if (!is.null(a$selection) && is.null(shared) && !is.null(theta) &&
      !change_tau && is.null(time) && !random && !component_slope && !has_modifier_id) {
    nz_b <- which(vapply(a$selection$partition, function(j) any(theta[, j] != 0), logical(1)))
    if (length(nz_b) < length(a$selection$partition)) sel_active_blocks <- nz_b
  }

  ordinary_likelihood <- function(i, candidate, delta) {
    if (!is.null(retained_loc)) {
      is_r <- retained_loc$ok[i]
      if (all(is_r)) {
        return(-0.5 * rowSums((retained_loc$ctx[i, , drop = FALSE] -
                                 delta * retained_loc$ratio[i, , drop = FALSE])^2))
      }
      if (any(is_r)) {
        out_r <- numeric(length(i))
        ir <- i[is_r]
        out_r[is_r] <- -0.5 * rowSums((retained_loc$ctx[ir, , drop = FALSE] -
                                         delta[is_r] * retained_loc$ratio[ir, , drop = FALSE])^2)
        nr <- !is_r
        i_nr <- i[nr]
        eta_nr <- location[i_nr, , drop = FALSE] + delta[nr] * theta[i_nr, , drop = FALSE]
        out_r[nr] <- .conditional_loglik(a, rows[i_nr], eta_nr, tau[i_nr, , drop = FALSE],
                                         blocks = sel_active_blocks)
        return(out_r)
      }
    }
    if (!is.null(fast_cache)) {
      arg_delta <- if (fast_cache$mode == 1L) {
        as.double(candidate / weights[1L])
      } else if (fast_cache$mode == 2L) {
        as.double(candidate / (weights[1L] * z[i, 1L]))
      } else {
        as.double(delta)
      }
      res <- .Call(
        C_rm_normal_selection_cond_loglik,
        fast_cache$y, fast_cache$se, fast_cache$base_loc, fast_cache$base_within,
        as.integer(i), arg_delta, fast_cache$shift, fast_cache$mode,
        fast_cache$z_cuts, fast_cache$sign, fast_cache$exempt, fast_cache$region,
        fast_cache$omega, fast_cache$obs_w
      )
      if (is.list(res) && identical(res$error, "selection_normalizer")) {
        .numeric_error("A selection normalizer is outside numeric range.")
      }
      return(res)
    }
    eta <- location[i, , drop = FALSE]
    scale <- tau[i, , drop = FALSE]
    if (change_tau) {
      if (is.null(a$scale)) {
        scale[] <- candidate / weights[1L]
      } else {
        scale <- scale * (candidate / (weights[1L] * z[i, 1L]))
      }
    } else if (!is.null(time)) {
      scale <- scale * exp(delta * time[i, , drop = FALSE])
    } else if (!random && !component_slope) {
      eta <- eta + delta * theta[i, , drop = FALSE]
    }
    if (has_modifier_id) {
      changed <- a$draws[rows[i], , drop = FALSE]
      changed[, ids] <- candidate / weights[1L]
      eta <- BayesTools::bt_contributions(model, changed) %*% t(a$design$matrix)
    }
    if (component_slope || random) {
      changed <- a$draws[rows[i], , drop = FALSE]
      changed[, ids] <- z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      if (component_slope) scale <- .study_scales(a, changed)
      .conditional_loglik(a, rows[i], eta, scale, draws = changed)
    } else {
      .conditional_loglik(a, rows[i], eta, scale, blocks = sel_active_blocks)
    }
  }

  # Coordinates that divide the total heterogeneity have one joint prior.
  divided <- intersect(ids, a$budget$ids)
  if (length(divided)) {
    present <- .division_states(a, rows)
    along <- matrix(0, n, length(a$budget$ids), dimnames = list(NULL, a$budget$ids))
    along[, divided] <- if (length(ids) == 1L) 1 / weights[1L] else direction[, match(divided, ids)]
    along <- along * present[, a$budget$id]
  }
  moves_unit <- !length(divided) && .moves_unit(a, c(ordinary, unlist(lapply(chart$ordered, `[[`, "ids"), use.names = FALSE)))
  log_kernel <- function(i, candidate) {
    if (change_tau && .jeffreys_tau(a)) candidate <- .positive_scale(a, candidate)
    delta <- candidate - x[i]
    value <- if (is.null(shared)) ordinary_likelihood(i, candidate, delta) else {
      proposed <- a$draws[rows[i], , drop = FALSE]
      proposed[, ids] <- if (length(ids) == 1L && is.null(W_row)) candidate / weights[1L] else {
        z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      }
      .shared_sd_likelihood(a, proposed, shared, chart$ordered)
    }
    if (moves_unit) {
      moved <- a$draws[rows[i], , drop = FALSE]
      new <- if (length(ids) == 1L && is.null(W_row)) matrix(candidate / weights[1L], length(i), 1L) else {
        z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      }
      moved[, ordinary] <- new[, match(ordinary, ids)]
      # An ordered total moves all increments of its factor.
      for (unit in chart$ordered) moved[, unit$ids] <- new[, match(unit$total, ids)] * .ordered_unit_shares(moved, unit)
      # A likelihood of zero stays zero where the unit variance overflows.
      use <- is.finite(value)
      if (any(use)) value[use] <- value[use] + .division_density(a, rows[i[use]], moved[use, , drop = FALSE])
    }
    for (component in laws) {
      use <- component$use[i]
      if (!any(use) || inherits(component$law, "budget_law")) next
      j <- component$column
      changed <- if (length(ids) == 1L && is.null(W_row)) candidate[use] / weights[1L] else {
        moved <- z[i[use], j] + delta[use] * direction[i[use], j]
        # a value within the limits stays within them after rounding
        inside <- candidate[use] >= left[i[use]] & candidate[use] <= right[i[use]]
        moved[inside] <- pmin(pmax(moved[inside], component$law$lower), component$law$upper)
        moved
      }
      increment <- if (is.null(component$sd)) BayesTools::bt_log_density(component$law, changed) else {
        stats::dnorm(changed, 0, component$sd[i[use]], log = TRUE)
      }
      value[use] <- value[use] + increment
    }
    value
  }

  nuisance <- NULL
  if (method == "IWMDE") {
    # Never fit a weight against any column that contains the focal draw.
    # Multi-term residuals may have deficient rank, handled by QR.
    moving_ids <- unlist(lapply(chart$ordered, function(u) u$ids), use.names = FALSE)
    stable <- setdiff(c(names(model$priors), unique(unname(c(chart$scale_ids, chart$null_scale_ids))),
                        extra_nuisance_ids), c(ids, moving_ids, shared))
    stable <- intersect(stable, colnames(a$draws))
    nuisance <- a$draws[rows, stable, drop = FALSE]
    if (length(ids) > 1L) nuisance <- cbind(nuisance, (z - x * direction)[, -1L, drop = FALSE])
    if (!is.null(a$bias)) {
      bias_cols <- .iwmde_bias_nuisance(a, rows, c(ids, moving_ids, shared))
      if (ncol(bias_cols)) nuisance <- cbind(nuisance, bias_cols)
    }
    # Retained latent random effects (selection context / multilevel gamma) are
    # often strongly correlated with location parameters; include one scalar mean
    # per auxiliary block so the Chen proposal tracks the conditional mean without
    # overfitting high-dimensional latent vectors.
    excl_all <- c(ids, moving_ids, shared)
    aux_cols <- setdiff(grep("^(context[0-9]+|gamma)\\[", colnames(a$draws), value = TRUE), excl_all)
    if (length(aux_cols)) {
      aux_grp <- sub("\\[.*$", "", aux_cols)
      for (g in unique(aux_grp)) {
        g_cols <- aux_cols[aux_grp == g]
        g_mean <- rowMeans(a$draws[rows, g_cols, drop = FALSE])
        if (all(is.finite(g_mean)) && stats::sd(g_mean) > 0) {
          nuisance <- cbind(nuisance, g_mean)
        }
      }
    }
  }
  if (length(divided)) {
    plan <- BayesTools::bt_total_budget_plan(a$budget, x, a$draws[rows, , drop = FALSE], along, present, log_kernel, gaussian, left, right)
  } else {
    plan <- .robma_ordinate_plan(
      x = x, log_kernel = log_kernel, gaussian = gaussian,
      lower = left, upper = right, nuisance = nuisance,
      log_link = !is.null(time) || component_slope
    )
  }
  plan$component <- state
  plan$unverified <- isTRUE(attr(direction, "unverified"))
  plan
}

# Model and estimand in .ordinate_plan().
.iwmde_bias_nuisance <- function(a, rows, exclude = character()) {
  if (is.null(a$bias)) return(matrix(numeric(), nrow = length(rows), ncol = 0L))
  cn <- colnames(a$draws)
  cols <- c(intersect(c("PET", "PEESE", "bias_indicator"), cn),
            cn[startsWith(cn, "omega[")])
  cols <- setdiff(unique(cols), exclude)
  if (!length(cols)) return(matrix(numeric(), nrow = length(rows), ncol = 0L))
  a$draws[rows, cols, drop = FALSE]
}

