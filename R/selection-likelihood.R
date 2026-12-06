# ============================================================================ #
# selection-likelihood.R
# ============================================================================ #
#
# Conditional Gaussian vector selection preparation. Generic numerical and
# random-covariance compilation is owned by BayesTools; this file supplies the
# meta-analytic covariance and constructor integration.
#
# ============================================================================ #


SELNORM_CLUSTER_QUADRATURE_ORDERS <-
  c(15L, 31L, 63L, 127L, 255L, 511L, 1023L)
# One shared sequence for every certified factor rank. How far a block climbs
# it is a property of the block, not of its rank: the nested rule over a forest
# support costs `order^(depth + 1)` and the tensor fallback `order^rank`, and
# the kernels stop at the first rule that exceeds their node budget.
SELNORM_FACTOR_QUADRATURE_ORDERS <-
  c(3L, 5L, 7L, 9L, 11L, 15L, 21L, 31L, 43L, 63L, 95L)

# Largest certified factor rank the deterministic routes accept. Mirrors
# SELNORM_FACTOR_MAX_RANK in src/selnorm/selnorm.h.
SELNORM_FACTOR_MAX_RANK <- 8L

# Node budget one deterministic factor rule may spend. Mirrors
# selnorm_factor_node_budget in src/selnorm/selnorm-mv.cc.
SELNORM_FACTOR_NODE_BUDGET <- 262144


.selection_transition_rule_resolves <- function(nodes, mean, residual_sd, loading,
                                                sei, selection, axes = seq_len(ncol(loading))) {

  if (!is.null(selection$kernel_mode) && selection$kernel_mode[[1L]] == SELKERNEL_NORMAL) return(TRUE)
  omega <- as.numeric(selection$omega[1L, ])
  cuts <- selection$z_lower[seq_len(length(omega) - 1L)]
  cuts <- cuts[is.finite(cuts) & utils::head(omega, -1L) != utils::tail(omega, -1L)]
  if (!length(cuts) || !length(axes)) return(TRUE)
  nodes <- sort(nodes)
  if (length(nodes) < 2L || any(!is.finite(nodes)) || any(diff(nodes) <= 0)) return(FALSE)
  coupled_intervals <- utils::head(nodes, -1L) <= 3 & utils::tail(nodes, -1L) >= -3
  coupled_gap <- if (any(coupled_intervals)) max(diff(nodes)[coupled_intervals]) else Inf
  for (axis in axes) {
    coefficient <- loading[, axis]
    active <- which(coefficient != 0)
    if (!length(active)) next
    if (any(!is.finite(coefficient[active])) || any(!is.finite(mean[active])) ||
        any(!is.finite(residual_sd[active]) | residual_sd[active] <= 0)) return(FALSE)
    other <- setdiff(seq_len(ncol(loading)), axis)
    coupled <- length(other) > 0L && any(rowSums(loading[active, other, drop = FALSE] != 0) > 0L)
    if (coupled) {
      if (any(coupled_gap * abs(coefficient[active]) > residual_sd[active])) return(FALSE)
      next
    }
    for (row in active) for (cut in cuts) {
      center <- (selection$sign * cut * sei[row] - mean[row]) / coefficient[row]
      if (is.na(center)) return(FALSE)
      # Exterior transitions still require the existing Gaussian-tail gates.
      if (center <= nodes[1L] || center >= utils::tail(nodes, 1L)) next
      lower <- findInterval(center, nodes)
      gap <- nodes[lower + 1L] - nodes[lower]
      if (nodes[lower] == center && lower > 1L) gap <- max(gap, nodes[lower] - nodes[lower - 1L])
      if (gap * abs(coefficient[row]) > residual_sd[row]) return(FALSE)
    }
  }
  TRUE
}

# The decision of .selection_transition_rule_resolves() for one scalar axis
# (a 1 x 1 loading) at each posterior row of `rows`, without a one-row
# selection context per row. `mean`, `residual_sd` and `coefficient` hold one
# value per element of `rows`; `sei` is the scalar selection SE; `selection` is
# the full context and supplies the fields the rule reads: `kernel_mode`,
# `omega`, `z_lower` and `sign`.
.selection_scalar_transition_rule_resolves <- function(nodes, mean, residual_sd, coefficient,
                                                       sei, selection, rows) {

  resolved <- rep(TRUE, length(rows))
  kernel_mode <- selection$kernel_mode
  normal <- if (is.null(kernel_mode)) FALSE else {
    (if (length(kernel_mode) == 1L) kernel_mode else kernel_mode[rows]) == SELKERNEL_NORMAL
  }
  omega <- selection$omega[rows, , drop = FALSE]
  n_cuts <- ncol(omega) - 1L
  cuts <- selection$z_lower[seq_len(n_cuts)]
  changed <- omega[, seq_len(n_cuts), drop = FALSE] != omega[, seq_len(n_cuts) + 1L, drop = FALSE] &
    rep(is.finite(cuts), each = length(rows))
  reaches_nodes <- !normal & rowSums(changed) > 0L
  if (!any(reaches_nodes)) return(resolved)
  nodes <- sort(nodes)
  if (length(nodes) < 2L || any(!is.finite(nodes)) || any(diff(nodes) <= 0)) {
    return(!reaches_nodes)
  }
  active <- reaches_nodes & !is.na(coefficient) & coefficient != 0
  invalid <- active & (!is.finite(coefficient) | !is.finite(mean) |
                         !is.finite(residual_sd) | residual_sd <= 0)
  resolved[invalid] <- FALSE
  tested <- which(active & !invalid)
  if (!length(tested)) return(resolved)
  centers <- (matrix(selection$sign * cuts * sei, length(tested), n_cuts, byrow = TRUE) -
                mean[tested]) / coefficient[tested]
  used <- changed[tested, , drop = FALSE]
  failed <- rowSums(used & is.na(centers)) > 0L
  interior <- which(used & !is.na(centers) & centers > nodes[1L] &
                      centers < nodes[length(nodes)])
  if (length(interior)) {
    lower <- findInterval(centers[interior], nodes)
    gap <- nodes[lower + 1L] - nodes[lower]
    tied <- nodes[lower] == centers[interior] & lower > 1L
    gap[tied] <- pmax(gap[tied], nodes[lower[tied]] - nodes[lower[tied] - 1L])
    tested_row <- (interior - 1L) %% length(tested) + 1L
    failed[tested_row[gap * abs(coefficient[tested][tested_row]) >
                        residual_sd[tested][tested_row]]] <- TRUE
  }
  resolved[tested[failed]] <- FALSE
  resolved
}

.selnorm_factor_rule_affordable <- function(order, exponent) {

  as.double(order)^as.double(exponent) <= SELNORM_FACTOR_NODE_BUDGET
}


#' Control numerical integration of selection likelihoods
#'
#' @description
#' Creates numerical integration settings for the product and best-p-value
#' selection likelihoods used by [bselmodel()], [bselmodel.mv()], [RoBMA()], and
#' [RoBMA.mv()]. Covariance factors use deterministic sequences of
#' Gauss-Hermite rules. Certified factors of structural rank one through eight
#' use deterministic interval refinement for rank-one product fallbacks and
#' randomized quasi-Monte Carlo for other unresolved factor integrals.
#' General covariance blocks with
#' product weights first try same-diagonal covariance approximations with a
#' common Gaussian factor and independent group factors. Monotone weights
#' permit covariance bounds on the normalizer. Two-sided and other nonmonotone
#' weights require a covariance-perturbation bound; agreement of auxiliary
#' normalizers alone is insufficient. The absolute bound uses the total
#' variation of the step weights. Strictly positive weights also permit a
#' relative Gaussian covariance bound, including reconstructed diagonal and
#' factor rounding, which remains useful for tiny normalizers. Their original
#' full covariance remains authoritative.
#' The covariance error bound, estimated
#' quadrature error, and a bound on Gaussian mass outside the quadrature nodes
#' share one numerical error budget. Interior quadrature error is estimated,
#' so this is not a rigorous probability interval. Unsupported or unresolved
#' cases use randomized quasi-Monte Carlo in the dense conditional-normal
#' representation.
#' Under product weights, a deterministic rung of the factor or cluster
#' quadrature ladder is accepted by a shift-amplitude certificate. Shifting the
#' nodes of one latent axis by a fraction of the node gap and reweighting leaves
#' the integral unchanged, so the change of the rule under half and quarter gap
#' shifts of each axis measures its aliasing error. The rung's successive
#' changes must be within `relative_tolerance`, the summed shift amplitudes must
#' not exceed half of it, and twice their sum, together with the exterior
#' Gaussian mass, must fit within it. A rung must also resolve the selection
#' edges: the edge width (conditional residual SD divided by the absolute
#' loading) is at least 0.15 times the node gap. When no rung is accepted,
#' rank-one clusters, tensors of rank at most two and depth-one forests try the
#' average of the finest rung over four shifts per axis before sparse grids and
#' the randomized fallback. That average asks the edges for at least one eighth
#' of the node gap, with a separate penalty for each axis's row count, and is used only when
#' `relative_tolerance` is at least 0.005, the tolerance at which its checks
#' were calibrated. For product weights with selection transitions, the ladder
#' and this refinement tier use the smaller of `relative_tolerance` and 0.005
#' for their acceptance checks: a loose request must not relax the calibration
#' of these deterministic rules. After these checks decline, rank-one product
#' integrals refine bounds over the complete Gaussian line, including both tails.
#' Exact row groups and nonnegative excess weights give interval extrema; the
#' returned midpoint must satisfy the requested relative tolerance against both
#' bounds. Floating arithmetic uses an explicit working-precision allowance,
#' rather than a universal guarantee for library probability evaluations.
#' Insufficient work or unresolved arithmetic is rejected without a QMC retry.
#' Other randomized fallbacks retain the requested tolerance and their empirical
#' diagnostics. The best-p-value rule and the other deterministic routes
#' instead require that the node gap across an interior transition not exceed
#' its conditional residual SD divided by the absolute loading; coupled axes use
#' conservative central node spacing. Unresolved candidates refine or use the
#' existing fallback; the numerical settings and likelihood target are
#' unchanged. These checks are heuristics, not a bound on the total integration
#' error, including reciprocal normalizers.
#' Each fit or post-fit request uses a fixed integration design, so repeated
#' likelihood evaluations are deterministic. One-observation blocks are evaluated
#' analytically.
#'
#' Post-fit dense two-bin product normalizers can use a bounded interpolation
#' of the standard-normal CDF. Its deterministic error is included in the same
#' numerical error budget, separately from Monte Carlo standard error. Other
#' weights, arithmetic outside its supported range, or insufficient error
#' budgets retain the ordinary scalar primitive. An unresolved interpolation
#' attempt retries the ordinary covariance-envelope calculation before QMC.
#' Fitting and random generation retain their ordinary scalar primitive.
#'
#' The numerical defaults are package operating settings, not statistical
#' estimands or literature-mandated constants. `points_per_scramble`,
#' `max_points_per_scramble`, and `scrambles` set the fixed computational
#' design, while
#' `relative_tolerance` sets its diagnostic acceptance rule. Increasing a
#' budget changes only the numerical evaluation of the same likelihood target.
#'
#' For qCMDE/IWMDE post-fit densities and hypotheses in Gaussian selection
#' models, pass this object as
#' `density_control$integration_control`, for example
#' `density_control = list(integration_control = set_selection_likelihood_control(max_points_per_scramble = 32768))`.
#' The default `NULL` retains the fitted integration settings. An explicit
#' control rebuilds a temporary execution plan from the stored covariance
#' metadata without changing the fitted object or its posterior draws.
#' In fitting and qCMDE/IWMDE likelihood evaluation, the maximum point budget
#' controls factor QMC fallback and the rank-one product refinement work ceiling.
#' For rank-one refinement, `max_points_per_scramble` and `scrambles` allow at
#' most their product (with `max_points_per_scramble` rounded up to an even
#' number) times the active exact row-group count times the positive
#' excess-weight bin count in scalar probability evaluations. This includes
#' latent interval masses and bound preparation. Active intervals are limited
#' to the same product and to the existing native node ceiling.
#' `points_per_scramble` initializes QMC
#' routes only. Post-fit full-event and partial-event
#' calculations, including z-plots and sensitivity diagnostics, also refine
#' dense QMC evaluations up to that budget. Analytic and deterministic
#' quadrature rules remain unchanged.
#'
#' @param points_per_scramble nominal number of integrand evaluations per
#'   randomized quasi-Monte Carlo scramble for certified factor
#'   fallbacks, and the number of shifted Halton points for general covariance
#'   blocks.
#'   Factor likelihood-normalizer fallbacks under product weights combine the
#'   prior Gaussian with a Gaussian at the tilted mean and covariance of the
#'   finest quadrature rung and a copy with 1.5 times its standard deviations,
#'   where the quadrature provides them (tensors and depth-one forests
#'   with at least three finite rules, exterior mass covered
#'   and a positive definite covariance). Otherwise, and for the best-p-value
#'   rule, they combine the prior Gaussian with proposals optimized from zero
#'   and selection-boundary starting points. Every finite optimized candidate is
#'   retained, including candidates that locate the same mode. The total count
#'   is divided as evenly as possible across the proposals, and importance
#'   weights use the actual allocation.
#'   Odd likelihood-normalizer factor budgets use the next even total because
#'   the fixed design uses two streams. This count
#'   is the initial nested-design budget, not an accuracy guarantee. The
#'   integration diagnostics determine whether it is adequate for each
#'   evaluated likelihood state.
#'   Selected-density projection fallbacks instead retain the prior Gaussian
#'   and one proposal optimized from zero.
#' @param max_points_per_scramble largest nested-design budget used for a
#'   certified factor fallback, including fitting-time refinement, or a post-fit Gaussian event
#'   calculation, when the initial `points_per_scramble` budget fails its
#'   integration diagnostic. Refinement doubles the point count up to this
#'   value while reusing the same fixed design.
#'   Rank-one product fallback instead uses this maximum and `scrambles` as
#'   the deterministic scalar-probability work ceiling described above.
#' @param scrambles number of independent randomized shifts used to estimate
#'   integration error for certified factors and general covariance
#'   blocks. The stopping multiplier of `relative_tolerance` (2.36) is that of
#'   the default eight scrambles and does not change with this number.
#'   It also scales the rank-one product deterministic work ceiling.
#' @param relative_tolerance largest accepted successive relative quadrature
#'   change for factor integration, or the largest nested-design relative
#'   change and 2.36 times the relative Monte Carlo standard error for a factor
#'   fallback and for the conditioned-sampling normalizer.
#'   Rank-one product interval refinement checks the relative radius of the
#'   returned midpoint against both bounds. A rejected dense three-row
#'   product normalizer can also use this refinement with an auxiliary
#'   one-factor covariance, including near a zero residual variance.
#'   Acceptance bounds the error against the supplied covariance matrix.
#'   General covariance
#'   blocks and Gaussian event integrals use 2.36 times the relative Monte
#'   Carlo standard error alone. Dense covariance-envelope
#'   quadrature additionally requires the
#'   sum of covariance-bound width, twice the successive quadrature change,
#'   the relative exterior-mass bound, and any post-fit CDF interpolation error
#'   to satisfy this tolerance. Factor quadrature also checks exterior Gaussian
#'   mass before accepting rule agreement; an unresolved rule sequence uses the
#'   existing QMC fallback. The returned deterministic candidate also requires
#'   its shift-amplitude certificate under product weights (summed shift
#'   amplitudes within half of this tolerance and twice their sum, with the
#'   exterior mass, within the tolerance; the four-shift average that follows a
#'   rejected ladder is used only for tolerances of at least 0.005) or, on the
#'   other routes, selection-transition resolution; coarser comparison rules
#'   retain their actual values without an added resolution requirement. The
#'   randomized fallback stops when the larger of its relative change and 2.36
#'   times its relative Monte Carlo standard error (the 97.5% quantile of
#'   Student's t distribution with seven degrees of freedom, for eight
#'   scrambles) is within this tolerance, and a result that does not pass that
#'   test is rejected; the reported standard error stays unscaled, and the
#'   criterion does not bound the error of the accepted value. Zplot
#'   projections additionally check density error relative to the peak within
#'   each posterior draw and raw normalizer-mass diagnostics, including their
#'   bounded approximation and omission terms. These diagnostics do not certify
#'   the total integrated error of a compressed displayed curve; see
#'   [as_zplot.brma()].
#' @param seed non-negative integer used only to create fixed quasi-Monte Carlo
#'   designs. It does not alter R's random-number state.
#'
#' @return A `RoBMA_selection_likelihood_control` object.
#'
#' @export
set_selection_likelihood_control <- function(
    points_per_scramble = 512L, max_points_per_scramble = 8192L,
    scrambles = 8L,
    relative_tolerance = 0.005, seed = 1L) {

  BayesTools::check_int(
    points_per_scramble,
    "points_per_scramble",
    lower = 8L,
    upper = .Machine$integer.max,
    check_length = 1L,
    allow_NA = FALSE
  )
  BayesTools::check_int(
    max_points_per_scramble,
    "max_points_per_scramble",
    lower = points_per_scramble,
    upper = .Machine$integer.max,
    check_length = 1L,
    allow_NA = FALSE
  )
  BayesTools::check_int(
    scrambles,
    "scrambles",
    lower = 2L,
    upper = .Machine$integer.max,
    check_length = 1L,
    allow_NA = FALSE
  )
  BayesTools::check_real(
    relative_tolerance,
    "relative_tolerance",
    lower = 0,
    upper = 1,
    check_length = 1L,
    allow_NA = FALSE
  )
  if (relative_tolerance == 0) {
    stop("'relative_tolerance' must be positive.", call. = FALSE)
  }
  BayesTools::check_int(
    seed,
    "seed",
    lower = 0L,
    upper = .Machine$integer.max,
    check_length = 1L,
    allow_NA = FALSE
  )

  structure(
    list(
      points_per_scramble     = as.integer(points_per_scramble),
      max_points_per_scramble = as.integer(max_points_per_scramble),
      scrambles               = as.integer(scrambles),
      relative_tolerance      = as.numeric(relative_tolerance),
      seed                    = as.integer(seed)
    ),
    class = c("RoBMA_selection_likelihood_control", "list")
  )
}


.check_selection_likelihood_control <- function(
    control, argument = "selection_control") {

  if (!inherits(control, "RoBMA_selection_likelihood_control")) {
    stop(
      "'", argument, "' must be created by ",
      "set_selection_likelihood_control().",
      call. = FALSE
    )
  }
  do.call(set_selection_likelihood_control, unclass(control))
}


# Reuse fitted covariance metadata when a post-fit call requests another design.
.selection_joint_execution_plan_with_control <- function(plan, control) {

  if (all(vapply(names(control), function(name) {

    identical(plan[[name]], control[[name]])
  }, logical(1)))) {
    return(plan)
  }

  if (identical(plan[["statistical_target"]], "whole_sampling_error_selection")) {
    for (name in names(control)) plan[[name]] <- control[[name]]
    plan[["designs"]] <- lapply(plan[["designs"]], function(design) {
      if (length(design) == 1L) return(design)
      BayesTools::selection_qmc_design(
        dimensions = dim(design)[[3L]], points = control[["max_points_per_scramble"]],
        scrambles = control[["scrambles"]], seed = control[["seed"]]
      )
    })
    return(plan)
  }

  updated <- .selection_joint_execution_plan(
    row_blocks             = plan[["row_blocks"]],
    block_methods          = plan[["block_methods"]],
    factor_ranks           = plan[["factor_ranks"]],
    selection_control      = control,
    sampling               = plan[["sampling"]],
    sampling_factor_blocks = plan[["sampling_factor_blocks"]],
    random_covariance      = plan[["random_covariance"]]
  )
  updated[["selection_spec"]] <- plan[["selection_spec"]]
  updated
}


.data_selection_model <- function(data) {

  model <- attr(data, "selection_model", exact = TRUE)
  if (!is.null(model) &&
      (!inherits(model, "RoBMA_selection_model") ||
       !identical(model[["schema_version"]], 3L))) {
    stop("The fitted selection-model specification is invalid.", call. = FALSE)
  }
  model
}


.is_data_joint_selection <- function(data) {

  !is.null(.data_selection_model(data))
}


.selection_retains_estimate <- function(data) {

  model <- .data_selection_model(data)
  !is.null(model) && identical(model[["estimate_random_effects"]], "condition") &&
    isTRUE(model[["applicability"]][["estimate_random_effects"]])
}


.selection_integrates_estimate <- function(data) {

  model <- .data_selection_model(data)
  !is.null(model) && identical(model[["estimate_random_effects"]], "integrate") &&
    isTRUE(model[["applicability"]][["estimate_random_effects"]])
}


.selection_retains_other_random <- function(data) {

  model <- .data_selection_model(data)
  !is.null(model) && identical(model[["other_random_effects"]], "condition") &&
    isTRUE(model[["applicability"]][["other_random_effects"]])
}


.selection_retains_any_random <- function(data) {

  .selection_retains_estimate(data) || .selection_retains_other_random(data)
}


.selection_retains_sampling <- function(data) {

  model <- .data_selection_model(data)
  !is.null(model) && identical(model[["known_sampling_variance"]], "condition") &&
    isTRUE(model[["applicability"]][["known_sampling_variance"]])
}


.selection_all_sources_conditioned <- function(data) {

  if (!.selection_retains_sampling(data)) return(FALSE)
  sources <- .data_selection_model(data)[["sources"]][["random"]]
  all(vapply(sources, function(source) isTRUE(source[["retained"]]), logical(1L)))
}


.setup_uses_joint_selection_likelihood <- function(setup) {

  .is_data_joint_selection(setup[["data"]])
}


# Likelihood weights are powers of the log scores. They do not change the
# observation law, its CDF or its tails, which are those of the same setup
# without weights. Weighted joint-selection setups therefore evaluate the law
# on a copy without weights and multiply only the pointwise log scores.
.setup_weighted_joint_selection <- function(setup) {

  identical(setup[["outcome_type"]], "norm") &&
    !is.null(setup[["weights"]]) &&
    .setup_uses_joint_selection_likelihood(setup)
}


.setup_without_likelihood_weights <- function(setup) {

  data <- setup[["data"]]
  attr(data, "weights")          <- FALSE
  data[["outcome"]][["weights"]] <- rep(NA, nrow(data[["outcome"]]))
  setup[["data"]]    <- data
  setup[["weights"]] <- NULL

  return(setup)
}


.data_selection_execution_plan <- function(data) {

  plan <- attr(data, "selection_execution_plan", exact = TRUE)
  if (.is_data_joint_selection(data) && is.null(plan)) {
    stop(
      "The fitted selection execution plan is unavailable.",
      call. = FALSE
    )
  }
  if (!is.null(plan) &&
      (!inherits(plan, "RoBMA_selection_execution_plan") ||
       !identical(plan[["schema_version"]], 5L))) {
    stop(
      "The fitted selection execution plan is invalid.",
      call. = FALSE
    )
  }

  .selection_joint_migrate_factor_quadrature(plan)
}


# Everything the joint selection block likelihood reads from the fitted data
# alone: the migrated execution plan, the sampling diagonal it implies, and the
# structural predicates the blocks are assembled with. Bridge sampling resolves
# this once for the whole bridge; the batched post-fit routes resolve it once
# per call. Passing it down replaces one attribute read, schema check and
# quadrature migration per row block with none.
.selection_joint_static <- function(data) {

  execution_plan <- .data_selection_execution_plan(data)

  list(
    execution_plan       = execution_plan,
    sampling_diagonal    = .selection_joint_sampling_diagonal(
      execution_plan[["sampling"]]
    ),
    is_random            = .is_data_random(data),
    is_weights           = .is_data_weights(data),
    integrates_estimate  = .selection_integrates_estimate(data),
    retains_estimate     = .selection_retains_estimate(data),
    retains_other_random = .selection_retains_other_random(data),
    plan_native          = .selection_joint_plan_native_args(execution_plan),
    block_native_cache   = new.env(parent = emptyenv()),
    factor_block_cache   = new.env(parent = emptyenv())
  )
}


# The row blocks' constant kernel arguments for one set of observation vectors.
# A bridge evaluates the same observations for every state; a post-fit batch
# that changes them rebuilds the set.
.selection_joint_block_native_cache <- function(static, yi, sei, obs_bin,
                                                execution_plan) {

  cache <- static[["block_native_cache"]]
  if (!is.environment(cache)) {
    return(NULL)
  }
  if (identical(cache[["yi"]], yi) && identical(cache[["sei"]], sei) &&
      identical(cache[["obs_bin"]], obs_bin)) {
    return(cache[["blocks"]])
  }

  blocks <- lapply(execution_plan[["row_blocks"]], function(rows) {

    .selection_joint_block_native_args(
      yi      = yi[rows],
      sei     = sei[rows],
      obs_bin = obs_bin[rows]
    )
  })
  cache[["yi"]]      <- yi
  cache[["sei"]]     <- sei
  cache[["obs_bin"]] <- obs_bin
  cache[["blocks"]]  <- blocks

  blocks
}


.selection_joint_block_native <- function(blocks, block_index) {

  if (is.null(blocks)) NULL else blocks[[block_index]]
}


# The sampling residual variance, loading and support of one row block. They
# are functions of the fitted plan and the number of evaluated states, so a
# bridge builds them once per block instead of once per state.
.selection_joint_factor_block_sampling_parts <- function(
    static, execution_plan, block_index, S, block_n) {

  cache <- static[["factor_block_cache"]]
  key   <- paste0(block_index, "@", S)
  if (is.environment(cache)) {
    parts <- cache[[key]]
    if (!is.null(parts)) {
      return(parts)
    }
  }

  sampling <- execution_plan[["sampling_factor_blocks"]][[block_index]]
  parts <- list(
    residual_variance = matrix(
      sampling[["diagonal"]],
      nrow = S,
      ncol = block_n,
      byrow = TRUE
    ),
    loading_parts = list(),
    support_parts = list()
  )
  if (sampling[["rank"]] > 0L) {
    part <- array(0, dim = c(S, block_n, sampling[["rank"]]))
    for (factor in seq_len(sampling[["rank"]])) {
      part[, , factor] <- matrix(
        sampling[["loading"]][, factor],
        nrow = S,
        ncol = block_n,
        byrow = TRUE
      )
    }
    parts[["loading_parts"]] <- list(part)
    parts[["support_parts"]] <- list(sampling[["loading"]] != 0)
  }
  if (is.environment(cache)) {
    cache[[key]] <- parts
  }

  parts
}


# The execution plan's own native kernel arguments. They are constants of the
# fitted plan, so a bridge passes them through the coercion guards once instead
# of once per kernel call and row block.
.selection_joint_plan_native_args <- function(execution_plan) {

  .selection_runtime_ensure()
  quadrature        <- execution_plan[["quadrature"]]
  factor_quadrature <- execution_plan[["factor_quadrature"]]

  list(
    quadrature_nodes = .native_numeric_vector(quadrature[["nodes"]]),
    quadrature_log_weights =
      .native_numeric_vector(quadrature[["log_weights"]]),
    quadrature_orders = .native_numeric_vector(quadrature[["orders"]]),
    factor_nodes = .native_numeric_vector(factor_quadrature[["nodes"]]),
    factor_log_weights =
      .native_numeric_vector(factor_quadrature[["log_weights"]]),
    factor_orders = .native_numeric_vector(factor_quadrature[["orders"]]),
    designs = lapply(execution_plan[["designs"]], .native_numeric_vector),
    factor_points_per_proposal = .native_integer_vector(
      execution_plan[["factor_points_per_proposal"]]
    ),
    factor_max_points_per_proposal = .native_integer_vector(
      execution_plan[["factor_max_points_per_proposal"]]
    ),
    scrambles = .native_integer_vector(execution_plan[["scrambles"]]),
    relative_tolerance = .native_numeric_vector(
      execution_plan[["relative_tolerance"]]
    )
  )
}


# A missing design is an empty argument, as the coercion guard made it.
.selection_joint_plan_design <- function(plan_native, design_key) {

  design <- plan_native[["designs"]][[design_key]]
  if (is.null(design)) numeric() else design
}


# The row block's own constant kernel arguments. A bridge evaluates the same
# rows for every state, so the block cache below coerces them once.
.selection_joint_block_native_args <- function(yi, sei, obs_bin) {

  list(
    yi      = .native_numeric_vector(yi),
    sei     = .native_numeric_vector(sei),
    obs_bin = .native_integer_vector(obs_bin)
  )
}


.selection_joint_setup_static <- function(setup, static = NULL) {

  if (!is.null(static)) {
    return(static)
  }

  .selection_joint_static(setup[["data"]])
}


# Plans stored before the quadrature was budgeted by support shape kept one rule
# sequence per factor rank, keyed by rank. The sequences are constants of the
# code, not of the fit -- the model, the blocks and every other planned field
# are unchanged -- so a stored plan takes the current ladder rather than being
# unreadable. Refinement still stops on the same relative tolerance.
.selection_joint_migrate_factor_quadrature <- function(plan) {

  quadrature <- plan[["factor_quadrature"]]
  if (is.null(quadrature) || !is.null(quadrature[["orders"]])) {
    return(plan)
  }

  plan[["factor_quadrature"]] <- .selection_joint_factor_quadrature_rules()

  plan
}


# MEASUREMENT CANDIDATE, not for merging: whether block 'block' of the
# prior_random() 'prior_random' has no declared parameterization, neither its
# own nor the top-level one.
.random_block_parameterization_undeclared <- function(prior_random, block) {

  inherits(prior_random, "prior_random") &&
    is.null(prior_random[["parameterization"]]) &&
    is.null(prior_random[["blocks"]][[block]][["parameterization"]])
}

# MEASUREMENT CANDIDATE, not for merging: 'prior_random' with block 'block'
# declared noncentered (a block without an entry gets one with only that
# declaration).
.random_block_declare_noncentered <- function(prior_random, block) {

  if (is.null(prior_random[["blocks"]][[block]])) {
    prior_random[["blocks"]][[block]] <- BayesTools::random_block(parameterization = "noncentered")
  } else {
    prior_random[["blocks"]][[block]][["parameterization"]] <- "noncentered"
  }

  prior_random
}


.prepare_selection_model_object <- function(object) {

  data   <- object[["data"]]
  priors <- .selection_bias_priors(object[["priors"]])
  models <- lapply(priors, BayesTools::selection_model_spec)
  active <- vapply(seq_along(priors), function(i) {

    !is.null(models[[i]]) && priors[[i]][["prior_weights"]] > 0
  }, logical(1))
  if (!any(active)) {
    attr(object[["data"]], "selection_binding") <- NULL
    return(object)
  }
  common <- models[[which(active)[[1L]]]]
  modes  <- c("estimate_random_effects", "other_random_effects", "known_sampling_variance")
  if (any(vapply(models[active], function(model) {

    !identical(model[modes], common[modes])
  }, logical(1)))) {
    stop(
      "Active weightfunction branches must use the same 'estimate_random_effects', ",
      "'other_random_effects', and 'known_sampling_variance' settings.",
      call. = FALSE
    )
  }

  random_sources <- list()
  if (.is_data_random(data)) {
    design <- .object_bayestools_formula_design(
      object                 = object,
      parameter              = "mu",
      source                 = "location",
      random_effects_compile = NULL
    )
    object[["formula_design"]][["mu"]] <- design
    roles <- BayesTools::random_effects_level_roles(
      design[["random_effects"]], n_rows = nrow(data[["outcome"]])
    )
    random_sources <- lapply(design[["random_effects"]], function(term) {

      name <- .random_effect_term_block_name(term)
      role <- roles[[name]]
      mode <- if (identical(role, "estimate")) {
        "estimate_random_effects"
      } else "other_random_effects"
      list(
        name     = name,
        role     = role,
        retained = identical(common[[mode]], "condition")
      )
    })
    declared_noncentered <- FALSE
    for (term in design[["random_effects"]]) {
      name <- .random_effect_term_block_name(term)
      source <- random_sources[[match(name, vapply(random_sources, `[[`, character(1L), "name"))]]
      if (isTRUE(source[["retained"]])) next
      if (identical(term[["parameterization_resolved"]], "mean_centered")) {
        stop("Mean-centered parameterization is unavailable for integrated selection source '",
             name, "'. Use 'random_block(parameterization = \"centered\")' or ",
             "'random_block(parameterization = \"noncentered\")' in 'prior_heterogeneity'.",
             call. = FALSE)
      }
      # MEASUREMENT CANDIDATE, not for merging: the fit passes
      # sampler_policy = "default", whose mean-centering rule would
      # mean-center an integrated source left undeclared; declaring it
      # noncentered (its meaning without a policy) keeps the policy off it.
      if (.random_block_parameterization_undeclared(object[["priors"]][["random"]], name)) {
        object[["priors"]][["random"]] <- .random_block_declare_noncentered(
          object[["priors"]][["random"]], name
        )
        declared_noncentered <- TRUE
      }
    }
    if (declared_noncentered) {
      object[["formula_design"]][["mu"]] <- .object_bayestools_formula_design(
        object                 = object,
        parameter              = "mu",
        source                 = "location",
        random_effects_compile = NULL
      )
    }
  } else if (!inherits(object, "brma.mv")) {
    random_sources <- list(list(
      name     = "estimate",
      role     = "estimate",
      retained = identical(common[["estimate_random_effects"]], "condition")
    ))
    if (.is_data_multilevel(data)) {
      random_sources[[2L]] <- list(
        name     = "cluster",
        role     = "other",
        retained = identical(common[["other_random_effects"]], "condition")
      )
    }
  }

  has_estimate <- any(vapply(random_sources, function(source) {

    identical(source[["role"]], "estimate")
  }, logical(1)))
  has_random_context <- any(vapply(random_sources, function(source) {

    identical(source[["role"]], "other")
  }, logical(1)))
  has_sampling_context <- any(data[["outcome"]][["sei"]] > 0)
  has_sampling_dependence <- FALSE
  if (.is_data_known_v(data)) {
    known_V <- .data_known_v_data(data)
    if (identical(common[["known_sampling_variance"]], "condition")) {
      known_V <- .known_v_resolve_selection_structure(known_V)
      attr(data, "known_V_data") <- known_V
    }
    has_sampling_dependence <- length(.known_v_correlated_blocks(known_V)) > 0L
  }

  binding <- attr(data, "selection_binding", exact = TRUE)
  if (is.null(binding)) {
    stop("Selection group binding data are unavailable.", call. = FALSE)
  }
  groups <- lapply(models[active], function(model) {

    .selection_bind_groups(
      model            = model,
      row_index        = binding[["row_index"]],
      input_data       = binding[["input_data"]],
      cluster          = binding[["cluster"]],
      allow_singletons = !.is_data_random(data) &&
        !has_random_context && !has_sampling_dependence
    )
  })
  best <- vapply(models[active], function(model) {

    identical(model[["weight_rule"]], "best")
  }, logical(1))
  publication_groups <- if (any(best)) groups[best] else groups[1L]
  partition <- publication_groups[[1L]][["group_index"]]
  if (any(vapply(publication_groups, function(group) {

    !identical(group[["group_index"]], partition)
  }, logical(1)))) {
    stop(
      "Active best-weight branches must use the same publication partition.",
      call. = FALSE
    )
  }

  model <- structure(list(
    schema_version          = 3L,
    estimate_random_effects = common[["estimate_random_effects"]],
    other_random_effects    = common[["other_random_effects"]],
    known_sampling_variance = common[["known_sampling_variance"]],
    branches         = models,
    active_branches  = which(active),
    groups           = publication_groups[[1L]],
    branch_groups    = groups,
    sources          = list(random = random_sources),
    applicability    = list(
      estimate_random_effects = has_estimate,
      other_random_effects    = has_random_context,
      known_sampling_variance = has_sampling_context
    )
  ), class = c("RoBMA_selection_model", "list"))
  attr(data, "selection_model")   <- model
  attr(data, "selection_binding") <- NULL
  object[["data"]] <- data
  object
}


.prepare_selection_likelihood_object <- function(
    object, selection_control) {

  selection_control <- .check_selection_likelihood_control(selection_control)

  if (!.is_priors_weightfunction(object[["priors"]])) {
    stop(
      "Selection-likelihood preparation requires a selection-kernel prior.",
      call. = FALSE
    )
  }
  model <- .data_selection_model(object[["data"]])
  if (is.null(model)) {
    return(object)
  }

  signed_yi <- object[["data"]][["outcome"]][["yi"]]
  if (identical(.data_effect_direction(object[["data"]]), "negative")) {
    signed_yi <- -signed_yi
  }
  selection_spec <- .selection_spec(
    priors           = object[["priors"]],
    yi               = signed_yi,
    sei              = object[["data"]][["outcome"]][["sei"]],
    effect_direction = .data_effect_direction(object[["data"]]),
    signed_data      = TRUE
  )
  if (is.null(selection_spec) || !identical(selection_spec[["mode"]], "step")) {
    stop(
      "Joint selection requires a step selection kernel. ",
      "P-hacking and other non-step kernels are unavailable.",
      call. = FALSE
    )
  }

  formula_design <- NULL
  if (.is_data_random(object[["data"]])) {
    formula_design <- object[["formula_design"]][["mu"]]
    if (!inherits(formula_design, "BayesTools_formula_design")) {
      stop(
        "The compiled selection random-effect metadata are unavailable.",
        call. = FALSE
      )
    }
    integrated_names <- vapply(Filter(function(source) {

      !source[["retained"]]
    }, model[["sources"]][["random"]]), `[[`, character(1), "name")
    formula_design[["random_effects"]] <- Filter(function(term) {

      .random_effect_term_block_name(term) %in% integrated_names
    }, formula_design[["random_effects"]])
    if (length(formula_design[["random_effects"]]) == 0L) {
      formula_design <- NULL
    }
  }

  if (.selection_retains_sampling(object[["data"]])) {
    return(.prepare_conditioned_sampling_likelihood(
      object, formula_design, selection_spec, selection_control
    ))
  }

  sampling <- .selection_joint_sampling_plan(object[["data"]])
  row_blocks <- .selection_joint_dependency_blocks(
    data         = object[["data"]],
    random_terms = if (is.null(formula_design)) {
      list()
    } else {
      formula_design[["random_effects"]]
    },
    sampling     = sampling
  )
  uses_best <- any(vapply(
    model[["branches"]][model[["active_branches"]]],
    function(branch) identical(branch[["weight_rule"]], "best"),
    logical(1)
  ))
  if (uses_best) {
    partition <- model[["groups"]][["group_index"]]
    for (rows in row_blocks) {
      if (length(unique(partition[rows])) > 1L) {
        cross_group <- outer(partition, partition, `!=`)
        sources <- character()
        if (!is.null(formula_design)) {
          for (term in formula_design[["random_effects"]]) {
            dependency <- BayesTools::random_effects_dependency_matrix(
              list(term), n_rows = length(partition)
            )
            if (any(dependency[cross_group])) {
              sources <- c(sources, paste0(
                "Random effects (from random): ", .random_effect_term_block_name(term)
              ))
            }
          }
        }
        if (.is_data_multilevel(object[["data"]]) &&
            !.selection_retains_other_random(object[["data"]])) {
          cluster <- object[["data"]][["outcome"]][["cluster"]]
          if (any(outer(cluster, cluster, `==`)[cross_group])) {
            sources <- c(sources, "Random effects: cluster")
          }
        }
        if (any(.selection_joint_sampling_block(
          sampling, seq_along(partition)
        )[cross_group] != 0) || length(sources) == 0L) {
          sources <- c(sources, "Sampling context (from V)")
        }
        stop(
          "'weight_rule = \"best\"' is unavailable because integrated ",
          "source(s) ", paste(sources, collapse = "; "),
          " connect publication groups ",
          paste(unique(partition[rows]), collapse = ", "),
          ".",
          call. = FALSE
        )
      }
    }
    row_blocks <- model[["groups"]][["row_blocks"]]
  }
  if (.is_data_weights(object[["data"]]) &&
      (uses_best || any(lengths(row_blocks) > 1L))) {
    stop(
      "'weights' are unavailable for jointly normalized selection vectors. ",
      "Omit 'weights'.",
      call. = FALSE
    )
  }
  sampling_factor_blocks <- if (!identical(
      sampling[["representation"]],
      "diagonal_factor"
    )) {
    NULL
  } else {
    .selection_joint_sampling_factor_blocks(sampling, row_blocks)
  }
  random_covariance <- NULL
  if (!is.null(formula_design)) {
    random_covariance <- BayesTools::JAGS_formula_random_marginal_covariance(
      formula_design = formula_design,
      row_blocks     = row_blocks,
      prefix         = "sel_joint_random",
      representation = if (!is.null(sampling_factor_blocks)) {
        "auto"
      } else "dense"
    )
  }
  block_routing <- .selection_joint_block_routing(
    data                   = object[["data"]],
    row_blocks             = row_blocks,
    sampling_factor_blocks = sampling_factor_blocks,
    random_covariance      = random_covariance
  )
  plan <- .selection_joint_execution_plan(
    row_blocks        = row_blocks,
    block_methods     = block_routing[["methods"]],
    factor_ranks      = block_routing[["ranks"]],
    selection_control = selection_control,
    sampling          = sampling,
    sampling_factor_blocks = sampling_factor_blocks,
    random_covariance = random_covariance
  )
  plan[["selection_spec"]] <- selection_spec
  attr(object[["data"]], "selection_execution_plan") <- plan
  object[["selection_control"]] <- selection_control

  object
}


.selection_joint_sampling_plan <- function(data) {

  if (.selection_retains_sampling(data)) {
    K <- nrow(data[["outcome"]])
    return(structure(list(
      representation = "diagonal_factor",
      diagonal       = numeric(K),
      loading        = matrix(0, nrow = K, ncol = 0L)
    ), class = c("RoBMA_selection_sampling_plan", "list")))
  }

  factor <- .selection_joint_sampling_factor(data)
  if (!is.null(factor)) {
    return(structure(
      c(list(representation = "diagonal_factor"), factor,
        list(supplied = .selection_joint_supplied_sampling(data))),
      class = c("RoBMA_selection_sampling_plan", "list")
    ))
  }

  structure(
    list(
      representation = "dense",
      covariance     = .known_v_covariance_matrix(.data_known_v_data(data))
    ),
    class = c("RoBMA_selection_sampling_plan", "list")
  )
}


# The supplied sampling entries behind a recovered factor. V stays the stored
# covariance, so every consumer that materializes a block reads these rather
# than the reconstruction. A declared factor is itself the supplied input and
# has no separate entries.
.selection_joint_supplied_sampling <- function(data) {

  if (!.is_data_known_v(data)) {
    return(NULL)
  }
  known_V <- .data_known_v_data(data)
  if (identical(.known_v_storage(known_V), "factor")) {
    return(NULL)
  }

  list(
    diagonal = .known_v_diagonal(known_V),
    blocks   = .known_v_correlated_blocks(known_V)
  )
}


.prepare_conditioned_sampling_likelihood <- function(
    object, formula_design, selection_spec, selection_control) {

  data  <- object[["data"]]
  model <- .data_selection_model(data)
  K     <- nrow(data[["outcome"]])
  if (.is_data_weights(data) && any(data[["outcome"]][["weights"]] != 1)) {
    stop("Non-unit 'weights' are unavailable with 'known_sampling_variance = \"condition\"'. ",
      "Omit 'weights' or set 'known_sampling_variance = \"integrate\"' in 'selection_model()'.",
      call. = FALSE)
  }
  full_sampling <- .selection_joint_sampling_factor(data)
  full_sampling <- if (is.null(full_sampling)) {
    list(representation = "dense",
         covariance = .known_v_covariance_matrix(.data_known_v_data(data)))
  } else c(list(representation = "diagonal_factor"), full_sampling,
           list(supplied = .selection_joint_supplied_sampling(data)))
  random_terms <- if (is.null(formula_design)) list() else
    formula_design[["random_effects"]]
  all_terms <- if (.is_data_random(data)) {
    object[["formula_design"]][["mu"]][["random_effects"]]
  } else list()
  retained_terms <- Filter(function(term) {
    !.random_effect_term_block_name(term) %in%
      vapply(random_terms, .random_effect_term_block_name, character(1))
  }, all_terms)
  row_blocks <- .selection_joint_dependency_blocks(data, all_terms, full_sampling)
  if (.is_data_multilevel(data) && !.is_data_random(data)) {
    adjacency <- outer(data[["outcome"]][["cluster"]], data[["outcome"]][["cluster"]], `==`)
    for (rows in row_blocks) adjacency[rows, rows] <- TRUE
    row_blocks <- .known_v_block_indices(adjacency * 1)
  }
  uses_best <- any(vapply(model[["branches"]][model[["active_branches"]]],
    function(branch) identical(branch[["weight_rule"]], "best"), logical(1)))
  if (uses_best) {
    candidate_blocks <- .selection_joint_dependency_blocks(
      data, random_terms, .selection_joint_sampling_plan(data)
    )
    partition <- model[["groups"]][["group_index"]]
    if (any(vapply(candidate_blocks, function(rows) {
      length(unique(partition[rows])) > 1L
    }, logical(1)))) {
      stop("'weight_rule = \"best\"' is unavailable because integrated random effects connect publication groups.",
           call. = FALSE)
    }
    adjacency <- diag(TRUE, K)
    for (rows in c(row_blocks, model[["groups"]][["row_blocks"]])) {
      adjacency[rows, rows] <- TRUE
    }
    row_blocks <- .known_v_block_indices(adjacency * 1)
  }
  random_covariance <- if (is.null(formula_design)) NULL else
    BayesTools::JAGS_formula_random_marginal_covariance(
      formula_design = formula_design, row_blocks = row_blocks,
      prefix = "sel_joint_random", representation = "auto"
    )
  retained_covariance <- NULL
  if (length(retained_terms)) {
    retained_design <- object[["formula_design"]][["mu"]]
    retained_design[["random_effects"]] <- retained_terms
    retained_covariance <- BayesTools::JAGS_formula_random_marginal_covariance(
      formula_design = retained_design, row_blocks = row_blocks,
      prefix = "sel_retained_random", representation = "auto"
    )
  }
  ranks <- if (is.null(random_covariance)) integer(length(row_blocks)) else
    as.integer(random_covariance[["loading_ranks"]])
  if (.is_data_multilevel(data) && !.is_data_random(data) &&
      !.selection_retains_other_random(data)) {
    ranks <- ranks + vapply(row_blocks, function(rows) {
      length(unique(data[["outcome"]][["cluster"]][rows]))
    }, integer(1))
  }
  plan <- .selection_joint_execution_plan(
    row_blocks = row_blocks,
    block_methods = rep("conditioned_sampling", length(row_blocks)),
    factor_ranks = ranks, selection_control = selection_control,
    sampling = .selection_joint_sampling_plan(data),
    sampling_factor_blocks = NULL, random_covariance = random_covariance
  )
  dimensions <- pmax(2L * lengths(row_blocks), ranks)
  keys       <- ifelse(ranks == 0L, "conditioned_analytic", paste0("conditioned_", dimensions))
  plan[["design_keys"]] <- keys
  plan[["designs"]] <- stats::setNames(lapply(unique(keys), function(key) {
    index <- match(key, keys)
    # A diagonal candidate law has an analytic normalizer. No QMC values are
    # used, but JAGS still requires a nonempty argument to the distribution.
    if (ranks[[index]] == 0L) return(array(0.5, c(1L, 1L, 1L)))
    BayesTools::selection_qmc_design(
      dimensions = dimensions[[index]],
      points = selection_control[["max_points_per_scramble"]],
      scrambles = selection_control[["scrambles"]], seed = selection_control[["seed"]]
    )
  }), unique(keys))
  plan[["statistical_target"]] <- "whole_sampling_error_selection"
  plan[["exactness"]] <- if (any(ranks > 4L)) "E2" else if (any(ranks > 1L)) {
    "EF"
  } else if (any(ranks == 1L)) "E1" else "E0"
  plan[["sampling_covariance"]] <- if (.is_data_known_v(data)) {
    .known_v_covariance_matrix(.data_known_v_data(data))
  } else diag(data[["outcome"]][["sei"]]^2, K)
  plan[["sampling_auxiliary"]] <- .selection_sampling_structure(data)
  plan[["integrated_parameter_stems"]] <- vapply(random_terms,
    `[[`, character(1), "parameter_stem")
  plan[["retained_parameter_stems"]] <- vapply(retained_terms,
    `[[`, character(1), "parameter_stem")
  plan[["retained_random_covariance"]] <- retained_covariance
  plan[["quadrature"]] <- .selection_joint_cluster_quadrature_rules(
    SELNORM_CLUSTER_QUADRATURE_ORDERS)
  plan[["factor_quadrature"]] <- .selection_joint_factor_quadrature_rules()
  plan[["selection_spec"]] <- selection_spec
  attr(data, "selection_execution_plan") <- plan
  object[["data"]] <- data
  object[["selection_control"]] <- selection_control
  object
}


.selection_joint_sampling_diagonal <- function(sampling) {

  if (identical(sampling[["representation"]], "dense")) {
    return(diag(sampling[["covariance"]]))
  }
  if (!identical(sampling[["representation"]], "diagonal_factor")) {
    stop("Selection sampling-covariance metadata are invalid.",
         call. = FALSE)
  }

  sampling[["diagonal"]] + rowSums(sampling[["loading"]]^2)
}


.selection_conditioned_random_expression <- function(data, retained = FALSE) {

  plan  <- .data_selection_execution_plan(data)
  stems <- plan[[if (retained) "retained_parameter_stems" else "integrated_parameter_stems"]]
  terms <- if (length(stems)) paste0(stems, "[i]") else character()
  if (!.is_data_random(data)) {
    if (if (retained) .selection_retains_estimate(data) else .selection_integrates_estimate(data)) {
      tau <- if (.is_data_multilevel(data)) "tau_within" else "tau"
      if (.is_data_scale(data)) tau <- paste0(tau, "[i]")
      terms <- c(terms, paste0("theta[i] * ", tau))
    }
    if (.is_data_multilevel(data) && .selection_retains_other_random(data) == retained) {
      tau   <- if (.is_data_scale(data)) "tau_between[i]" else "tau_between"
      terms <- c(terms, paste0("gamma[cluster[i]] * ", tau))
    }
  }
  if (!length(terms)) return("0")
  expression <- paste(terms, collapse = " + ")
  if (identical(.data_effect_direction(data), "negative")) {
    expression <- paste0("-(", expression, ")")
  }
  expression
}


.selection_conditioned_sampling_fit_data <- function(data, priors) {

  plan         <- .data_selection_execution_plan(data)
  all_retained <- .selection_all_sources_conditioned(data)
  yi           <- data[["outcome"]][["yi"]]
  if (identical(.data_effect_direction(data), "negative")) yi <- -yi
  sei  <- data[["outcome"]][["sei"]]
  selection_data <- list()
  if (!all_retained) {
    spec <- .selection_spec(priors = priors, yi = yi, sei = sei,
      effect_direction = .data_effect_direction(data), signed_data = TRUE)
    spec[["obs_bin"]] <- .selection_kernel_obs_bin(spec, data[["outcome"]][["bias_exempt"]])
    selection_data <- spec[["jags_data"]]
    selection_data[["sel_obs_bin"]] <- NULL
  }
  out <- c(list(K = length(yi)), selection_data)
  if (.is_data_multilevel(data) && !all_retained) out[["cluster"]] <- data[["outcome"]][["cluster"]]
  if (.is_priors_PET(priors) || .is_priors_PEESE(priors)) out[["sei"]] <- sei
  if (!all_retained) {
    auxiliary   <- plan[["sampling_auxiliary"]]
    blocks      <- auxiliary[["latent_blocks"]]
    independent <- setdiff(seq_along(yi), unlist(lapply(blocks, `[[`, "index")))
    if (length(independent) && auxiliary[["rank"]] > 0L) {
      out[["known_v_independent_n"]] <- length(independent)
      out[["known_v_independent_index"]] <- independent
    }
    for (index in seq_along(blocks)) {
      out[[paste0("sampling_B_", index)]] <- blocks[[index]][["B"]]
    }
    for (key in names(plan[["designs"]])) {
      out[[.selection_joint_qmc_name(key)]] <- plan[["designs"]][[key]]
    }
    out[["sel_cond_cluster_nodes"]] <- plan[["quadrature"]][["nodes"]]
    out[["sel_cond_cluster_log_weights"]] <- plan[["quadrature"]][["log_weights"]]
    out[["sel_cond_cluster_orders"]] <- plan[["quadrature"]][["orders"]]
    out[["sel_cond_factor_nodes"]] <- plan[["factor_quadrature"]][["nodes"]]
    out[["sel_cond_factor_log_weights"]] <- plan[["factor_quadrature"]][["log_weights"]]
    out[["sel_cond_factor_orders"]] <- plan[["factor_quadrature"]][["orders"]]
  }
  groups <- .data_selection_model(data)[["groups"]][["group_index"]]
  for (index in seq_along(plan[["row_blocks"]])) {
    rows       <- plan[["row_blocks"]][[index]]
    prefix     <- paste0("sel_joint_block_", index)
    covariance <- plan[["sampling_covariance"]][rows, rows, drop = FALSE]
    out[[paste0(prefix, "_y")]] <- yi[rows]
    if (!all_retained) {
      out[[paste0(prefix, "_sei")]] <- sei[rows]
      out[[paste0(prefix, "_obs_bin")]] <- spec[["obs_bin"]][rows]
    }
    out[[paste0(prefix, "_row")]] <- rows
    out[[paste0(prefix, "_sampling_lower")]] <-
      unname(covariance[lower.tri(covariance, diag = TRUE)])
    pairs               <- which(lower.tri(covariance, diag = TRUE), arr.ind = TRUE)
    retained_covariance <- plan[["retained_random_covariance"]]
    specialized_scale   <- !.is_data_random(data) && .is_data_scale(data)
    if (!is.null(retained_covariance) || (specialized_scale &&
        (.selection_retains_estimate(data) || .selection_retains_other_random(data)))) {
      out[[paste0(prefix, "_local_row_1")]] <- pairs[, 1L]
    }
    if ((!is.null(retained_covariance) && retained_covariance[["loading_ranks"]][[index]] > 0L) ||
        (specialized_scale && .is_data_multilevel(data) && .selection_retains_other_random(data))) {
      out[[paste0(prefix, "_local_row_2")]] <- pairs[, 2L]
    }
    if (!is.null(retained_covariance) || .selection_retains_estimate(data)) {
      out[[paste0(prefix, "_pair_diagonal")]] <- as.integer(pairs[, 1L] == pairs[, 2L])
    }
    if (.is_data_multilevel(data) && !.is_data_random(data) && .selection_retains_other_random(data)) {
      cluster <- data[["outcome"]][["cluster"]][rows]
      out[[paste0(prefix, "_same_cluster")]] <- as.integer(cluster[pairs[, 1L]] == cluster[pairs[, 2L]])
    }
    if (!all_retained) out[[paste0(prefix, "_group")]] <- match(groups[rows], unique(groups[rows]))
    if (.is_data_multilevel(data) && !.is_data_random(data) &&
        !.selection_retains_other_random(data)) {
      cluster <- data[["outcome"]][["cluster"]][rows]
      out[[paste0(prefix, "_cluster_loading")]] <-
        1L * outer(cluster, unique(cluster), `==`)
    }
  }
  if (!is.null(plan[["random_covariance"]])) {
    out <- c(out, plan[["random_covariance"]][["data"]])
  }
  if (!is.null(plan[["retained_random_covariance"]])) {
    out <- c(out, plan[["retained_random_covariance"]][["data"]])
  }
  out
}


.selection_conditioned_sampling_model_syntax <- function(data, selection_spec) {

  plan                <- .data_selection_execution_plan(data)
  all_retained        <- .selection_all_sources_conditioned(data)
  covariance          <- plan[["random_covariance"]]
  retained_covariance <- plan[["retained_random_covariance"]]
  syntax              <- if (is.null(covariance)) "" else covariance[["syntax"]]
  if (!is.null(retained_covariance)) syntax <- paste0(syntax, retained_covariance[["syntax"]])
  for (index in seq_along(plan[["row_blocks"]])) {
    rows     <- plan[["row_blocks"]][[index]]
    K        <- length(rows)
    rank     <- plan[["factor_ranks"]][[index]]
    prefix   <- paste0("sel_joint_block_", index)
    row      <- paste0(prefix, "_row[j]")
    diagonal <- "0"
    loading  <- character()
    if (!is.null(covariance)) {
      diagonal <- paste0(covariance[["diagonal_names"]][[index]], "[j]")
      loading  <- paste0(covariance[["loading_names"]][[index]],
        "[j,", seq_len(rank), "]")
      if (!rank) loading <- character()
    } else if (!.is_data_random(data)) {
      if (.selection_integrates_estimate(data)) {
        tau <- if (.is_data_multilevel(data)) "tau_within" else "tau"
        if (.is_data_scale(data)) tau <- paste0(tau, "[", row, "]")
        diagonal <- paste0("pow(", tau, ",2)")
      }
      if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
        tau <- if (.is_data_scale(data)) paste0("tau_between[", row, "]") else
          "tau_between"
        loading <- paste0(tau, " * ", prefix, "_cluster_loading[j,",
          seq_len(rank), "]")
      }
    }
    syntax <- paste0(syntax, "for(j in 1:", K, "){\n",
      "  ", prefix, "_mu[j] = sel_joint_mu[", row, "]\n",
      if (!all_retained) paste0(
        "  ", prefix, "_e0[j] = sampling_dependency[", row, "] + sel_joint_retained[", row, "]\n",
        "  ", prefix, "_u0[j] = sel_joint_integrated[", row, "]\n") else "",
      if (!all_retained || K > 1L) paste0("  ", prefix, "_diagonal[j] = ", diagonal, "\n") else "",
      if (rank) paste0("  ", prefix, "_loading[j,", seq_len(rank), "] = ",
        loading, "\n", collapse = "") else "",
      "}\n")
    local_1        <- paste0(prefix, "_local_row_1[l]")
    local_2        <- paste0(prefix, "_local_row_2[l]")
    retained_parts <- paste0(prefix, "_sampling_lower[l]")
    if (!is.null(retained_covariance)) {
      retained_parts <- c(retained_parts, paste0(prefix, "_pair_diagonal[l] * ",
        retained_covariance[["diagonal_names"]][[index]], "[", local_1, "]"))
      retained_rank <- retained_covariance[["loading_ranks"]][[index]]
      if (retained_rank) retained_parts <- c(retained_parts, paste0("inprod(",
        retained_covariance[["loading_names"]][[index]], "[", local_1, ",1:", retained_rank, "],",
        retained_covariance[["loading_names"]][[index]], "[", local_2, ",1:", retained_rank, "])") )
    } else if (!.is_data_random(data)) {
      global_1 <- paste0(prefix, "_row[", local_1, "]")
      global_2 <- paste0(prefix, "_row[", local_2, "]")
      if (.selection_retains_estimate(data)) {
        tau <- if (.is_data_multilevel(data)) "tau_within" else "tau"
        if (.is_data_scale(data)) tau <- paste0(tau, "[", global_1, "]")
        retained_parts <- c(retained_parts, paste0(prefix, "_pair_diagonal[l] * pow(", tau, ",2)"))
      }
      if (.is_data_multilevel(data) && .selection_retains_other_random(data)) {
        between <- if (.is_data_scale(data)) paste0("tau_between[", global_1,
          "] * tau_between[", global_2, "]") else "pow(tau_between,2)"
        retained_parts <- c(retained_parts, paste0(prefix, "_same_cluster[l] * ", between))
      }
    }
    syntax <- paste0(syntax, "for(l in 1:", K * (K + 1L) / 2L, "){\n",
      "  ", prefix, "_retained_covariance[l] = ", paste(retained_parts, collapse = " + "), "\n}\n")
    if (all_retained) {
      # The source-support preflight has ruled out zero acceptance. Positive
      # weights then cancel, leaving the full observed Gaussian covariance.
      # Keep normalized auxiliary priors for latent reconstruction, but do not
      # make them or omega parents of the observed likelihood.
      syntax <- paste0(syntax, if (K == 1L) {
        paste0(prefix, "_y[1] ~ dnorm(", prefix, "_mu[1], 1/",
          prefix, "_retained_covariance[1])\n")
      } else {
        paste0(prefix, "_y[1:", K, "] ~ dknown_v_mnorm(",
          prefix, "_mu[1:", K, "],", prefix, "_diagonal[1:", K, "],",
          prefix, "_retained_covariance)\n")
      })
      next
    }
    loading_expression <- if (rank) paste0(prefix, "_loading[1:", K,
      ",1:", rank, "]") else "0"
    syntax <- paste0(syntax, prefix, "_y[1:", K,
      "] ~ dselnorm_sampling_conditioned(",
      prefix, "_mu[1:", K, "],", prefix, "_retained_covariance,",
      prefix, "_diagonal[1:", K, "],", loading_expression, ",", rank, ",",
      prefix, "_e0[1:", K, "],", prefix, "_u0[1:", K, "],",
      prefix, "_sei,", selection_spec[["jags_omega"]], ",",
      "sel_z_lower,sel_z_upper,", prefix, "_obs_bin,sel_sign,",
      .selection_joint_kernel_mode_expression(selection_spec), ",",
      "sel_telescope_probabilities,", selection_spec[["jags_vector_rule"]], ",",
      prefix, "_group,", .selection_joint_qmc_name(plan[["design_keys"]][[index]]), ",",
      plan[["points_per_scramble"]], ",", plan[["max_points_per_scramble"]], ",",
      plan[["scrambles"]], ",", format(plan[["relative_tolerance"]], digits = 17, scientific = FALSE),
      ",sel_cond_cluster_nodes,sel_cond_cluster_log_weights,sel_cond_cluster_orders,",
      "sel_cond_factor_nodes,sel_cond_factor_log_weights,sel_cond_factor_orders)\n")
  }
  syntax
}


.selection_joint_sampling_block <- function(sampling, rows) {

  if (identical(sampling[["representation"]], "dense")) {
    return(sampling[["covariance"]][rows, rows, drop = FALSE])
  }
  if (!identical(sampling[["representation"]], "diagonal_factor")) {
    stop("Selection sampling-covariance metadata are invalid.",
         call. = FALSE)
  }

  supplied <- sampling[["supplied"]]
  if (!is.null(supplied)) {
    covariance <- diag(
      supplied[["diagonal"]][rows],
      nrow = length(rows),
      ncol = length(rows)
    )
    for (block in supplied[["blocks"]]) {
      local <- match(block[["index"]], rows)
      keep  <- which(!is.na(local))
      if (length(keep) < 2L) {
        next
      }
      covariance[local[keep], local[keep]] <-
        block[["covariance"]][keep, keep, drop = FALSE]
    }
    return(covariance)
  }

  covariance <- diag(
    sampling[["diagonal"]][rows],
    nrow = length(rows),
    ncol = length(rows)
  )
  loading <- sampling[["loading"]][rows, , drop = FALSE]
  if (ncol(loading) > 0L) {
    covariance <- covariance + tcrossprod(loading)
  }
  covariance
}


# The Gaussian base a diagonal-factor plan adds its loading to. Recovered
# blocks carry their dependence in the loading and contribute only their
# residual diagonal; blocks the factor does not represent keep their supplied
# entries here, so base + loading loading' is the stored covariance either way.
.selection_joint_sampling_dense_base <- function(sampling) {

  if (!identical(sampling[["representation"]], "diagonal_factor")) {
    stop("Selection sampling-covariance metadata are invalid.",
         call. = FALSE)
  }
  K          <- length(sampling[["diagonal"]])
  covariance <- diag(sampling[["diagonal"]], nrow = K, ncol = K)
  dense_rows <- sampling[["dense_rows"]]
  if (length(dense_rows) == 0L) {
    return(covariance)
  }
  supplied <- sampling[["supplied"]]
  if (is.null(supplied)) {
    stop("Internal error: a sampling factor with dense rows lacks the supplied entries.",
         call. = FALSE)
  }
  for (block in supplied[["blocks"]]) {
    index <- block[["index"]]
    if (!any(index %in% dense_rows)) {
      next
    }
    covariance[index, index] <- block[["covariance"]]
  }
  covariance
}


.selection_sampling_auxiliary <- function(fit, data, posterior_samples = NULL) {

  samples   <- .get_posterior_samples(fit, posterior_samples)
  structure <- .selection_sampling_structure(data)
  out       <- matrix(0, nrow(samples), nrow(data[["outcome"]]))
  if (!structure[["rank"]]) return(out)
  z <- .extract_indexed_parameter_samples(
    samples, "sampling_z", n_expected = structure[["rank"]]
  )
  for (block in structure[["latent_blocks"]]) {
    columns <- seq.int(block[["z_start"]], block[["z_end"]])
    out[, block[["index"]]] <- out[, block[["index"]], drop = FALSE] +
      z[, columns, drop = FALSE] %*% t(block[["B"]])
  }
  if (identical(.data_effect_direction(data), "negative")) out <- -out
  out
}


.selection_conditioned_sampling_factors <- function(setup) {

  data   <- setup[["data"]]
  plan   <- .data_selection_execution_plan(data)
  S      <- setup[["S"]]
  K      <- setup[["K"]]
  result <- setup[["selection_conditioned_factors"]]
  if (!is.null(result)) {
    if (nrow(result[["diagonal"]]) == 1L && S > 1L) {
      result[["diagonal"]] <- result[["diagonal"]][rep(1L, S), , drop = FALSE]
      result[["loadings"]] <- lapply(result[["loadings"]], function(loading) {
        loading[rep(1L, S), , , drop = FALSE]
      })
    }
    return(result)
  }
  if (!is.null(plan[["random_covariance"]])) {
    return(.selection_joint_random_factor_samples(setup))
  }
  diagonal <- matrix(0, S, K)
  if (!.is_data_random(data) && .selection_integrates_estimate(data)) {
    scale <- setup[["tau_within"]]
    if (nrow(scale) == 1L && S > 1L) scale <- scale[rep(1L, S), , drop = FALSE]
    diagonal <- diagonal + scale^2
  }
  loadings <- lapply(seq_along(plan[["row_blocks"]]), function(index) {
    rows    <- plan[["row_blocks"]][[index]]
    rank    <- plan[["factor_ranks"]][[index]]
    loading <- array(0, c(S, length(rows), rank))
    if (rank && .is_data_multilevel(data) && !.is_data_random(data) &&
        !.selection_retains_other_random(data)) {
      cluster <- data[["outcome"]][["cluster"]][rows]
      scale   <- setup[["tau_between"]]
      if (nrow(scale) == 1L && S > 1L) scale <- scale[rep(1L, S), , drop = FALSE]
      for (column in seq_len(rank)) {
        local <- which(cluster == unique(cluster)[[column]])
        loading[, local, column] <- scale[, rows[local], drop = FALSE]
      }
    }
    loading
  })
  list(diagonal = diagonal, loadings = loadings,
       ranks = as.integer(plan[["factor_ranks"]]))
}


.selection_conditioned_sampling_context <- function(setup) {

  .selection_context_from_parts(
    fit = setup[["fit"]], data = setup[["data"]], priors = setup[["priors"]],
    posterior_samples = setup[["posterior_samples"]],
    effect_direction = .data_effect_direction(setup[["data"]])
  )
}


# Stopping multiplier of the randomized (QMC) selection normalizers: a returned
# result is accepted when z times its relative Monte Carlo standard error (and,
# where reported, its nested-design relative change) is within
# 'relative_tolerance'. The one constant lives in the native code, where the
# native stops and the JAGS wrappers use it; the reported MCSE stays raw.
.selection_qmc_z <- function() {

  .Call("RoBMA_selnorm_qmc_z", PACKAGE = "RoBMA")
}


# The clause of the rejection messages that names this rule (the native
# wrappers carry the same wording, SELNORM_QMC_CRITERION_* in selnorm-qmc-z.h).
# The multiplier is printed with "%g" as the native messages do, so the text does
# not follow options(digits) or options(OutDec).
.selection_qmc_criterion <- function(change = TRUE) {

  paste0(" (accepted when ", sprintf("%g", .selection_qmc_z()), " times the standard error",
         if (change) " and the change are" else " is", " within 'relative_tolerance')")
}


.selection_conditioned_sampling_diagnostics <- function(result, plan) {

  mcse   <- max(result[["relative_mcse"]])
  change <- max(result[["relative_change"]])
  if (!is.finite(mcse) || !is.finite(change) ||
      max(.selection_qmc_z() * mcse, change) > plan[["relative_tolerance"]]) {
    stop("Selection normalizer was rejected by diagnostics: relative Monte Carlo standard error was ",
      format(mcse), " and refinement/design relative change was ", format(change),
      .selection_qmc_criterion(),
      ". Diagnostics cover deterministic refinement or randomized integration; ",
      "rank-one product fallback uses a deterministic work budget. ",
      "Increase 'max_points_per_scramble' or 'scrambles' with 'set_selection_likelihood_control()'. ",
      "Pass the control as 'selection_control' when fitting, 'integration_control' in zplot(), or ",
      "'density_control$integration_control' for supported post-fit densities and hypotheses.",
      call. = FALSE)
  }
  invisible(NULL)
}


.selection_conditioned_sampling_chunks <- function(S, K) {

  # Retained, integrated, total, and source covariances coexist with factor
  # loadings and packed native inputs. Reuse the existing covariance budget
  # with room for those simultaneous arrays, including one global row block.
  .known_v_covariance_chunk_indices(
    S, K, max_bytes = .known_v_covariance_max_bytes() / 4
  )
}


.selection_conditioned_sampling_subset_setup <- function(setup, rows) {

  subset_draws <- function(value) {
    if (is.null(value)) return(NULL)
    dimensions <- dim(value)
    if (!length(dimensions) %in% c(2L, 3L) || !dimensions[[1L]] %in% c(1L, setup[["S"]])) {
      stop("Conditioned sampling setup has inconsistent posterior rows.", call. = FALSE)
    }
    index <- if (dimensions[[1L]] == 1L) rep.int(1L, length(rows)) else rows
    if (length(dimensions) == 2L) return(value[index, , drop = FALSE])
    value[index, , , drop = FALSE]
  }
  current <- setup
  for (name in c("posterior_samples", "mu", "tau_within", "tau_between")) {
    current[name] <- list(subset_draws(setup[[name]]))
  }
  for (name in c("selection_conditioned_factors", "selection_random_factor_samples")) {
    factors <- setup[[name]]
    if (is.null(factors)) next
    factors[["diagonal"]] <- subset_draws(factors[["diagonal"]])
    factors[["loadings"]] <- lapply(factors[["loadings"]], subset_draws)
    current[[name]] <- factors
  }
  current[["S"]] <- length(rows)
  current
}


# This worker owns only one bounded draw chunk. Public consumers retain their
# requested matrices or source draws, never the sequence of covariance states.
# For C = V + sum(retained random covariances) and integrated covariance I,
# prior auxiliaries C0 and I0 give delta = solve(C + I, y - mu - C0 - I0).
# Every source j is reconstructed as source_j0 + covariance_j %*% delta.
# The joint likelihood factor is phi_(C+I)(y-mu) W(y) / A(mu + C0 + C delta).
# Backend sampling of an auxiliary does not change its selection source role.
.selection_conditioned_sampling_state <- function(setup) {

  data <- setup[["data"]]
  S    <- nrow(setup[["posterior_samples"]])
  K    <- nrow(data[["outcome"]])
  setup[["S"]] <- S
  setup[["K"]] <- K
  .known_v_check_full_covariance_allocation(
    S, K, max_bytes = .known_v_covariance_max_bytes() / 4,
    caller = "Conditioned sampling state"
  )
  plan                       <- .data_selection_execution_plan(data)
  sources                    <- .data_selection_model(data)[["sources"]][["random"]]
  contributions              <- .selection_random_source_contributions(setup)
  baseline                   <- setup[["mu"]]
  retained                   <- matrix(0, S, K)
  retained_random_covariance <- .block_covariance_zero(S, K)
  integrated                 <- matrix(0, S, K)
  for (source in sources) {
    contribution <- contributions[[source[["name"]]]]
    if (source[["retained"]]) {
      retained                   <- retained + contribution
      retained_random_covariance <- .block_covariance_add(
        retained_random_covariance, .selection_random_source_covariance(setup, source)
      )
    } else {
      integrated <- integrated + contribution
    }
  }
  auxiliary <- .selection_sampling_auxiliary(setup[["fit"]], data,
    setup[["posterior_samples"]])
  factors          <- .selection_conditioned_sampling_factors(setup)
  context          <- .selection_conditioned_sampling_context(setup)
  covariance       <- vector("list", length(plan[["row_blocks"]]))
  fixed_outcome    <- factors[["diagonal"]] == 0
  e                <- correction <- matrix(0, S, K)
  block_log_lik    <- log_normalizer <- matrix(0, S, length(plan[["row_blocks"]]))
  diagnostics      <- vector("list", length(plan[["row_blocks"]]))
  groups           <- .data_selection_model(data)[["groups"]][["group_index"]]
  for (index in seq_along(plan[["row_blocks"]])) {
    rows           <- plan[["row_blocks"]][[index]]
    loading        <- factors[["loadings"]][[index]]
    rank           <- dim(loading)[[3L]]
    V              <- plan[["sampling_covariance"]][rows, rows, drop = FALSE]
    retained_lower <- matrix(0, S, length(rows) * (length(rows) + 1L) / 2L)
    covariance[[index]] <- array(0, c(S, length(rows), length(rows)))
    for (draw in seq_len(S)) {
      L <- matrix(loading[draw, , ], length(rows), rank)
      if (rank) fixed_outcome[draw, rows] <- fixed_outcome[draw, rows] & rowSums(L != 0) == 0L
      covariance[[index]][draw, , ] <- diag(factors[["diagonal"]][draw, rows],
        length(rows)) + tcrossprod(L)
      C <- V + .block_covariance_sub(retained_random_covariance, draw, rows)
      retained_lower[draw, ] <- C[lower.tri(C, diag = TRUE)]
    }
    result <- .Call("RoBMA_selnorm_sampling_conditioned_batch",
      as.numeric(data[["outcome"]][["yi"]][rows]), baseline[, rows, drop = FALSE],
      retained_lower,
      factors[["diagonal"]][, rows, drop = FALSE], matrix(loading, nrow = S),
      as.integer(rank), auxiliary[, rows, drop = FALSE] + retained[, rows, drop = FALSE],
      integrated[, rows, drop = FALSE],
      as.numeric(context[["sei"]][rows]), context[["omega"]],
      as.numeric(context[["z_lower"]]), as.numeric(context[["z_upper"]]),
      as.integer(.selection_kernel_obs_bin(context)[rows]), as.integer(context[["sign"]]),
      as.integer(context[["kernel_mode"]]), isTRUE(context[["telescope_probabilities"]]),
      as.integer(context[["vector_rule"]]), as.integer(match(groups[rows], unique(groups[rows]))),
      plan[["designs"]][[plan[["design_keys"]][[index]]]],
      as.integer(plan[["points_per_scramble"]]), as.integer(plan[["max_points_per_scramble"]]),
      as.integer(plan[["scrambles"]]), as.numeric(plan[["relative_tolerance"]]),
      as.numeric(plan[["quadrature"]][["nodes"]]),
      as.numeric(plan[["quadrature"]][["log_weights"]]),
      as.numeric(plan[["quadrature"]][["orders"]]),
      as.numeric(plan[["factor_quadrature"]][["nodes"]]),
      as.numeric(plan[["factor_quadrature"]][["log_weights"]]),
      as.numeric(plan[["factor_quadrature"]][["orders"]]), PACKAGE = "RoBMA")
    .selection_conditioned_sampling_diagnostics(result, plan)
    correction[, rows] <- result[["delta"]]
    for (draw in seq_len(S)) {
      e[draw, rows] <- auxiliary[draw, rows] + as.vector(V %*% result[["delta"]][draw, ])
      baseline[draw, rows] <- setup[["mu"]][draw, rows] + retained[draw, rows] +
        as.vector(.block_covariance_sub(retained_random_covariance, draw, rows) %*%
          result[["delta"]][draw, ])
    }
    block_log_lik[, index] <- result[["log_lik"]]
    log_normalizer[, index] <- result[["log_normalizer"]]
    diagnostics[[index]] <- result[c("relative_mcse", "relative_change")]
  }
  covariance <- .block_covariance(plan[["row_blocks"]], covariance, S, K)
  total_covariance <- .block_covariance_add(.block_covariance_add(
    .block_covariance_from_matrix(plan[["sampling_covariance"]], S),
    retained_random_covariance
  ), covariance)
  list(e = e, correction = correction, integrated_covariance = covariance,
       baseline_mu = baseline, sampling_covariance = plan[["sampling_covariance"]],
       total_covariance = total_covariance,
       log_lik = rowSums(block_log_lik), block_log_lik = block_log_lik,
       log_normalizer = log_normalizer, candidate_factors = factors, fixed_outcome = fixed_outcome,
       diagnostics = diagnostics)
}


.selection_conditioned_sampling_normalizer <- function(setup, means) {

  means <- as.matrix(means)
  S <- nrow(means)
  K <- ncol(means)
  chunks <- .selection_conditioned_sampling_chunks(S, K)
  setup[["S"]] <- S
  value <- numeric(S)
  diagnostics <- vector("list", length(.data_selection_execution_plan(setup[["data"]])[["row_blocks"]]))
  block_log_mass <- matrix(0, S, length(diagnostics))
  for (rows in chunks) {
    current <- .selection_conditioned_sampling_subset_setup(setup, rows)
    result <- .selection_conditioned_sampling_normalizer_chunk(current, means[rows, , drop = FALSE])
    value[rows] <- result[["log_mass"]]
    block_log_mass[rows, ] <- result[["block_log_mass"]]
    for (block in seq_along(diagnostics)) {
      if (is.null(diagnostics[[block]])) {
        diagnostics[[block]] <- lapply(result[["diagnostics"]][[block]], function(x) numeric(S))
      }
      for (name in names(diagnostics[[block]])) {
        diagnostics[[block]][[name]][rows] <- result[["diagnostics"]][[block]][[name]]
      }
    }
  }
  list(log_mass = value, diagnostics = diagnostics, block_log_mass = block_log_mass)
}


.selection_conditioned_sampling_normalizer_chunk <- function(setup, means) {

  means <- as.matrix(means)
  S     <- nrow(means)
  K     <- ncol(means)
  data  <- setup[["data"]]
  plan  <- .data_selection_execution_plan(data)
  setup[["S"]] <- S
  setup[["K"]] <- K
  if (nrow(setup[["posterior_samples"]]) == 1L && S > 1L) {
    setup[["posterior_samples"]] <- setup[["posterior_samples"]][rep(1L, S), , drop = FALSE]
  }
  factors     <- .selection_conditioned_sampling_factors(setup)
  context     <- .selection_conditioned_sampling_context(setup)
  groups      <- .data_selection_model(data)[["groups"]][["group_index"]]
  value       <- numeric(S)
  diagnostics <- vector("list", length(plan[["row_blocks"]]))
  block_log_mass <- matrix(0, S, length(diagnostics))
  for (index in seq_along(plan[["row_blocks"]])) {
    rows    <- plan[["row_blocks"]][[index]]
    loading <- factors[["loadings"]][[index]]
    rank    <- dim(loading)[[3L]]
    result  <- .Call("RoBMA_selnorm_conditioned_normalizer_batch",
      means[, rows, drop = FALSE], factors[["diagonal"]][, rows, drop = FALSE],
      matrix(loading, nrow = S), as.integer(rank), as.numeric(context[["sei"]][rows]),
      context[["omega"]], as.numeric(context[["z_lower"]]), as.numeric(context[["z_upper"]]),
      as.integer(context[["sign"]]), as.integer(context[["kernel_mode"]]),
      isTRUE(context[["telescope_probabilities"]]), as.integer(context[["vector_rule"]]),
      as.integer(match(groups[rows], unique(groups[rows]))),
      plan[["designs"]][[plan[["design_keys"]][[index]]]],
      as.integer(plan[["points_per_scramble"]]), as.integer(plan[["max_points_per_scramble"]]),
      as.integer(plan[["scrambles"]]), as.numeric(plan[["relative_tolerance"]]),
      as.numeric(plan[["quadrature"]][["nodes"]]),
      as.numeric(plan[["quadrature"]][["log_weights"]]),
      as.numeric(plan[["quadrature"]][["orders"]]),
      as.numeric(plan[["factor_quadrature"]][["nodes"]]),
      as.numeric(plan[["factor_quadrature"]][["log_weights"]]),
      as.numeric(plan[["factor_quadrature"]][["orders"]]),
      if (!is.null(context[["bias_exempt"]])) as.integer(!context[["bias_exempt"]][rows]),
      PACKAGE = "RoBMA")
    .selection_conditioned_sampling_diagnostics(result, plan)
    value <- value + result[["log_normalizer"]]
    block_log_mass[, index] <- result[["log_normalizer"]]
    diagnostics[[index]] <- result[c("relative_mcse", "relative_change")]
  }
  list(log_mass = value, diagnostics = diagnostics, block_log_mass = block_log_mass)
}


.selection_joint_sampling_factor <- function(data) {

  if (!.is_data_known_v(data)) {
    return(list(
      diagonal = data[["outcome"]][["sei"]]^2,
      loading  = matrix(
        0,
        nrow = length(data[["outcome"]][["sei"]]),
        ncol = 0L
      ),
      dense_rows = integer(0)
    ))
  }
  known_V <- .data_known_v_data(data)
  storage <- .known_v_storage(known_V)
  if (storage == "diagonal" ||
      (storage == "blocks" &&
       length(.known_v_correlated_blocks(known_V)) == 0L)) {
    return(list(
      diagonal = .known_v_diagonal(known_V),
      loading  = matrix(0, nrow = .known_v_nrow(known_V), ncol = 0L),
      dense_rows = integer(0)
    ))
  }
  if (.known_v_has_certified_factor(known_V)) {
    loading <- .known_v_certified_factor_loading(known_V)
    blocks  <- if (identical(storage, "factor")) {
      known_V[["block_indices"]]
    } else {
      lapply(.known_v_blocks(known_V), `[[`, "index")
    }
    .known_v_validate_dependency_blocks(blocks, .known_v_nrow(known_V))
    partition <- integer(.known_v_nrow(known_V))
    for (block in seq_along(blocks)) partition[blocks[[block]]] <- block
    for (column in seq_len(ncol(loading))) {
      if (length(unique(partition[loading[, column] != 0])) > 1L) {
        # Exact covariance cancellation can separate rows sharing auxiliary
        # columns. The existing dense plan preserves V across those blocks.
        return(NULL)
      }
    }
    return(list(
      diagonal   = .known_v_certified_factor_diagonal(known_V),
      loading    = loading,
      dense_rows = .known_v_certified_factor_dense_rows(known_V)
    ))
  }
  NULL
}


.selection_joint_sampling_factor_blocks <- function(factor, row_blocks) {

  diagonal <- factor[["diagonal"]]
  loading  <- factor[["loading"]]
  K        <- length(diagonal)
  if (!is.numeric(diagonal) || anyNA(diagonal) || any(!is.finite(diagonal)) ||
      any(diagonal < 0) || !is.numeric(loading) || !is.matrix(loading) ||
      nrow(loading) != K || anyNA(loading) || any(!is.finite(loading))) {
    stop("Selection sampling-factor metadata are invalid.",
         call. = FALSE)
  }

  support <- lapply(seq_len(ncol(loading)), function(column) {
    which(loading[, column] != 0)
  })
  singleton <- which(lengths(support) == 1L)
  if (length(singleton) > 0L) {
    for (column in singleton) {
      row <- support[[column]][[1L]]
      diagonal[[row]] <- diagonal[[row]] + loading[row, column]^2
    }
  }
  dependent  <- which(lengths(support) > 1L)
  dense_rows <- factor[["dense_rows"]]

  lapply(row_blocks, function(rows) {
    columns <- dependent[vapply(
      support[dependent],
      function(column_rows) any(column_rows %in% rows),
      logical(1L)
    )]
    if (length(columns) > 0L && any(vapply(
      support[columns],
      function(column_rows) !all(column_rows %in% rows),
      logical(1L)
    ))) {
      stop(
        "Internal error: a certified sampling factor crosses selection blocks.",
        call. = FALSE
      )
    }
    list(
      diagonal  = diagonal[rows],
      loading   = loading[rows, columns, drop = FALSE],
      rank      = length(columns),
      certified = !any(rows %in% dense_rows)
    )
  })
}


.selection_dependency_union <- function(K) {

  parent <- seq_len(K)
  size <- rep.int(1L, K)
  root <- function(row) {
    while (parent[[row]] != row) {
      parent[[row]] <<- parent[[parent[[row]]]]
      row <- parent[[row]]
    }
    row
  }
  join <- function(rows) {
    if (length(rows) < 2L) return(invisible(NULL))
    first <- root(rows[[1L]])
    for (row in rows[-1L]) {
      other <- root(row)
      if (first == other) next
      if (size[[first]] < size[[other]]) {
        previous <- first; first <- other; other <- previous
      }
      parent[[other]] <<- first
      size[[first]] <<- size[[first]] + size[[other]]
    }
    invisible(NULL)
  }
  list(join = join, blocks = function() {
    roots <- vapply(seq_len(K), root, integer(1L))
    unname(split(seq_len(K), match(roots, unique(roots))))
  })
}


.selection_joint_dependency_blocks <- function(
    data, random_terms = list(), sampling = NULL) {

  if (!is.list(random_terms)) {
    stop("Random-effect dependency metadata must be a list.",
         call. = FALSE)
  }
  if (is.null(sampling)) {
    sampling <- .selection_joint_sampling_plan(data)
  }
  dense <- identical(sampling[["representation"]], "dense")
  K <- if (dense) nrow(sampling[["covariance"]]) else length(sampling[["diagonal"]])
  loading <- if (dense) NULL else sampling[["loading"]]
  supplied <- if (dense) list(list(index = seq_len(K), covariance = sampling[["covariance"]])) else
    sampling[["supplied"]][["blocks"]]
  clustered <- !length(random_terms) && .is_data_multilevel(data) &&
    !.selection_retains_other_random(data)
  if (!dense && !ncol(loading) && !length(supplied) &&
      !length(random_terms) && !clustered) return(as.list(seq_len(K)))

  components <- .selection_dependency_union(K)
  if (!is.null(loading)) for (column in seq_len(ncol(loading))) {
    components$join(which(loading[, column] != 0))
  }
  # Read already supplied covariance one row at a time. Its exact zero edges,
  # including cancellation that declined factor recovery, remain authoritative.
  for (block in supplied) {
    index <- block[["index"]]
    covariance <- block[["covariance"]]
    for (row in seq_along(index)) {
      neighbors <- which(covariance[row, ] != 0)
      components$join(c(index[[row]], index[neighbors]))
    }
  }
  block_names <- vapply(random_terms, .random_effect_term_block_name, character(1L))
  if (anyDuplicated(block_names)) {
    stop("Random-effect block names must be non-empty and unique.", call. = FALSE)
  }
  for (term in random_terms) {
    groups <- term[["group_map"]]
    if (!is.numeric(groups) || length(groups) != K || anyNA(groups) ||
        any(!is.finite(groups)) || any(groups < 1L) ||
        any(groups > .Machine$integer.max) || any(groups != as.integer(groups))) {
      stop("Random-effect grouping metadata are invalid for dependency construction.", call. = FALSE)
    }
    known <- .random_effect_term_has_known_group_covariance(term)
    if (!is.null(term[["group_covariance"]]) && !known) {
      stop("Known random-effect group covariance metadata are unavailable for block '",
        term[["block_name"]], "'. Compile the formula before resolving dependencies.", call. = FALSE)
    }
    kernel <- if (known) term[["group_covariance"]][["kernel"]] else NULL
    valid_kernel <- !known || (is.matrix(kernel) && is.numeric(kernel) &&
      nrow(kernel) == ncol(kernel) && !any(groups > nrow(kernel)))
    if (known && valid_kernel) for (row in seq_len(nrow(kernel))) {
      if (any(!is.finite(kernel[row, ])) || any(kernel[row, ] != kernel[, row]) || kernel[row, row] <= 0) {
        valid_kernel <- FALSE
        break
      }
    }
    if (!valid_kernel) {
      stop("Known random-effect group covariance is invalid for dependency construction.", call. = FALSE)
    }
    independent_columns <- identical(term[["structure"]], "id") || identical(term[["structure"]], "diag")
    model_matrix <- if (independent_columns) term[["model_matrix"]] else NULL
    if (independent_columns && (!is.matrix(model_matrix) || !is.numeric(model_matrix) ||
        nrow(model_matrix) != K || ncol(model_matrix) < 1L || any(!is.finite(model_matrix)) ||
        !identical(as.integer(term[["n_columns"]]), ncol(model_matrix)))) {
      stop("Random-effect coefficient support is unavailable for block '", term[["block_name"]],
        "': valid compiled 'model_matrix' metadata are required.", call. = FALSE)
    }
    for (column in seq_len(if (independent_columns) ncol(model_matrix) else 1L)) {
      rows <- if (independent_columns) which(model_matrix[, column] != 0) else seq_len(K)
      by_group <- split(rows, groups[rows])
      for (group in names(by_group)) {
        neighbors <- if (known) names(by_group)[kernel[as.integer(group), as.integer(names(by_group))] != 0] else group
        components$join(unlist(by_group[neighbors], use.names = FALSE))
      }
    }
  }
  if (clustered) for (rows in split(seq_len(K), data[["outcome"]][["cluster"]])) components$join(rows)
  components$blocks()
}


.selection_joint_lower_pairs <- function(plan, rows) {

  pairs <- plan[["lower_pairs"]][[as.character(length(rows))]]
  if (is.null(pairs)) {
    row_1 <- unlist(lapply(seq_along(rows), function(column) {
      column:length(rows)
    }), use.names = FALSE)
    row_2 <- rep.int(seq_along(rows), rev(seq_along(rows)))
    pairs <- data.frame(row_1 = row_1, row_2 = row_2)
  }
  if (!is.data.frame(pairs) ||
      !identical(names(pairs), c("row_1", "row_2")) ||
      nrow(pairs) != length(rows) * (length(rows) + 1L) / 2L ||
      anyNA(pairs) ||
      any(unlist(pairs, use.names = FALSE) < 1L) ||
      any(unlist(pairs, use.names = FALSE) > length(rows))) {
    stop(
      "Internal error: selection covariance ordering is invalid.",
      call. = FALSE
    )
  }
  list(
    row_1 = rows[pairs[["row_1"]]],
    row_2 = rows[pairs[["row_2"]]]
  )
}


.selection_joint_uses_diagonal_indicator <- function(
    data, method, random_covariance) {

  method == "dense" &&
    (!.is_data_random(data) ||
      identical(random_covariance[["representation"]], "diagonal_factor"))
}


.selection_joint_fit_data <- function(data, priors) {

  if (.selection_retains_sampling(data)) {
    return(.selection_conditioned_sampling_fit_data(data, priors))
  }
  plan             <- .data_selection_execution_plan(data)
  yi               <- data[["outcome"]][["yi"]]
  effect_direction <- .data_effect_direction(data)
  if (identical(effect_direction, "negative")) {
    yi <- -yi
  }
  sei <- data[["outcome"]][["sei"]]
  selection_spec <- .selection_spec(
    priors           = priors,
    yi               = yi,
    sei              = sei,
    effect_direction = effect_direction,
    signed_data      = TRUE
  )
  selection_data <- selection_spec[["jags_data"]]
  selection_spec[["obs_bin"]] <- .selection_kernel_obs_bin(selection_spec, data[["outcome"]][["bias_exempt"]])
  selection_data[["sel_obs_bin"]] <- NULL
  fit_data <- c(list(K = length(yi)), selection_data)
  if (.is_data_multilevel(data) && .selection_retains_other_random(data)) {
    fit_data[["cluster"]] <- data[["outcome"]][["cluster"]]
  }
  if (.is_priors_PET(priors) || .is_priors_PEESE(priors)) {
    fit_data[["sei"]] <- sei
  }

  block_methods <- plan[["block_methods"]]
  if (any(block_methods %in% c("rank_one", "dense"))) {
    quadrature <- plan[["quadrature"]]
    fit_data[["sel_joint_cluster_nodes"]] <- quadrature[["nodes"]]
    fit_data[["sel_joint_cluster_log_weights"]] <-
      quadrature[["log_weights"]]
    fit_data[["sel_joint_cluster_orders"]] <- quadrature[["orders"]]
  }
  if (any(block_methods == "factor")) {
    quadrature <- plan[["factor_quadrature"]]
    fit_data[[.selection_joint_factor_quadrature_name("nodes")]] <-
      quadrature[["nodes"]]
    fit_data[[.selection_joint_factor_quadrature_name("log_weights")]] <-
      quadrature[["log_weights"]]
    fit_data[[.selection_joint_factor_quadrature_name("orders")]] <-
      quadrature[["orders"]]
  }
  for (design_key in names(plan[["designs"]])) {
    fit_data[[.selection_joint_qmc_name(design_key)]] <-
      plan[["designs"]][[design_key]]
  }

  if (length(plan[["singleton_blocks"]]) > 0L) {
    rows <- plan[["singleton_rows"]]
    fit_data[["sel_joint_singleton_n"]] <- length(rows)
    fit_data[["sel_joint_singleton_y"]] <- yi[rows]
    fit_data[["sel_joint_singleton_sei"]] <- sei[rows]
    fit_data[["sel_joint_singleton_weights"]] <- if (.is_data_weights(data)) {
      data[["outcome"]][["weights"]][rows]
    } else rep(1, length(rows))
    fit_data[["sel_joint_singleton_obs_bin"]] <-
      selection_spec[["obs_bin"]][rows]
    fit_data[["sel_joint_singleton_row"]] <- rows
    fit_data[["sel_joint_singleton_sampling_variance"]] <-
      .selection_joint_sampling_diagonal(plan[["sampling"]])[rows]
  }

  for (block_index in plan[["dependent_blocks"]]) {
    rows   <- plan[["row_blocks"]][[block_index]]
    prefix <- paste0("sel_joint_block_", block_index)
    method <- block_methods[[block_index]]
    fit_data[[paste0(prefix, "_y")]]       <- yi[rows]
    fit_data[[paste0(prefix, "_sei")]]     <- sei[rows]
    fit_data[[paste0(prefix, "_obs_bin")]] <- selection_spec[["obs_bin"]][rows]
    fit_data[[paste0(prefix, "_row")]]     <- rows
    uses_diagonal <- .selection_joint_uses_diagonal_indicator(
      data              = data,
      method            = method,
      random_covariance = plan[["random_covariance"]]
    )
    if (method %in% c("rank_one", "factor")) {
      sampling_factor <- plan[["sampling_factor_blocks"]][[block_index]]
      fit_data[[paste0(prefix, "_sampling_variance")]] <-
        sampling_factor[["diagonal"]]
      if (sampling_factor[["rank"]] > 0L) {
        fit_data[[paste0(prefix, "_sampling_loading")]] <-
          unname(sampling_factor[["loading"]])
      }
      if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
        cluster <- data[["outcome"]][["cluster"]][rows]
        fit_data[[paste0(prefix, "_cluster_loading")]] <-
          1L * outer(cluster, unique(cluster), `==`)
      }
    }
    if (method == "dense") {
      pairs <- .selection_joint_lower_pairs(plan, rows)
      if (!is.null(plan[["random_covariance"]]) && uses_diagonal) {
        fit_data[[paste0(prefix, "_local_row_1")]] <-
          match(pairs[["row_1"]], rows)
        if (plan[["random_covariance"]][["loading_ranks"]][[block_index]] > 0L) {
          fit_data[[paste0(prefix, "_local_row_2")]] <-
            match(pairs[["row_2"]], rows)
        }
      }
    }
    if (uses_diagonal) {
      # The dense covariance syntax references the pair-diagonal indicator only
      # for a compiled random covariance or an integrated specialized estimate
      # variance. Emitting it otherwise leaves unused JAGS data behind.
      if (!is.null(plan[["random_covariance"]]) ||
          (!.is_data_random(data) && .selection_integrates_estimate(data))) {
        fit_data[[paste0(prefix, "_diagonal")]] <- as.integer(
          pairs[["row_1"]] == pairs[["row_2"]]
        )
      }
      if (!.is_data_random(data) && .is_data_scale(data)) {
        fit_data[[paste0(prefix, "_row_1")]] <- pairs[["row_1"]]
        if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
          fit_data[[paste0(prefix, "_row_2")]] <- pairs[["row_2"]]
        }
      }
      if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
        cluster <- data[["outcome"]][["cluster"]]
        fit_data[[paste0(prefix, "_same_cluster")]] <- as.integer(
          cluster[pairs[["row_1"]]] == cluster[pairs[["row_2"]]]
        )
      }
    }
    if (method == "dense") {
      sampling_covariance <- .selection_joint_sampling_block(
        plan[["sampling"]],
        rows
      )
      fit_data[[paste0(prefix, "_sampling_lower")]] <- unname(
        sampling_covariance[cbind(
          match(pairs[["row_1"]], rows),
          match(pairs[["row_2"]], rows)
        )]
      )
    }
  }
  if (!is.null(plan[["random_covariance"]])) {
    fit_data <- c(fit_data, plan[["random_covariance"]][["data"]])
  }

  fit_data
}


.selection_joint_block_routing <- function(
    data, row_blocks, sampling_factor_blocks, random_covariance) {

  block_sizes <- lengths(row_blocks)
  methods <- rep("dense", length(row_blocks))
  ranks   <- rep(NA_integer_, length(row_blocks))
  methods[block_sizes == 1L] <- "singleton"
  ranks[block_sizes == 1L]   <- 0L

  if (is.null(sampling_factor_blocks)) {
    return(list(methods = methods, ranks = ranks))
  }
  random_factor <- is.null(random_covariance) || identical(
    random_covariance[["representation"]],
    "diagonal_factor"
  )
  if (!random_factor) {
    return(list(methods = methods, ranks = ranks))
  }

  for (block_index in which(block_sizes > 1L)) {
    sampling <- sampling_factor_blocks[[block_index]]
    # A block the sampling factor does not represent keeps the supplied
    # entries and the dense normalizer.
    if (any(sampling[["diagonal"]] <= 0) ||
        !is.null(sampling[["certified"]]) && !isTRUE(sampling[["certified"]])) {
      next
    }
    random_rank <- if (is.null(random_covariance)) {
      0L
    } else {
      random_covariance[["loading_ranks"]][[block_index]]
    }
    specialized_rank <- if (.is_data_multilevel(data) &&
        !.is_data_random(data) && !.selection_retains_other_random(data)) {
      length(unique(data[["outcome"]][["cluster"]][row_blocks[[block_index]]]))
    } else 0L
    rank <- sampling[["rank"]] + random_rank + specialized_rank
    ranks[[block_index]] <- rank
    methods[[block_index]] <- if (rank == 1L) {
      "rank_one"
    } else if (rank >= 2L && rank <= SELNORM_FACTOR_MAX_RANK) {
      "factor"
    } else {
      "dense"
    }
  }
  list(methods = methods, ranks = ranks)
}


.selection_joint_execution_plan <- function(
    row_blocks, block_methods, factor_ranks, selection_control, sampling,
    sampling_factor_blocks, random_covariance) {

  block_sizes <- lengths(row_blocks)
  if (length(block_sizes) != length(block_methods) ||
      length(block_sizes) != length(factor_ranks)) {
    stop("Internal error: selection integration routing is invalid.",
         call. = FALSE)
  }
  design_keys <- rep(NA_character_, length(block_sizes))
  dense <- which(block_methods == "dense" & block_sizes > 1L)
  factor <- which(block_methods %in% c("rank_one", "factor"))
  factor_points_per_proposal <- as.integer(ceiling(
    selection_control[["points_per_scramble"]] / 2
  ))
  factor_max_points_per_proposal <- as.integer(ceiling(
    selection_control[["max_points_per_scramble"]] / 2
  ))
  design_keys[dense]  <- as.character(block_sizes[dense])
  design_keys[factor] <- paste0("factor_", factor_ranks[factor])
  unique_keys <- unique(design_keys[!is.na(design_keys)])
  designs <- stats::setNames(lapply(unique_keys, function(key) {
    block_index <- which(design_keys == key)[[1L]]
    dimensions <- if (block_methods[[block_index]] %in% c("rank_one", "factor")) {
      2L * factor_ranks[[block_index]]
    } else {
      2L * block_sizes[[block_index]]
    }
    points <- if (block_methods[[block_index]] %in% c("rank_one", "factor")) {
      factor_max_points_per_proposal
    } else {
      selection_control[["points_per_scramble"]]
    }
    BayesTools::selection_qmc_design(
      dimensions = dimensions,
      points     = points,
      scrambles  = selection_control[["scrambles"]],
      seed       = selection_control[["seed"]]
    )
  }), unique_keys)
  pair_sizes <- sort(unique(block_sizes[block_methods == "dense"]))
  lower_pairs <- stats::setNames(lapply(pair_sizes, function(block_n) {
    row_1 <- unlist(lapply(seq_len(block_n), function(column) {
      column:block_n
    }), use.names = FALSE)
    row_2 <- rep.int(seq_len(block_n), rev(seq_len(block_n)))
    data.frame(row_1 = row_1, row_2 = row_2)
  }), as.character(pair_sizes))

  exactness <- if (any(block_methods == "dense")) {
    "E2"
  } else if (any(block_methods == "factor")) {
    "EF"
  } else if (any(block_methods == "rank_one")) {
    "E1"
  } else {
    "E0"
  }
  structure(list(
    schema_version      = 5L,
    statistical_target  = "conditional_gaussian_vector_selection",
    row_blocks          = row_blocks,
    block_sizes         = as.integer(block_sizes),
    block_methods       = block_methods,
    factor_ranks        = as.integer(factor_ranks),
    singleton_blocks    = which(block_sizes == 1L),
    singleton_rows      = as.integer(vapply(
      row_blocks[block_sizes == 1L],
      `[[`,
      integer(1L),
      1L
    )),
    dependent_blocks    = which(block_sizes > 1L),
    sampling            = sampling,
    sampling_factor_blocks = sampling_factor_blocks,
    random_covariance   = random_covariance,
    design_keys         = design_keys,
    designs             = designs,
    points_per_scramble = selection_control[["points_per_scramble"]],
    max_points_per_scramble =
      selection_control[["max_points_per_scramble"]],
    factor_points_per_proposal = factor_points_per_proposal,
    factor_max_points_per_proposal = factor_max_points_per_proposal,
    scrambles            = selection_control[["scrambles"]],
    seed                 = selection_control[["seed"]],
    relative_tolerance   = selection_control[["relative_tolerance"]],
    quadrature          = if (any(block_methods %in% c("rank_one", "dense"))) {
      orders <- SELNORM_CLUSTER_QUADRATURE_ORDERS
      if (any(block_methods == "dense") && !any(block_methods == "rank_one")) {
        orders <- c(7L, orders)
      }
      .selection_joint_cluster_quadrature_rules(orders)
    } else NULL,
    factor_quadrature   = .selection_joint_factor_quadrature_rules(),
    lower_pairs         = lower_pairs,
    exactness           = exactness
  ), class = c("RoBMA_selection_execution_plan", "list"))
}


.selection_joint_cluster_quadrature_rules <- function(orders) {

  rules  <- lapply(orders, .gauss_hermite_nodes)
  list(
    orders = orders,
    nodes = unlist(lapply(rules, `[[`, "nodes"), use.names = FALSE),
    log_weights = unlist(
      lapply(rules, `[[`, "log_weights"),
      use.names = FALSE
    )
  )
}


.selection_joint_factor_quadrature_rules <- function() {

  .selection_joint_cluster_quadrature_rules(SELNORM_FACTOR_QUADRATURE_ORDERS)
}


.selection_joint_qmc_name <- function(block_n) {

  paste0("sel_joint_qmc_", block_n)
}


.selection_joint_factor_quadrature_name <- function(quantity) {

  paste0("sel_joint_factor_", quantity)
}


.selection_joint_kernel_mode_expression <- function(selection_spec) {

  if (isTRUE(selection_spec[["jags_use_step_switch"]])) {
    return(selection_spec[["jags_kernel_mode"]])
  }
  as.character(SELKERNEL_STEP)
}


.selection_joint_signed_context <- function(setup, signed_yi) {

  context <- .selection_context_from_parts(
    fit               = setup[["fit"]],
    data              = setup[["data"]],
    priors            = setup[["priors"]],
    posterior_samples = setup[["posterior_samples"]],
    effect_direction  = setup[["effect_direction"]]
  )
  context[["sign"]]    <- 1L
  context[["yi"]]      <- signed_yi
  context[["obs_bin"]] <- .selection_obs_bin(
    yi     = signed_yi,
    sei    = setup[["selection_sei"]],
    p_cuts = context[["p_cuts"]],
    sign   = 1L
  )
  context[["jags_data"]][["sel_sign"]]    <- 1L
  context[["jags_data"]][["sel_obs_bin"]] <- context[["obs_bin"]]

  .selection_reset_native_cache(context)
}


.selection_joint_random_covariance_samples <- function(setup) {

  if (!.is_data_random(setup[["data"]])) {
    return(NULL)
  }
  plan <- .data_selection_execution_plan(setup[["data"]])
  if (is.null(plan[["random_covariance"]])) {
    return(NULL)
  }
  object <- list(
    fit    = setup[["fit"]],
    data   = setup[["data"]],
    priors = setup[["priors"]]
  )
  random_vcov <- .brma_mv_random_effects_marginal_vcov(
    object            = object,
    posterior_samples = setup[["posterior_samples"]],
    blocks            = plan[["random_covariance"]][["term_names"]]
  )
  samples <- random_vcov[["samples"]]
  if (!identical(dim(samples), c(setup[["S"]], setup[["K"]], setup[["K"]])) ||
      any(!is.finite(samples))) {
    stop(
      "Selection random-effect covariance samples are invalid.",
      call. = FALSE
    )
  }

  samples
}


# One compiled random-effect factor contract, retained while a density line
# evaluates its replacement chunks. BayesTools re-validates the contract by
# value on every call and the evaluated states are never cached, so a different
# model recompiles rather than reusing anything; only one entry is kept.
.selection_random_factor_contract_cache <- local({

  store <- new.env(parent = emptyenv())
  function() {

    if (!identical(store[["process_id"]], Sys.getpid())) {
      store[["process_id"]]  <- Sys.getpid()
      store[["states"]]      <- new.env(parent = emptyenv())
      store[["diagonal"]]    <- new.env(parent = emptyenv())
      store[["contract_id"]] <- NULL
    }
    store
  }
})


# A random covariance the fitted plan declares as loading-free is a per-row
# diagonal variance, and the fitted model's own marginalized random-effect
# evaluator - the one every non-covariance backend reads the same variance from
# - produces it directly. Compiling the factor contract and reducing it to that
# diagonal is then work a density line pays for every candidate row: on the
# Assink correlated-V selection fit it is 0.92 s per 100 000 rows against 0.05 s
# for the same values, bit for bit. Any declared loading keeps the compiled
# factor geometry, which is the only thing that can carry one.
.selection_joint_random_diagonal_samples <- function(setup, execution_plan,
                                                     inputs = NULL) {

  # A caller that overrides the contract's inputs is asking for a covariance
  # the evaluated draws alone do not determine.
  if (!is.null(inputs)) {
    return(NULL)
  }
  random_covariance <- execution_plan[["random_covariance"]]
  row_blocks        <- execution_plan[["row_blocks"]]
  ranks             <- random_covariance[["loading_ranks"]]
  if (!identical(random_covariance[["representation"]], "diagonal_factor") ||
      !is.numeric(ranks) || length(ranks) != length(row_blocks) ||
      anyNA(ranks) || any(ranks != 0)) {
    return(NULL)
  }
  # The evaluator sums the model's marginalized terms, so the plan's sources
  # must be exactly those or the diagonal it returns is a different quantity;
  # and it reads each term's standard deviation from the evaluated draws, so
  # every one of those columns has to be there. A contract that binds a source
  # some other way keeps the compiled geometry, which resolves it.
  terms   <- .data_marginalized_random_effects(setup[["data"]])
  columns <- colnames(setup[["posterior_samples"]])
  names   <- vapply(terms, function(term) {
    name <- term[["block_name"]]
    if (is.character(name) && length(name) == 1L) name else NA_character_
  }, character(1L))
  bound <- vapply(terms, function(term) {
    parameter <- term[["sd_parameter_names"]]
    is.character(parameter) && length(parameter) == 1L && !is.na(parameter) &&
      nzchar(parameter) && parameter %in% columns
  }, logical(1L))
  # The evaluator scales a term's variance by its row multiplier alone, while
  # the compiled geometry also carries the term's design entry. The two agree
  # only where that entry is one for every row, or where a row multiplier is
  # the quantity carrying it; anything else keeps the compiled geometry.
  design_carried <- vapply(terms, function(term) {
    if (.marginalized_random_effect_has_row_multiplier(term)) {
      return(TRUE)
    }
    # The scalar evaluator does not carry a known group kernel's diagonal.
    # Its compiled factor state owns that scaling, including Rscale = 'none'.
    if (.random_effect_term_has_known_group_covariance(term)) {
      return(FALSE)
    }
    model_matrix <- term[["model_matrix"]]
    is.matrix(model_matrix) && ncol(model_matrix) == 1L &&
      nrow(model_matrix) == setup[["K"]] && all(is.finite(model_matrix)) &&
      all(model_matrix[, 1L] == 1)
  }, logical(1L))
  if (anyNA(names) || !all(bound) || !all(design_carried) ||
      !identical(sort(names), sort(random_covariance[["term_names"]]))) {
    return(NULL)
  }
  diagonal <- .evaluate_marginalized_random_variance(
    data              = setup[["data"]],
    posterior_samples = setup[["posterior_samples"]],
    K                 = setup[["K"]],
    source_samples    = setup[["marginalized_random_source_samples"]]
  )
  if (!identical(dim(diagonal), c(setup[["S"]], setup[["K"]]))) {
    return(NULL)
  }

  return(list(
    diagonal         = diagonal,
    loadings         = lapply(row_blocks, function(rows) {
      array(0, dim = c(setup[["S"]], length(rows), 0L))
    }),
    loading_supports = lapply(row_blocks, function(rows) {
      matrix(logical(), length(rows), 0L)
    }),
    ranks            = rep(0L, length(row_blocks)),
    row_blocks       = row_blocks
  ))
}


.selection_joint_random_factor_samples <- function(setup, inputs = NULL) {

  if (!.is_data_random(setup[["data"]])) {
    return(NULL)
  }
  execution_plan <- .data_selection_execution_plan(setup[["data"]])
  random_covariance <- execution_plan[["random_covariance"]]
  if (is.null(random_covariance)) {
    return(NULL)
  }
  blocks <- random_covariance[["term_names"]]
  if (!is.character(blocks) || !length(blocks) || anyNA(blocks) ||
      any(!nzchar(blocks)) || anyDuplicated(blocks)) {
    stop("Selection random-effect source metadata are invalid.", call. = FALSE)
  }
  object <- list(
    fit    = setup[["fit"]],
    data   = setup[["data"]],
    priors = setup[["priors"]]
  )
  result <- setup[["selection_random_factor_samples"]]
  if (is.null(result)) {
    result <- .selection_joint_random_diagonal_samples(
      setup = setup, execution_plan = execution_plan, inputs = inputs
    )
  }
  if (is.null(result)) {
    # The JAGS syntax representation does not determine post-fit covariance
    # eligibility. Retain its declared source names/row partition, and let
    # BayesTools compile the corresponding exact post-fit factor geometry.
    arguments <- list(
      object = object, posterior_samples = setup[["posterior_samples"]],
      blocks = blocks, row_blocks = execution_plan[["row_blocks"]]
    )
    if (!is.null(inputs)) arguments[["inputs"]] <- inputs
    # A density line calls this once per replacement chunk with the same
    # contract and different draws. Compiling the contract and reducing it to
    # diagonal-plus-factor form are both invariant; only the evaluated states
    # are not.
    cache <- .selection_random_factor_contract_cache()
    arguments[["cache"]] <- cache[["states"]]
    factors <- do.call(.brma_mv_random_effects_marginal_factor_states, arguments)
    if (!identical(cache[["contract_id"]], factors[["contract_id"]])) {
      cache[["contract_id"]] <- factors[["contract_id"]]
      cache[["diagonal"]]    <- new.env(parent = emptyenv())
    }
    result <- tryCatch(
      BayesTools::random_effects_marginal_diagonal_factor(
        factors, cache = cache[["diagonal"]]
      ),
      BayesTools_random_effects_marginal_factor_unavailable = function(e) NULL
    )
    if (is.null(result)) {
      return(NULL)
    }
  }
  expected <- c(setup[["S"]], setup[["K"]])
  ranks <- if (is.list(result)) result[["ranks"]] else NULL
  if (!is.list(result) || !identical(dim(result[["diagonal"]]), expected) ||
      any(!is.finite(result[["diagonal"]])) ||
      any(result[["diagonal"]] < 0) ||
      !identical(result[["row_blocks"]], execution_plan[["row_blocks"]]) ||
      length(result[["loadings"]]) != length(execution_plan[["row_blocks"]]) ||
      length(result[["loading_supports"]]) != length(result[["loadings"]]) ||
      !is.integer(ranks) || length(ranks) != length(result[["loadings"]]) ||
      anyNA(ranks) || any(ranks < 0L)) {
    stop("Selection random-effect factors are invalid.",
         call. = FALSE)
  }
  for (block_index in seq_along(result[["loadings"]])) {
    expected_dim <- c(
      setup[["S"]],
      length(execution_plan[["row_blocks"]][[block_index]]),
      result[["ranks"]][[block_index]]
    )
    if (!identical(dim(result[["loadings"]][[block_index]]), expected_dim) ||
        any(!is.finite(result[["loadings"]][[block_index]]))) {
      stop("Selection random-effect factor loadings are invalid.",
           call. = FALSE)
    }
    support <- result[["loading_supports"]][[block_index]]
    if (!is.logical(support) || anyNA(support) ||
        !identical(dim(support), expected_dim[-1L])) {
      stop("Selection random-effect loading supports are invalid.",
           call. = FALSE)
    }
  }
  result
}


.selection_joint_singleton_variances <- function(
    setup, rows, block_indices, random_covariance_samples = NULL,
    random_factor_samples = NULL, static = NULL) {

  static      <- .selection_joint_setup_static(setup, static)
  execution_plan <- static[["execution_plan"]]
  S           <- setup[["S"]]
  variances   <- matrix(
    static[["sampling_diagonal"]][rows],
    nrow = S,
    ncol = length(rows),
    byrow = TRUE
  )

  if (!static[["is_random"]]) {
    if (static[["integrates_estimate"]]) {
      variances <- variances + setup[["tau_within"]][, rows, drop = FALSE]^2
    }
    if (isTRUE(setup[["is_multilevel"]]) &&
        !static[["retains_other_random"]]) {
      variances <- variances + setup[["tau_between"]][, rows, drop = FALSE]^2
    }
    return(variances)
  }

  if (!is.null(random_factor_samples)) {
    variances <- variances +
      random_factor_samples[["diagonal"]][, rows, drop = FALSE]
    for (index in seq_along(rows)) {
      block_index <- block_indices[[index]]
      if (random_factor_samples[["ranks"]][[block_index]] > 0L) {
        loading <- matrix(
          random_factor_samples[["loadings"]][[block_index]],
          nrow = S
        )
        variances[, index] <- variances[, index] + rowSums(loading^2)
      }
    }
    return(variances)
  }

  if (is.null(random_covariance_samples)) {
    if (is.null(execution_plan[["random_covariance"]])) {
      return(variances)
    }
    stop(
      "Selection random-effect covariance samples are missing.",
      call. = FALSE
    )
  }
  array_indices <- cbind(
    rep(seq_len(S), times = length(rows)),
    rep(rows, each = S),
    rep(rows, each = S)
  )
  variances + matrix(
    random_covariance_samples[array_indices],
    nrow = S,
    ncol = length(rows)
  )
}


.selection_joint_factor_block_samples <- function(
    setup, block_index, random_factor_samples = NULL, static = NULL) {

  static      <- .selection_joint_setup_static(setup, static)
  execution_plan <- static[["execution_plan"]]
  rows        <- execution_plan[["row_blocks"]][[block_index]]
  S           <- setup[["S"]]
  block_n     <- length(rows)
  # The block's sampling contribution comes from the fitted plan alone; only
  # the random-effect factors of the evaluated state are added to it.
  sampling_parts <- .selection_joint_factor_block_sampling_parts(
    static         = static,
    execution_plan = execution_plan,
    block_index    = block_index,
    S              = S,
    block_n        = block_n
  )
  residual_variance <- sampling_parts[["residual_variance"]]
  loading_parts     <- sampling_parts[["loading_parts"]]
  support_parts     <- sampling_parts[["support_parts"]]

  if (static[["is_random"]]) {
    if (is.null(random_factor_samples) &&
        !is.null(execution_plan[["random_covariance"]])) {
      stop("Selection random-effect factors are missing.",
           call. = FALSE)
    }
    if (!is.null(random_factor_samples)) {
      residual_variance <- residual_variance +
        random_factor_samples[["diagonal"]][, rows, drop = FALSE]
    }
    if (!is.null(random_factor_samples) &&
        random_factor_samples[["ranks"]][[block_index]] > 0L) {
      loading_parts[[length(loading_parts) + 1L]] <-
        random_factor_samples[["loadings"]][[block_index]]
      support_parts[[length(support_parts) + 1L]] <-
        random_factor_samples[["loading_supports"]][[block_index]]
    }
  } else {
    if (static[["integrates_estimate"]]) {
      residual_variance <- residual_variance +
        setup[["tau_within"]][, rows, drop = FALSE]^2
    }
    if (isTRUE(setup[["is_multilevel"]]) &&
        !static[["retains_other_random"]]) {
      cluster <- setup[["data"]][["outcome"]][["cluster"]][rows]
      support <- outer(cluster, unique(cluster), `==`)
      part <- array(0, dim = c(S, block_n, ncol(support)))
      for (j in seq_len(ncol(support))) {
        part[, , j] <- sweep(
          setup[["tau_between"]][, rows, drop = FALSE], 2L, support[, j], `*`
        )
      }
      loading_parts[[length(loading_parts) + 1L]] <- part
      support_parts[[length(support_parts) + 1L]] <- support
    }
  }
  if (any(!is.finite(residual_variance)) || any(residual_variance <= 0)) {
    stop(
      "Selection factor residual variances must be finite and positive.",
      call. = FALSE
    )
  }
  loading <- if (length(loading_parts) == 0L) {
    matrix(numeric(), nrow = S, ncol = 0L)
  } else {
    part_ranks <- vapply(
      loading_parts,
      function(part) dim(part)[[3L]],
      integer(1L)
    )
    combined <- array(0, dim = c(S, block_n, sum(part_ranks)))
    start <- 1L
    for (part_index in seq_along(loading_parts)) {
      columns <- seq.int(start, length.out = part_ranks[[part_index]])
      combined[, , columns] <- loading_parts[[part_index]]
      start <- start + part_ranks[[part_index]]
    }
    matrix(combined, nrow = S)
  }
  list(
    residual_sd = sqrt(residual_variance),
    loading     = loading,
    loading_support = if (length(support_parts)) do.call(cbind, support_parts) else
      matrix(logical(), block_n, 0L),
    rank        = if (block_n == 0L) 0L else ncol(loading) %/% block_n
  )
}


.selection_joint_covariance_lower <- function(
    setup, block_index, random_covariance_samples = NULL,
    random_factor_samples = NULL, static = NULL) {

  static      <- .selection_joint_setup_static(setup, static)
  execution_plan <- static[["execution_plan"]]
  rows        <- execution_plan[["row_blocks"]][[block_index]]
  sampling    <- .selection_joint_sampling_block(
    execution_plan[["sampling"]],
    rows
  )
  block_n     <- length(rows)
  pairs       <- .selection_joint_lower_pairs(
    execution_plan,
    seq_len(block_n)
  )
  lower_n     <- length(pairs[["row_1"]])
  lower       <- matrix(
    sampling[cbind(pairs[["row_1"]], pairs[["row_2"]])],
    nrow = setup[["S"]],
    ncol = lower_n,
    byrow = TRUE
  )
  global_row_1 <- rows[pairs[["row_1"]]]
  global_row_2 <- rows[pairs[["row_2"]]]

  if (static[["is_random"]]) {
    if (!is.null(random_factor_samples)) {
      diagonal <- pairs[["row_1"]] == pairs[["row_2"]]
      lower[, diagonal] <- lower[, diagonal, drop = FALSE] +
        random_factor_samples[["diagonal"]][
          , global_row_1[diagonal], drop = FALSE
        ]
      loading <- random_factor_samples[["loadings"]][[block_index]]
      if (dim(loading)[[3L]] == 0L) {
        return(lower)
      }
      for (column in seq_len(lower_n)) {
        row_1_loading <- matrix(
          loading[, pairs[["row_1"]][[column]], , drop = FALSE],
          nrow = setup[["S"]]
        )
        row_2_loading <- matrix(
          loading[, pairs[["row_2"]][[column]], , drop = FALSE],
          nrow = setup[["S"]]
        )
        lower[, column] <- lower[, column] +
          rowSums(row_1_loading * row_2_loading)
      }
      return(lower)
    }
    if (is.null(random_covariance_samples)) {
      if (is.null(execution_plan[["random_covariance"]])) {
        return(lower)
      }
      stop(
        "Selection random-effect covariance samples are missing.",
        call. = FALSE
      )
    }
    for (column in seq_len(lower_n)) {
      lower[, column] <- lower[, column] + random_covariance_samples[
        , global_row_1[[column]], global_row_2[[column]]
      ]
    }
    return(lower)
  }

  diagonal <- pairs[["row_1"]] == pairs[["row_2"]]
  if (static[["integrates_estimate"]]) {
    lower[, diagonal] <- lower[, diagonal, drop = FALSE] +
      setup[["tau_within"]][, global_row_1[diagonal], drop = FALSE]^2
  }
  if (isTRUE(setup[["is_multilevel"]]) &&
      !static[["retains_other_random"]]) {
    cluster      <- setup[["data"]][["outcome"]][["cluster"]]
    same_cluster <- cluster[global_row_1] == cluster[global_row_2]
    lower[, same_cluster] <- lower[, same_cluster, drop = FALSE] +
      setup[["tau_between"]][
        , global_row_1[same_cluster], drop = FALSE
      ] * setup[["tau_between"]][
        , global_row_2[same_cluster], drop = FALSE
      ]
  }

  lower
}


.selection_joint_dense_loglik_block <- function(
    yi, means, covariance_lower, sei, selection_context, execution_plan,
    block_size, return_normalizer = FALSE, normalizer_grid = NULL) {

  S <- nrow(means)
  if (!return_normalizer && !is.null(normalizer_grid) && !any(selection_context[["bias_exempt"]])) {
    result <- .selection_normalizer_grid_loglik(yi, means, covariance_lower, sei,
      selection_context, execution_plan, block_size, normalizer_grid)
    if (!is.null(result)) return(result)
  }
  native_static <- BayesTools::selection_native_static_args(selection_context)
  # This local post-fit request never mutates the fitted/JAGS quadrature plan.
  quadrature <- execution_plan[["quadrature"]]
  if (!is.null(quadrature)) attr(quadrature, "bounded_cdf") <- TRUE
  result <- .Call(
    "RoBMA_selnorm_mnorm_step_loglik_batch",
    .native_numeric_vector(yi),
    .native_numeric_matrix(means),
    .native_numeric_matrix(covariance_lower),
    .native_numeric_vector(sei),
    .native_numeric_matrix(selection_context[["omega"]]),
    native_static[["z_lower"]],
    native_static[["z_upper"]],
    .native_integer_vector(.selection_kernel_obs_bin(selection_context)),
    native_static[["sign"]],
    native_static[["telescope_probabilities"]],
    .native_integer_vector(selection_context[["kernel_mode"]]),
    .native_numeric_vector(execution_plan[["designs"]][[
      as.character(block_size)
    ]]),
    .native_integer_vector(execution_plan[["points_per_scramble"]]),
    .native_integer_vector(execution_plan[["scrambles"]]),
    .native_numeric_vector(execution_plan[["relative_tolerance"]]),
    as.logical(return_normalizer),
    .native_integer_vector(selection_context[["vector_rule"]]),
    quadrature,
    PACKAGE = "RoBMA"
  )
  expected_names <- c("log_density", "relative_mcse", "log_normalizer",
                      "integration_diagnostics")
  if (!is.list(result) || !identical(names(result), expected_names) ||
      any(lengths(result[1:3]) != S) ||
      !identical(dim(result[["integration_diagnostics"]]), c(S, 4L))) {
    stop("The selection native kernel returned invalid output.",
         call. = FALSE)
  }
  if (!is.null(quadrature)) {
    cdf_error <- attr(result[["integration_diagnostics"]], "cdf_relative_error", exact = TRUE)
    if (!is.numeric(cdf_error) || length(cdf_error) != S || !is.null(dim(cdf_error)) ||
        any(!is.finite(cdf_error)) || any(cdf_error < 0)) {
      stop("Selection CDF integration diagnostics are unavailable.", call. = FALSE)
    }
  }
  if (return_normalizer) return(result)
  .selection_joint_dense_loglik_check_mcse(result[["relative_mcse"]], execution_plan)

  result[["log_density"]]
}


.selection_joint_singleton_loglik_matrix <- function(
    yi, means, variances, sei, selection_context) {

  sigma <- sqrt(variances)
  .selnorm_kernel_loglik_matrix(
    yi             = yi,
    mu_num         = means,
    sigma_num      = sigma,
    mu_norm        = means,
    sigma_norm     = sigma,
    sei            = sei,
    omega          = selection_context[["omega"]],
    selection_spec = selection_context,
    alpha          = selection_context[["alpha"]],
    phack_kind     = selection_context[["phack_kind"]],
    kernel_mode    = selection_context[["kernel_mode"]]
  )
}


.selection_joint_factor_check_diagnostics <- function(result, execution_plan, method) {

  diagnostic <- pmax(.selection_qmc_z() * result[["relative_mcse"]], result[["relative_change"]])
  failed <- which(!is.finite(diagnostic) | diagnostic > execution_plan[["relative_tolerance"]])
  if (length(failed)) {
    first <- failed[[1L]]
    stop("Selection ", method, " normalizer was rejected by diagnostics: ",
      "relative Monte Carlo standard error was ", format(result[["relative_mcse"]][first], digits = 4),
      " and refinement/design relative change was ", format(result[["relative_change"]][first], digits = 4),
      .selection_qmc_criterion(),
      ". Diagnostics cover deterministic refinement or randomized integration; ",
      "rank-one product fallback uses a deterministic work budget. ",
      "Increase 'max_points_per_scramble' or 'scrambles' in ",
      "'set_selection_likelihood_control()'. Pass the control as ",
      "'selection_control' when fitting, 'integration_control' in zplot(), ",
      "or 'density_control$integration_control' for supported post-fit densities and hypotheses.",
      call. = FALSE)
  }
  invisible(NULL)
}


.selection_joint_cluster_loglik_block <- function(
    yi, means, residual_sd, loading, sei, selection_context,
    execution_plan, return_normalizer = FALSE, normalizer_grid = NULL,
    plan_native = NULL, block_native = NULL) {

  S <- nrow(means)
  if (!return_normalizer && !is.null(normalizer_grid) && !any(selection_context[["bias_exempt"]])) {
    result <- .selection_joint_factor_grid_loglik(
      yi = yi, means = means, residual_sd = residual_sd, loading = loading,
      sei = sei, selection_context = selection_context,
      execution_plan = execution_plan, metadata = normalizer_grid,
      method = "rank_one")
    if (!is.null(result)) return(result)
  }
  native_static <- BayesTools::selection_native_static_args(selection_context)
  if (is.null(plan_native)) {
    plan_native <- .selection_joint_plan_native_args(execution_plan)
  }
  if (is.null(block_native)) {
    block_native <- .selection_joint_block_native_args(
      yi = yi, sei = sei, obs_bin = .selection_kernel_obs_bin(selection_context)
    )
  }
  result <- .Call(
    "RoBMA_selnorm_cluster_step_loglik_batch",
    block_native[["yi"]],
    .native_numeric_matrix(means),
    .native_numeric_matrix(residual_sd),
    .native_numeric_matrix(loading),
    block_native[["sei"]],
    .native_numeric_matrix(selection_context[["omega"]]),
    native_static[["z_lower"]],
    native_static[["z_upper"]],
    block_native[["obs_bin"]],
    native_static[["sign"]],
    native_static[["telescope_probabilities"]],
    .native_integer_vector(selection_context[["kernel_mode"]]),
    plan_native[["quadrature_nodes"]],
    plan_native[["quadrature_log_weights"]],
    plan_native[["quadrature_orders"]],
    .selection_joint_plan_design(plan_native, "factor_1"),
    plan_native[["factor_points_per_proposal"]],
    plan_native[["factor_max_points_per_proposal"]],
    plan_native[["scrambles"]],
    plan_native[["relative_tolerance"]],
    as.logical(return_normalizer),
    .native_integer_vector(selection_context[["vector_rule"]]),
    PACKAGE = "RoBMA"
  )
  expected_names <- c("log_density", "relative_mcse", "relative_change",
                      "log_normalizer")
  if (!is.list(result) || !identical(names(result), expected_names) ||
      any(lengths(result) != S)) {
    stop("The cluster selection kernel returned invalid output.",
         call. = FALSE)
  }
  if (return_normalizer) return(result)
  .selection_joint_factor_check_diagnostics(result, execution_plan, "cluster")
  result[["log_density"]]
}


# Route a factor block's mean sweep through the shared normalizer grid. The
# block's own certified route evaluates every anchor; only the interpolation
# between them is shared with the dense implementation.
.selection_joint_factor_grid_loglik <- function(
    yi, means, residual_sd, loading, sei, selection_context, execution_plan,
    metadata, method, block_index = NULL) {

  block_size <- length(yi)
  # A mean sweep repeats one posterior row per state, so the packed block
  # covariance repeats with it. Building only its distinct rows leaves every
  # packed value unchanged and keeps the whole candidate matrix out of memory.
  covariance <- .selection_factor_covariance_rows(
    residual_sd = residual_sd, loading = loading, block_size = block_size,
    state_index = metadata[["state"]][["state_index"]]
  )

  .selection_normalizer_grid_loglik(
    yi                = yi,
    means             = means,
    covariance_lower  = covariance[["values"]],
    sei               = sei,
    selection_context = selection_context,
    execution_plan    = execution_plan,
    block_size        = block_size,
    metadata          = metadata,
    factor            = list(
      method      = method,
      residual_sd = residual_sd,
      loading     = loading,
      block_index = block_index
    ),
    covariance_rows   = covariance[["rows"]]
  )
}


.selection_joint_factor_loglik_block <- function(
    yi, means, residual_sd, loading, sei, selection_context,
    execution_plan, block_index, return_normalizer = FALSE,
    normalizer_grid = NULL, plan_native = NULL, block_native = NULL) {

  S <- nrow(means)
  if (!return_normalizer && !is.null(normalizer_grid) && !any(selection_context[["bias_exempt"]])) {
    result <- .selection_joint_factor_grid_loglik(
      yi = yi, means = means, residual_sd = residual_sd, loading = loading,
      sei = sei, selection_context = selection_context,
      execution_plan = execution_plan, metadata = normalizer_grid,
      method = "factor", block_index = block_index)
    if (!is.null(result)) return(result)
  }
  factor_rank <- execution_plan[["factor_ranks"]][[block_index]]
  design_key  <- execution_plan[["design_keys"]][[block_index]]
  quadrature <- execution_plan[["factor_quadrature"]]
  if (factor_rank < 2L || factor_rank > SELNORM_FACTOR_MAX_RANK ||
      ncol(loading) != length(yi) * factor_rank || is.na(design_key) ||
      length(quadrature[["orders"]]) < 3L) {
    stop("Internal error: selection factor inputs are inconsistent.",
         call. = FALSE)
  }
  native_static <- BayesTools::selection_native_static_args(selection_context)
  if (is.null(plan_native)) {
    plan_native <- .selection_joint_plan_native_args(execution_plan)
  }
  if (is.null(block_native)) {
    block_native <- .selection_joint_block_native_args(
      yi = yi, sei = sei, obs_bin = .selection_kernel_obs_bin(selection_context)
    )
  }
  result <- .Call(
    "RoBMA_selnorm_factor_step_loglik_batch",
    block_native[["yi"]],
    .native_numeric_matrix(means),
    .native_numeric_matrix(residual_sd),
    .native_numeric_matrix(loading),
    block_native[["sei"]],
    .native_numeric_matrix(selection_context[["omega"]]),
    native_static[["z_lower"]],
    native_static[["z_upper"]],
    block_native[["obs_bin"]],
    native_static[["sign"]],
    native_static[["telescope_probabilities"]],
    .native_integer_vector(selection_context[["kernel_mode"]]),
    plan_native[["factor_nodes"]],
    plan_native[["factor_log_weights"]],
    plan_native[["factor_orders"]],
    .selection_joint_plan_design(plan_native, design_key),
    plan_native[["factor_points_per_proposal"]],
    plan_native[["factor_max_points_per_proposal"]],
    plan_native[["scrambles"]],
    plan_native[["relative_tolerance"]],
    as.logical(return_normalizer),
    .native_integer_vector(selection_context[["vector_rule"]]),
    PACKAGE = "RoBMA"
  )
  expected_names <- c("log_density", "relative_mcse", "relative_change",
                      "log_normalizer")
  if (!is.list(result) || !identical(names(result), expected_names) ||
      any(lengths(result) != S)) {
    stop("The selection factor kernel returned invalid output.",
         call. = FALSE)
  }
  if (return_normalizer) return(result)
  .selection_joint_factor_check_diagnostics(result, execution_plan, "factor")
  result[["log_density"]]
}


.selection_joint_block_loglik_from_setup <- function(setup) {

  if (.selection_retains_sampling(setup[["data"]])) {
    blocks <- .data_selection_execution_plan(setup[["data"]])[["row_blocks"]]
    result <- matrix(0, setup[["S"]], length(blocks))
    for (rows in .selection_conditioned_sampling_chunks(setup[["S"]], setup[["K"]])) {
      current <- .selection_conditioned_sampling_subset_setup(setup, rows)
      result[rows, ] <- .selection_conditioned_sampling_state(current)[["block_log_lik"]]
    }
    return(result)
  }
  if (!.is_data_joint_selection(setup[["data"]])) {
    stop("Selection-likelihood metadata are unavailable.",
         call. = FALSE)
  }
  location <- .estimate_normal_covariance_target_location_from_setup(setup)
  static   <- .selection_joint_setup_static(setup, setup[["selection_static"]])
  # A mean sweep repeats one posterior row per state, and everything below the
  # location reads that row alone, so the state's own rows carry the whole
  # construction and the candidate rows only repeat it.
  state_rows  <- setup[["state_rows"]]
  state_setup <- state_rows[["setup"]]
  state_index <- state_rows[["index"]]
  if (!is.null(state_index)) {
    random_factor <- .selection_joint_random_factor_samples(state_setup)
    # Without a factor form the state's covariance is a whole row x row cube,
    # which the candidate rows cannot repeat within the batch's memory bound.
    if (is.null(random_factor) &&
        !is.null(static[["execution_plan"]][["random_covariance"]])) {
      state_setup <- NULL
      state_index <- NULL
    }
  }
  if (is.null(state_index)) {
    selection_context <- .selection_joint_signed_context(
      setup     = setup,
      signed_yi = location[["y"]]
    )
    random_factor <- .selection_joint_random_factor_samples(setup)
  } else {
    selection_context <- BayesTools::selection_context_subset_rows(
      context = .selection_joint_signed_context(
        setup     = state_setup,
        signed_yi = location[["y"]]
      ),
      rows    = state_index
    )
  }
  random_covariance <- if (is.null(random_factor)) {
    .selection_joint_random_covariance_samples(setup)
  } else {
    NULL
  }
  .selection_joint_block_loglik(
    setup             = setup,
    yi                = location[["y"]],
    means             = location[["means"]],
    selection_context = selection_context,
    random_covariance = random_covariance,
    random_factor     = random_factor,
    static            = static,
    state_setup       = state_setup,
    state_index       = state_index
  )
}


# The joint bridge target and posterior block scores share the same evaluator.
# `state_setup` and `state_index` describe a batch whose rows repeat one
# posterior row per state: the block variances, factors and covariances are
# then evaluated on the states and their rows repeated, while the location and
# the normalizer grid stay per candidate row.
.selection_joint_block_loglik <- function(
    setup, yi, means, selection_context, random_covariance, random_factor,
    static = NULL, state_setup = NULL, state_index = NULL) {

  static <- .selection_joint_setup_static(setup, static)
  execution_plan <- static[["execution_plan"]]
  parts_setup <- if (is.null(state_index)) setup else state_setup
  log_lik <- matrix(
    0,
    nrow = setup[["S"]],
    ncol = length(execution_plan[["row_blocks"]])
  )

  singleton_blocks <- execution_plan[["singleton_blocks"]]
  if (length(singleton_blocks) > 0L) {
    rows <- execution_plan[["singleton_rows"]]
    singleton_context <- BayesTools::selection_context_subset_observations(selection_context, rows)
    variances <- .selection_joint_expand_state_rows(
      parts = .selection_joint_singleton_variances(
        setup                     = parts_setup,
        rows                      = rows,
        block_indices             = singleton_blocks,
        random_covariance_samples = random_covariance,
        random_factor_samples     = random_factor,
        static                    = static
      ),
      state_index = state_index
    )
    log_lik[, singleton_blocks] <- .selection_joint_singleton_loglik_matrix(
      yi                = yi[rows],
      means             = means[, rows, drop = FALSE],
      variances         = variances,
      sei               = setup[["selection_sei"]][rows],
      selection_context = singleton_context
    )
    if (static[["is_weights"]]) {
      log_lik[, singleton_blocks] <- sweep(
        log_lik[, singleton_blocks, drop = FALSE], 2L,
        setup[["data"]][["outcome"]][["weights"]][rows], `*`
      )
    }
  }
  block_native <- if (length(execution_plan[["dependent_blocks"]]) > 0L) {
    .selection_joint_block_native_cache(
      static         = static,
      yi             = yi,
      sei            = setup[["selection_sei"]],
      obs_bin        = .selection_kernel_obs_bin(selection_context),
      execution_plan = execution_plan
    )
  } else {
    NULL
  }
  for (block_index in execution_plan[["dependent_blocks"]]) {
    rows <- execution_plan[["row_blocks"]][[block_index]]
    method <- execution_plan[["block_methods"]][[block_index]]
    # The grid subsets the context to its own rows when it evaluates anchors,
    # so the block's observation fields must already be the block's.
    block_context <- BayesTools::selection_context_subset_observations(selection_context, rows)
    if (method %in% c("rank_one", "factor")) {
      components <- .selection_joint_expand_state_rows(
        parts = .selection_joint_factor_block_samples(
          setup                 = parts_setup,
          block_index           = block_index,
          random_factor_samples = random_factor,
          static                = static
        ),
        state_index = state_index
      )
    }
    block_normalizer_grid <- if (is.null(setup[["normalizer_grid"]])) NULL else list(
      state = setup[["normalizer_grid"]], block = block_index, rows = rows,
      sign = if (identical(setup[["effect_direction"]], "negative")) -1 else 1)
    if (method == "rank_one") {
      log_lik[, block_index] <- .selection_joint_cluster_loglik_block(
        yi                 = yi[rows],
        means              = means[, rows, drop = FALSE],
        residual_sd        = components[["residual_sd"]],
        loading            = components[["loading"]],
        sei                = setup[["selection_sei"]][rows],
        selection_context  = block_context,
        execution_plan     = execution_plan,
        normalizer_grid    = block_normalizer_grid,
        plan_native        = static[["plan_native"]],
        block_native       = .selection_joint_block_native(
          block_native, block_index
        )
      )
      next
    }
    if (method == "factor") {
      log_lik[, block_index] <- .selection_joint_factor_loglik_block(
        yi                = yi[rows],
        means             = means[, rows, drop = FALSE],
        residual_sd       = components[["residual_sd"]],
        loading           = components[["loading"]],
        sei               = setup[["selection_sei"]][rows],
        selection_context = block_context,
        execution_plan    = execution_plan,
        block_index       = block_index,
        normalizer_grid   = block_normalizer_grid,
        plan_native       = static[["plan_native"]],
        block_native      = .selection_joint_block_native(
          block_native, block_index
        )
      )
      next
    }
    log_lik[, block_index] <- .selection_joint_dense_loglik_block(
      yi                = yi[rows],
      means             = means[, rows, drop = FALSE],
      covariance_lower  = .selection_joint_expand_state_rows(
        parts = .selection_joint_covariance_lower(
          setup                     = parts_setup,
          block_index               = block_index,
          random_covariance_samples = random_covariance,
          random_factor_samples     = random_factor,
          static                    = static
        ),
        state_index = state_index
      ),
      sei               = setup[["selection_sei"]][rows],
      selection_context = block_context,
      execution_plan    = execution_plan,
      block_size        = length(rows),
      normalizer_grid   = block_normalizer_grid
    )
  }

  log_lik
}


.selection_joint_loglik_from_setup <- function(setup) {

  rowSums(.selection_joint_block_loglik_from_setup(setup))
}


# Repeat a per-state construction for the candidate rows that share the state.
# The native batch entries take one factor, loading and variance per evaluated
# row, so the repetition is a copy of rows the construction already holds, not
# a second evaluation of it. `state_index` of NULL leaves the parts as they are,
# which is what a batch whose rows are already the evaluated states needs.
.selection_joint_expand_state_rows <- function(parts, state_index) {

  if (is.null(parts) || is.null(state_index)) {
    return(parts)
  }
  if (is.matrix(parts)) {
    return(parts[state_index, , drop = FALSE])
  }
  for (field in c("diagonal", "residual_sd", "loading")) {
    value <- parts[[field]]
    if (is.matrix(value)) {
      parts[[field]] <- value[state_index, , drop = FALSE]
    }
  }
  if (is.list(parts[["loadings"]])) {
    parts[["loadings"]] <- lapply(parts[["loadings"]], function(value) {
      if (length(dim(value)) == 3L) {
        value[state_index, , , drop = FALSE]
      } else {
        value
      }
    })
  }

  return(parts)
}


.selection_joint_singleton_random_variance_expression <- function(
    plan, block_index) {

  random_covariance <- plan[["random_covariance"]]
  if (is.null(random_covariance)) {
    return(NULL)
  }
  if (identical(random_covariance[["representation"]], "dense")) {
    return(paste0(random_covariance[["lower_names"]][[block_index]], "[1]"))
  }
  if (!identical(
      random_covariance[["representation"]],
      "diagonal_factor"
    )) {
    stop("Selection random-covariance metadata are invalid.",
         call. = FALSE)
  }

  terms <- paste0(
    random_covariance[["diagonal_names"]][[block_index]],
    "[1]"
  )
  rank <- random_covariance[["loading_ranks"]][[block_index]]
  if (rank > 0L) {
    loading <- paste0(
      random_covariance[["loading_names"]][[block_index]],
      "[1,1:", rank, "]"
    )
    terms <- c(terms, paste0("inprod(", loading, ",", loading, ")"))
  }
  paste(terms, collapse = " + ")
}


.selection_joint_singleton_model_syntax <- function(
    data, selection_spec, plan) {

  if (length(plan[["singleton_blocks"]]) == 0L) {
    return("")
  }

  random_assignments <- ""
  if (!is.null(plan[["random_covariance"]])) {
    random_assignments <- paste0(vapply(
      seq_along(plan[["singleton_blocks"]]),
      function(index) {
        block_index <- plan[["singleton_blocks"]][[index]]
        paste0(
          "sel_joint_singleton_random_variance[", index, "] = ",
          .selection_joint_singleton_random_variance_expression(
            plan,
            block_index
          ),
          "\n"
        )
      },
      character(1L)
    ), collapse = "")
  }

  row <- "sel_joint_singleton_row[s]"
  variance_terms <- "sel_joint_singleton_sampling_variance[s]"
  if (!is.null(plan[["random_covariance"]])) {
    variance_terms <- c(
      variance_terms,
      "sel_joint_singleton_random_variance[s]"
    )
  } else if (!.is_data_random(data)) {
    tau_within <- if (.is_data_multilevel(data)) "tau_within" else "tau"
    if (.is_data_scale(data)) {
      tau_within <- paste0(tau_within, "[", row, "]")
    }
    if (.selection_integrates_estimate(data)) {
      variance_terms <- c(variance_terms, paste0("pow(", tau_within, ",2)"))
    }
    if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
      tau_between <- "tau_between"
      if (.is_data_scale(data)) {
        tau_between <- paste0(tau_between, "[", row, "]")
      }
      variance_terms <- c(
        variance_terms,
        paste0("pow(", tau_between, ",2)")
      )
    }
  }

  paste0(
    random_assignments,
    "for(s in 1:sel_joint_singleton_n){\n",
    "  sel_joint_singleton_variance[s] = ",
    paste(variance_terms, collapse = " + "), "\n",
    "  sel_joint_singleton_y[s] ~ dselnorm_step_switch(",
    "sel_joint_mu[", row, "],sqrt(sel_joint_singleton_variance[s]),",
    "sel_joint_singleton_sei[s],sel_joint_singleton_weights[s],",
    selection_spec[["jags_omega"]], ",",
    "sel_z_lower,sel_z_upper,sel_joint_singleton_obs_bin[s],sel_sign,",
    .selection_joint_kernel_mode_expression(selection_spec), ",",
    "sel_telescope_probabilities)\n",
    "}\n"
  )
}


.selection_joint_model_syntax <- function(data, selection_spec) {

  if (.selection_retains_sampling(data)) {
    return(.selection_conditioned_sampling_model_syntax(data, selection_spec))
  }
  plan <- .data_selection_execution_plan(data)
  random_covariance <- plan[["random_covariance"]]
  random_representation <- if (is.null(random_covariance)) {
    NULL
  } else {
    random_covariance[["representation"]]
  }
  syntax <- ""
  if (!is.null(random_covariance)) {
    syntax <- paste0(syntax, random_covariance[["syntax"]])
  }
  syntax <- paste0(
    syntax,
    .selection_joint_singleton_model_syntax(data, selection_spec, plan)
  )

  for (block_index in plan[["dependent_blocks"]]) {
    rows      <- plan[["row_blocks"]][[block_index]]
    block_n   <- length(rows)
    method    <- plan[["block_methods"]][[block_index]]
    factor_rank <- plan[["factor_ranks"]][[block_index]]
    lower_n <- if (method %in% c("rank_one", "factor")) {
      0L
    } else {
      length(.selection_joint_lower_pairs(plan, rows)[["row_1"]])
    }
    prefix    <- paste0("sel_joint_block_", block_index)
    design_key <- plan[["design_keys"]][[block_index]]
    qmc_name  <- if (!is.na(design_key)) {
      .selection_joint_qmc_name(design_key)
    } else {
      NULL
    }
    covariance_syntax <- ""
    if (method == "dense") {
      random_lower <- if (is.null(random_covariance) ||
          identical(random_representation, "diagonal_factor")) {
        NULL
      } else {
        paste0(
          random_covariance[["lower_names"]][[block_index]],
          "[l]"
        )
      }
      random_factor_covariance <- NULL
      uses_diagonal <- .selection_joint_uses_diagonal_indicator(
        data              = data,
        method            = method,
        random_covariance = random_covariance
      )
      if (!is.null(random_covariance) && uses_diagonal) {
        row_1_expression <- paste0(prefix, "_local_row_1[l]")
        row_2_expression <- paste0(prefix, "_local_row_2[l]")
        random_diagonal <- paste0(
          prefix, "_diagonal[l] * ",
          random_covariance[["diagonal_names"]][[block_index]],
          "[", row_1_expression, "]"
        )
        random_rank <- random_covariance[["loading_ranks"]][[block_index]]
        random_product <- if (random_rank == 0L) {
          NULL
        } else {
          paste0(
            "inprod(", random_covariance[["loading_names"]][[block_index]],
            "[", row_1_expression, ",1:", random_rank, "],",
            random_covariance[["loading_names"]][[block_index]],
            "[", row_2_expression, ",1:", random_rank, "])"
          )
        }
        random_factor_covariance <- paste(
          c(random_diagonal, random_product),
          collapse = " + "
        )
      }

      extra_covariance <- NULL
      if (!.is_data_random(data)) {
        within <- if (.is_data_multilevel(data)) "tau_within" else "tau"
        if (.is_data_scale(data)) {
          within <- paste0(within, "[", prefix, "_row_1[l]]")
        }
        if (.selection_integrates_estimate(data)) {
          extra_covariance <- paste0(prefix, "_diagonal[l] * pow(", within, ",2)")
        }
        if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
          between <- if (.is_data_scale(data)) {
            paste0("tau_between[", prefix, "_row_1[l]] * tau_between[",
                   prefix, "_row_2[l]]")
          } else "pow(tau_between,2)"
          extra_covariance <- c(
            extra_covariance, paste0(prefix, "_same_cluster[l] * ", between)
          )
        }
      }
      covariance_terms <- c(
        paste0(prefix, "_sampling_lower[l]"),
        random_lower,
        random_factor_covariance,
        extra_covariance
      )
      covariance_syntax <- paste0(
        "for(l in 1:", lower_n, "){\n",
        "  ", prefix, "_covariance[l] = ",
        paste(covariance_terms, collapse = " + "), "\n",
        "}\n"
      )
    }

    factor_setup_syntax <- ""
    if (method %in% c("rank_one", "factor")) {
      residual_terms <- paste0(prefix, "_sampling_variance[j]")
      loading_expressions <- character()
      sampling_rank <- plan[["sampling_factor_blocks"]][[
        block_index
      ]][["rank"]]
      if (sampling_rank > 0L) {
        loading_expressions <- c(
          loading_expressions,
          paste0(prefix, "_sampling_loading[j,", seq_len(sampling_rank), "]")
        )
      }
      if (.is_data_random(data) && !is.null(random_covariance)) {
        residual_terms <- c(
          residual_terms,
          paste0(
            random_covariance[["diagonal_names"]][[block_index]],
            "[j]"
          )
        )
        random_rank <- random_covariance[["loading_ranks"]][[block_index]]
        if (random_rank > 0L) {
          loading_expressions <- c(
            loading_expressions,
            paste0(
              random_covariance[["loading_names"]][[block_index]],
              "[j,", seq_len(random_rank), "]"
            )
          )
        }
      } else if (!.is_data_random(data)) {
        tau_within <- if (.is_data_multilevel(data)) "tau_within" else "tau"
        if (.is_data_scale(data)) {
          tau_within <- paste0(tau_within, "[", prefix, "_row[j]]")
        }
        if (.selection_integrates_estimate(data)) {
          residual_terms <- c(
            residual_terms,
            paste0("pow(", tau_within, ",2)")
          )
        }
        if (.is_data_multilevel(data) && !.selection_retains_other_random(data)) {
          tau_between <- "tau_between"
          if (.is_data_scale(data)) {
            tau_between <- paste0(
              tau_between, "[", prefix, "_row[j]]"
            )
          }
          cluster_rank <- length(unique(data[["outcome"]][["cluster"]][rows]))
          loading_expressions <- c(
            loading_expressions,
            paste0(tau_between, " * ", prefix, "_cluster_loading[j,",
                   seq_len(cluster_rank), "]")
          )
        }
      }
      if (length(loading_expressions) != factor_rank) {
        stop(
          "Internal error: selection factor syntax rank is inconsistent.",
          call. = FALSE
        )
      }
      loading_assignments <- if (method == "rank_one") {
        paste0("  ", prefix, "_loading[j] = ", loading_expressions, "\n")
      } else {
        paste0(
          "  ", prefix, "_loading[j,", seq_len(factor_rank), "] = ",
          loading_expressions, "\n",
          collapse = ""
        )
      }
      factor_setup_syntax <- paste0(
        "for(j in 1:", block_n, "){\n",
        "  ", prefix, "_residual_sd[j] = sqrt(",
        paste(residual_terms, collapse = " + "), ")\n",
        loading_assignments,
        "}\n"
      )
    }

    density_syntax <- if (method == "rank_one") {
      paste0(
        prefix, "_y[1:", block_n, "] ~ dselnorm_cluster_step(",
        prefix, "_mu[1:", block_n, "],",
        prefix, "_residual_sd[1:", block_n, "],",
        prefix, "_loading[1:", block_n, "],",
        prefix, "_sei[1:", block_n, "],",
        selection_spec[["jags_omega"]], ",",
        "sel_z_lower,sel_z_upper,",
        prefix, "_obs_bin[1:", block_n, "],",
        "sel_sign,sel_telescope_probabilities,",
        .selection_joint_kernel_mode_expression(selection_spec), ",",
        "sel_joint_cluster_nodes,sel_joint_cluster_log_weights,",
        "sel_joint_cluster_orders,",
        qmc_name, "[1:", plan[["scrambles"]], ",1:",
        plan[["factor_max_points_per_proposal"]], ",1:2],",
        plan[["factor_points_per_proposal"]], ",",
        plan[["factor_max_points_per_proposal"]], ",",
        plan[["scrambles"]], ",",
        format(plan[["relative_tolerance"]], digits = 17, scientific = FALSE), ",",
        selection_spec[["jags_vector_rule"]], ")\n"
      )
    } else if (method == "factor") {
      paste0(
        prefix, "_y[1:", block_n, "] ~ dselnorm_factor_step(",
        prefix, "_mu[1:", block_n, "],",
        prefix, "_residual_sd[1:", block_n, "],",
        prefix, "_loading[1:", block_n, ",1:", factor_rank, "],",
        prefix, "_sei[1:", block_n, "],",
        selection_spec[["jags_omega"]], ",",
        "sel_z_lower,sel_z_upper,",
        prefix, "_obs_bin[1:", block_n, "],",
        "sel_sign,sel_telescope_probabilities,",
        .selection_joint_kernel_mode_expression(selection_spec), ",",
        .selection_joint_factor_quadrature_name("nodes"), ",",
        .selection_joint_factor_quadrature_name("log_weights"), ",",
        .selection_joint_factor_quadrature_name("orders"), ",",
        qmc_name, "[1:", plan[["scrambles"]], ",1:",
        plan[["factor_max_points_per_proposal"]], ",1:",
        2L * factor_rank, "],",
        plan[["factor_points_per_proposal"]], ",",
        plan[["factor_max_points_per_proposal"]], ",",
        plan[["scrambles"]], ",",
        format(plan[["relative_tolerance"]], digits = 17, scientific = FALSE), ",",
        selection_spec[["jags_vector_rule"]], ")\n"
      )
    } else {
      paste0(
        prefix, "_y[1:", block_n, "] ~ dselnorm_mnorm_step(",
        prefix, "_mu[1:", block_n, "],",
        prefix, "_covariance[1:", lower_n, "],",
        prefix, "_sei[1:", block_n, "],",
        selection_spec[["jags_omega"]], ",",
        "sel_z_lower,sel_z_upper,",
        prefix, "_obs_bin[1:", block_n, "],",
        "sel_sign,sel_telescope_probabilities,",
        .selection_joint_kernel_mode_expression(selection_spec), ",",
        qmc_name, "[1:", plan[["scrambles"]], ",1:",
        plan[["points_per_scramble"]], ",1:", 2L * block_n, "],",
        plan[["points_per_scramble"]], ",",
        plan[["scrambles"]], ",",
        format(plan[["relative_tolerance"]], digits = 17, scientific = FALSE), ",",
        selection_spec[["jags_vector_rule"]], ",",
        "sel_joint_cluster_nodes,sel_joint_cluster_log_weights,",
        "sel_joint_cluster_orders)\n"
      )
    }

    syntax <- paste0(
      syntax,
      "for(j in 1:", block_n, "){\n",
      "  ", prefix, "_mu[j] = sel_joint_mu[", prefix, "_row[j]]\n",
      "}\n",
      factor_setup_syntax,
      covariance_syntax,
      density_syntax
    )
  }

  syntax
}


.selection_joint_dense_loglik_check_mcse <- function(relative_mcse, execution_plan) {

  failed <- which(
    !is.finite(relative_mcse) |
      .selection_qmc_z() * relative_mcse > execution_plan[["relative_tolerance"]]
  )
  if (length(failed) > 0L) {
    observed <- relative_mcse[failed[[1L]]]
    stop(
      "Selection normalizer was rejected by diagnostics: relative ",
      "Monte Carlo standard error was ", format(observed, digits = 4),
      .selection_qmc_criterion(change = FALSE),
      ". Increase 'points_per_scramble' or 'scrambles' in ",
      "'set_selection_likelihood_control()'. Pass the control as ",
      "'selection_control' when fitting, 'integration_control' in zplot(), ",
      "or ",
      "'density_control$integration_control' for supported post-fit ",
      "densities and hypotheses.",
      call. = FALSE
    )
  }

  invisible(NULL)
}


# Refine only rows rejected by the existing Gaussian-event MCSE criterion.
# compute(plan, rows) returns row vectors, with NULL selecting the initial batch.
.selection_joint_checked_event <- function(compute, execution_plan, subject, remedy) {

  plan <- execution_plan
  current <- compute(plan, NULL)
  S <- length(current[["relative_mcse"]])
  result <- current
  active <- seq_len(S)
  repeat {
    if (!is.list(current) || !length(current) || !S ||
        any(vapply(current, function(value) {
          !is.numeric(value) || !is.null(dim(value)) || length(value) != length(active)
        }, logical(1)))) {
      stop("Gaussian selection event results are inconsistent.", call. = FALSE)
    }
    for (name in names(current)) result[[name]][active] <- current[[name]]
    quadrature_error <- current[["relative_quadrature_error"]]
    failed_quadrature <- which(!is.finite(quadrature_error) |
      quadrature_error > plan[["relative_tolerance"]])
    if (length(failed_quadrature)) {
      stop(subject, " was rejected by diagnostics: relative quadrature error was ",
        format(quadrature_error[failed_quadrature[[1L]]], digits = 4),
        ". Inspect the integration diagnostics.", call. = FALSE)
    }
    error <- current[["relative_mcse"]]
    failed <- which(!is.finite(error) | .selection_qmc_z() * error > plan[["relative_tolerance"]])
    if (!length(failed)) return(result)
    if (plan[["points_per_scramble"]] >= plan[["max_points_per_scramble"]]) {
      stop(subject, " was rejected by diagnostics: relative integration MCSE was ",
        format(error[failed[[1L]]], digits = 4), .selection_qmc_criterion(change = FALSE),
        ". ", remedy, call. = FALSE)
    }
    active <- active[failed]
    plan[["points_per_scramble"]] <- min(
      2L * plan[["points_per_scramble"]], plan[["max_points_per_scramble"]]
    )
    design_names <- names(plan[["designs"]])
    if (length(design_names)) {
      plan[["designs"]] <- plan[["designs"]][!grepl("^[0-9]+$", design_names)]
    }
    current <- compute(plan, active)
  }
}
