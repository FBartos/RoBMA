# ============================================================================ #
# marglik.R
# ============================================================================ #
#
# This file implements marginal likelihood computation for brma class objects
# via bridge sampling. The marginal likelihood is used for Bayesian model
# comparison via Bayes factors.
#
# The implementation reuses the evaluate and pdf helper functions from
# evaluate.R and pdf.R by converting single-sample parameters
# to 1-row matrices.
#
# ============================================================================ #


### RoBMA 4.0.0


# ---------------------------------------------------------------------------- #
# add_marglik generic and method
# ---------------------------------------------------------------------------- #

#' @export
add_marglik <- function(object, ...) UseMethod("add_marglik")


#' @title Add Marginal Likelihood to brma Objects
#'
#' @description Compute the marginal likelihood of a brma model using
#' bridge sampling and store the result in the object.
#'
#' @param object a brma model object.
#' @param parallel whether bridge-density evaluations run in parallel. The
#' default, \code{NULL}, inherits the setting used to fit \code{object}.
#' @param cores number of bridge-sampling worker processes. The default,
#' \code{NULL}, inherits the fitted core count and is capped by
#' \code{RoBMA.get_option("max_cores")}. It is used only when
#' \code{parallel = TRUE}.
#' @param repetitions number of independent bridge-sampling repetitions.
#' @param method bridge transformation; either \code{"normal"} or
#' \code{"warp3"}.
#' @param maxiter maximum number of bridge iterations per repetition.
#' @param silent whether bridge-sampling progress is suppressed. The typed
#' iteration-limit diagnostic remains visible even when \code{silent = TRUE}.
#' @param ... reserved for future use. Unused arguments produce a warning.
#'
#' @details
#' The marginal likelihood is computed using the \code{bridgesampling} package
#' via the \code{BayesTools::JAGS_bridgesampling} wrapper. The result is stored
#' in the object and can be extracted using \code{\link{bridge_sampler.brma}}.
#' Proposal draws use the seed stored with the fit. When that seed is non-NULL,
#' the caller's random-number state is restored after the call; a NULL fit seed
#' uses and advances the caller's random-number stream.
#' A finite bridge estimate remains available when observed iteration counts
#' exceed \code{maxiter}. The stored result's \code{success} records finite
#' availability, not certified convergence. Its optional
#' \code{iteration_limit_exceeded} is \code{TRUE} for observed excess,
#' \code{FALSE} for complete counts without excess, and \code{NA} or absent
#' when telemetry is unavailable. Counts may include upstream retries.
#' Observed excess raises \code{BayesTools_marglik_iteration_limit}, inheriting
#' from \code{BayesTools_marglik_diagnostic}, under either \code{silent} setting.
#' Inspect \code{print(object[["marglik"]])} and its repetition diagnostics.
#' \code{bridge_sampler(object)} returns the original upstream bridge object;
#' it does not promise the stored wrapper's optional telemetry field.
#'
#' Product-space model-averaging objects (\code{BMA.norm}, \code{BMA.glmm},
#' \code{BMA.mv}, \code{RoBMA}, and \code{RoBMA.mv}) do not expose a
#' bridge-sampling marginal likelihood;
#' use predictive comparison methods such as \code{\link{loo.brma}} instead.
#' For a single model whose bridge parameters are all fixed by point priors,
#' the log marginal likelihood is evaluated exactly at those fixed values;
#' no bridge-sampling repetitions are required.
#' For \code{brma.mv()} known-\code{V} objects, bridge sampling evaluates the
#' joint likelihood corresponding to the fitted known-\code{V} backend, not the
#' conditional estimate-wise target used by LOO/WAIC diagnostics. Sampled
#' Gaussian location random-effect blocks are integrated exactly during bridge
#' evaluation as their draw-specific \eqn{ZGZ'} covariance. Their SD,
#' allocation, and correlation parameters remain bridge coordinates; only the
#' standardized latent effects are removed. This is a reparameterization of the
#' same marginal-likelihood target, not a likelihood approximation. Fitted
#' estimate-level marginalized blocks remain in the diagonal row variance.
#' For Gaussian models fitted with the specialized \code{cluster} interface,
#' the standardized cluster effects are likewise integrated exactly. The bridge
#' retains total heterogeneity and its allocation while evaluating the implied
#' diagonal-plus-cluster-rank-one covariance, including row-specific scale
#' regression and likelihood weights.
#' Selection models retain every context that the fitted model conditions on,
#' including its normalized prior, and integrate only the Gaussian sources
#' declared by that model. The likelihood uses the same full publication events
#' and integration plan as fitting. A context integrated before selection
#' normalization cannot be replaced by a retained-context parameterization.
#' With \code{known_sampling_variance = "condition"}, the bridge retains the
#' independent Gaussian augmentation coordinates and their normalized priors.
#' The complete sampling error and random effects are reconstructed for each
#' proposed bridge state before evaluating its selection normalizer.
#'
#' A non-finite bridge repetition raises a
#' \code{RoBMA_marglik_repetition_failure} error, inheriting from
#' \code{RoBMA_marglik_error}. Its \code{parent} retains the complete upstream
#' condition, including the failed \code{repetitions} table. Increase
#' \code{maxiter} when a failed repetition reached its iteration limit;
#' otherwise inspect the posterior samples and priors for non-finite densities.
#' Fitting more posterior draws (for example with a larger \code{sample} or
#' \code{update()}) may help in either case. These actions do not guarantee
#' that the diagnostics will pass.
#'
#' A checked posterior sample that cannot form a full-rank bridge proposal
#' raises \code{RoBMA_marglik_rank_deficiency}, inheriting from
#' \code{RoBMA_marglik_error}. Its unchanged upstream \code{parent} and exposed
#' \code{reason}, \code{rank}, \code{n_coordinates}, \code{n_draws}, and
#' \code{dependent_coordinates} describe the observed sample. For
#' \code{reason = "insufficient_draws"}, fit more posterior draws with a larger
#' \code{sample} or \code{update()}; dependence may persist. For
#' \code{reason = "dependent_coordinates"}, inspect the parameterization and
#' sampling; more draws alone need not resolve dependence. The message names the
#' first reported pivot coordinates; they identify one dependent set, not
#' uniquely faulty nodes.
#'
#' The stored result records an identity of the data, weights, priors, and
#' model it was computed for. \code{bridge_sampler()}, \code{logml()},
#' \code{bf()}, and \code{post_prob()} refuse a stored result that no longer
#' matches the object, or that an earlier RoBMA version stored, with an error of
#' class \code{RoBMA_marglik_stale} (inheriting from \code{RoBMA_marglik_error});
#' recompute it with \code{add_marglik()}. \code{update(slab = )} keeps it, and
#' extending the fit with \code{update()} recomputes or drops it.
#'
#' @return The brma object with the marginal likelihood result stored in
#' \code{object[["marglik"]]}.
#'
#' @seealso \code{\link{bridge_sampler.brma}}, \code{\link{logml.brma}},
#' \code{\link{bf.brma}}, \code{\link{post_prob.brma}}
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit <- add_marglik(fit)
#'
#'   bridge <- bridge_sampler(fit)
#'   print(bridge)
#'
#'   logml(fit)
#' }
#' }
#'
#' @aliases add_marglik
#' @export
add_marglik.brma <- function(object, parallel = NULL, cores = NULL,
                             repetitions = 1L,
                             method = c("normal", "warp3"),
                             maxiter = 10000L, silent = TRUE, ...) {

  .check_marglik_available(object, "add_marglik()")
  .brma_validate_fit_contract(object, requires = .MARGLIK_FIT_CONTRACT)
  method <- match.arg(method)
  parallel_control <- .marglik_parallel_control(
    object   = object,
    parallel = parallel,
    cores    = cores
  )
  .warn_unused_dots(list(...), allowed = character(), caller = "add_marglik()")
  marglik <- tryCatch(.marglik(
    object      = object,
    cores       = parallel_control[["cores"]],
    repetitions = repetitions,
    method      = method,
    maxiter     = maxiter,
    silent      = silent
  ), BayesTools_marglik_repetition_failure = function(condition) {
    limit_reached <- !condition[["repetitions"]][["within_maxiter"]]
    remedy <- c(
      if (any(limit_reached)) "increase 'maxiter'",
      if (!all(limit_reached)) {
        "inspect the posterior samples and priors for non-finite densities"
      },
      "fit more posterior draws (for example with a larger 'sample' or update())"
    )
    n_remedy <- length(remedy)
    remedy   <- if (n_remedy == 2L) {
      paste(remedy, collapse = " or ")
    } else {
      paste0(paste(remedy[-n_remedy], collapse = ", "), ", or ", remedy[[n_remedy]])
    }
    remedy <- paste0(toupper(substr(remedy, 1L, 1L)), substring(remedy, 2L))
    stop(errorCondition(
      message = paste0(
        "Bridge sampling was rejected by diagnostics: repetition(s) ",
        paste(condition[["repetitions"]][["repetition"]], collapse = ", "),
        " returned a non-finite natural-log marginal likelihood. ",
        remedy, "."
      ),
      class = c("RoBMA_marglik_repetition_failure", "RoBMA_marglik_error"),
      call = NULL,
      parent = condition
    ))
  }, BayesTools_marglik_rank_deficiency = function(condition) {
    reason <- condition[["reason"]]
    if (!identical(reason, "insufficient_draws") &&
        !identical(reason, "dependent_coordinates")) {
      stop(condition)
    }
    remedy <- if (identical(reason, "insufficient_draws")) {
      paste0(
        "Fit more posterior draws, for example with a larger 'sample' or update(); ",
        "dependence between coordinates may persist."
      )
    } else {
      paste0(
        "Inspect the parameterization and sampling; more posterior draws alone ",
        "need not resolve dependence."
      )
    }
    dependent <- condition[["dependent_coordinates"]]
    dependent_text <- if (length(dependent) > 0L) {
      paste0(
        " Dependent coordinates: ",
        paste0("'", utils::head(dependent, 3L), "'", collapse = ", "),
        if (length(dependent) > 3L) ", ...",
        "."
      )
    } else {
      ""
    }
    stop(errorCondition(
      message = paste0(
        "Bridge sampling was rejected by diagnostics: the checked posterior ",
        "sample cannot form a full-rank bridge proposal (rank ",
        condition[["rank"]], " of ", condition[["n_coordinates"]],
        " varying coordinates from ", condition[["n_draws"]], " draws). ",
        remedy, dependent_text, " Reported dependent coordinates identify one ",
        "pivot-dependent set, not uniquely faulty nodes."
      ),
      class = c("RoBMA_marglik_rank_deficiency", "RoBMA_marglik_error"),
      call = NULL,
      parent = condition,
      reason = reason,
      rank = condition[["rank"]],
      n_coordinates = condition[["n_coordinates"]],
      n_draws = condition[["n_draws"]],
      dependent_coordinates = condition[["dependent_coordinates"]]
    ))
  })
  marglik <- .brma_mv_attach_marglik_target_metadata(marglik, object)
  attr(marglik, "RoBMA_marglik_identity") <- .marglik_identity(object)
  object[["marglik"]] <- marglik
  return(object)
}


# ---------------------------------------------------------------------------- #
# .marglik_identity
# ---------------------------------------------------------------------------- #
#
# Identity of the inputs a stored marginal likelihood depends on: the persisted
# data (outcomes, weights, designs) and priors and the model class, plus a
# version that changes with the stored-result contract. Study labels are
# excluded, so update(slab = ) keeps the stored result. Posterior draws are not
# hashed: the marginal likelihood is a property of the model and data.
#
# ---------------------------------------------------------------------------- #
.MARGLIK_IDENTITY_VERSION <- 1L

.marglik_identity <- function(object) {

  data <- object[["data"]]
  data[["outcome"]][["slab"]] <- NULL
  attr(data, "slab") <- NULL
  # the note collection of a construction, which the data carry while the
  # constructor computes the marginal likelihood (.open_formula_reference_zero_note())
  attr(data, "formula_reference_zero_collection") <- NULL

  return(list(
    version = .MARGLIK_IDENTITY_VERSION,
    class   = class(object)[1L],
    hash    = rlang::hash(.marglik_identity_normalize(
      list(data = data, priors = object[["priors"]])
    ))
  ))
}

# rlang::hash() hashes an environment, and so a formula or terms object, by its
# identity in the current session. The identity therefore hashes a copy without
# formula environments, with other environments, pointers, and closures replaced
# by stable text, so a fit saved and reloaded in a new session keeps it.
.marglik_identity_normalize <- function(x) {

  if (is.environment(x) || typeof(x) %in% c("externalptr", "weakref", "bytecode")) {
    return(paste0("<", typeof(x), ">"))
  }
  if (is.function(x)) {
    return(deparse(x))
  }
  if (is.list(x)) {
    attrs <- attributes(x)
    x     <- lapply(x, .marglik_identity_normalize)
    attributes(x) <- attrs
  }
  attrs <- attributes(x)
  if (length(attrs) > 0L) {
    attrs[[".Environment"]] <- NULL
    attributes(x) <- lapply(attrs, .marglik_identity_normalize)
  }

  return(x)
}


# Fitted-object metadata the marginal likelihood reads: an object whose fit
# predates them must be refitted, not only have its marginal likelihood
# recomputed.
.MARGLIK_FIT_CONTRACT <- c(
  "name_encoding", "formula_name_map", "formula_design", "parameter_map", "draw_geometry"
)


# ---------------------------------------------------------------------------- #
# .marglik internal function
# ---------------------------------------------------------------------------- #

# Compute marginal likelihood for brma objects using bridge sampling.
# This is an internal function called by add_marglik.brma.
#
# @param object a brma model object.
#
# @return A `BayesTools_marglik` object.
#
# @keywords internal
.marglik <- function(object, cores = 1L, repetitions = 1L,
                     method = c("normal", "warp3"), maxiter = 10000L,
                     silent = TRUE) {

  # Keep optional continuation snapshots out of bridge callbacks and workers.
  attr(object[["fit"]], "runtime_state") <- NULL
  data   <- object[["data"]]
  priors <- object[["priors"]]
  fit    <- object[["fit"]]
  method <- match.arg(method)
  sampling_conditioned <- .is_data_joint_selection(data) &&
    .selection_retains_sampling(data)

  .check_marglik_available(object, ".marglik()")

  ### create model base
  fit_priors       <- .create_fit_priors(data = data, priors = priors)
  fit_data         <- .create_fit_data(data = data, priors = priors)
  fit_data         <- .marglik_add_selection_bridge_data(
    fit_data         = fit_data,
    priors           = priors,
    effect_direction = .data_effect_direction(data),
    model_data       = data
  )
  bridge_setup <- .marglik_fixed_zero_random_setup(
    object     = object,
    fit        = fit,
    fit_priors = fit_priors
  )
  fit        <- bridge_setup[["fit"]]
  fit_priors <- bridge_setup[["fit_priors"]]
  fit <- .marglik_fit_with_scale_source_values(
    object = object,
    fit    = fit
  )
  cluster_marginalization <- .marglik_cluster_effects_setup(
    data       = data,
    priors     = priors,
    fit_priors = fit_priors
  )
  fit_priors <- cluster_marginalization[["fit_priors"]]
  sampling_latent_setup <- .marglik_sampling_latent_setup(
    data       = data,
    priors     = priors,
    fit_priors = fit_priors
  )
  fit_priors <- sampling_latent_setup[["fit_priors"]]
  bridge_random_marginalization <- .marglik_bridge_random_marginalization(
    object            = object,
    fit               = fit,
    fixed_zero_random = bridge_setup[["fixed_zero_random"]],
    sampling_latent_marginalized = sampling_latent_setup[["marginalized"]]
  )
  if (sampling_latent_setup[["marginalized"]] &&
      is.null(bridge_random_marginalization[["dependency_blocks"]])) {
    bridge_random_marginalization[["dependency_blocks"]] <-
      .random_effect_dependency_blocks(
        sampling_covariance = .known_v_dependency_covariance(
          data,
          sampling_latent_marginalized = TRUE
        ),
        formula_design = NULL,
        blocks         = character()
      )
  }
  fit_data <- .marglik_add_random_covariance_bridge_data(
    fit_data          = fit_data,
    model_data        = data,
    marginalizing     = length(bridge_random_marginalization[["blocks"]]) > 0L ||
      sampling_latent_setup[["marginalized"]],
    sampling_latent_marginalized = sampling_latent_setup[["marginalized"]],
    dependency_blocks = bridge_random_marginalization[["dependency_blocks"]]
  )
  known_V <- if (.is_data_known_v(data)) .data_known_v_data(data) else NULL
  known_v_backend <- if (is.null(known_V)) {
    NULL
  } else {
    .known_v_effective_backend(known_V)
  }
  marginalized_variance_plan <- if (bridge_setup[["fixed_zero_random"]]) {
    NULL
  } else {
    .marglik_marginalized_variance_plan(data)
  }
  bridge_context_mode <- if (sampling_conditioned) {
    "nodes"
  } else if (length(bridge_random_marginalization[["blocks"]]) > 0L) {
    "marginal"
  } else if (!bridge_setup[["fixed_zero_random"]] &&
             .marglik_needs_bridge_context(data)) {
    "nodes"
  } else {
    FALSE
  }
  # Allocated random-effect SDs that no compiled plan reads from bridge nodes
  # are evaluated per bridge row by one prepared deterministic-node evaluator.
  sd_evaluator <- if (is.null(marginalized_variance_plan) &&
                      !bridge_setup[["fixed_zero_random"]]) {
    .marginalized_random_sd_evaluator(
      fit   = fit,
      terms = .data_marginalized_random_effects(data)
    )
  } else {
    NULL
  }
  covariance_plan_cache <- new.env(parent = emptyenv())
  joint_selection <- .is_data_joint_selection(data)
  sampling_conditioned_plan <- .marglik_conditioned_sampling_plan(data)
  # Bridge sampling evaluates the log posterior once per retained draw. What
  # the fitted data alone decide -- the migrated selection execution plan, the
  # data predicates it is read with, and the layout of the one-row sample
  # matrix -- is resolved here, once for this bridge, and travels with the
  # callback instead of being rebuilt for every state.
  selection_static <- if (joint_selection) {
    .selection_joint_static(data)
  } else {
    NULL
  }
  bridge_sample_cache <- new.env(parent = emptyenv())

  ### compute marginal likelihood
  marglik <- BayesTools::JAGS_bridgesampling(
    fit                = fit,
    log_posterior      = .log_posterior,
    data               = fit_data,
    prior_list         = fit_priors,
    formula_random_effects_marginalize_list = .optional_jags_value(
      bridge_random_marginalization[["request"]]
    ),
    bridge_context                      = bridge_context_mode,
    bridge_context_node_names           = if (sampling_conditioned) NULL else
      .marglik_variance_plan_node_names(marginalized_variance_plan),
    repetitions                         = repetitions,
    method                              = method,
    maxiter                             = maxiter,
    silent                              = silent,
    cores                               = cores,
    # The bridge proposal draws follow the fit's seed and leave the caller's
    # random-number stream unchanged (NULL draws from the caller's stream).
    seed                                = object[["fit_control"]][["seed"]],
    packages                            = .marglik_bridge_packages(fit, cores),
    # additional arguments passed to .log_posterior via ...
    is_scale                 = .is_data_scale(data),
    is_random                = .is_data_random(data),
    is_multilevel            = .is_data_multilevel(data),
    is_weights               = .is_data_weights(data),
    is_known_v               = .is_data_known_v(data),
    model_data               = data,
    known_V                  = known_V,
    known_v_backend          = known_v_backend,
    marginalized_variance_plan = marginalized_variance_plan,
    sd_evaluator             = sd_evaluator,
    is_PET                   = .is_priors_PET(priors),
    is_PEESE                 = .is_priors_PEESE(priors),
    is_weightfunction        = .is_priors_weightfunction(priors),
    joint_selection    = joint_selection,
    selection_static         = selection_static,
    bridge_sample_cache      = bridge_sample_cache,
    selection_fit            = if (sampling_conditioned) fit else NULL,
    selection_priors         = if (sampling_conditioned) priors else NULL,
    sampling_conditioned     = sampling_conditioned,
    sampling_conditioned_plan = sampling_conditioned_plan,
    fixed_tau                = .fixed_tau_prior_value(priors),
    fixed_rho                = bridge_setup[["fixed_rho"]],
    fixed_zero_random        = bridge_setup[["fixed_zero_random"]],
    cluster_effects_marginalized = cluster_marginalization[["marginalized"]],
    sampling_latent_marginalized = sampling_latent_setup[["marginalized"]],
    covariance_plan_cache    = covariance_plan_cache,
    effect_direction         = .data_effect_direction(data),
    outcome_type             = .data_outcome_type(data)
  )

  marglik[["diagnostics"]][["random_effect_marginalization"]] <-
    bridge_random_marginalization[["diagnostics"]]
  marglik[["diagnostics"]][["sampling_latent_marginalization"]] <-
    sampling_latent_setup[["diagnostics"]]
  marglik[["diagnostics"]][["cluster_effects_marginalization"]] <-
    cluster_marginalization[["diagnostics"]]

  return(marglik)
}


.marglik_marginalized_variance_plan <- function(data) {

  if (!.is_data_known_v(data) || !.is_data_random(data)) {
    return(NULL)
  }

  terms <- .data_marginalized_random_effects(data)
  K     <- nrow(data[["outcome"]])
  plans <- vector("list", length(terms))
  for (term_i in seq_along(terms)) {
    term      <- terms[[term_i]]
    parameter <- term[["sd_parameter_names"]]
    if (length(parameter) != 1L || is.na(parameter) || !nzchar(parameter)) {
      return(NULL)
    }
    multiplier <- .marginalized_random_effect_row_multiplier(term, K = K)
    plans[[term_i]] <- list(
      parameter  = parameter,
      multiplier = if (is.null(multiplier)) rep(1, K) else multiplier
    )
  }

  list(K = K, terms = plans)
}


.marglik_variance_plan_node_names <- function(plan) {

  if (is.null(plan) || length(plan[["terms"]]) == 0L) {
    return(NULL)
  }
  unique(vapply(plan[["terms"]], `[[`, character(1), "parameter"))
}


.marglik_cluster_effects_setup <- function(data, priors, fit_priors) {

  joint_selection <- .is_data_joint_selection(data)
  integrate_cluster <- joint_selection && !.selection_retains_other_random(data)
  eligible <- .is_data_multilevel(data) &&
    !(joint_selection && .selection_retains_sampling(data)) &&
    .data_outcome_type(data) == "norm" &&
    (if (joint_selection) integrate_cluster else !.is_priors_weightfunction(priors)) &&
    ("gamma" %in% names(fit_priors) || integrate_cluster)
  if (!eligible) {
    reason <- if (!.is_data_multilevel(data)) {
      "model has no cluster effect from the specialized multilevel interface"
    } else if (joint_selection && .selection_retains_sampling(data)) {
      "cluster effects remain in the retained-sampling selection context"
    } else if (.data_outcome_type(data) != "norm") {
      "cluster effects enter a non-Gaussian likelihood"
    } else if ((joint_selection && !integrate_cluster) ||
               .is_priors_weightfunction(priors)) {
      "selection normalization is non-Gaussian in the cluster effect"
    } else {
      "cluster effect is already structurally absent"
    }
    return(list(
      fit_priors  = fit_priors,
      marginalized = FALSE,
      diagnostics = list(
        requested = FALSE,
        exact     = TRUE,
        reason    = reason
      )
    ))
  }

  list(
    fit_priors  = fit_priors[setdiff(names(fit_priors), "gamma")],
    marginalized = TRUE,
    diagnostics = list(
      requested = TRUE,
      included  = "gamma",
      exact     = TRUE,
      target    = paste(
        "standard-normal cluster effects integrated as diagonal plus",
        "cluster-block rank-one covariance"
      )
    )
  )
}


.marglik_parallel_control <- function(object, parallel = NULL, cores = NULL) {

  fit_control <- object[["fit_control"]]
  if (is.null(parallel)) {
    parallel <- fit_control[["parallel"]]
    if (is.null(parallel)) {
      parallel <- FALSE
    }
  }
  BayesTools::check_bool(parallel, "parallel", allow_NA = FALSE)

  if (is.null(cores)) {
    cores <- fit_control[["cores"]]
    if (is.null(cores)) {
      cores <- RoBMA.get_option("max_cores")
    }
  }
  BayesTools::check_int(cores, "cores", lower = 1, allow_NA = FALSE)

  max_cores <- as.integer(RoBMA.get_option("max_cores"))
  cores <- if (isTRUE(parallel)) {
    min(as.integer(cores), max_cores)
  } else {
    1L
  }

  list(parallel = isTRUE(parallel), cores = cores)
}


.marglik_bridge_packages <- function(fit, cores) {

  if (cores <= 1L) {
    return(NULL)
  }

  packages <- c("BayesTools", "RoBMA", attr(fit, "required_packages"))
  unique(packages[!is.na(packages) & nzchar(packages)])
}


# Remove bridge coordinates that are provably irrelevant because their SD
# ancestor is point-fixed at zero. The fitted object is copied before its
# formula-design replay metadata are changed.
.marglik_fixed_zero_random_setup <- function(object, fit, fit_priors) {

  fixed_tau <- .fixed_tau_prior_value(object[["priors"]])
  fixed_rho <- .fixed_rho_prior_value(object[["priors"]])

  if (.is_data_joint_selection(object[["data"]]) &&
      .selection_retains_sampling(object[["data"]])) {
    # Matheron replay uses the fitted source map even when a source scale is
    # zero. Keep its original formula metadata and normalized auxiliaries.
    return(list(
      fit               = fit,
      fit_priors        = fit_priors,
      fixed_rho         = fixed_rho,
      fixed_zero_random = FALSE
    ))
  }

  if (.is_data_multilevel(object[["data"]]) &&
      !is.null(fixed_tau) && identical(fixed_tau, 0)) {
    fit_priors <- fit_priors[setdiff(names(fit_priors), c("gamma", "rho"))]
    if (is.null(fixed_rho)) {
      fixed_rho <- 0
    }
  }

  if (!.is_data_random(object[["data"]])) {
    return(list(
      fit               = fit,
      fit_priors        = fit_priors,
      fixed_rho         = fixed_rho,
      fixed_zero_random = FALSE
    ))
  }

  formula_design <- attr(fit, "formula_design", exact = TRUE)
  mu_design      <- formula_design[["mu"]]
  if (!.marglik_formula_random_effects_fixed_zero(
    design = mu_design,
    data   = object[["data"]]
  )) {
    return(list(
      fit               = fit,
      fit_priors        = fit_priors,
      fixed_rho         = fixed_rho,
      fixed_zero_random = FALSE
    ))
  }

  # This path is rare and exact: a fitted sampled random block whose complete
  # scale is point-fixed at zero. Rebuild only that fixed design so BayesTools
  # does not need irrelevant latent coordinates. Ordinary bridge setup consumes
  # the authoritative fitted design directly and never rebuilds formulas.
  fit_formula_args <- .create_jags_formula_args(
    data   = object[["data"]],
    priors = object[["priors"]]
  )
  # The fixed formula as written: the stored formula of the fitted design has
  # the intercept that BayesTools adds to a formula without one, which changes
  # R's coding of its first factor (formula_parsing = "R").
  fixed_formula <- if (.is_data_mods(object[["data"]])) {
    attr(object[["data"]][["mods"]], "formula")
  } else {
    ~ 1
  }
  fixed_formula <- .formula_with_parsing(fixed_formula, object[["data"]])
  environment(fixed_formula) <- environment(
    fit_formula_args[["formula_list"]][["mu"]]
  )

  fixed_formula_output <- .formula_reference_zero_compile(data = object[["data"]], BayesTools::JAGS_formula(
    formula       = fixed_formula,
    parameter     = "mu",
    data          = fit_formula_args[["formula_data_list"]][["mu"]],
    prior_list    = fit_formula_args[["formula_prior_list"]][["mu"]],
    formula_scale = fit_formula_args[["formula_scale_list"]][["mu"]]
  ))
  .marglik_check_fixed_design(
    rebuilt = fixed_formula_output[["formula_design"]],
    fitted  = mu_design
  )
  fixed_priors <- c(fixed_formula_output[["prior_list"]], fit_priors)
  model_data <- .create_fit_data(data = object[["data"]], priors = object[["priors"]])
  fixed_design <- BayesTools::JAGS_formula_point_finalize(
    fixed_formula_output[["formula_design"]], fixed_priors,
    fit_formula_args[["formula_data_list"]][["mu"]], model_data,
    parameter_names = BayesTools::parameter_coordinates(fit)[["coordinate_name"]]
  )
  fixed_scale <- BayesTools::JAGS_formula_scale_finalize(
    fixed_formula_output[["formula_scale"]], fixed_design,
    prior_list = fixed_priors, model_data = model_data, owner_scope = "fit"
  )
  fixed_design[["formula_scale"]] <- fixed_scale

  formula_design[["mu"]] <- fixed_design
  attr(fit, "formula_design") <- formula_design
  formula_scale <- attr(fit, "formula_scale", exact = TRUE)
  formula_scale[["mu"]] <- fixed_scale
  attr(fit, "formula_scale") <- formula_scale

  return(list(
    fit               = fit,
    fit_priors        = fit_priors,
    fixed_rho         = fixed_rho,
    fixed_zero_random = TRUE
  ))
}


# The fixed-effect design rebuilt without the random effects fixed at zero
# must have the fitted coordinates (column names, coding and values), so that
# the bridge evaluates the posterior draws of the fitted coefficients.
.marglik_check_fixed_design <- function(rebuilt, fitted) {

  same <- identical(rebuilt[["raw_column_names"]], fitted[["raw_column_names"]]) &&
    identical(rebuilt[["coding"]], fitted[["coding"]]) &&
    isTRUE(all.equal(
      unname(as.matrix(rebuilt[["model_matrix"]])),
      unname(as.matrix(fitted[["model_matrix"]])),
      tolerance = 0
    ))
  if (!same) {
    stop(
      "Internal error: the fixed-effect design rebuilt for the marginal ",
      "likelihood of the model whose random effects are fixed at zero has the ",
      "columns ", paste0("'", rebuilt[["raw_column_names"]], "'", collapse = ", "),
      ", but the fitted design has ",
      paste0("'", fitted[["raw_column_names"]], "'", collapse = ", "), ".",
      call. = FALSE
    )
  }

  invisible(TRUE)
}


.marglik_formula_random_effects_fixed_zero <- function(design, data) {

  if (is.null(design) || length(design[["random_effects"]]) == 0L) {
    return(FALSE)
  }

  prior_list <- design[["prior_list"]]
  K          <- nrow(data[["outcome"]])
  all(vapply(
    design[["random_effects"]],
    .marglik_random_effect_fixed_zero,
    logical(1),
    data       = data,
    prior_list = prior_list,
    K          = K
  ))
}


.marglik_random_effect_fixed_zero <- function(term, data, prior_list, K) {

  binding <- term[["sd_binding"]]
  if (is.null(binding)) {
    return(FALSE)
  }

  source <- binding[["source"]]
  if (!is.null(source)) {
    values <- .random_sd_source_fixed_values(
      source     = source,
      data       = data,
      prior_list = prior_list,
      K          = K
    )
    return(!is.null(values) && all(values == 0))
  }

  sources <- binding[["sources_by_column"]]
  if (length(sources) > 0L) {
    fixed_zero <- vapply(sources, function(column_source) {
      values <- .random_sd_source_fixed_values(
        source     = column_source,
        data       = data,
        prior_list = prior_list,
        K          = K
      )
      !is.null(values) && all(values == 0)
    }, logical(1))
    return(all(fixed_zero))
  }

  parameters <- term[["sd_parameter_names"]]
  parameters <- parameters[!is.na(parameters) & nzchar(parameters)]
  if (length(parameters) == 0L) {
    return(FALSE)
  }

  all(vapply(parameters, function(parameter) {
    values <- .prior_fixed_values(prior_list[[parameter]])
    !is.null(values) && all(values == 0)
  }, logical(1)))
}


.marglik_needs_bridge_context <- function(data) {

  .is_data_known_v(data) &&
    .is_data_random(data) &&
    .data_has_marginalized_random_effects(data)
}


.marglik_conditioned_sampling_plan <- function(data) {

  if (!.is_data_joint_selection(data) || !.selection_retains_sampling(data) ||
      .is_data_random(data) || .is_data_multilevel(data)) return(NULL)
  plan <- .data_selection_execution_plan(data)
  if (!length(plan[["row_blocks"]]) || any(lengths(plan[["row_blocks"]]) != 1L)) {
    return(NULL)
  }
  sampling <- .selection_sampling_structure(data)
  K <- nrow(data[["outcome"]])
  indices <- integer(K)
  loading <- numeric(K)
  for (block in sampling[["latent_blocks"]]) {
    if (length(block[["index"]]) != 1L || ncol(block[["B"]]) != 1L) return(NULL)
    indices[block[["index"]]] <- block[["z_start"]]
    loading[block[["index"]]] <- block[["B"]][1L, 1L]
  }
  if (any(indices == 0L)) return(NULL)
  list(
    yi                 = data[["outcome"]][["yi"]],
    sampling_sd        = sqrt(diag(plan[["sampling_covariance"]])),
    sampling_indices   = indices,
    sampling_loading   = loading,
    integrate_estimate = .selection_integrates_estimate(data)
  )
}


# Scalar Gaussian augmentation uses the same native step normalizer as the
# general covariance evaluator. Only invariant model preparation is removed.
.marglik_conditioned_sampling_independent <- function(
    parameters, data, plan, is_scale, is_PET, is_PEESE, effect_direction,
    fixed_tau) {

  if (is.null(plan) || is.null(parameters[["mu"]])) return(NULL)
  selection <- .marglik_selection_context(parameters, data)
  if (!selection[["kernel_mode"]] %in% c(SELKERNEL_NORMAL, SELKERNEL_STEP) ||
      selection[["vector_rule"]] != 0L || any(selection[["omega"]] <= 0)) return(NULL)
  K <- length(plan[["yi"]])
  mu <- .marglik_get_mu_samples(parameters, is_PET, is_PEESE,
    effect_direction, data[["sei"]], K, bias_exempt = data[["bias_exempt"]])
  tau <- .marglik_get_tau_samples(parameters, is_scale, FALSE, K,
    fixed_tau = fixed_tau)[["tau_within"]]
  total_sd <- .root_sum_squares(tau, matrix(plan[["sampling_sd"]], 1L, K))
  gaussian <- stats::dnorm(plan[["yi"]], as.numeric(mu), as.numeric(total_sd), log = TRUE)
  if (!plan[["integrate_estimate"]] || all(tau == 0) ||
      selection[["kernel_mode"]] == SELKERNEL_NORMAL ||
      all(selection[["omega"]] == selection[["omega"]][1L])) return(sum(gaussian))
  z <- parameters[["sampling_z"]]
  theta <- parameters[["theta"]]
  if (is.null(z) || is.null(theta)) return(NULL)
  direction <- if (identical(effect_direction, "negative")) -1 else 1
  auxiliary <- direction * plan[["sampling_loading"]] * z[plan[["sampling_indices"]]]
  integrated <- as.numeric(tau) * theta
  fraction <- (plan[["sampling_sd"]] / as.numeric(total_sd))^2
  correction <- fraction * (plan[["yi"]] - as.numeric(mu) - auxiliary - integrated)
  # Route delicate reconstructions to the joint kernel, which checks the
  # actual changing cuts. The wider routing margin also covers rounding in
  # the scalar and Cholesky forms of the same Gaussian update.
  magnitude <- abs(mu) + abs(auxiliary) + abs(correction)
  delicate <- tau > 0 & tau <= 1e-10 * magnitude
  delicate[selection[["bias_exempt"]]] <- FALSE
  if (any(delicate)) return(NULL)
  context_mean <- as.numeric(mu) + auxiliary + correction
  # Bridge selection metadata use signed observations and sign = 1.
  means <- matrix(direction * context_mean, 1L, K)
  log_mass <- .selection_step_log_norm_matrix(means, tau, data[["sei"]], selection)
  log_weight <- log(selection[["omega"]][1L, selection[["obs_bin"]]])
  log_weight[selection[["bias_exempt"]]] <- 0
  sum(gaussian + log_weight - as.numeric(log_mass))
}


.marglik_fit_with_scale_source_values <- function(object, fit) {

  data <- object[["data"]]
  if (!.is_data_random(data) || !.is_data_scale(data)) {
    return(fit)
  }

  formula_design <- attr(fit, "formula_design", exact = TRUE)
  mu_design      <- formula_design[["mu"]]
  if (is.null(mu_design) || length(mu_design[["random_effects"]]) == 0L) {
    return(fit)
  }

  # BayesTools has already evaluated the fixed scale formulas for this draw.
  # Reuse those outputs instead of rebuilding their designs inside each source:
  # each source reads the evaluated formula of its scale parameter.
  specs  <- .data_scale_component_specs(data)
  values <- lapply(specs, function(spec) {

    parameter <- spec[["parameter"]]
    function(data, parameters, n_rows) {

      exp(parameters[[parameter]])
    }
  })
  inputs <- lapply(specs, `[[`, "parameter")
  names(values) <- names(inputs) <- vapply(specs, `[[`, character(1), "source")
  mu_design[["random_effects"]] <- lapply(
    mu_design[["random_effects"]],
    .predict_known_v_random_term_with_tau_source_values,
    values = values,
    inputs = inputs
  )
  formula_design[["mu"]] <- mu_design
  attr(fit, "formula_design") <- formula_design

  fit
}


.marglik_sampling_latent_setup <- function(data, priors, fit_priors) {

  joint_selection <- .is_data_joint_selection(data)
  if (joint_selection) {
    # Integrated sampling uses V directly and need not have a latent
    # decomposition. Conditioned sampling keeps the independent augmentation
    # priors; the transformed sampling realization depends on every candidate.
    integrate_sampling <- .is_data_known_v(data) && !.selection_retains_sampling(data)
    return(list(
      fit_priors = fit_priors,
      marginalized = integrate_sampling,
      diagnostics = list(
        requested = integrate_sampling,
        included = if (integrate_sampling) "known V" else character(),
        exact = TRUE,
        target = if (.selection_retains_sampling(data)) {
          "full sampling error retained through Gaussian augmentation"
        } else "full sampling error integrated before selection normalization"
      )
    ))
  }
  eligible <- .is_data_known_v_backend(data, "latent") &&
    .data_outcome_type(data) == "norm" &&
    !.is_priors_weightfunction(priors) && .data_known_v_rank(data) > 0L
  if (!eligible) {
    return(list(
      fit_priors = fit_priors,
      marginalized = FALSE,
      diagnostics = list(
        requested = FALSE,
        included = character(),
        exact = TRUE,
        reason = "not an eligible Gaussian latent known-V likelihood"
      )
    ))
  }

  sampling_prior <- fit_priors[["sampling_z"]]
  valid_standard_normal <- inherits(sampling_prior, "prior.simple") &&
    identical(sampling_prior[["distribution"]], "normal") &&
    identical(as.numeric(sampling_prior[["parameters"]][["mean"]]), 0) &&
    identical(as.numeric(sampling_prior[["parameters"]][["sd"]]), 1) &&
    identical(as.numeric(sampling_prior[["truncation"]][["lower"]]), -Inf) &&
    identical(as.numeric(sampling_prior[["truncation"]][["upper"]]), Inf) &&
    identical(as.numeric(sampling_prior[["prior_weights"]]), 1)
  if (!isTRUE(valid_standard_normal)) {
    stop(
      "Known-V sampling latent marginalization requires its fitted normalized standard-normal prior.",
      call. = FALSE
    )
  }

  fit_priors[["sampling_z"]] <- NULL
  list(
    fit_priors = fit_priors,
    marginalized = TRUE,
    diagnostics = list(
      requested = TRUE,
      included = paste0("sampling_z[", seq_len(.data_known_v_rank(data)), "]"),
      exact = TRUE,
      target = "Gaussian sampling factors integrated into V"
    )
  )
}


.marglik_bridge_random_marginalization <- function(object, fit,
                                                     fixed_zero_random,
                                                     sampling_latent_marginalized = FALSE) {

  data   <- object[["data"]]
  priors <- object[["priors"]]
  empty <- function(reason) {
    list(
      blocks = list(),
      diagnostics = list(
        requested = FALSE,
        included = character(),
        skipped = data.frame(
          block_name = character(),
          reason = character(),
          stringsAsFactors = FALSE
        ),
        reason = reason
      )
    )
  }

  if (!.is_data_random(data) || !.is_data_known_v(data) ||
      .data_outcome_type(data) != "norm") {
    return(empty("not an eligible Gaussian known-V random-formula model"))
  }
  joint_selection <- .is_data_joint_selection(data)
  if (joint_selection && .selection_retains_sampling(data)) {
    return(empty("Gaussian augmentation coordinates remain in the fitted joint target"))
  }
  if (.is_priors_weightfunction(priors) && !joint_selection) {
    return(empty("selection likelihood is not Gaussian in the shared random effects"))
  }
  if (isTRUE(fixed_zero_random)) {
    return(empty("all random-effect contributions are point-fixed at zero"))
  }

  formula_design <- attr(fit, "formula_design", exact = TRUE)
  mu_design      <- formula_design[["mu"]]
  if (is.null(mu_design)) {
    return(empty("fitted mu formula design is unavailable"))
  }
  all_terms      <- mu_design[["random_effects"]]
  if (length(all_terms) == 0L) {
    return(empty("no fitted sampled Gaussian random-effect blocks"))
  }

  block_names <- vapply(all_terms, .random_effect_term_block_name, character(1))
  compile_modes <- vapply(
    all_terms,
    .random_effect_term_compile_mode,
    character(1)
  )
  eligible <- if (joint_selection) {
    block_names %in% .data_selection_execution_plan(data)[["random_covariance"]][["term_names"]]
  } else {
    compile_modes == "sampled"
  }
  sampled_blocks <- block_names[eligible]
  skipped <- data.frame(
    block_name = block_names[!eligible],
    reason = rep(
      if (joint_selection) {
        "retained during the fitted selection normalization"
      } else {
        "already marginalized by the fitted likelihood"
      },
      sum(!eligible)
    ),
    stringsAsFactors = FALSE
  )
  if (length(sampled_blocks) == 0L) {
    out <- empty("no sampled random-effect block has an exact covariance contract")
    out[["diagnostics"]][["skipped"]] <- skipped
    return(out)
  }
  dependency_blocks <- if (joint_selection) {
    .data_selection_execution_plan(data)[["row_blocks"]]
  } else {
    .random_effect_dependency_blocks(
      sampling_covariance = .known_v_dependency_covariance(
        data,
        sampling_latent_marginalized = sampling_latent_marginalized
      ),
      formula_design = mu_design,
      blocks         = sampled_blocks
    )
  }

  list(
    blocks = list(mu = sampled_blocks),
    request = list(
      mu = list(
        blocks = sampled_blocks,
        row_blocks = dependency_blocks,
        factor_state = TRUE
      )
    ),
    dependency_blocks = dependency_blocks,
    diagnostics = list(
      requested = TRUE,
      included = sampled_blocks,
      skipped = skipped,
      exact = TRUE,
      target = "Gaussian random effects integrated as ZGZ'"
    )
  )
}


.marglik_add_random_covariance_bridge_data <- function(
    fit_data, model_data, marginalizing,
    sampling_latent_marginalized = FALSE, dependency_blocks = NULL) {

  if (!isTRUE(marginalizing)) {
    return(fit_data)
  }
  if (!.is_data_known_v(model_data)) {
    stop("Random-covariance bridge data require known-V model metadata.",
         call. = FALSE)
  }

  covariance <- .known_v_dependency_covariance(
    model_data,
    sampling_latent_marginalized = sampling_latent_marginalized
  )
  fit_data[["marglik_sampling_covariance"]] <- covariance
  sampling_factors <- if (!.selection_retains_sampling(model_data) &&
      (sampling_latent_marginalized ||
       !identical(.data_known_v_effective_backend(model_data), "latent"))) {
    .known_v_sampling_factor_plan(.data_known_v_data(model_data))
  } else NULL
  if (!is.null(sampling_factors)) {
    fit_data[["marglik_sampling_covariance"]] <- sampling_factors[["sampling_covariance"]]
    fit_data[["marglik_sampling_factors"]] <- sampling_factors
  }
  fit_data[["marglik_dependency_blocks"]] <- dependency_blocks

  fit_data
}


.check_marglik_available <- function(object, caller) {

  if (inherits(object, "RoBMA")) {
    .stop_product_space_marglik()
  }
  if (.is_random(object) &&
      !(inherits(object, "brma.mv") && .is_data_known_v(object[["data"]]))) {
    .check_random_formula_postfit_deferred(object, caller)
  }

  # Public constructors reject p-hacking/composed selection kernels earlier.
  if (.marglik_has_composed_bias(object[["priors"]][["outcome"]][["bias"]])) {
    stop(
      "Marginal likelihood is not available for combined ",
      "prior_bias(selection, phacking) models yet.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}


.stop_product_space_marglik <- function() {

  stop(
    "Marginal likelihood is not available for product-space ",
    "model-averaging objects (BMA.norm, BMA.glmm, BMA.mv, RoBMA, RoBMA.mv).",
    call. = FALSE
  )
}


.marglik_has_composed_bias <- function(prior) {

  if (is.null(prior)) {
    return(FALSE)
  }
  if (BayesTools::is.prior.mixture(prior)) {
    return(any(vapply(as.list(prior), .marglik_has_composed_bias, logical(1))))
  }
  if (!.is_prior_bias_kernel(prior)) {
    return(FALSE)
  }

  return(.prior_has_phacking(prior))
}


.marglik_add_selection_bridge_data <- function(
    fit_data, priors, effect_direction, model_data) {

  if (!.is_priors_weightfunction(priors)) {
    return(fit_data)
  }

  joint_selection <- .is_data_joint_selection(model_data)
  if (is.null(fit_data[["yi"]])) {
    if (!joint_selection) {
      return(fit_data)
    }
    fit_data[["yi"]]  <- model_data[["outcome"]][["yi"]]
    fit_data[["sei"]] <- model_data[["outcome"]][["sei"]]
    if (identical(effect_direction, "negative")) {
      fit_data[["yi"]] <- -fit_data[["yi"]]
    }
  }

  selection_spec <- .selection_spec(
    priors           = priors,
    yi               = fit_data[["yi"]],
    sei              = fit_data[["sei"]],
    effect_direction = effect_direction,
    signed_data      = TRUE
  )

  if (is.null(selection_spec)) {
    return(fit_data)
  }

  # Gaussian endpoint fitting does not need selection inputs, but bridge
  # preparation still owns the complete weight/prior metadata.
  selection_data <- selection_spec[["jags_data"]]
  fit_data[names(selection_data)] <- selection_data
  fixed_omega <- selection_spec[["fixed_omega"]]
  if (is.matrix(fixed_omega) && nrow(fixed_omega) == 1L && all(is.finite(fixed_omega))) {
    fit_data[["sel_omega"]] <- as.numeric(fixed_omega[1L, ])
  }
  fit_data[["sel_kernel_mode"]]           <- selection_spec[["kernel_mode"]]
  fit_data[["sel_branch_kernel_mode"]]    <- selection_spec[["branch_kernel_mode"]]
  fit_data[["sel_branch_vector_rule"]]    <- selection_spec[["branch_vector_rule"]]
  fit_data[["sel_segment_bounds"]]        <- .selection_jags_bounds(selection_spec[["segments"]][["bounds"]])
  fit_data[["sel_segment_step_bin"]]      <- selection_spec[["segments"]][["step_bin"]]
  fit_data[["sel_segment_phack_region"]]  <- selection_spec[["segments"]][["phack_region"]]
  fit_data[["sel_phack_q"]]               <- selection_spec[["phack_q"]]
  fit_data[["sel_phack_z_source"]]        <- selection_spec[["phack_z_source"]]
  fit_data[["sel_phack_z_dest"]]          <- selection_spec[["phack_z_dest"]]
  fit_data[["sel_obs_bin"]]               <- selection_spec[["obs_bin"]]
  fit_data[["bias_exempt"]]               <- model_data[["outcome"]][["bias_exempt"]]
  fit_data[["sel_telescope_probabilities"]] <-
    isTRUE(selection_spec[["telescope_probabilities"]])

  if (joint_selection) {
    execution_plan <- .data_selection_execution_plan(model_data)
    row_blocks      <- execution_plan[["row_blocks"]]
    K <- fit_data[["K"]]
    if (!is.list(row_blocks) ||
        !identical(sort(as.integer(unlist(row_blocks))), seq_len(K)) ||
        length(.selection_joint_sampling_diagonal(
          execution_plan[["sampling"]]
        )) != K) {
      stop("Selected bridge metadata are invalid.", call. = FALSE)
    }
  }

  fit_data[["selection_bridge_context"]] <- .marglik_selection_context(
    parameters = list(),
    data       = fit_data
  )
  jags_selection_names <- grep("^sel_", names(fit_data), value = TRUE)
  fit_data[jags_selection_names] <- NULL
  priority_names <- c(
    "selection_bridge_context",
    "K", "yi", "sei", "cluster", "weight"
  )
  priority_names <- priority_names[priority_names %in% names(fit_data)]
  fit_data <- fit_data[c(
    priority_names,
    names(fit_data)[!names(fit_data) %in% priority_names]
  )]

  return(fit_data)
}


# ---------------------------------------------------------------------------- #
# .log_posterior
# ---------------------------------------------------------------------------- #
#
# Evaluate the full fitted data likelihood at one proposed bridge state.
# BayesTools::JAGS_bridgesampling reconstructs deterministic formula nodes and
# evaluates the normalized priors of the retained bridge coordinates, including
# retained standardized latent effects and GLMM nuisance parameters. This
# callback supplies the remaining data likelihood, integrating only the Gaussian
# sources declared by the bridge setup. It does not use pointwise deletion scores.
#
# One-state parameter values are converted to 1-row matrices where the shared
# evaluate.R and pdf.R helpers require them. A bridge state need not be a stored
# posterior draw.
#
# @param parameters       named list of parameter values (preprocessed by BayesTools)
#                         - mu: scalar (no mods) or vector of length K (with mods)
#                         - tau: scalar (no scale regression)
#                         - log_tau: vector of length K (scale regression)
#                         - rho: scalar (if multilevel)
#                         - gamma: vector of length n_clusters (if multilevel)
#                         - PET: scalar (if PET model)
#                         - PEESE: scalar (if PEESE model)
#                         - omega: vector of weights (if weightfunction)
#                         - pi: vector of baserates (if binomial)
#                         - phi: vector of log-rates (if Poisson)
#                         - theta: standard-normal estimate effects (GLMM or conditional selection)
# @param data             list containing fit_data (from .create_fit_data)
# @param is_scale         logical; whether model has scale regression
# @param is_multilevel    logical; whether model is multilevel
# @param is_weights       logical; whether model uses likelihood weights
# @param is_PET           logical; whether model includes PET
# @param is_PEESE         logical; whether model includes PEESE
# @param is_weightfunction logical; whether model includes selection weights
# @param effect_direction character; "positive" or "negative"
# @param outcome_type     character; "norm", "bin", or "pois"
#
# @return scalar; sum of log-likelihoods across all observations
#
# ---------------------------------------------------------------------------- #
.log_posterior <- function(
    parameters, data,
    is_scale, is_multilevel, is_weights,
    is_known_v, is_PET, is_PEESE, is_weightfunction, effect_direction,
    outcome_type, is_random = FALSE, model_data = NULL,
    known_V = NULL, known_v_backend = NULL,
    marginalized_variance_plan = NULL,
    bridge_context = NULL, fixed_tau = NULL, fixed_rho = NULL,
    fixed_zero_random = FALSE, cluster_effects_marginalized = FALSE,
    sampling_latent_marginalized = FALSE,
    covariance_plan_cache = NULL, joint_selection = NULL,
    selection_static = NULL, bridge_sample_cache = NULL,
    selection_fit = NULL, selection_priors = NULL,
    sampling_conditioned = NULL,
    sampling_conditioned_plan = NULL, sd_evaluator = NULL) {

  ### extract number of observations
  K <- data[["K"]]
  if (is.null(joint_selection)) {
    joint_selection <- .is_data_joint_selection(model_data)
  }
  if (is.null(sampling_conditioned)) {
    sampling_conditioned <- joint_selection &&
      .selection_retains_sampling(model_data)
  }

  if (isTRUE(sampling_conditioned)) {
    fast <- .marglik_conditioned_sampling_independent(
      parameters, data, sampling_conditioned_plan, is_scale, is_PET, is_PEESE,
      effect_direction, fixed_tau
    )
    if (!is.null(fast)) return(fast)
    nodes <- bridge_context[["nodes"]]
    if (is.null(nodes) || is.null(selection_fit) || is.null(selection_priors)) {
      stop("Conditioned-sampling bridge likelihood requires complete candidate nodes and fitted model metadata.",
           call. = FALSE)
    }
    samples <- matrix(as.numeric(nodes), nrow = 1L,
                      dimnames = list(NULL, names(nodes)))
    setup <- .log_lik_posterior_setup(
      fit               = selection_fit,
      posterior_samples = samples,
      data              = model_data,
      priors            = selection_priors,
      unit              = "estimate",
      data_hash         = NULL
    )
    return(.selection_joint_loglik_from_setup(setup))
  }

  if (is_known_v) {
    if (is.null(known_V)) {
      if (is.null(model_data) || !.is_data_known_v(model_data)) {
        stop("Known-V bridge likelihood requires current model metadata.",
             call. = FALSE)
      }
      known_V <- .data_known_v_data(model_data)
    }
    if (is.null(known_v_backend)) {
      known_v_backend <- .known_v_effective_backend(known_V)
    }
  }
  if (is_known_v && is_weights) {
    stop(
      "Known-V bridge likelihoods do not support likelihood weights.",
      call. = FALSE
    )
  }

  ### compute mu samples as 1 x K matrix
  # BayesTools evaluates the formula and returns:
  # - scalar mu (no mods) -> replicate to K columns

  # - vector mu of length K (with mods) -> use directly
  mu_samples <- .marglik_get_mu_samples(
    parameters       = parameters,
    is_PET           = is_PET,
    is_PEESE         = is_PEESE,
    effect_direction = effect_direction,
    sei              = if (outcome_type == "norm") data[["sei"]] else NULL,
    K                = K,
    bias_exempt      = data[["bias_exempt"]]
  )

  ### compute tau samples as 1 x K matrix
  # BayesTools returns:
  # - scalar tau (no scale regression) -> replicate to K columns
  # - vector log_tau of length K (scale regression) -> exponentiate, use directly
  tau_result <- if (is_random) {
    .marglik_get_zero_tau_samples(K)
  } else {
    .marglik_get_tau_samples(
      parameters      = parameters,
      is_scale        = is_scale,
      is_multilevel   = is_multilevel,
      K               = K,
      fixed_tau       = fixed_tau,
      fixed_rho       = fixed_rho
    )
  }
  tau_within_samples  <- tau_result[["tau_within"]]
  tau_between_samples <- tau_result[["tau_between"]]

  retains_estimate <- if (is.null(selection_static)) {
    joint_selection && .selection_retains_estimate(model_data)
  } else {
    selection_static[["retains_estimate"]]
  }
  if (retains_estimate && !is_random) {
    mu_samples <- mu_samples + .marglik_get_theta_samples(
      parameters = parameters,
      tau_within = tau_within_samples,
      K          = K
    )
  }

  ### add cluster-level (gamma) contribution for multilevel models
  if (is_multilevel && !isTRUE(cluster_effects_marginalized)) {
    cluster_contribution <- .marglik_get_cluster_effects(
      parameters  = parameters,
      tau_between = tau_between_samples,
      cluster     = data[["cluster"]]
    )
    mu_samples <- mu_samples + cluster_contribution
  }

  if (is_known_v && !joint_selection && !isTRUE(sampling_latent_marginalized)) {
    sampling_dependency <- .marglik_get_sampling_dependency(
      parameters       = parameters,
      model_data       = model_data,
      known_V          = known_V,
      effect_direction = effect_direction,
      K                = K
    )
    mu_samples <- mu_samples + sampling_dependency
  }

  ### dispatch to appropriate log-likelihood computation based on outcome type
  if (outcome_type == "norm") {

    # for selection models, PET, and PEESE, the outcome is in "positive" space
    # (yi flipped for negative effect direction in .create_fit_data)
    # so we need to flip mu_samples to match
    if (effect_direction == "negative") {
      mu_samples <- -mu_samples
    }

    if (joint_selection) {

      log_lik <- .marglik_joint_selection_log_lik(
        parameters               = parameters,
        data                     = data,
        model_data               = model_data,
        bridge_context           = bridge_context,
        covariance_plan_cache    = covariance_plan_cache,
        selection_static         = selection_static,
        mu_samples               = mu_samples,
        tau_within_samples       = tau_within_samples,
        tau_between_samples      = tau_between_samples,
        is_random                = is_random,
        is_multilevel            = is_multilevel,
        fixed_zero_random        = fixed_zero_random,
        K                        = K
      )

    } else if (is_known_v) {

      log_lik <- .marglik_known_v_norm_log_lik(
        parameters               = parameters,
        data                     = data,
        model_data               = model_data,
        known_V                  = known_V,
        known_v_backend          = known_v_backend,
        bridge_context           = bridge_context,
        fixed_zero_random        = fixed_zero_random,
        marginalized_variance_plan = marginalized_variance_plan,
        sampling_latent_marginalized = sampling_latent_marginalized,
        covariance_plan_cache    = covariance_plan_cache,
        bridge_sample_cache      = bridge_sample_cache,
        sd_evaluator             = sd_evaluator,
        mu_samples               = mu_samples,
        tau_within_samples       = tau_within_samples,
        is_random                = is_random,
        is_weightfunction        = is_weightfunction,
        effect_direction         = effect_direction,
        K                        = K
      )

    } else if (is_weightfunction) {

      selection_context <- .marglik_selection_context(parameters, data)
      log_lik <- .outcome_pdf.selnorm(
        yi                = data[["yi"]],
        mu_samples        = mu_samples,
        tau_within        = tau_within_samples,
        sei               = data[["sei"]],
        selection_sei     = data[["sei"]],
        selection_context = selection_context
      )

    } else if (isTRUE(cluster_effects_marginalized)) {

      log_lik <- .marglik_cluster_norm_log_lik(
        yi          = data[["yi"]],
        mu          = as.numeric(mu_samples),
        tau_within  = as.numeric(tau_within_samples),
        tau_between = as.numeric(tau_between_samples),
        sei         = data[["sei"]],
        cluster     = data[["cluster"]],
        weights     = if (is_weights) data[["weight"]] else NULL
      )

    } else {

      # standard normal likelihood
      log_lik <- .outcome_pdf.norm(
        yi         = data[["yi"]],
        mu_samples = mu_samples,
        tau_within = tau_within_samples,
        sei        = data[["sei"]]
      )

    }

  } else if (outcome_type == "bin") {

    # add GLMM random effects (theta * tau_within) for binomial models
    theta_contribution <- .marglik_get_theta_samples(
      parameters = parameters,
      tau_within = tau_within_samples,
      K          = K
    )
    mu_samples <- mu_samples + theta_contribution

    # get baserate samples
    logit_baserate <- .marglik_get_baserate_samples(
      parameters = parameters,
      K          = K
    )

    log_lik <- .outcome_pdf.binom_conditional(
      ai             = data[["ai"]],
      ci             = data[["ci"]],
      n1i            = data[["n1i"]],
      n2i            = data[["n2i"]],
      mu_samples     = mu_samples,
      logit_baserate = logit_baserate
    )

  } else if (outcome_type == "pois") {

    # add GLMM random effects (theta * tau_within) for Poisson models
    theta_contribution <- .marglik_get_theta_samples(
      parameters = parameters,
      tau_within = tau_within_samples,
      K          = K
    )
    mu_samples <- mu_samples + theta_contribution

    # get log-rate samples
    log_phi <- .marglik_get_lograte_samples(
      parameters = parameters,
      K          = K
    )

    log_lik <- .outcome_pdf.pois_conditional(
      x1i        = data[["x1i"]],
      x2i        = data[["x2i"]],
      t1i        = data[["t1i"]],
      t2i        = data[["t2i"]],
      mu_samples = mu_samples,
      log_phi    = log_phi
    )

  }

  if (is_weights && !isTRUE(cluster_effects_marginalized)) {
    log_lik <- .apply_log_lik_weights(log_lik, data[["weight"]])
  }

  ### return sum of log-likelihoods (scalar)
  return(sum(log_lik))
}


# ---------------------------------------------------------------------------- #
# Helper functions for .log_posterior
# ---------------------------------------------------------------------------- #
#
# These functions convert single-sample parameters from BayesTools to 1-row
# matrices compatible with the evaluate and pdf helper functions.
# ---------------------------------------------------------------------------- #


#' @keywords internal
.marglik_get_mu_samples <- function(parameters, is_PET, is_PEESE,
                                    effect_direction, sei, K, bias_exempt = NULL) {

  # BayesTools returns:
  # - scalar mu (no mods)
  #   => replicate to 1 x K matrix
  # - vector mu of length K (with mods, formula already evaluated)
  #   => vector of length K -> 1 x K matrix
  mu_samples <- matrix(parameters[["mu"]], nrow = 1, ncol = K)

  bias_parameters <- c(if (is_PET) "PET", if (is_PEESE) "PEESE")
  for (parameter in bias_parameters) {
    mu_samples <- mu_samples + parameters[[parameter]] *
      .bias_regression_predictor(
        sei              = sei,
        parameter        = parameter,
        effect_direction = effect_direction,
        bias_exempt      = bias_exempt
      )
  }

  return(mu_samples)
}


#' @keywords internal
.marglik_get_tau_samples <- function(parameters, is_scale, is_multilevel, K,
                                     fixed_tau = NULL, fixed_rho = NULL) {

  # BayesTools returns:
  # - scalar tau (no scale regression)
  # - vector log_tau of length K (scale regression, need to exponentiate)
  if (is_scale) {
    # log_tau vector -> exponentiate and convert to 1 x K matrix
    tau_samples <- matrix(exp(parameters[["log_tau"]]), nrow = 1, ncol = K)
  } else {
    if (!is.null(fixed_tau) && is.null(parameters[["tau"]])) {
      tau_samples <- matrix(fixed_tau, nrow = 1, ncol = K)
    } else {
      # scalar tau -> replicate to 1 x K matrix
      tau_samples <- matrix(parameters[["tau"]], nrow = 1, ncol = K)
    }
  }

  rho <- if (is_multilevel && !is.null(fixed_rho)) {
    fixed_rho
  } else if (is_multilevel) {
    parameters[["rho"]]
  } else {
    NULL
  }

  return(.heterogeneity_components(
    tau_total     = tau_samples,
    rho           = rho,
    is_multilevel = is_multilevel,
    context       = "Marginal-likelihood heterogeneity"
  ))
}


.marglik_get_zero_tau_samples <- function(K) {

  tau_samples <- matrix(0, nrow = 1L, ncol = K)

  return(list(
    tau_total   = tau_samples,
    tau_within  = tau_samples,
    tau_between = tau_samples
  ))
}


#' @keywords internal
.marglik_get_cluster_effects <- function(parameters, tau_between, cluster) {

  K <- ncol(tau_between)

  if (is.null(parameters[["gamma"]]) && all(tau_between == 0)) {
    return(matrix(0, nrow = 1L, ncol = K))
  }

  # extract gamma samples (vector of length n_clusters)
  # BayesTools returns gamma as a vector
  gamma <- parameters[["gamma"]]

  # gamma[cluster] maps each observation to its cluster-level effect
  # multiply by tau_between to get the contribution
  cluster_contribution <- matrix(gamma[cluster] * tau_between, nrow = 1, ncol = K)

  return(cluster_contribution)
}


# Restore exact IEEE infinities from selection bounds serialized for JAGS.
.marglik_restore_jags_selection_bounds <- function(x) {

  if (is.null(x)) {
    return(NULL)
  }

  # by magnitude: R parses 1e300 inexactly on Apple silicon, and fits move between machines
  negative_sentinel <- !is.na(x) & x <= -1e299
  positive_sentinel <- !is.na(x) & x >=  1e299
  x[negative_sentinel] <- -Inf
  x[positive_sentinel] <-  Inf

  return(x)
}


.marglik_selection_context <- function(parameters, data) {

  template <- data[["selection_bridge_context"]]
  branch <- parameters[["bias_indicator"]]
  # An absent indicator is this function's own single-branch constant; only a
  # supplied one has to be checked for exactness.
  branch <- if (is.null(branch)) {
    1L
  } else {
    .as_exact_model_indicator(branch, "bias_indicator")
  }
  if (!is.null(template)) {
    omega <- if (!is.null(parameters[["omega"]])) {
      matrix(parameters[["omega"]], nrow = 1)
    } else {
      template[["omega"]]
    }
    alpha <- if (!is.null(parameters[["alpha"]])) {
      parameters[["alpha"]]
    } else {
      template[["alpha"]]
    }
    phack_kind <- if (!is.null(parameters[["phack_kind"]])) {
      as.integer(parameters[["phack_kind"]])
    } else {
      template[["phack_kind"]]
    }

    if (length(branch) != 1L || branch < 1L ||
        branch > length(template[["branch_kernel_mode"]])) {
      stop("Selection bridge branch metadata are invalid.", call. = FALSE)
    }
    # Only these fields depend on the evaluated state. Assigning them in one
    # replacement leaves the template's own fields, and its native cache,
    # untouched instead of copying the context once per assignment.
    kernel_mode <- template[["branch_kernel_mode"]][branch]
    phack_q     <- if (phack_kind > 0L) phack_kind else 1L
    selection_context <- template
    selection_context[c("kernel_mode", "vector_rule", "use_normal", "omega",
                        "alpha", "phack_kind", "phack_q")] <- list(
      kernel_mode,
      template[["branch_vector_rule"]][branch],
      kernel_mode == SELKERNEL_NORMAL,
      omega,
      alpha,
      phack_kind,
      phack_q
    )
    if (!identical(phack_q, template[["phack_q"]])) {
      selection_context <- .selection_reset_native_cache(selection_context)
    }
    return(selection_context)
  }

  z_lower        <- .marglik_restore_jags_selection_bounds(data[["sel_z_lower"]])
  z_upper        <- .marglik_restore_jags_selection_bounds(data[["sel_z_upper"]])
  segment_bounds <- .marglik_restore_jags_selection_bounds(
    data[["sel_segment_bounds"]]
  )
  n_bins         <- length(z_lower)
  phack_z_source <- if (!is.null(data[["phack_z_source"]])) {
    data[["phack_z_source"]]
  } else if (!is.null(data[["sel_phack_z_source"]])) {
    data[["sel_phack_z_source"]]
  } else {
    c(0, 0)
  }
  phack_z_dest <- if (!is.null(data[["phack_z_dest"]])) {
    data[["phack_z_dest"]]
  } else if (!is.null(data[["sel_phack_z_dest"]])) {
    data[["sel_phack_z_dest"]]
  } else {
    c(0, 0)
  }
  omega <- if (!is.null(parameters[["omega"]])) {
    matrix(parameters[["omega"]], nrow = 1)
  } else if (!is.null(data[["sel_omega"]])) {
    matrix(data[["sel_omega"]], nrow = 1)
  } else {
    matrix(1, nrow = 1, ncol = n_bins)
  }

  alpha <- if (!is.null(parameters[["alpha"]])) parameters[["alpha"]] else {
    if (!is.null(data[["sel_phack_alpha"]])) data[["sel_phack_alpha"]] else 0
  }
  phack_kind <- if (!is.null(parameters[["phack_kind"]])) {
    as.integer(parameters[["phack_kind"]])
  } else {
    if (!is.null(data[["sel_phack_kind"]])) {
      as.integer(data[["sel_phack_kind"]])
    } else if (!is.null(data[["sel_phack_q"]]) &&
               data[["sel_kernel_mode"]] %in% c(SELKERNEL_PHACK_POWER, SELKERNEL_STEP_PHACK_POWER)) {
      as.integer(data[["sel_phack_q"]])
    } else {
      0L
    }
  }

  selection_context <- list(
    kernel_mode    = data[["sel_kernel_mode"]],
    vector_rule    = data[["sel_branch_vector_rule"]][branch],
    branch_kernel_mode = data[["sel_branch_kernel_mode"]],
    branch_vector_rule = data[["sel_branch_vector_rule"]],
    z_lower        = z_lower,
    z_upper        = z_upper,
    obs_bin        = data[["sel_obs_bin"]],
    sign           = data[["sel_sign"]],
    n_bins         = n_bins,
    p_cuts         = c(0, stats::pnorm(z_lower, lower.tail = FALSE)),
    has_step       = data[["sel_kernel_mode"]] %in% c(SELKERNEL_STEP, SELKERNEL_STEP_PHACK_POWER),
    has_phack      = data[["sel_kernel_mode"]] %in% c(SELKERNEL_PHACK_POWER, SELKERNEL_STEP_PHACK_POWER),
    phack_q        = if (phack_kind > 0L) phack_kind else 1L,
    phack_z_source = phack_z_source,
    phack_z_dest   = phack_z_dest,
    segments       = list(
      bounds       = segment_bounds,
      step_bin     = data[["sel_segment_step_bin"]],
      phack_region = data[["sel_segment_phack_region"]]
    ),
    telescope_probabilities =
      isTRUE(data[["sel_telescope_probabilities"]]),
    omega          = omega,
    alpha          = alpha,
    phack_kind     = phack_kind
  )

  selection_context[["bias_exempt"]] <- data[["bias_exempt"]]
  return(.selection_reset_native_cache(selection_context))
}




.marglik_joint_selection_log_lik <- function(
    parameters, data, model_data, bridge_context, covariance_plan_cache,
    mu_samples, tau_within_samples, tau_between_samples, is_random,
    is_multilevel, fixed_zero_random, K, selection_static = NULL) {

  if (is.null(selection_static)) {
    selection_static <- .selection_joint_static(model_data)
  }
  execution_plan <- selection_static[["execution_plan"]]
  row_blocks     <- execution_plan[["row_blocks"]]

  factor_setup <- list(
    data          = model_data,
    S             = 1L,
    K             = K,
    tau_within    = tau_within_samples,
    tau_between   = tau_between_samples,
    is_multilevel = is_multilevel
  )
  random_factor     <- NULL
  random_covariance <- NULL
  has_integrated_random <- length(
    execution_plan[["random_covariance"]][["term_names"]]
  ) > 0L
  if (is_random && !isTRUE(fixed_zero_random) && has_integrated_random) {
    marginal_random <- .marglik_bridge_random_covariance(
      bridge_context  = bridge_context,
      K               = K,
      validation_cache = covariance_plan_cache
    )
    if (is.null(marginal_random)) {
      stop(
        "Selected bridge random-effect covariance is unavailable.",
        call. = FALSE
      )
    }
    random_representation <- execution_plan[["random_covariance"]][["representation"]]
    if (identical(random_representation, "diagonal_factor")) {
      random_factor <-
        BayesTools::random_effects_marginal_diagonal_factor(
          marginal_random,
          cache = covariance_plan_cache
        )
    } else {
      random_covariance <- BayesTools::random_effects_marginal_factor_vcov(
        marginal_random
      )
    }
  } else if (is_random) {
    if (identical(
      execution_plan[["random_covariance"]][["representation"]],
      "diagonal_factor"
    )) {
      ranks <- execution_plan[["random_covariance"]][["loading_ranks"]]
      random_factor <- list(
        diagonal = matrix(0, nrow = 1L, ncol = K),
        loadings = lapply(seq_along(row_blocks), function(block_index) {
          array(
            0,
            dim = c(
              1L,
              length(row_blocks[[block_index]]),
              ranks[[block_index]]
            )
          )
        }),
        ranks = as.integer(ranks),
        row_blocks = row_blocks
      )
    } else {
      random_covariance <- array(0, dim = c(1L, K, K))
    }
  }
  factor_setup[["selection_sei"]] <- data[["sei"]]
  sum(.selection_joint_block_loglik(
    setup             = factor_setup,
    yi                = data[["yi"]],
    means             = mu_samples,
    selection_context = .marglik_selection_context(parameters, data),
    random_covariance = random_covariance,
    random_factor     = random_factor,
    static            = selection_static
  ))
}


.marglik_get_sampling_dependency <- function(parameters, effect_direction, K,
                                             model_data = NULL, known_V = NULL) {

  if (is.null(known_V)) {
    if (is.null(model_data) || !.is_data_known_v(model_data)) {
      stop("Known-V latent dependency requires current model metadata.",
           call. = FALSE)
    }
    known_V <- .data_known_v_data(model_data)
  }
  sampling_rank <- .known_v_rank(known_V)
  if (sampling_rank == 0L) {
    return(matrix(0, nrow = 1, ncol = K))
  }
  latent_blocks <- .known_v_backend_blocks(known_V, "latent")

  sampling_z <- parameters[["sampling_z"]]
  if (is.null(sampling_z)) {
    sampling_z_names <- paste0("sampling_z[", seq_len(sampling_rank), "]")
    if (!all(sampling_z_names %in% names(parameters))) {
      stop("Missing known-V latent sampling factors.", call. = FALSE)
    }
    sampling_z <- unlist(parameters[sampling_z_names], use.names = FALSE)
  }

  sampling_dependency <- numeric(K)
  for (block in latent_blocks) {
    if (block[["rank"]] == 0L) {
      next
    }
    index <- block[["index"]]
    sampling_dependency[index] <- as.vector(
      block[["B"]] %*% sampling_z[block[["z_start"]]:block[["z_end"]]]
    )
  }
  sampling_dependency <- matrix(
    sampling_dependency,
    nrow = 1,
    ncol = K
  )

  if (effect_direction == "negative") {
    sampling_dependency <- -sampling_dependency
  }

  return(sampling_dependency)
}


.marglik_known_v_norm_log_lik <- function(parameters, data, model_data,
                                          known_V, known_v_backend,
                                          bridge_context,
                                          fixed_zero_random,
                                          marginalized_variance_plan,
                                          sampling_latent_marginalized,
                                          covariance_plan_cache,
                                          mu_samples, tau_within_samples,
                                          is_random, is_weightfunction,
                                          effect_direction, K,
                                          bridge_sample_cache = NULL,
                                          sd_evaluator = NULL) {

  extra_variance <- .marglik_known_v_extra_variance(
    parameters         = parameters,
    model_data         = model_data,
    bridge_context     = bridge_context,
    fixed_zero_random  = fixed_zero_random,
    marginalized_variance_plan = marginalized_variance_plan,
    tau_within_samples = tau_within_samples,
    is_random          = is_random,
    K                  = K,
    bridge_sample_cache = bridge_sample_cache,
    sd_evaluator       = sd_evaluator
  )
  tau_within <- sqrt(extra_variance)
  marginal_random_covariance <- .marglik_bridge_random_covariance(
    bridge_context = bridge_context,
    K              = K,
    validation_cache = covariance_plan_cache
  )

  if (isTRUE(sampling_latent_marginalized) ||
      !is.null(marginal_random_covariance)) {
    if (is_weightfunction) {
      stop(
        "Shared Gaussian random-effect marginalization is not available for selection likelihoods.",
        call. = FALSE
      )
    }
    return(.marglik_known_v_integrated_gaussian_log_lik(
      data                       = data,
      model_data                 = model_data,
      mu_samples                 = mu_samples,
      extra_variance             = extra_variance,
      marginal_random_covariance = marginal_random_covariance,
      covariance_plan_cache      = covariance_plan_cache,
      effect_direction           = effect_direction,
      K                          = K
    ))
  }

  if (known_v_backend %in% c("latent", "diagonal")) {
    sampling_sei <- sqrt(.known_v_residual_variance(known_V))
    if (is_weightfunction) {
      selection_context <- .marglik_selection_context(parameters, data)
      return(.outcome_pdf.selnorm(
        yi                = data[["yi"]],
        mu_samples        = mu_samples,
        tau_within        = tau_within,
        sei               = sampling_sei,
        selection_sei     = data[["sei"]],
        selection_context = selection_context
      ))
    }

    return(.outcome_pdf.norm(
      yi         = data[["yi"]],
      mu_samples = mu_samples,
      tau_within = tau_within,
      sei        = sampling_sei
    ))
  }

  if (is_weightfunction) {
    stop(
      "Selection-model bridge likelihoods for known-V data require ",
      "known_v_parameterization = 'latent'.",
      call. = FALSE
    )
  }
  if (known_v_backend == "whitened") {
    return(.marglik_known_v_whitened_log_lik(
      data           = data,
      known_V        = known_V,
      mu_samples     = mu_samples,
      extra_variance = extra_variance,
      K              = K
    ))
  }
  if (known_v_backend == "block_mvn") {
    return(.marglik_known_v_block_mvn_log_lik_sum(
      model_data       = model_data,
      known_V          = known_V,
      mu_samples       = mu_samples,
      extra_variance   = extra_variance,
      effect_direction = effect_direction,
      covariance_plan_cache = covariance_plan_cache
    ))
  }

  stop("Unknown known-V parameterization: ", known_v_backend,
       call. = FALSE)
}


.marglik_cluster_norm_log_lik <- function(yi, mu, tau_within, tau_between,
                                           sei, cluster, weights = NULL) {

  K <- length(yi)
  if (length(mu) != K || length(tau_within) != K ||
      length(tau_between) != K || length(sei) != K ||
      length(cluster) != K) {
    stop("Internal error: invalid clustered bridge likelihood dimensions.",
         call. = FALSE)
  }
  if (is.null(weights)) {
    weights <- rep(1, K)
  }
  if (length(weights) != K || anyNA(weights) || any(!is.finite(weights)) ||
      any(weights < 0)) {
    stop("Internal error: invalid clustered bridge likelihood weights.",
         call. = FALSE)
  }

  # A row has the sd sqrt(sei^2 + tau_within^2), formed without squaring a scale.
  if (!all(is.finite(sei)) || !all(is.finite(tau_within)) ||
      any(pmax(abs(sei), abs(tau_within)) == 0)) {
    return(-Inf)
  }
  cluster <- as.integer(cluster)
  if (anyNA(cluster) || any(cluster < 1L) ||
      !identical(sort(unique(cluster)), seq_len(max(cluster)))) {
    stop("Internal error: invalid clustered bridge likelihood indices.",
         call. = FALSE)
  }

  # One posterior row of the cluster-unit likelihood: the stable one-factor
  # integral of the cluster effect (native, with the R reference as fallback),
  # in which no explained quadratic is subtracted from the total.
  sum(.log_lik_cluster_norm_analytic_sum(
    setup = list(
      S           = 1L,
      mu          = rbind(mu),
      tau_within  = rbind(tau_within),
      tau_between = rbind(tau_between),
      cluster     = split(seq_len(K), cluster),
      weights     = weights
    ),
    yi  = yi,
    sei = sei
  ))
}


.marglik_bridge_random_covariance <- function(bridge_context, K,
                                               validation_cache = NULL) {

  if (is.null(bridge_context) ||
      is.null(bridge_context[["marginalized_random"]]) ||
      is.null(bridge_context[["marginalized_random"]][["mu"]])) {
    return(NULL)
  }

  value <- bridge_context[["marginalized_random"]][["mu"]]
  representation <- value[["representation"]]
  if (identical(representation, "factor_state")) {
    return(.marglik_bridge_random_covariance_states(
      value            = value,
      K                = K,
      validation_cache = validation_cache
    ))
  }
  if (!identical(representation, "dense")) {
    stop(
      "Bridge-marginalized random-effect covariance has an unknown representation.",
      call. = FALSE
    )
  }

  covariance <- value[["covariance"]]
  covariance <- .marglik_validate_random_covariance_matrix(covariance, K)

  list(
    representation = "dense",
    covariance = covariance
  )
}


.marglik_bridge_random_covariance_states <- function(
    value, K, validation_cache = NULL) {

  contract_id <- value[["contract_id"]]
  if (!is.environment(contract_id)) {
    stop(
      "Bridge-marginalized random-effect factor-state contract is missing its identity.",
      call. = FALSE
    )
  }
  process_id <- Sys.getpid()
  cached <- if (is.environment(validation_cache)) {
    validation_cache[["factor_state_validation"]]
  } else {
    NULL
  }
  if (!is.null(cached) && identical(cached[["process_id"]], process_id)) {
    if (!identical(contract_id, cached[["contract_id"]])) {
      stop(
        "Bridge-marginalized random-effect factor-state contract changed between evaluations.",
        call. = FALSE
      )
    }
    if (!identical(value[["factor_plans"]], cached[["source_factor_plans"]])) {
      stop("Bridge-marginalized random-effect factor-state plan changed between evaluations.",
           call. = FALSE)
    }
    if (!identical(value[["row_blocks"]], cached[["source_row_blocks"]])) {
      stop("Bridge-marginalized random-effect row blocks changed between evaluations.",
           call. = FALSE)
    }
    return(list(
      representation = "factor_state",
      contract_id = contract_id,
      row_blocks = cached[["row_blocks"]],
      factor_plans = cached[["factor_plans"]],
      factor_states = .marglik_validate_random_covariance_factor_states(
        states          = value[["factor_states"]],
        templates       = cached[["factor_plans"]],
        K               = K,
        state_templates = cached[["state_templates"]]
      )
    ))
  }

  factor_plans  <- value[["factor_plans"]]
  factor_states <- value[["factor_states"]]
  if (!is.list(factor_plans) || length(factor_plans) == 0L ||
      !is.list(factor_states) ||
      length(factor_states) != length(factor_plans)) {
    stop(
      "Bridge-marginalized random-effect factor-state contract is invalid.",
      call. = FALSE
    )
  }
  validated <- .marglik_validate_random_covariance_plans(
    row_blocks = value[["row_blocks"]],
    plans = factor_plans,
    K = K
  )
  validated_plans  <- validated[["factor_plans"]]
  state_templates  <- .marglik_random_covariance_state_templates(
    validated_plans
  )
  validated_states <- .marglik_validate_random_covariance_factor_states(
    states = factor_states, templates = validated_plans, K = K,
    state_templates = state_templates
  )
  if (is.environment(validation_cache)) {
    validation_cache[["factor_state_validation"]] <- list(
      process_id = process_id,
      contract_id = contract_id,
      source_factor_plans = factor_plans,
      source_row_blocks = value[["row_blocks"]],
      row_blocks = validated[["row_blocks"]],
      factor_plans = validated_plans,
      state_templates = state_templates
    )
  }

  list(
    representation = "factor_state",
    contract_id = contract_id,
    row_blocks = validated[["row_blocks"]],
    factor_plans = validated_plans,
    factor_states = validated_states
  )
}


.marglik_validate_random_covariance_factor_states <- function(
    states, templates, K, state_templates = NULL) {

  if (!is.list(states) || length(states) != length(templates)) {
    stop(
      "Bridge-marginalized random-effect covariance factor states changed between evaluations.",
      call. = FALSE
    )
  }
  if (is.null(state_templates)) {
    state_templates <- .marglik_random_covariance_state_templates(templates)
  }

  out <- vector("list", length(states))
  for (factor_i in seq_along(states)) {
    state    <- states[[factor_i]]
    template <- state_templates[[factor_i]]
    type     <- template[["type"]]
    coefficient_structure <- template[["coefficient_structure"]]
    expected_names <- template[["expected_names"]]
    if (!is.list(state) || !identical(names(state), expected_names)) {
      stop(
        "Bridge-marginalized random-effect covariance factor state structure changed between evaluations.",
        call. = FALSE
      )
    }
    if (identical(type, "dense")) {
      out[[factor_i]] <- list(
        covariance = .marglik_validate_random_covariance_matrix(
          state[["covariance"]],
          K
        )
      )
      next
    }
    n_columns <- template[["n_columns"]]
    coefficient_factor <- state[["coefficient_factor"]]
    if (!is.matrix(coefficient_factor) ||
        !is.numeric(coefficient_factor) ||
        !identical(dim(coefficient_factor), c(n_columns, n_columns)) ||
        anyNA(coefficient_factor) || any(!is.finite(coefficient_factor))) {
      stop(
        "Bridge-marginalized random-effect coefficient factor is invalid.",
        call. = FALSE
      )
    }

    value <- list(coefficient_factor = coefficient_factor)
    if (identical(coefficient_structure, "markov")) {
      value <- c(
        value,
        .marglik_validate_random_covariance_markov_state(
          state,
          n_columns
        )
      )
    }
    if (identical(type, "row_group")) {
      row_scale <- state[["row_scale"]]
      if (!is.numeric(row_scale) || length(row_scale) != K ||
          anyNA(row_scale) || any(!is.finite(row_scale)) ||
          any(row_scale < 0)) {
        stop(
          "Bridge-marginalized random-effect row scale is invalid.",
          call. = FALSE
        )
      }
      value[["row_scale"]] <- as.double(row_scale)
    }
    out[[factor_i]] <- value
  }

  out
}


# The structural expectations one validated factor plan puts on every state:
# its geometry type, its coefficient structure, the node names a state must
# carry and its coefficient dimension. A bridge validates thousands of states
# against the same plans.
.marglik_random_covariance_state_templates <- function(templates) {

  lapply(templates, function(template) {

    type <- template[["type"]]
    coefficient_structure <- template[["coefficient_structure"]]

    list(
      type = type,
      coefficient_structure = coefficient_structure,
      n_columns = if (identical(type, "dense")) {
        NA_integer_
      } else {
        ncol(template[["model_matrix"]])
      },
      expected_names = if (identical(type, "dense")) {
        "covariance"
      } else c(
        "coefficient_factor",
        if (identical(coefficient_structure, "markov")) c(
          "coefficient_scale",
          "markov_transition",
          "markov_innovation_variance"
        ) else character(),
        if (identical(type, "row_group")) "row_scale" else character()
      )
    )
  })
}


.marglik_validate_random_covariance_plans <- function(row_blocks, plans, K) {

  if (!is.list(row_blocks) || length(row_blocks) == 0L) {
    stop(
      "Bridge-marginalized random-effect row blocks are missing.",
      call. = FALSE
    )
  }
  row_blocks <- lapply(row_blocks, function(index) {
    if (!is.numeric(index) || length(index) == 0L || anyNA(index) ||
        any(!is.finite(index)) || any(index != as.integer(index)) ||
        any(index < 1L) || any(index > K) || anyDuplicated(index)) {
      stop(
        "Bridge-marginalized random-effect covariance block indices are invalid.",
        call. = FALSE
      )
    }
    as.integer(index)
  })
  if (!identical(sort(as.integer(unlist(row_blocks))), seq_len(K))) {
    stop(
      "Bridge-marginalized random-effect row blocks must partition every observation.",
      call. = FALSE
    )
  }
  plans <- lapply(
    plans,
    .marglik_validate_random_covariance_plan,
    K = K
  )

  list(
    row_blocks = row_blocks,
    factor_plans = plans
  )
}




.marglik_validate_random_covariance_markov_state <- function(
    factor, n_columns, allow_zero_innovation = FALSE) {

  coefficient_scale <- factor[["coefficient_scale"]]
  transition <- factor[["markov_transition"]]
  innovation <- factor[["markov_innovation_variance"]]
  if (!is.numeric(coefficient_scale) ||
      length(coefficient_scale) != n_columns ||
      anyNA(coefficient_scale) || any(!is.finite(coefficient_scale)) ||
      any(coefficient_scale < 0) ||
      !is.numeric(transition) || length(transition) != n_columns - 1L ||
      anyNA(transition) || any(!is.finite(transition)) ||
      !is.numeric(innovation) || length(innovation) != n_columns - 1L ||
      anyNA(innovation) || any(!is.finite(innovation)) ||
      any(innovation < 0) ||
      (!allow_zero_innovation && any(innovation == 0))) {
    stop(
      "Bridge-marginalized random-effect Markov state is invalid.",
      call. = FALSE
    )
  }

  list(
    coefficient_scale = as.double(coefficient_scale),
    markov_transition = as.double(transition),
    markov_innovation_variance = as.double(innovation)
  )
}


.marglik_validate_random_covariance_plan <- function(factor, K) {

  if (!is.list(factor) || !is.character(factor[["type"]]) ||
      length(factor[["type"]]) != 1L || is.na(factor[["type"]])) {
    stop("Bridge-marginalized random-effect covariance factor is invalid.",
         call. = FALSE)
  }
  type <- factor[["type"]]
  if (identical(type, "dense")) {
    return(list(type = type))
  }
  if (!type %in% c("group", "row_group", "known_group")) {
    stop("Bridge-marginalized random-effect covariance factor type is unknown.",
         call. = FALSE)
  }
  model_matrix <- factor[["model_matrix"]]
  group_map    <- factor[["group_map"]]
  if (!is.matrix(model_matrix) || !is.numeric(model_matrix) ||
      nrow(model_matrix) != K || ncol(model_matrix) < 1L ||
      anyNA(model_matrix) || any(!is.finite(model_matrix))) {
    stop("Bridge-marginalized random-effect design matrix is invalid.",
         call. = FALSE)
  }
  if (!is.numeric(group_map) || length(group_map) != K || anyNA(group_map) ||
      any(!is.finite(group_map)) || any(group_map != as.integer(group_map)) ||
      any(group_map < 1L)) {
    stop("Bridge-marginalized random-effect group mapping is invalid.",
         call. = FALSE)
  }
  group_map <- as.integer(group_map)
  coefficient_structure <- factor[["coefficient_structure"]]
  if (!is.character(coefficient_structure) ||
      length(coefficient_structure) != 1L ||
      is.na(coefficient_structure) ||
      !coefficient_structure %in% c("dense", "diagonal", "markov")) {
    stop(
      "Bridge-marginalized random-effect coefficient structure is invalid.",
      call. = FALSE
    )
  }
  if (type %in% c("group", "row_group")) {
    out <- list(
      type = type,
      model_matrix = model_matrix,
      group_map = group_map,
      coefficient_structure = coefficient_structure
    )
    return(out)
  }

  group_covariance <- factor[["group_covariance"]]
  if (!is.matrix(group_covariance) || !is.numeric(group_covariance) ||
      nrow(group_covariance) != ncol(group_covariance) ||
      any(group_map > nrow(group_covariance))) {
    stop("Bridge-marginalized known group covariance is invalid.",
         call. = FALSE)
  }
  group_covariance <- .marglik_validate_random_covariance_matrix(
    group_covariance,
    nrow(group_covariance)
  )
  out <- list(
    type = type,
    model_matrix = model_matrix,
    group_map = group_map,
    group_covariance = group_covariance,
    coefficient_structure = coefficient_structure
  )
  out
}


.marglik_validate_random_covariance_matrix <- function(covariance, K) {

  if (!is.matrix(covariance) || !is.numeric(covariance) ||
      !identical(dim(covariance), c(K, K))) {
    stop(
      "Bridge-marginalized random-effect covariance has inconsistent dimensions.",
      call. = FALSE
    )
  }
  if (anyNA(covariance) || any(!is.finite(covariance))) {
    stop(
      "Bridge-marginalized random-effect covariance must be finite.",
      call. = FALSE
    )
  }
  if (K > 1L && any(covariance != t(covariance))) {
    stop(
      "Bridge-marginalized random-effect covariance must be symmetric.",
      call. = FALSE
    )
  }

  covariance
}


.marglik_known_v_integrated_gaussian_log_lik <- function(
    data, model_data, mu_samples, extra_variance,
    marginal_random_covariance, covariance_plan_cache,
    effect_direction, K) {

  sampling_covariance <- data[["marglik_sampling_covariance"]]
  if (!is.matrix(sampling_covariance) ||
      !identical(dim(sampling_covariance), c(K, K))) {
    stop(
      "Known-V shared-random bridge likelihood is missing its sampling covariance.",
      call. = FALSE
    )
  }

  yi <- model_data[["outcome"]][["yi"]]
  if (effect_direction == "negative") {
    yi <- -yi
  }

  sampling_factors <- data[["marglik_sampling_factors"]]
  block_indices <- data[["marglik_dependency_blocks"]]
  factor_representation <- !is.null(marginal_random_covariance) &&
    identical(
      marginal_random_covariance[["representation"]],
      "factor_state"
    )
  if (factor_representation) {
    random_indices <- marginal_random_covariance[["row_blocks"]]
    if (!is.null(block_indices) && !identical(block_indices, random_indices)) {
      stop(
        "Known-V bridge dependency blocks disagree with the random covariance contract.",
        call. = FALSE
      )
    }
    block_indices <- random_indices
  } else if (is.null(block_indices) && !is.null(sampling_factors)) {
    # Residual sampling covariance can split latent-factor dependencies.
    # Keep their complete joint covariance when no partition was supplied.
    block_indices <- list(seq_len(K))
  } else if (is.null(block_indices)) {
    covariance <- sampling_covariance +
      if (is.null(marginal_random_covariance)) 0 else
        marginal_random_covariance[["covariance"]]
    diag(covariance) <- diag(covariance) +
      as.numeric(extra_variance[1L, ])
    block_indices <- .known_v_block_indices(covariance)
  }
  if (!is.list(block_indices) ||
      !identical(sort(as.integer(unlist(block_indices))), seq_len(K))) {
    stop(
      "Known-V shared-random bridge dependency blocks are invalid.",
      call. = FALSE
    )
  }
  random_covariance_plans <- if (factor_representation) {
    marginal_random_covariance[["factor_plans"]]
  } else if (!is.null(marginal_random_covariance)) {
    list(list(type = "dense"))
  } else {
    list()
  }
  random_covariance_states <- if (factor_representation) {
    marginal_random_covariance[["factor_states"]]
  } else if (!is.null(marginal_random_covariance)) {
    list(list(covariance = marginal_random_covariance[["covariance"]]))
  } else {
    list()
  }
  if (!is.null(sampling_factors)) {
    random_covariance_plans <- c(random_covariance_plans,
      list(sampling_factors[["factor_plan"]]))
    random_covariance_states <- c(random_covariance_states,
      list(sampling_factors[["factor_state"]]))
  }

  .marglik_covariance_plan_loglik(
    cache                    = covariance_plan_cache,
    y                        = as.double(yi),
    mean                     = as.double(mu_samples[1L, ]),
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    random_covariance_states = random_covariance_states,
    block_indices            = block_indices,
    extra_variance           = as.double(extra_variance[1L, ])
  )
}


.marglik_covariance_plan_loglik <- function(
    cache, y, mean, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variance) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_loglik",
    plan,
    mean,
    random_covariance_states,
    extra_variance,
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_loglik_batch <- function(
    cache, y, means, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_loglik_batch",
    plan,
    t(means),
    random_covariance_states,
    t(extra_variances),
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_group_iid_variance_grid_loglik <- function(
    cache, y, means, sampling_covariance, block_indices, group_variances,
    diagonal_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = list(),
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_group_iid_variance_grid_loglik",
    plan,
    t(means),
    group_variances,
    diagonal_variances,
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_affine_grid_loglik <- function(
    cache, y, means, sampling_covariance, block_indices,
    base_covariances, update_covariances, reference_coefficient,
    coefficients) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = list(),
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_affine_grid_loglik",
    plan,
    t(means),
    base_covariances,
    update_covariances,
    as.double(reference_coefficient),
    as.double(coefficients),
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_factor_grid_loglik <- function(
    cache, y, means, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances, update_grid) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_factor_grid_loglik",
    plan,
    t(means),
    random_covariance_states,
    t(extra_variances),
    update_grid,
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_location_quadratic_batch <- function(
    cache, y, means, bases, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  .Call(
    "RoBMA_known_v_covariance_plan_location_quadratic_batch",
    plan,
    t(means),
    t(bases),
    random_covariance_states,
    t(extra_variances),
    PACKAGE = "RoBMA"
  )
}


.marglik_covariance_plan_conditional_loglik_batch <- function(
    cache, y, means, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  t(.Call(
    "RoBMA_known_v_covariance_plan_conditional_loglik_batch",
    plan,
    t(means),
    random_covariance_states,
    t(extra_variances),
    PACKAGE = "RoBMA"
  ))
}


.marglik_covariance_plan_conditional_summary_batch <- function(
    cache, y, means, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  summary <- .Call(
    "RoBMA_known_v_covariance_plan_conditional_summary_batch",
    plan,
    t(means),
    random_covariance_states,
    t(extra_variances),
    PACKAGE = "RoBMA"
  )
  summary[["residual"]] <- t(summary[["residual"]])
  summary[["variance"]] <- t(summary[["variance"]])

  return(summary)
}


.marglik_covariance_plan_precision_residual_batch <- function(
    cache, y, means, sampling_covariance, random_covariance_plans,
    random_covariance_states, block_indices, extra_variances) {

  plan <- .marglik_covariance_plan_get(
    cache                    = cache,
    y                        = y,
    sampling_covariance      = sampling_covariance,
    random_covariance_plans  = random_covariance_plans,
    block_indices            = block_indices
  )
  applied <- .Call(
    "RoBMA_known_v_covariance_plan_precision_residual_batch",
    plan,
    t(means),
    random_covariance_states,
    t(extra_variances),
    PACKAGE = "RoBMA"
  )
  .known_v_precision_check_available(attr(applied, "unavailable"))
  attr(applied, "unavailable") <- NULL
  precision_residual <- t(applied)
  expected_dimensions <- c(nrow(means), length(y))
  if (!is.numeric(precision_residual) ||
      !identical(dim(precision_residual), expected_dimensions) ||
      any(!is.finite(precision_residual))) {
    stop("Covariance factor plan returned invalid precision residuals.",
         call. = FALSE)
  }

  return(precision_residual)
}


# The precision application B^-1 (r - U c) of a nearly singular known
# covariance is dominated by rounding. The native plan reports the reciprocal
# condition number of each posterior draw it declined to apply; the application
# is then unavailable, never a rounded number. The positions are those among the
# draws of the request (the active draws when a caller applies the covariance
# only to some), not row indices of the posterior samples.
.known_v_precision_check_available <- function(unavailable) {

  rows <- which(!is.na(unavailable))
  if (!length(rows)) {
    return(invisible(TRUE))
  }

  stop(structure(
    class = c("RoBMA_known_v_precision_unavailable",
              "RoBMA_numerical_unavailable", "error", "condition"),
    list(
      message = paste0(
        "The precision application of the known covariance is unavailable: ",
        "the known sampling covariance with its random effects is too ",
        "ill-conditioned at draw", if (length(rows) > 1L) "s", " ",
        paste(utils::head(rows, 5L), collapse = ", "),
        if (length(rows) > 5L) paste0(" (and ", length(rows) - 5L, " more)"),
        " among the posterior draws it was applied to",
        " (reciprocal condition number ",
        format(min(unavailable[rows]), digits = 3L), "). ",
        "Inspect the known covariance for near-singular rows."
      ),
      call = NULL,
      rows = rows,
      reciprocal_condition = unavailable[rows]
    )
  ))
}


.marglik_covariance_plan_get <- function(
    cache, y, sampling_covariance, random_covariance_plans, block_indices) {

  if (!is.null(cache) && !is.environment(cache)) {
    stop("Known-V covariance plan cache must be an environment.",
         call. = FALSE)
  }

  process_id <- Sys.getpid()
  rebuild_plan <- is.null(cache) ||
    !identical(cache[["process_id"]], process_id) ||
    is.null(cache[["plan"]])
  if (rebuild_plan) {
    plan <- .Call(
      "RoBMA_known_v_covariance_plan_create",
      y,
      sampling_covariance,
      random_covariance_plans,
      block_indices,
      PACKAGE = "RoBMA"
    )
    if (is.environment(cache)) {
      cache[["plan"]]       <- plan
      cache[["process_id"]] <- process_id
    }
  } else {
    plan <- cache[["plan"]]
  }

  return(plan)
}




.marglik_known_v_extra_variance <- function(parameters, model_data,
                                            bridge_context,
                                            tau_within_samples, is_random, K,
                                            fixed_zero_random = FALSE,
                                            marginalized_variance_plan = NULL,
                                            bridge_sample_cache = NULL,
                                            sd_evaluator = NULL) {

  extra_variance <- if (isTRUE(fixed_zero_random)) {
    matrix(0, nrow = 1L, ncol = K)
  } else if (is_random && !is.null(marginalized_variance_plan)) {
    .marglik_evaluate_marginalized_variance_plan(
      plan           = marginalized_variance_plan,
      bridge_context = bridge_context,
      K              = K
    )
  } else if (is_random) {
    if (is.null(model_data)) {
      stop(
        "Random-formula known-V bridge likelihood requires model metadata.",
        call. = FALSE
      )
    }
    .evaluate_marginalized_random_variance(
      data              = model_data,
      posterior_samples = .marglik_bridge_posterior_samples(
        parameters     = parameters,
        bridge_context = bridge_context,
        cache          = bridge_sample_cache
      ),
      K                 = K,
      source_samples    = .marglik_bridge_row_source_samples(
        data           = model_data,
        bridge_context = bridge_context,
        K              = K
      ),
      sd_evaluator      = sd_evaluator
    )
  } else {
    tau_within_samples^2
  }
  extra_variance <- as.matrix(extra_variance)

  if (nrow(extra_variance) != 1L || ncol(extra_variance) != K) {
    stop(
      "Known-V bridge diagonal variance contributions have inconsistent dimensions.",
      call. = FALSE
    )
  }
  if (any(!is.finite(extra_variance)) || any(extra_variance < 0)) {
    stop(
      "Known-V bridge diagonal variance contributions must be finite and non-negative.",
      call. = FALSE
    )
  }

  return(extra_variance)
}

.marglik_bridge_row_source_samples <- function(data, bridge_context, K) {

  if (!.is_data_scale(data) ||
      !inherits(bridge_context, "BayesTools_bridge_context")) {
    return(NULL)
  }

  nodes   <- bridge_context[["nodes"]]
  sources <- unique(unname(.data_scale_formula_sources(data)))
  out     <- list()
  for (source in sources) {
    columns <- paste0(source, "[", seq_len(K), "]")
    if (is.null(nodes) || !all(columns %in% names(nodes))) {
      next
    }
    out[[source]] <- matrix(
      unname(nodes[columns]),
      nrow = 1L,
      ncol = K
    )
  }

  if (length(out) == 0L) NULL else out
}


.marglik_evaluate_marginalized_variance_plan <- function(
    plan, bridge_context, K) {

  if (!is.list(plan) || !identical(plan[["K"]], K) ||
      !is.list(plan[["terms"]])) {
    stop("Known-V bridge marginalized-variance plan is invalid.",
         call. = FALSE)
  }
  nodes <- if (inherits(bridge_context, "BayesTools_bridge_context")) {
    bridge_context[["nodes"]]
  } else {
    NULL
  }
  variance <- numeric(K)
  for (term in plan[["terms"]]) {
    parameter <- term[["parameter"]]
    if (is.null(nodes) || !parameter %in% names(nodes)) {
      stop(
        "Bridge context is missing marginalized random-effect SD node: ",
        parameter,
        call. = FALSE
      )
    }
    scale <- nodes[[parameter]]
    if (!is.numeric(scale) || length(scale) != 1L || is.na(scale) ||
        !is.finite(scale) || scale < 0) {
      stop(
        "Bridge marginalized random-effect SD node must be finite and non-negative: ",
        parameter,
        call. = FALSE
      )
    }
    variance <- variance + scale^2 * term[["multiplier"]]
  }

  matrix(variance, nrow = 1L, ncol = K)
}


.marglik_known_v_whitened_log_lik <- function(data, mu_samples,
                                              extra_variance, K,
                                              known_V) {

  whitening_blocks <- .known_v_backend_blocks(known_V, "whitened")
  log_lik          <- numeric(K)
  variance         <- numeric(K)

  independent <- .known_v_independent_indices(known_V)
  if (length(independent) > 0L) {
    variance[independent] <- .known_v_diagonal(known_V)[independent] +
      as.numeric(extra_variance[1L, independent])
    if (any(!is.finite(variance[independent])) ||
        any(variance[independent] <= 0)) {
      stop("Known-V whitened bridge variances must be positive.",
           call. = FALSE)
    }
    log_lik[independent] <- stats::dnorm(
      x    = data[["known_v_independent_y"]],
      mean = as.numeric(mu_samples[1L, independent]),
      sd   = sqrt(variance[independent]),
      log  = TRUE
    )
  }

  for (b in seq_along(whitening_blocks)) {
    block        <- whitening_blocks[[b]]
    index        <- block[["index"]]
    whitening_mu <- as.vector(
      block[["rotation"]] %*% as.numeric(mu_samples[1L, index])
    )
    variance[index] <- block[["variance"]] +
      as.numeric(extra_variance[1L, index])
    if (any(!is.finite(variance[index])) || any(variance[index] <= 0)) {
      stop("Known-V whitened bridge variances must be positive.",
           call. = FALSE)
    }
    log_lik[index] <- stats::dnorm(
      x    = data[[paste0("whitening_y_", b)]],
      mean = whitening_mu,
      sd   = sqrt(variance[index]),
      log  = TRUE
    )
  }

  if (any(!is.finite(variance)) || any(variance <= 0)) {
    stop("Known-V whitened bridge variances must be positive.", call. = FALSE)
  }

  return(matrix(log_lik, nrow = 1L, ncol = K))
}


.marglik_known_v_block_mvn_log_lik_sum <- function(model_data, known_V,
                                                   mu_samples,
                                                   extra_variance,
                                                   effect_direction,
                                                   covariance_plan_cache) {

  yi <- model_data[["outcome"]][["yi"]]

  if (effect_direction == "negative") {
    yi <- -yi
  }

  .marglik_covariance_plan_loglik(
    cache                    = covariance_plan_cache,
    y                        = as.double(yi),
    mean                     = as.double(mu_samples[1L, ]),
    sampling_covariance      = .known_v_covariance_matrix(known_V),
    random_covariance_plans  = list(),
    random_covariance_states = list(),
    block_indices            = lapply(.known_v_blocks(known_V), `[[`, "index"),
    extra_variance           = as.double(extra_variance[1L, ])
  )
}


.parameters_as_sample_matrix <- function(parameters) {

  values <- numeric()
  for (name in names(parameters)) {
    value <- parameters[[name]]
    if (length(value) == 0L) {
      next
    }
    value <- as.numeric(value)
    names(value) <- if (length(value) == 1L) {
      name
    } else {
      paste0(name, "[", seq_along(value), "]")
    }
    values <- c(values, value)
  }

  posterior_row <- attr(parameters, "posterior_samples", exact = TRUE)
  if (!is.null(posterior_row)) {
    posterior_row <- as.matrix(posterior_row)
    if (nrow(posterior_row) != 1L || is.null(colnames(posterior_row))) {
      stop("Bridge posterior row metadata have invalid dimensions.",
           call. = FALSE)
    }
    extra <- setdiff(colnames(posterior_row), names(values))
    if (length(extra) > 0L) {
      extra_values <- as.numeric(posterior_row[1L, extra, drop = TRUE])
      names(extra_values) <- extra
      values <- c(values, extra_values)
    }
  }

  out <- matrix(values, nrow = 1L)
  colnames(out) <- names(values)
  return(out)
}


.marglik_bridge_posterior_samples <- function(parameters, bridge_context = NULL,
                                              cache = NULL) {

  if (is.environment(cache)) {
    layout <- .marglik_bridge_sample_layout(
      parameters     = parameters,
      bridge_context = bridge_context,
      cache          = cache
    )
    if (!is.null(layout)) {
      return(.marglik_fill_bridge_sample_layout(
        layout         = layout,
        parameters     = parameters,
        bridge_context = bridge_context
      ))
    }
  }

  posterior_samples <- .parameters_as_sample_matrix(parameters)

  if (!inherits(bridge_context, "BayesTools_bridge_context")) {
    return(posterior_samples)
  }

  nodes <- bridge_context[["nodes"]]
  if (length(nodes) == 0L) {
    return(posterior_samples)
  }
  if (!is.numeric(nodes) || is.null(names(nodes))) {
    stop("Bridge context nodes must be a named numeric vector.",
         call. = FALSE)
  }

  nodes <- nodes[!is.na(names(nodes)) & nzchar(names(nodes))]
  extra <- setdiff(names(nodes), colnames(posterior_samples))
  if (length(extra) == 0L) {
    return(posterior_samples)
  }

  extra_samples <- matrix(
    as.numeric(nodes[extra]),
    nrow     = 1L,
    dimnames = list(NULL, extra)
  )
  posterior_samples <- cbind(posterior_samples, extra_samples)

  return(posterior_samples)
}


# The one-row sample matrix a bridge assembles has a column layout the fitted
# model fixes: the reconstructed parameter names and lengths, the bridge row
# metadata and the context node names are the same for every evaluated state,
# and only the values change. The layout is resolved once per bridge and the
# values are filled by position; a state of any other shape rebuilds it.
.marglik_bridge_sample_layout <- function(parameters, bridge_context, cache) {

  posterior_row <- attr(parameters, "posterior_samples", exact = TRUE)
  posterior_row_names <- if (is.null(posterior_row)) {
    NULL
  } else {
    colnames(as.matrix(posterior_row))
  }
  nodes <- if (inherits(bridge_context, "BayesTools_bridge_context")) {
    bridge_context[["nodes"]]
  } else {
    NULL
  }
  node_names <- names(nodes)

  shape <- list(
    names(parameters),
    lengths(parameters),
    posterior_row_names,
    node_names
  )
  if (identical(shape, cache[["sample_shape"]])) {
    return(cache[["sample_layout"]])
  }

  layout <- .marglik_build_bridge_sample_layout(
    parameters          = parameters,
    posterior_row       = posterior_row,
    posterior_row_names = posterior_row_names,
    nodes               = nodes,
    node_names          = node_names
  )
  cache[["sample_shape"]]  <- shape
  cache[["sample_layout"]] <- layout

  layout
}


.marglik_build_bridge_sample_layout <- function(parameters, posterior_row,
                                                posterior_row_names, nodes,
                                                node_names) {

  parameter_names <- names(parameters)
  if (is.null(parameter_names)) {
    return(NULL)
  }
  kept    <- character()
  columns <- character()
  for (name in parameter_names) {
    value <- parameters[[name]]
    if (length(value) == 0L) {
      next
    }
    kept    <- c(kept, name)
    columns <- c(columns, if (length(value) == 1L) {
      name
    } else {
      paste0(name, "[", seq_along(value), "]")
    })
  }
  if (length(columns) == 0L) {
    return(NULL)
  }

  row_index <- integer()
  if (!is.null(posterior_row)) {
    if (nrow(as.matrix(posterior_row)) != 1L || is.null(posterior_row_names)) {
      return(NULL)
    }
    extra     <- setdiff(posterior_row_names, columns)
    row_index <- match(extra, posterior_row_names)
    columns   <- c(columns, extra)
  }

  node_index <- integer()
  if (length(nodes) > 0L) {
    if (!is.numeric(nodes) || is.null(node_names)) {
      return(NULL)
    }
    named      <- !is.na(node_names) & nzchar(node_names)
    extra      <- setdiff(node_names[named], columns)
    node_index <- match(extra, node_names)
    columns    <- c(columns, extra)
  }

  list(
    parameters = kept,
    row_index  = row_index,
    node_index = node_index,
    columns    = columns
  )
}


.marglik_fill_bridge_sample_layout <- function(layout, parameters,
                                               bridge_context) {

  values <- numeric(length(layout[["columns"]]))
  position <- 0L
  for (name in layout[["parameters"]]) {
    value <- as.numeric(parameters[[name]])
    values[position + seq_along(value)] <- value
    position <- position + length(value)
  }
  if (length(layout[["row_index"]]) > 0L) {
    posterior_row <- as.matrix(
      attr(parameters, "posterior_samples", exact = TRUE)
    )
    value <- as.numeric(posterior_row[1L, layout[["row_index"]], drop = TRUE])
    values[position + seq_along(value)] <- value
    position <- position + length(value)
  }
  if (length(layout[["node_index"]]) > 0L) {
    value <- as.numeric(
      bridge_context[["nodes"]][layout[["node_index"]]]
    )
    values[position + seq_along(value)] <- value
    position <- position + length(value)
  }
  if (position != length(values)) {
    stop("Bridge posterior sample layout and values are inconsistent.",
         call. = FALSE)
  }

  matrix(values, nrow = 1L, dimnames = list(NULL, layout[["columns"]]))
}


#' @keywords internal
.marglik_get_theta_samples <- function(parameters, tau_within, K) {

  # Standard-normal estimate effects enter GLMM and conditional selection means.
  theta <- parameters[["theta"]]
  if (is.null(theta) || length(theta) != K || any(!is.finite(theta))) {
    stop("Fitted estimate-level random effects are unavailable.", call. = FALSE)
  }

  # theta contribution = theta[k] * tau_within[k]
  theta_contribution <- matrix(theta * tau_within, nrow = 1, ncol = K)

  return(theta_contribution)
}


#' @keywords internal
.marglik_get_baserate_samples <- function(parameters, K) {

  # pi is a vector of length K (baserates for binomial models)
  pi <- parameters[["pi"]]

  # return logit(pi) as 1 x K matrix
  logit_baserate <- matrix(.logit(pi), nrow = 1, ncol = K)

  return(logit_baserate)
}


#' @keywords internal
.marglik_get_lograte_samples <- function(parameters, K) {

  # phi is a vector of length K (log-rates for Poisson models)
  phi <- parameters[["phi"]]

  # return log(phi) as 1 x K matrix
  # Note: phi is already on log scale in JAGS model
  log_phi <- matrix(phi, nrow = 1, ncol = K)

  return(log_phi)
}
