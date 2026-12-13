#' @title Options for the RoBMA package
#'
#' @description Inspect or change package-level defaults used by RoBMA.
#'
#' @param name a single non-missing character string matching one public option
#' exactly; for available options, see details below.
#' @param ... named option(s) to change. Names must be exact public option names,
#' nonempty, and unique.
#'
#' @details
#' The available options are:
#' \describe{
#'   \item{\code{max_cores}}{number of cores to use for parallel computing (default is one fewer than detected logical cores, with a minimum/fallback of 1)}
#'   \item{\code{native_threads}}{maximum number of native threads used to evaluate independent posterior rows of the compiled selection-likelihood batches in post-processing such as likelihood-aware densities, z-plots, and predictions. The default \code{NA} inherits the model's fitting setup: models fitted with \code{parallel = TRUE} evaluate their post-processing rows with up to \code{max_cores} native threads, unless this option sets an explicit thread count. Parallel work is arranged so that every reduction sums in a fixed order, so results do not depend on the thread count; single-state fitting and bridge-sampling evaluations stay serial. A model fitted with \code{parallel = FALSE} does its post-processing serially unless this option sets an explicit thread count. Builds with OpenMP stay within the OpenMP runtime's own thread limit; builds without OpenMP (such as CRAN's macOS builds) cap the native threads by a positive `OMP_THREAD_LIMIT` environment variable, and at two under an active `_R_CHECK_LIMIT_CORES_` (as set by `R CMD check --as-cran`).}
#'   \item{\code{check_scaling}}{whether to check scaling of predictors (default \code{TRUE})}
#'   \item{\code{silent}}{whether to suppress fitting progress and some diagnostic warnings (default \code{FALSE}). All fitting functions use this option when their \code{silent} argument is omitted. \code{update()} uses the setting stored with the fit when its \code{silent} argument is omitted.}
#'   \item{\code{jags.worker_output}}{file path for parallel JAGS worker stdout and stderr when fitting or extending. The parent directory must exist; workers append to the same file and messages may interleave. The default empty string disables capture. Set this option inside any background job that fits the model. It does not change sampling or numerical integration settings.}
#'   \item{\code{autocompute.loo}}{whether to automatically compute LOO (default \code{FALSE}); a GLMM whose nuisance-prior likelihood the quadrature cannot certify warns and the fit is returned without it}
#'   \item{\code{autocompute.waic}}{whether to automatically compute WAIC (default \code{FALSE}); a GLMM whose nuisance-prior likelihood the quadrature cannot certify warns and the fit is returned without it}
#'   \item{\code{autocompute.marglik}}{whether to automatically compute marginal likelihood (default \code{FALSE})}
#'   \item{\code{cluster_likelihood.n_gamma}}{number of Gauss-Hermite nodes formerly used for weighted normal cluster-unit log-likelihoods (default \code{15}). Normal cluster-unit log-likelihoods, weighted or not, are now integrated in closed form, so the option is still accepted but no longer affects them; selected-normal likelihoods use their own quadrature schedules and integration controls.}
#'   \item{\code{selection.cache_max_bytes}}{one shared storage budget for exact and coarse selection-normalizer caches across all chains in a fit. The default \code{"auto"} uses the smaller of 4 GiB and one quarter of currently available system RAM, resolved before fitting. Supply a nonnegative whole number of bytes to set an explicit total; \code{0} disables caching. Storage grows as needed. Chains receive equal shares, pooled within each worker process; sequential chains share the total.}
#'   \item{\code{selection.cache_retain}}{whether to save selection-normalizer cache entries with the fitted object after fitting or extending (default \code{FALSE}). Retained entries survive \code{saveRDS()} and are restored when extending a compatible fit. See \code{\link{remove_selection_cache}} for memory costs and removal.}
#'   \item{\code{selection.sampler}}{the samplers of selection and model-averaged fits, in three tiers. \code{"slice.coarse"} (the default) adds the corrected selection sampler: coarse slice proposals with a full-target Metropolis correction for eligible scalar updates involving multivariate, cluster or factor step selection blocks (see \code{\link{selection_sampler_info}} for the blocks that take part, the fallback to the exact slice sampler and the per-fit record); a block that \code{sampler.blocks} declares is updated jointly by the corrected block sampler when it has such a selection block among its children, and by the factor slice sampler of the BayesTools JAGS module otherwise; the selection weights of a branch that \code{sampler.gates} declares are updated together by the corrected gated block sampler when the branch has such a selection block or independent step-selection rows (the estimates of \code{RoBMA()}), and the other gated parameters keep the gated sampler; indicators with fixed prior probabilities (the bias, heterogeneity, effect and moderator indicators) whose children include such a selection block, and the bias indicator of independent step-selection rows, are updated by the screened indicator sampler unless a joint sampler or \code{sampler.probabilities} takes them. \code{"slice"} uses the samplers JAGS assigns together with the gated and factor slice samplers of the BayesTools JAGS module where \code{sampler.gates} and \code{sampler.blocks} declare them. \code{"jags.default"} uses only the samplers JAGS assigns, in every model and disables all specialized sampler options (as \code{"default"} did in RoBMA 4.1.1). The posterior target is unchanged. Settings are captured when each model is compiled, and \code{update()} keeps those of the fit. The deprecated values \code{"coarse_corrected"} (now \code{"slice.coarse"}) and \code{"default"} (now \code{"jags.default"}) are accepted with a warning of class \code{RoBMA_deprecated_option_value} (family \code{RoBMA_deprecated}).}
#'   \item{\code{selection.coarse_min_acceptance}}{acceptance threshold of the corrected sampler (default \code{0.90}, a number between \code{0} and \code{1}). Each corrected sampler that made at least 50 evidence proposals during adaptation (proposals for which a selection block's surrogate differed from its exact density) with an acceptance rate below it updates its parameter, block or indicator with the exact sampler for the rest of the fit, and a fit with at least 1,000 counted evidence proposals whose post-adaptation acceptance rate, or that of its worst sampler, is below it warns. A block of d directions is judged by its acceptance rate to the power 1/d (see \code{\link{selection_sampler_info}}); the location block sampler (\code{sampler.joint}) is one corrected sampler per chain, whose acceptance is that of its whole sweep. \code{0} disables the fallback and the warning. Captured when each model is compiled, like the other sampler settings.}
#'   \item{\code{selection.coarse_grid}}{named nonnegative grid steps \code{c(mean = .05, variance = .05, log_weight = .01)} of the dense multivariate step blocks; cluster and factor blocks evaluate their coarse rule at the actual parameters and ignore the grid. Mean spacing is its step times the largest original sampling SE in the block; covariance-diagonal spacing is its step times that SE squared. Each diagonal is rounded upward on a grid whose origin is its own squared original sampling SE, retaining all off-diagonal entries. Positive weights are rounded on the natural-log scale; zero weights remain zero. A zero step retains that coordinate exactly but does not disable the coarse rule budget or fallback. These settings affect proposals, not the corrected target.}
#'   \item{\code{selection.coarse_max_rules}}{coarse quadrature rule budget (default \code{3}, minimum \code{3}). Dense multivariate blocks try at most this many rules from the beginning of the fitted quadrature schedule for a coarse anchor; unsupported or unsuccessful coarse integration uses the prescribed unit normalizer, without QMC fallback. Cluster and factor blocks use the one rule of this number in their own schedule (the last rule of a shorter schedule) at the actual parameters, and the exact density where that rule is unavailable. The full-target evaluator retains its ordinary numerical controls and diagnostics.}
#'   \item{\code{sampler.gates}}{whether the parameters of the publication-bias branches of model-averaged fits (\code{RoBMA()}, \code{RoBMA.mv()}) are updated by the gated slice sampler of the BayesTools JAGS module, or, for the selection weights of a branch under \code{selection.sampler = "slice.coarse"} (a branch with a selection block that takes part in the corrected sampler or with independent step-selection rows), by the corrected gated block sampler (default \code{TRUE}): while the bias indicator does not select a branch, its parameters are drawn directly from their prior instead of by slice sampling. \code{selection.sampler = "jags.default"} turns the gated sampler off.}
#'   \item{\code{sampler.blocks}}{whether the global parameters of selection models with estimated heterogeneity are updated jointly (default \code{TRUE}), slice-sampling along the principal directions of their posterior covariance learned during adaptation: under \code{selection.sampler = "slice.coarse"} by the corrected block sampler when the block has a dense, cluster or factor selection block that takes part in the corrected sampler (\code{\link{selection_sampler_info}}), otherwise and under \code{"slice"} by the factor slice sampler of the BayesTools JAGS module. Single models (\code{bselmodel()}, \code{bselmodel.mv()}) update the effect, moderator, heterogeneity and selection-weight parameters together, the directly sampled scalar random-effect SDs (the SD of a random intercept, or the one SD shared by the levels of \code{id()}, \code{diag(hom = TRUE)}, \code{cs()}, \code{ar1()} and \code{car()}) and the scalar correlations of \code{cs()}, \code{hcs()}, \code{ar1()}, \code{har()} and \code{car()} included. Never block members: random-effect SD priors over several levels and unstructured correlation matrices, vector (mean-difference and orthonormal) factor terms, the unit-level latent parameters and random-effect coordinates, and every mixture, spike-and-slab, ordered and point prior. Model-averaged fits (\code{RoBMA.mv()}) update only the allocation SD and weights of the heterogeneity allocation together. \code{selection.sampler = "jags.default"} turns both block samplers off. Neither option changes the model or its posterior distribution, only the draws; settings are captured when each model is fitted, and \code{update()} keeps those of the fit.}
#'   \item{\code{sampler.joint}}{joint sampler policy for eligible model-averaged fits. \code{"auto"} (the default) allows the joint bias, effect-inclusion and intercept update on independent, unmoderated step-selection models. It also allows joint coefficient and heterogeneity updates in unweighted independent Gaussian meta-regressions with one standardized numeric moderator, no supplied covariance matrix, eligible zero-spike normal mixtures, and up to 800 retained estimates. \code{"bias"} requests the independent joint bias update and also allows unweighted selection meta-regressions with additive numeric or factor moderators on their fitted scale, no supplied covariance matrix, and the ordinary selection-weight layout. \code{"gaussian"} requests the Gaussian joint sampler, including for larger models and for unstandardized numeric moderators. Both Gaussian routes require sufficient proposal coverage. \code{"location"} requests the location block sampler, which \code{"auto"} also uses for multilevel, random-effect and clustered fits of normal outcomes (\code{RoBMA.mv()}, \code{BMA.mv()}, and \code{RoBMA()} or \code{BMA()} with clusters) and for independent fits with a gated moderator that no other joint sampler takes (including an automatic Gaussian candidate that its bound design declines, but not a fit over the Gaussian row limit, which keeps the ordinary samplers): one update of all location terms whose prior mixes an exact zero with a normal slab, the other normal location coefficients and the standardized effects of the sampled random-effect term or the clusters, with the inclusion indicators updated along the Gaussian posterior of the correlated coefficients and the study effects; under \code{"location"} every fit of a normal outcome qualifies. Its selection-model updates use the corrected selection sampler's surrogate and one exact correction per update (\code{selection.sampler}); naming a location indicator in \code{sampler.probabilities} keeps the ordinary samplers. With a publication-bias mixture of no-bias, selection, PET and PEESE components it also updates the bias indicator and the PET and PEESE coefficients together with the intercept (naming \code{bias_indicator} in \code{sampler.probabilities} keeps their ordinary samplers). When it owns the standardized effects, it also owns the heterogeneity parameters of their term (the total heterogeneity SD and its allocation weights, or \code{tau} and \code{rho} of clustered fits), updates them with their ordinary samplers and follows them with an exact joint rescaling of the heterogeneity and the standardized effects that leaves the fitted model unchanged. \code{"clustered"} and \code{"clustered.scale"} request the grouped moderator update in eligible positive-direction clustered models with one factor moderator and no bias-exempt rows. \code{"clustered.scale"} also updates heterogeneity jointly. Unsupported or declined candidates use the ordinary sampler policy. Set \code{sampler.joint = "off"} to omit all joint-sampler markers.}
#'   \item{\code{sampler.nested.weights}}{whether to request the nested parameterization for eligible pairs of cumulative selection-weight priors (default \code{TRUE}; \code{FALSE} keeps the ordinary layout). The physical weight priors and likelihood are preserved. The nested layout can be used with the independent joint bias update in unmoderated models and with the location block sampler. Set \code{sampler.joint = "off"} to use the nested layout alone. If the nested layout is declined, the ordinary rules for joint sampling apply.}
#'   \item{\code{sampler.probabilities}}{a character vector of exact JAGS indicator node names to request conditional branch probabilities from the finite sampler. The names must exist in each fit. The default is \code{character(0)}. Read the traces in \code{BayesTools::bt_execution(fit$fit)$sampler_probabilities}. A requested indicator owned by a joint sampler has a \code{NULL} trace. Its report row shows the owner and status \code{"unavailable"}.}
#'   \item{\code{default_UISD.effect}}{default scaling of the unit information standard deviation for the effect size parameter (default \code{0.5})}
#'   \item{\code{default_UISD.heterogeneity}}{default scaling of the unit information standard deviation for the heterogeneity parameter (default \code{0.25})}
#'   \item{\code{default_UISD.mods}}{default scaling of the unit information standard deviation for the moderators (default \code{0.25})}
#'   \item{\code{default_UISD.scale}}{default scaling of the unit information standard deviation for the scale parameter (default \code{0.5})}
#'   \item{\code{default_lograte.sd}}{default standard deviation of the estimate-specific midpoint log-rate prior in Poisson GLMMs (default \code{1})}
#'   \item{\code{default_informed_priors.mods}}{default scaling of informed priors for moderators (default \code{0.5})}
#'   \item{\code{default_informed_priors.scale}}{default scaling of informed priors for the scale parameter (default \code{0.5})}
#'   \item{\code{default_bias_weightfunction.alpha}}{default alpha for the weightfunction (default \code{1})}
#'   \item{\code{default_bias_PET.scale}}{default scale for the PET (default \code{1})}
#'   \item{\code{default_bias_PEESE.scale}}{default scale for the PEESE (default \code{5})}
#' }
#'
#' For joint sampler candidates and explicitly requested weight or probability options,
#' inspect \code{attr(fit$fit, "sampler_declarations")$robma} for eligibility
#' and sampler assignments. The joint sampler report records \code{"budget_bypassed"}
#' when an otherwise eligible automatic Gaussian fit exceeds the row limit.
#' For the location block sampler, \code{$joint$counters} holds its per-fit
#' counters (with a bias indicator owned by the block, \code{max_swap_working}
#' is the largest representability criterion of the working means after
#' adaptation, over the cross-family swap's own base points that pass their
#' representability check, also in attempts that end before a proposal, and
#' over the proposal ends that were rebuilt successfully; a criterion above
#' \code{1e-8} skips the swap and counts in \code{swap_unrepresentable} at the
#' attempt's own end and in \code{swap_irreproducible} at its rebuilt proposal
#' end; the criterion grows with the number of rows and with their
#' \code{|y| / SE}, so for outcomes located far from zero relative to their
#' standard errors every swap is skipped, measured from a median
#' \code{|y| / SE} of about 1,000 with 10 rows, between 61 and 81 with 1,000
#' rows and between 20 and 30 with 10,000 rows, while the chain keeps its other
#' label moves) and
#' \code{$joint$scale}, present when the block also owns the
#' heterogeneity sources, the scale ownership decisions and the move's counters:
#' \code{moves} counts updates in states where the declared sources are active
#' (slice calls that exhausted their interval included), \code{identity} and
#' \code{outside} the updates where the move is the identity (sources inactive,
#' or an allocation weight or share outside \[2^-20, 1 - 2^-20\]);
#' after adaptation \code{likelihood_changed} counts the moves that changed the
#' likelihood by rounding, \code{likelihood_rejected} those its correction
#' undid, and \code{likelihood_change_max} is the largest such change (log units).
#' \code{$evidence} describes indicators that may not switch (it decides
#' nothing and is absent when no run reported): \code{location} per gate and
#' chain the updates after adaptation and the transitions the chain retained
#' (\code{switched_on}, \code{switched_off}), with the inner stage's flips and
#' log odds as \code{inner_*}; \code{screened} per screened indicator of the
#' corrected selection sampler (\code{node}) and chain its \code{levels}, its
#' \code{updates} after adaptation, the observed \code{changes} of its level,
#' and the mean and maximum probability that an update changes the level
#' (\code{leave_mean}, \code{leave_max}: before its exact correction, and the
#' exact probability once the indicator fell back to exact updates), where
#' \code{run}, \code{process} and \code{serial} identify a record whose node
#' could not be named; with a bias indicator owned by the block,
#' \code{bias} per chain the proposals and acceptances of its label, Gaussian
#' family, slope and swap moves, the swaps skipped because their base point
#' was not representable (\code{swap_unrepresentable}) or because their proposal
#' did not reproduce them (\code{swap_irreproducible}), and their cross-family
#' evidence over the updates after adaptation, \code{bias_labels} the tally of those updates by the label
#' they end in, and \code{bias_sojourns} per chain the runs of the retained
#' draws of the indicator in the step-selection and the Gaussian families
#' (absent when the indicator is not monitored).
#' \code{BayesTools::bt_execution(fit$fit)$samplers} lists the assigned sampler
#' for each sampled node in the first worker, and
#' \code{BayesTools::bt_execution(fit$fit)$samplers_by_worker} records assignments when workers differ.
#' The probability report includes the requested spelling and the fitted trace key.
#' These settings and declarations carry over to
#' \code{update()}.
#'
#' Boolean options require scalar \code{TRUE} or \code{FALSE} values.
#' \code{max_cores} must be integer-like and at least 1;
#' \code{cluster_likelihood.n_gamma} must be integer-like and at least 3.
#' \code{native_threads} accepts \code{NA} or a positive integer.
#' \code{selection.coarse_min_acceptance} must be a number between 0 and 1.
#' Scale and alpha defaults must be finite positive numbers.
#'
#' @return `RoBMA.options()` invisibly returns a named list with all current
#' options after applying any changes. `RoBMA.get_option()` returns the current
#' value of the requested option.
#'
#' @export RoBMA.options
#' @export RoBMA.get_option
#' @name RoBMA_options
#' @aliases RoBMA_options RoBMA.options RoBMA.get_option
NULL


#' @rdname RoBMA_options
RoBMA.options    <- function(...) {

  opts <- list(...)

  if (length(opts) > 0 && (is.null(names(opts)) || any(names(opts) == ""))) {
    stop("All options must be named.", call. = FALSE)
  }

  option_names <- RoBMA.private[["option_names"]]

  if (length(opts) > 0 && anyDuplicated(names(opts))) {
    stop("Option names must be unique.", call. = FALSE)
  }

  # deprecation warnings wait until every option of the call is valid
  deprecations <- list()
  for (i in seq_along(opts)) {

    if (!names(opts)[i] %in% option_names) {
      stop(paste("Unmatched or ambiguous option '", names(opts)[i], "'", sep = ""), call. = FALSE)
    }

    opts[[i]] <- withCallingHandlers(
      .RoBMA_validate_option(names(opts)[i], opts[[i]]),
      RoBMA_deprecated = function(w) {
        deprecations[[length(deprecations) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
  }
  for (deprecation in deprecations) {
    warning(deprecation)
  }

  if (length(opts) > 0L && any(startsWith(names(opts), "selection.")) &&
      .selection_runtime_available() && !isTRUE(RoBMA.private[["selection_runtime_loading"]])) {
    options <- utils::modifyList(.RoBMA_current_options(), opts)
    capacity <- if ("selection.cache_max_bytes" %in% names(opts) ||
                    !isTRUE(RoBMA.private[["selection_runtime_initialized"]])) NULL else
      .Call("RoBMA_selnorm_cache_control", NULL, 0L, PACKAGE = "RoBMA")[["capacity_bytes"]]
    .selection_runtime_configure(.selection_runtime_settings(options, capacity))
  }
  if (length(opts) > 0L && "native_threads" %in% names(opts)) {
    .native_threads_configure(opts[["native_threads"]])
  }
  for (i in seq_along(opts)) {
    assign(names(opts)[i], opts[[i]], envir = RoBMA.private)
  }

  return(invisible(.RoBMA_current_options()))
}


# Push the native row-thread budget into the compiled batch kernels. The
# process-global value is only read between rows; ongoing calls are unaffected.
# Returns the budget it replaced (NULL without the native routines), so a
# scoped caller restores that value on exit instead of a fixed one.
.native_threads_configure <- function(threads) {

  if (!is.loaded("RoBMA_selnorm_set_native_threads", PACKAGE = "RoBMA")) {
    return(invisible(NULL))
  }
  if (length(threads) != 1L || is.na(threads)) {
    threads <- 1L
  }
  invisible(.Call("RoBMA_selnorm_set_native_threads", as.numeric(threads),
                  PACKAGE = "RoBMA"))
}


# Evaluate 'expr' with the native row-thread budget resolved for 'object' and
# put the previous budget back afterwards, whether or not 'expr' succeeds.
.with_native_threads <- function(object, expr) {

  previous <- .native_threads_configure(.resolve_native_threads(object))
  if (!is.null(previous)) {
    on.exit(.native_threads_configure(previous), add = TRUE)
  }

  expr
}


# The state of R's random-number stream: the RNG kind and '.Random.seed'
# (NULL before the stream is initialized).
.rng_state <- function() {

  list(
    kind = RNGkind(),
    seed = if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    }
  )
}


# Put back a state recorded by .rng_state().
.rng_state_restore <- function(state) {

  if (!identical(RNGkind(), state[["kind"]])) {
    do.call(RNGkind, as.list(state[["kind"]]))
  }
  if (!is.null(state[["seed"]])) {
    assign(".Random.seed", state[["seed"]], envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }

  invisible(NULL)
}


# Evaluate 'expr' and restore the caller's RNG kind and '.Random.seed'. The
# optional Box-Muller generator's hidden normal cache cannot be restored
# across reseeding, kind changes or normal draws. With 'initialize', a stream
# the caller has not initialized is seeded first, so that read-only stochastic
# summaries are repeatable.
.with_preserved_rng <- function(expr, initialize = TRUE) {

  state <- .rng_state()
  on.exit(.rng_state_restore(state), add = TRUE)
  if (initialize && is.null(state[["seed"]])) {
    set.seed(1L)
  }

  expr
}


# Resolve the native row-thread budget for a fitted object. An explicit
# 'native_threads' option always wins; otherwise models fitted in parallel
# inherit parallel row evaluation for their post-processing and models fitted
# sequentially stay single-threaded.
.resolve_native_threads <- function(object) {

  requested <- RoBMA.private[["native_threads"]]
  if (length(requested) == 1L && !is.na(requested)) {
    return(max(1L, as.integer(requested)))
  }
  fit_control <- if (!is.null(object) && !is.null(object[["fit_control"]])) {
    object[["fit_control"]]
  } else {
    NULL
  }
  if (isTRUE(fit_control[["parallel"]])) {
    return(max(1L, as.integer(RoBMA.private[["max_cores"]])))
  }
  return(1L)
}

#' @rdname RoBMA_options
RoBMA.get_option <- function(name) {

  if (!is.character(name) || length(name) != 1 || is.na(name)) {
    stop("Only 1 option can be retrieved at a time", call. = FALSE)
  }

  option_names <- RoBMA.private[["option_names"]]

  if (!name %in% option_names) {
    stop(paste("Unmatched or ambiguous option '", name, "'", sep = ""), call. = FALSE)
  }

  return(RoBMA.private[[name]])
}

RoBMA.private <- new.env()

.RoBMA_default_max_cores <- function() {

  cores <- parallel::detectCores(logical = TRUE)
  if (length(cores) != 1 || is.na(cores) || !is.finite(cores)) {
    return(1L)
  }

  return(max(1L, as.integer(cores) - 1L))
}


.RoBMA_default_native_threads <- function() {

  return(NA_integer_)
}


.RoBMA_check_option_threads <- function(value, name) {

  if (length(value) == 1L && is.na(value)) {
    return(NA_integer_)
  }
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != floor(value) ||
      value > .Machine$integer.max || value < 1L) {
    stop("Option '", name, "' must be NA or a positive integer.", call. = FALSE)
  }
  return(as.integer(value))
}

.RoBMA_check_option_bool <- function(value, name) {

  if (!is.logical(value) || length(value) != 1 || is.na(value)) {
    stop(paste0("Option '", name, "' must be TRUE or FALSE."), call. = FALSE)
  }

  return(value)
}

.RoBMA_check_option_int <- function(value, name, lower = -Inf) {

  if (!is.numeric(value) || length(value) != 1 || is.na(value) ||
      !is.finite(value) || value != floor(value) ||
      value > .Machine$integer.max || value < lower) {
    stop(paste0("Option '", name, "' must be an integer >= ", lower, "."), call. = FALSE)
  }

  return(as.integer(value))
}

.RoBMA_check_option_real <- function(value, name, lower = -Inf, allow_bound = TRUE) {

  if (!is.numeric(value) || length(value) != 1 || is.na(value) || !is.finite(value)) {
    stop(paste0("Option '", name, "' must be a finite number."), call. = FALSE)
  }

  below_bound <- if (allow_bound) value < lower else value <= lower
  if (below_bound) {
    bound_text <- if (allow_bound) " >= " else " > "
    stop(paste0("Option '", name, "' must be", bound_text, lower, "."), call. = FALSE)
  }

  return(as.numeric(value))
}

.RoBMA_check_option_unit <- function(value, name) {

  value <- .RoBMA_check_option_real(value, name, lower = 0)
  if (value > 1) {
    stop(paste0("Option '", name, "' must be <= 1."), call. = FALSE)
  }
  return(value)
}

.RoBMA_check_option_bytes <- function(value, name) {

  value <- .RoBMA_check_option_real(value, name, lower = 0)
  if (value != floor(value) || value > 2^53 - 1) {
    stop(paste0("Option '", name, "' must be a nonnegative whole number of bytes representable exactly in R."),
         call. = FALSE)
  }
  return(value)
}

.RoBMA_check_option_cache_bytes <- function(value, name) {

  if (identical(value, "auto")) return(value)
  return(.RoBMA_check_option_bytes(value, name))
}

# The values of 'selection.sampler', in tiers: the corrected selection sampler
# with the BayesTools samplers, the BayesTools samplers alone, and only the
# samplers JAGS assigns. The released values are deprecated aliases.
.selection_sampler_values <- c("slice.coarse", "slice", "jags.default")

.selection_sampler_deprecated <- c(
  coarse_corrected = "'selection.sampler = \"coarse_corrected\"' is deprecated; use \"slice.coarse\".",
  default          = paste0(
    "'selection.sampler = \"default\"' is deprecated and now means \"jags.default\" (only the samplers JAGS ",
    "assigns, as in RoBMA 4.1.1); use \"jags.default\", or \"slice\" to keep the gated and factor slice samplers.")
)

.RoBMA_check_option_sampler <- function(value, name) {

  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !value %in% c(.selection_sampler_values, names(.selection_sampler_deprecated))) {
    stop(paste0("Option '", name, "' must be 'slice.coarse', 'slice' or 'jags.default'."), call. = FALSE)
  }
  # the bare value: a name or other attribute must not change how it is read
  value <- as.vector(value, mode = "character")
  if (value %in% names(.selection_sampler_deprecated)) {
    warning(structure(
      list(message = .selection_sampler_deprecated[[value]], call = NULL),
      class = c("RoBMA_deprecated_option_value", "RoBMA_deprecated", "deprecatedWarning",
                "warning", "condition")
    ))
    value <- c(coarse_corrected = "slice.coarse", default = "jags.default")[[value]]
  }
  return(value)
}

.RoBMA_check_option_joint_sampler <- function(value, name) {

  choices <- c("auto", "off", "bias", "gaussian", "location", "clustered", "clustered.scale")
  if (!is.character(value) || length(value) != 1L || !value %in% choices) {
    stop("Option '", name, "' must be ", paste0("'", choices, "'", collapse = ", "), ".",
         call. = FALSE)
  }
  return(as.vector(value, mode = "character"))
}

.RoBMA_check_option_sampler_probabilities <- function(value, name) {

  if (!is.character(value) || !is.null(dim(value)) || anyNA(value) ||
      any(!nzchar(value)) || anyDuplicated(value)) {
    stop("Option '", name, "' must be a character vector of distinct JAGS indicator node names.",
         call. = FALSE)
  }
  return(as.vector(value, mode = "character"))
}

# Whether a 'selection.sampler' value, current or frozen in a fit, turns the
# corrected selection sampler on. Frozen settings keep the value they were
# fitted with: "coarse_corrected" (corrected) and "default" (not corrected) of
# earlier versions are read as they were meant then, without a warning.
.selection_sampler_corrected <- function(sampler) {

  return(isTRUE(sampler %in% c("slice.coarse", "coarse_corrected")))
}


.RoBMA_check_option_worker_output <- function(value, name) {

  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    stop(paste0("Option '", name, "' must be a file path or an empty string."), call. = FALSE)
  }
  return(value)
}

.RoBMA_check_option_coarse_grid <- function(value, name) {

  keys <- c("mean", "variance", "log_weight")
  if (!is.numeric(value) || length(value) != 3L ||
      anyDuplicated(names(value)) || !setequal(names(value), keys) ||
      any(!is.finite(value)) || any(value < 0)) {
    stop(paste0("Option '", name,
      "' must contain finite nonnegative 'mean', 'variance', and 'log_weight' steps."),
      call. = FALSE)
  }
  return(stats::setNames(as.numeric(value[keys]), keys))
}

.RoBMA_option_schema <- list(
  "max_cores" = list(
    default  = .RoBMA_default_max_cores,
    validate = function(value, name) .RoBMA_check_option_int(value, name, lower = 1L)
  ),
  "native_threads" = list(
    default  = .RoBMA_default_native_threads,
    validate = .RoBMA_check_option_threads
  ),
  "check_scaling" = list(
    default  = TRUE,
    validate = .RoBMA_check_option_bool
  ),
  "silent" = list(
    default  = FALSE,
    validate = .RoBMA_check_option_bool
  ),
  "jags.worker_output" = list(
    default  = "",
    validate = .RoBMA_check_option_worker_output
  ),
  "autocompute.loo" = list(
    default  = FALSE,
    validate = .RoBMA_check_option_bool
  ),
  "autocompute.waic" = list(
    default  = FALSE,
    validate = .RoBMA_check_option_bool
  ),
  "autocompute.marglik" = list(
    default  = FALSE,
    validate = .RoBMA_check_option_bool
  ),
  "cluster_likelihood.n_gamma" = list(
    default  = 15L,
    validate = function(value, name) .RoBMA_check_option_int(value, name, lower = 3L)
  ),
  "selection.cache_max_bytes" = list(
    default  = "auto",
    validate = .RoBMA_check_option_cache_bytes
  ),
  "selection.cache_retain" = list(
    default  = FALSE,
    validate = .RoBMA_check_option_bool
  ),
  "selection.sampler" = list(
    default  = "slice.coarse",
    validate = .RoBMA_check_option_sampler
  ),
  "selection.coarse_min_acceptance" = list(
    default  = 0.90,
    validate = .RoBMA_check_option_unit
  ),
  "selection.coarse_grid" = list(
    default  = c(mean = .05, variance = .05, log_weight = .01),
    validate = .RoBMA_check_option_coarse_grid
  ),
  "selection.coarse_max_rules" = list(
    default  = 3L,
    validate = function(value, name) .RoBMA_check_option_int(value, name, lower = 3L)
  ),
  "sampler.gates" = list(
    default  = TRUE,
    validate = .RoBMA_check_option_bool
  ),
  "sampler.blocks" = list(
    default  = TRUE,
    validate = .RoBMA_check_option_bool
  ),
  "sampler.joint" = list(
    default  = "auto",
    validate = .RoBMA_check_option_joint_sampler
  ),
  "sampler.nested.weights" = list(
    default  = TRUE,
    validate = .RoBMA_check_option_bool
  ),
  "sampler.probabilities" = list(
    default  = character(),
    validate = .RoBMA_check_option_sampler_probabilities
  ),
  "default_UISD.effect" = list(
    default  = 1/2,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_UISD.heterogeneity" = list(
    default  = 1/4,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_UISD.mods" = list(
    default  = 1/4,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_UISD.scale" = list(
    default  = 1/2,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_lograte.sd" = list(
    default  = 1,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_informed_priors.mods" = list(
    default  = 1/2,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_informed_priors.scale" = list(
    default  = 1/2,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_bias_weightfunction.alpha" = list(
    default  = 1,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_bias_PET.scale" = list(
    default  = 1,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  ),
  "default_bias_PEESE.scale" = list(
    default  = 5,
    validate = function(value, name) .RoBMA_check_option_real(value, name, lower = 0, allow_bound = FALSE)
  )
)

assign("option_names", names(.RoBMA_option_schema), envir = RoBMA.private)

for (option_name in names(.RoBMA_option_schema)) {

  default <- .RoBMA_option_schema[[option_name]][["default"]]
  value   <- if (is.function(default)) default() else default
  assign(option_name, value, envir = RoBMA.private)
}

.RoBMA_validate_option <- function(name, value) {

  validator <- .RoBMA_option_schema[[name]][["validate"]]
  return(validator(value, name))
}


.RoBMA_current_options <- function() {

  option_names <- RoBMA.private[["option_names"]]
  out          <- mget(option_names, envir = RoBMA.private, inherits = FALSE)

  return(out)
}


# check and fix number of threads (sometimes bugs out during installation)
.check_max_cores <- function() {

  max_cores <- .RoBMA_default_max_cores()
  if (RoBMA.private$max_cores > max_cores || RoBMA.private$max_cores < 1) {
    RoBMA.options(max_cores = max_cores)
  }
}


#' @title Control MCMC fitting process
#'
#' @description \code{set_autofit_control} and \code{set_convergence_checks} control settings for the
#' autofit process of the MCMC JAGS sampler and specify termination criteria and convergence checks.
#'
#' @param max_Rhat maximum value of the R-hat diagnostic.
#' Defaults to \code{1.05}.
#' @param min_ESS minimum estimated sample size.
#' Defaults to \code{500}.
#' @param max_error maximum value of the MCMC error.
#' Defaults to \code{NULL}. Be aware that PEESE publication bias
#' adjustment can have estimates on different scale than the rest of
#' the output, resulting in relatively large max MCMC error.
#' @param max_SD_error maximum value of the proportion of MCMC error
#' of the estimated SD of the parameter.
#' Defaults to \code{NULL}.
#' @param check_indicators whether model indicator variables should be included
#' in convergence checks. Binary indicators are checked as state occupancies
#' and categorical indicators are checked separately for every observed state.
#' Eligible indicators remain included when \code{monitor} selects a narrower
#' parameter set; auxiliary inclusion-probability coordinates remain excluded
#' unless requested explicitly.
#' Defaults to \code{FALSE}.
#' @param monitor optional character vector selecting the parameters used for
#' convergence checks. A base name selects all indexed elements. Defaults to
#' \code{NULL}, which checks every eligible parameter.
#' @param allow_not_assessable whether requested sampled parameters with
#' undefined diagnostics may be ignored by the convergence checks. Defaults to
#' \code{FALSE}, with which the fitted model reports the parameters whose
#' diagnostics are not assessable. Automatic fitting does not extend a model
#' for diagnostics that cannot be assessed from the samples available at a
#' check (a mixture component or indicator state that no chain has visited,
#' samples that are constant), so a parameter that only more samples would
#' reveal is not waited for; every diagnostic that can be assessed still
#' extends the model.
#' @param max_time list with the time and unit specifying the maximum
#' autofitting process per model. Passed to \link[base]{difftime} function
#' (possible units are \code{"secs"}, \code{"mins"}, \code{"hours"},
#' \code{"days"}, and \code{"weeks"}).
#' Defaults to \code{list(time = 60, unit = "mins")}.
#' @param sample_extend number of samples per chain by which each automatic
#' extension extends the fit when the criteria are not satisfied, or
#' \code{"auto"} (the default) to size each extension from the convergence
#' check that failed: BayesTools projects the additional draws that the
#' parameter furthest from its criteria needs (from its ESS and MCMC errors,
#' and at least as many draws again for an R-hat above \code{max_Rhat};
#' diagnostics that are not assessable add nothing) and adds a tenth,
#' rounded up to a multiple of 100; the extension is then at most twice the
#' current draws per chain (rounded down to a multiple of 100), at least
#' 1000, and at most the draws
#' per chain that the time left under \code{max_time} allows at the rate
#' observed so far, including adaptation and burn-in (rounded down to a
#' multiple of 100; automatic fitting stops when that is below 100). Without
#' \code{max_time}, each extension of a model that cannot converge
#' multiplies the draws per chain by about 2.1 (a failed R-hat) and up to 3
#' (large ESS or error deficits), up to \code{max_extend}. See
#' \code{autofit_control} in \code{\link[BayesTools]{JAGS_fit}}.
#' @param restarts number of times new initial values should be generated in case a
#' model fails to initialize. Defaults to \code{10}.
#' @param max_extend number of times after which the automatic fitting function is stopped.
#' Defaults to \code{10}.
#' @param burnin_max_Rhat threshold of the readiness check between burn-in and
#' sampling. Defaults to \code{"auto"}, which is \code{1.7 + 0.9 / chains}
#' (\code{2.15} for two chains, \code{2} for three, \code{1.925} for four); a
#' number fixes the threshold and \code{NULL} turns the check off. The check
#' runs, also with \code{autofit = FALSE}, in the initial fit of a model (not
#' when \code{update()} extends the chains, nor in the automatic extensions
#' after sampling)
#' when there are at least two chains, the block of the last
#' \code{min(burnin_extend, burnin)} samples of burn-in, taken
#' every \code{thin} iterations as in sampling, has at least 100 samples, and
#' JAGS assigns the model a sampler. The iterations of the block run with the
#' monitors on and their samples are checked and then dropped: the chains are
#' ready when the
#' split-chain R-hat point estimate (each chain's block split into halves) is at
#' most \code{burnin_max_Rhat} for every parameter of the convergence check
#' (\code{monitor}, \code{check_indicators}). With \code{autofit}, burn-in of
#' chains that are not ready is extended by blocks of \code{burnin_extend}
#' samples (\code{burnin_extend * thin} iterations) until they are,
#' \code{burnin_max_extend} blocks were added, or
#' \code{max_time} is exceeded; without it, burn-in is kept. Chains that are
#' still not ready start sampling, and a warning is issued once that sampling
#' has finished (an attempt that is restarted warns nothing). In a model to
#' which JAGS assigns no sampler, whose chains cannot disagree, burn-in runs as
#' with the check off. A fit whose chains are ready
#' at once has the draws it would have with the check off, unless a monitored
#' node has no observed descendants (see \code{autofit_control} in
#' \code{\link[BayesTools]{JAGS_fit}}). The automatic value falls with the
#' number of chains: for chains that agree but are autocorrelated, the
#' split-chain R-hat has the same typical value for any number of chains but
#' varies less the more chains are run, so a threshold that falls with the
#' number of chains keeps false alarms from becoming more frequent with them
#' and keeps part of the sensitivity to one deviating chain that a fixed value
#' loses. A slowly mixing model can exceed the threshold although its chains
#' agree, because the statistic grows with the autocorrelation of the block's
#' samples; a larger \code{thin} then helps when more widely spaced samples are
#' less correlated, while more burn-in is the remedy for chains that have not
#' yet reached the same region. With \code{burnin} below 100 the check does
#' not run, and with \code{burnin} at most \code{burnin_extend} it checks the
#' whole burn-in (\code{burnin} counts samples at the fit's thinning, see
#' \code{\link{fitting_specification}}). When the
#' warning appears for chains that started in different components (for
#' example of the publication-bias mixture), a longer adaptation (such as
#' \code{adapt = 5000}) resolves it sooner than more burn-in alone.
#' @param burnin_extend number of final burn-in samples, taken every
#' \code{thin} iterations, that the readiness check assesses, and of each
#' extension of burn-in (\code{burnin_extend * thin} iterations); at least
#' \code{100}. Defaults to \code{500}.
#' @param burnin_max_extend largest number of extensions of burn-in, with
#' \code{autofit} only. Defaults to \code{10}.
#'
#' @details
#' \code{set_autofit_control} controls the automatic model fitting process, determining when to
#' stop iterating based on convergence criteria. \code{set_convergence_checks} sets thresholds
#' for determining whether a model has converged adequately.
#'
#' The autofit control manages computational resources by setting maximum time limits and
#' determining how many additional samples to draw if convergence criteria are not met.
#' Automatic fitting stops once every diagnostic that can be assessed from the
#' samples available at a check meets its criterion, also when other
#' diagnostics are not assessable then, or at \code{max_time} or
#' \code{max_extend}; \code{set_convergence_checks(allow_not_assessable = )}
#' decides whether the fitted model reports the parameters whose diagnostics
#' are not assessable.
#' The convergence checks determine the quality standards that fitted models must meet.
#' Autofit thresholds \code{max_Rhat}, \code{min_ESS}, \code{max_error},
#' \code{max_SD_error}, \code{max_time}, \code{restarts}, \code{max_extend},
#' and \code{burnin_max_Rhat} can be set to \code{NULL}; \code{sample_extend}
#' must be a positive integer or \code{"auto"}, and \code{burnin_max_Rhat} a
#' finite number of at least 1 or \code{"auto"}. The routing controls are delegated to
#' \code{BayesTools::JAGS_check_convergence()}.
#' Thresholds can be disabled with \code{NULL}; otherwise \code{max_Rhat} must be
#' at least 1, \code{min_ESS} and \code{max_error} must be nonnegative, and
#' \code{max_SD_error} must be between 0 and 1.
#'
#' @examples
#' # Set custom autofit control with shorter time limit
#' autofit_ctrl <- set_autofit_control(
#'   max_time = list(time = 30, unit = "mins"),
#'   sample_extend = 2000
#' )
#'
#' # Set custom convergence checks with stricter criteria
#' conv_checks <- set_convergence_checks(
#'   max_Rhat = 1.01,
#'   min_ESS = 1000
#' )
#'
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit <- RoBMA(
#'     yi                 = yi,
#'     vi                 = vi,
#'     data               = dat.lehmann2018,
#'     measure            = "SMD",
#'     autofit_control    = autofit_ctrl,
#'     convergence_checks = conv_checks
#'   )
#' }
#' }
#'
#' @return \code{set_autofit_control} returns a list of autofit control settings
#' including \code{max_Rhat}, \code{min_ESS}, \code{max_error},
#' \code{max_SD_error}, \code{max_time}, \code{sample_extend},
#' \code{restarts}, \code{max_extend}, \code{check_indicators},
#' \code{monitor}, \code{burnin_max_Rhat}, \code{burnin_extend}, and
#' \code{burnin_max_extend}.
#' \code{set_convergence_checks} returns a list with convergence thresholds
#' \code{max_Rhat}, \code{min_ESS}, \code{max_error}, \code{max_SD_error},
#' \code{check_indicators}, \code{monitor}, and
#' \code{allow_not_assessable}.
#'
#' @export set_autofit_control
#' @export set_convergence_checks
#' @name RoBMA_control
#' @aliases set_autofit_control set_convergence_checks
#'
#' @seealso [RoBMA()]
NULL

#' @rdname RoBMA_control
set_autofit_control     <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL, max_time = list(time = 60, unit = "mins"), sample_extend = "auto", restarts = 10, max_extend = 10, check_indicators = FALSE, monitor = NULL, burnin_max_Rhat = "auto", burnin_extend = 500, burnin_max_extend = 10){

  # list() keeps an explicit NULL 'burnin_max_Rhat', which turns the readiness
  # check off; BayesTools gives an omitted element its default
  autofit_settings <- list(
    max_Rhat          = max_Rhat,
    min_ESS           = min_ESS,
    max_error         = max_error,
    max_SD_error      = max_SD_error,
    max_time          = max_time,
    sample_extend     = sample_extend,
    restarts          = restarts,
    max_extend        = max_extend,
    check_indicators  = check_indicators,
    monitor           = monitor,
    burnin_max_Rhat   = burnin_max_Rhat,
    burnin_extend     = burnin_extend,
    burnin_max_extend = burnin_max_extend
  )
  autofit_settings <- BayesTools::JAGS_check_and_list_autofit_settings(autofit_settings, call = "Checking 'autofit_control':\n\t")

  return(autofit_settings)
}
#' @rdname RoBMA_control
set_convergence_checks  <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL, check_indicators = FALSE, monitor = NULL, allow_not_assessable = FALSE){

  convergence_checks <- list(
    max_Rhat     = max_Rhat,
    min_ESS      = min_ESS,
    max_error    = max_error,
    max_SD_error         = max_SD_error,
    check_indicators     = check_indicators,
    monitor              = monitor,
    allow_not_assessable = allow_not_assessable
  )
  # allows NULL arguments so it can be used in this way too
  convergence_checks <- .check_and_list_convergence_checks(convergence_checks)

  return(convergence_checks)
}


# Internal control parameter update functions:
# Purpose: Merge user-specified parameters with existing control settings
# Used for updating model fitting, convergence checking, and autofit parameters
# LLM Note: These functions implement parameter inheritance for model updates

# Update MCMC fitting control parameters:
# Handles chains, adaptation, burnin, sampling parameters for JAGS
.update_fit_control     <- function(old_fit_control, chains, adapt, burnin, sample, thin, autofit, parallel, cores, silent, seed){

  if(is.null(chains)){
    chains <- old_fit_control[["chains"]]
  }
  if(is.null(adapt)){
    adapt  <- old_fit_control[["adapt"]]
  }
  if(is.null(burnin)){
    burnin <- old_fit_control[["burnin"]]
  }
  if(is.null(sample)){
    sample <- old_fit_control[["sample"]]
  }
  if(is.null(thin)){
    thin  <- old_fit_control[["thin"]]
  }
  if(is.null(autofit)){
    autofit  <- old_fit_control[["autofit"]]
  }
  if(is.null(parallel)){
    parallel <- old_fit_control[["parallel"]]
  }
  if(is.null(cores)){
    cores <- old_fit_control[["cores"]]
  }
  if(is.null(silent)){
    silent <- old_fit_control[["silent"]]
  }
  if(is.null(seed)){
    seed   <- old_fit_control[["seed"]]
  }

  new_fit_control <- BayesTools::JAGS_check_and_list_fit_settings(chains = chains, adapt = adapt, burnin = burnin, sample = sample, thin = thin, autofit = autofit, parallel = parallel, cores = cores, silent = silent, seed = seed)

  return(new_fit_control)
}
.update_autofit_control <- function(old_autofit_control, autofit_control){

  # the caller's elements must be settings of this control; the stored control
  # is rebuilt below, which drops what earlier versions stored in it
  .check_control_names(autofit_control, "autofit_control", set_autofit_control)

  if("max_Rhat" %in% names(autofit_control)){
    max_Rhat <- autofit_control[["max_Rhat"]]
  }else{
    max_Rhat <- old_autofit_control[["max_Rhat"]]
  }
  if("min_ESS" %in% names(autofit_control)){
    min_ESS <- autofit_control[["min_ESS"]]
  }else{
    min_ESS <- old_autofit_control[["min_ESS"]]
  }
  if("max_error" %in% names(autofit_control)){
    max_error <- autofit_control[["max_error"]]
  }else{
    max_error <- old_autofit_control[["max_error"]]
  }
  if("max_SD_error" %in% names(autofit_control)){
    max_SD_error <- autofit_control[["max_SD_error"]]
  }else{
    max_SD_error <- old_autofit_control[["max_SD_error"]]
  }
  if("max_time" %in% names(autofit_control)){
    max_time <- autofit_control[["max_time"]]
  }else{
    max_time <- old_autofit_control[["max_time"]]
  }
  if(!is.null(autofit_control[["sample_extend"]])){
    sample_extend <- autofit_control[["sample_extend"]]
  }else{
    sample_extend <- old_autofit_control[["sample_extend"]]
  }
  if("restarts" %in% names(autofit_control)){
    restarts <- autofit_control[["restarts"]]
  }else{
    restarts <- old_autofit_control[["restarts"]]
  }
  if("max_extend" %in% names(autofit_control)){
    max_extend <- autofit_control[["max_extend"]]
  }else{
    max_extend <- old_autofit_control[["max_extend"]]
  }

  check_indicators <- if(!is.null(autofit_control[["check_indicators"]])) {
    autofit_control[["check_indicators"]]
  } else if(is.null(old_autofit_control[["check_indicators"]])) {
    FALSE
  } else {
    isTRUE(old_autofit_control[["check_indicators"]])
  }
  monitor <- if("monitor" %in% names(autofit_control)) {
    autofit_control[["monitor"]]
  } else {
    old_autofit_control[["monitor"]]
  }

  # The readiness settings, also an explicit NULL 'burnin_max_Rhat' (check
  # off); settings that neither control holds (fits stored before they
  # existed) take the defaults of set_autofit_control().
  burnin_settings <- list()
  for (name in c("burnin_max_Rhat", "burnin_extend", "burnin_max_extend")) {
    if (name %in% names(autofit_control)) {
      burnin_settings[name] <- list(autofit_control[[name]])
    } else if (name %in% names(old_autofit_control)) {
      burnin_settings[name] <- list(old_autofit_control[[name]])
    }
  }

  # the control is rebuilt from its current elements, so the
  # 'allow_not_assessable' that fits of RoBMA 4.1.1 store is dropped
  new_autofit_control <- do.call(set_autofit_control, c(list(max_Rhat = max_Rhat, min_ESS = min_ESS, max_error = max_error, max_SD_error = max_SD_error, max_time = max_time, sample_extend = sample_extend, restarts = restarts, max_extend = max_extend, check_indicators = check_indicators, monitor = monitor), burnin_settings))
  new_autofit_control <- BayesTools::JAGS_check_and_list_autofit_settings(autofit_control = new_autofit_control)

  return(new_autofit_control)
}
.update_convergence_checks <- function(old_convergence_checks, convergence_checks){

  .check_control_names(convergence_checks, "convergence_checks", set_convergence_checks)

  if("max_Rhat" %in% names(convergence_checks)){
    max_Rhat <- convergence_checks[["max_Rhat"]]
  }else{
    max_Rhat <- old_convergence_checks[["max_Rhat"]]
  }
  if("min_ESS" %in% names(convergence_checks)){
    min_ESS <- convergence_checks[["min_ESS"]]
  }else{
    min_ESS <- old_convergence_checks[["min_ESS"]]
  }
  if("max_error" %in% names(convergence_checks)){
    max_error <- convergence_checks[["max_error"]]
  }else{
    max_error <- old_convergence_checks[["max_error"]]
  }
  if("max_SD_error" %in% names(convergence_checks)){
    max_SD_error <- convergence_checks[["max_SD_error"]]
  }else{
    max_SD_error <- old_convergence_checks[["max_SD_error"]]
  }
  check_indicators <- if(!is.null(convergence_checks[["check_indicators"]])) {
    convergence_checks[["check_indicators"]]
  } else if(is.null(old_convergence_checks[["check_indicators"]])) {
    FALSE
  } else {
    isTRUE(old_convergence_checks[["check_indicators"]])
  }
  monitor <- if("monitor" %in% names(convergence_checks)) {
    convergence_checks[["monitor"]]
  } else {
    old_convergence_checks[["monitor"]]
  }
  allow_not_assessable <- if(!is.null(convergence_checks[["allow_not_assessable"]])) {
    convergence_checks[["allow_not_assessable"]]
  } else {
    isTRUE(old_convergence_checks[["allow_not_assessable"]])
  }
  new_convergence_checks <- set_convergence_checks(max_Rhat = max_Rhat, min_ESS = min_ESS, max_error = max_error, max_SD_error = max_SD_error, check_indicators = check_indicators, monitor = monitor, allow_not_assessable = allow_not_assessable)
  new_convergence_checks <- .check_and_list_convergence_checks(new_convergence_checks)

  return(new_convergence_checks)
}


# Elements that a control does not have (the arguments of its setter) are
# refused, not ignored or misrouted: BayesTools' validator of the convergence
# checks also accepts the autofit-only settings.
.check_control_names <- function(control, name, setter){

  .check_control_named(control, name)
  BayesTools::check_list(control, name, check_names = names(formals(setter)), allow_NULL = TRUE,
                         call = paste0("Checking '", name, "':\n\t"))
}

# Every element of a control list needs its own name: an unnamed element would
# be dropped and a repeated one would silently lose all but its first value.
.check_control_named <- function(control, name){

  if (!is.list(control) || length(control) == 0L) {
    return(invisible(NULL))
  }
  element_names <- names(control)
  if (is.null(element_names) || anyNA(element_names) || !all(nzchar(element_names))) {
    stop("Checking '", name, "':\n\tEvery element of the '", name, "' argument must be named.", call. = FALSE)
  }
  repeated <- unique(element_names[duplicated(element_names)])
  if (length(repeated) > 0L) {
    stop("Checking '", name, "':\n\tThe '", name, "' argument sets '", paste0(repeated, collapse = "', '"),
         "' more than once.", call. = FALSE)
  }

  return(invisible(NULL))
}

.check_and_list_convergence_checks <- function(convergence_checks){

  .check_control_names(convergence_checks, "convergence_checks", set_convergence_checks)
  call <- "Checking 'convergence_checks':\n\t"
  # 'allow_not_assessable' is an argument of BayesTools::JAGS_check_convergence()
  # but not an element of BayesTools' autofit settings, which check the others
  allow_not_assessable <- FALSE
  if(is.list(convergence_checks) && "allow_not_assessable" %in% names(convergence_checks)){
    if(!is.null(convergence_checks[["allow_not_assessable"]])){
      allow_not_assessable <- convergence_checks[["allow_not_assessable"]]
    }
    convergence_checks <- convergence_checks[names(convergence_checks) != "allow_not_assessable"]
    # a list that held nothing else
    if(length(convergence_checks) == 0L){
      convergence_checks <- list(check_indicators = FALSE)
    }
  }
  convergence_checks <- BayesTools::JAGS_check_and_list_autofit_settings(convergence_checks, skip_sample_extend = TRUE, call = call)
  BayesTools::check_bool(allow_not_assessable, "allow_not_assessable", allow_NA = FALSE, call = call)
  convergence_checks[["allow_not_assessable"]] <- allow_not_assessable

  return(convergence_checks)
}

# Apply shared metafor-style defaults for observed-study point markers.
.plot_point_style_defaults <- function(dots) {

  if (is.null(dots[["pch"]]))  dots[["pch"]]  <- 21
  if (is.null(dots[["col"]]))  dots[["col"]]  <- "black"
  if (is.null(dots[["bg"]]))   dots[["bg"]]   <- "#A6A6A6"
  if (is.null(dots[["cex"]]))  dots[["cex"]]  <- 1
  if (is.null(dots[["size"]])) dots[["size"]] <- 2

  return(dots)
}

.normalize_max_samples <- function(max_samples, argument = "max_samples",
                                   minimum = 10L) {

  valid <- is.numeric(max_samples) &&
    length(max_samples) == 1L &&
    !is.na(max_samples) &&
    max_samples > 0

  if (!valid || (!is.infinite(max_samples) && max_samples != floor(max_samples))) {
    stop("'", argument, "' must be a single positive integer or Inf.", call. = FALSE)
  }

  if (!is.infinite(max_samples) && max_samples < minimum) {
    stop("'", argument, "' must be at least ", minimum, ".", call. = FALSE)
  }

  if (is.infinite(max_samples)) {
    return(Inf)
  }

  return(as.integer(max_samples))
}

.thin_sample_rows <- function(n_samples, max_samples) {

  if (is.infinite(max_samples) || n_samples <= max_samples) {
    return(NULL)
  }

  return(unique(round(seq(
    from       = 1,
    to         = n_samples,
    length.out = as.integer(max_samples)
  ))))
}

.nested_srs_rows <- function(rows, max_samples) {

  if (length(rows) <= max_samples) {
    return(rows)
  }

  positions <- seq_along(rows)
  seed <- sum(
    (as.double(rows) %% 104729) * ((positions %% 997) + 1)
  )
  seed <- as.integer(seed %% (.Machine$integer.max - 1)) + 1L

  selected <- .with_preserved_rng({
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    permutation <- sample.int(length(rows), length(rows), replace = FALSE)
    sort(permutation[seq_len(as.integer(max_samples))])
  })

  return(rows[selected])
}

.check_plot_numeric <- function(x, argument, check_length = NULL,
                                lower = -Inf, upper = Inf,
                                allow_null = TRUE) {

  if (is.null(x)) {
    if (allow_null) {
      return(invisible(TRUE))
    }
    stop("'", argument, "' must not be NULL.", call. = FALSE)
  }

  if (!is.numeric(x) || length(x) == 0L || anyNA(x) || any(!is.finite(x))) {
    stop("'", argument, "' must be a finite numeric vector.", call. = FALSE)
  }
  if (!is.null(check_length) && length(x) != check_length) {
    stop("'", argument, "' must have length ", check_length, ".", call. = FALSE)
  }
  if (any(x < lower) || any(x > upper)) {
    stop("'", argument, "' must be between ", lower, " and ", upper, ".", call. = FALSE)
  }

  return(invisible(TRUE))
}

.check_plot_limits <- function(x, argument) {

  .check_plot_numeric(x, argument, check_length = 2, allow_null = TRUE)
  if (is.null(x)) {
    return(invisible(TRUE))
  }
  if (x[1] >= x[2]) {
    stop("'", argument, "' must be an increasing numeric vector of length 2.", call. = FALSE)
  }

  return(invisible(TRUE))
}

.check_plot_label <- function(x, argument) {

  if (is.null(x)) {
    return(invisible(TRUE))
  }
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    return(invisible(TRUE))
  }
  if (is.expression(x) && length(x) == 1L) {
    return(invisible(TRUE))
  }

  stop("'", argument, "' must be a single character string or expression.", call. = FALSE)
}

.check_plot_function <- function(x, argument) {

  if (!is.null(x) && !is.function(x)) {
    stop("'", argument, "' must be a function or NULL.", call. = FALSE)
  }

  return(invisible(TRUE))
}

.check_plot_list <- function(x, argument) {

  if (!is.null(x) && !is.list(x)) {
    stop("'", argument, "' must be a list or NULL.", call. = FALSE)
  }

  return(invisible(TRUE))
}

.check_plot_positive_scalar <- function(x, argument, allow_zero = FALSE) {

  .check_plot_numeric(x, argument, check_length = 1, lower = 0, allow_null = FALSE)
  if (!allow_zero && x <= 0) {
    stop("'", argument, "' must be positive.", call. = FALSE)
  }

  return(invisible(TRUE))
}

# New posterior draws of the same quantity as the BayesTools draws 'draws',
# holding 'values' instead: the class and the public draw metadata of 'draws'
# are carried over. Replacing the values of the draws in place would leave
# metadata describing the old values, which BayesTools rejects as stale.
.brma_draws_with_values <- function(draws, values) {

  fields <- c(
    "support", "atoms", "undefined_draws", "prior_density", "prior_densities",
    "prior_context", "condition", "linear_weights", "quantities", "measure_unavailable"
  )
  metadata <- stats::setNames(lapply(fields, function(field) {
    BayesTools::posterior_metadata(draws, field)
  }), fields)
  if (length(values) != length(draws)) {
    stop("Replacement draws differ in length from the draws they replace.",
         call. = FALSE)
  }

  out <- as.numeric(values)
  class(out) <- class(draws)
  for (field in fields[!vapply(metadata, is.null, logical(1))]) {
    BayesTools::posterior_metadata(out, field) <- metadata[[field]]
  }

  return(out)
}
