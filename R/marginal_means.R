# ============================================================================ #
# brma.marginal_means.R
# ============================================================================ #
#
# Estimated marginal means for brma objects with moderators.
#
# The expensive computation is delegated to BayesTools::as_marginal_inference()
# and stored in a small RoBMA-side result object. Summary and plot methods only
# format or render the stored BayesTools marginal-inference object.
#
# ============================================================================ #


#' @title Estimated Marginal Means
#'
#' @description S3 generic for estimated marginal means. The \code{brma}
#' method works with fitted moderator models and stores the BayesTools
#' marginal-inference object for \code{summary()} and \code{plot()}.
#'
#' @param object a fitted model object.
#' @param ... additional arguments passed to methods.
#'
#' @return A method-specific estimated marginal means object.
#'
#' @seealso [summary()], [plot()], [summary.brma()], [regplot()]
#' @export
marginal_means <- BayesTools::marginal_means


#' @title Estimated Marginal Means for brma Objects
#'
#' @description Computes estimated marginal means for a fitted \code{brma}
#' object with moderators using \code{BayesTools::as_marginal_inference()}.
#' Alternative-conditioned marginal means condition on the union of every
#' nonzero formula coefficient contributing to the corresponding output cell.
#' A location intercept fixed at zero is omitted whenever moderators are
#' present.
#'
#' @param object a fitted \code{brma} object with moderators.
#' @param null_hypothesis point null hypothesis used for inclusion Bayes
#' factors, specified on the fitted linear-predictor scale. Defaults to
#' \code{0}. This remains on the fitted scale when \code{output_measure} or
#' \code{transform} changes the displayed scale. A marginal mean whose
#' Savage-Dickey Bayes factor at the null hypothesis is undefined (BayesTools
#' refuses it with a condition of class \code{BayesTools_hypothesis_ordinate}:
#' its posterior has a point mass at the null, or its prior density there is a
#' point mass, zero (for example a null outside a truncated prior), infinite,
#' undefined, or without an exact value) has an \code{NA} inclusion Bayes
#' factor, whose reason the summary prints below the table; the other marginal
#' means are computed. A point hypothesis on that mean with [hypothesis()]
#' stops with the BayesTools class.
#' Declared unavailable formula measures (class
#' \code{BayesTools_formula_measure_unavailable}) likewise give an \code{NA}
#' row with the original reason, while available siblings are computed.
#' @param normal_approximation whether the prior and posterior density at the
#' null hypothesis should be approximated with a normal distribution (the
#' BayesTools normal approximation of the Savage-Dickey density ratio) instead
#' of a kernel density estimate. Defaults to \code{FALSE}. It requires
#' \code{density_method = "KDE"}.
#' @param n_samples number of samples/grid points used by BayesTools for
#' marginal prior densities. Defaults to \code{10000}.
#' @param bf whether inclusion Bayes factors should be shown by default in
#' summaries. Defaults to \code{TRUE} for RoBMA/BMA objects and \code{FALSE}
#' for single-model \code{brma} objects. With qCMDE/IWMDE, setting
#' \code{bf = FALSE} also skips point-ordinate precomputation; point hypotheses
#' can still compute requested ordinates on demand.
#' With KDE, \code{summary(..., bf = TRUE)} computes previously skipped
#' inclusion Bayes factors from the stored conditional marginal posteriors.
#' @param density_method posterior density method. \code{"KDE"} uses the
#' standard BayesTools kernel density estimate. \code{"qCMDE"} attaches RoBMA
#' row-normalized q-grid conditional densities. \code{"IWMDE"} attaches
#' Chen-style moment-matched IWMDE densities for plotting. RoBMA stores
#' separate precomputed posterior ordinates at \code{null_hypothesis}; these
#' ordinates do not alter the plotting grid. qCMDE is preferred when its
#' additional normalization cost is acceptable; IWMDE can be faster but is
#' more sensitive to its fitted conditional weights. Matching is
#' case-insensitive. Selected weightfunction models near zero cumulative ordered
#' effects can take more than 10 minutes with qCMDE or IWMDE. Ordered effects use
#' normalized conditional-source
#' contributions for both methods, with their respective row budgets; regular
#' exact offsets can require positive conditional blocks. Their numerical
#' proof is reported separately from the chain MCSE. When an ordinate is used for a Bayes factor,
#' \code{BF_error} is a conditional Monte Carlo error estimate. It excludes
#' uncertainty in the prior ordinate and, for IWMDE, uncertainty from estimating
#' the conditional weight function. Use \code{density_diagnostics()} on a
#' subsequent \code{hypothesis()} result to inspect the ordinate diagnostics.
#' IWMDE is unavailable for binomial and Poisson GLMMs because its
#' high-dimensional conditional weights did not meet the bridge-sampling
#' certification tolerance. Use qCMDE for GLMM density curves and Bayes factors.
#' @param parameter,type,levels optional selectors restricting qCMDE/IWMDE
#' density precomputation to a marginal-means parameter, output type, or factor
#' levels. \code{parameter} and \code{levels} also restrict the conditional
#' ordinates used for inclusion Bayes factors. These ordinates are always
#' computed from conditional marginal means, even when \code{type} excludes
#' \code{"conditional"}.
#' @param density_control named list of density-estimation settings for
#' precomputed qCMDE/IWMDE methods. It is rejected with an error when
#' \code{density_method} is \code{"KDE"}. Supported
#' entries are \code{n_points} (default \code{100}), \code{samples} for density
#' curves and point ordinates,
#' \code{target_relative_mcse} (default \code{0.05}), \code{display_grid}
#' (default \code{"adaptive"}), \code{normalization_points} (default
#' \code{NULL}, resolved to \code{max(50, n_points)}), and
#' \code{normalization_prob} (default \code{0.999}; see [hypothesis()] for the
#' per-row truncation it permits and the ordinate bound reported for it).
#' \code{integration_control} (default \code{NULL}) retains the fitted
#' selection-integration settings. Supply a control created by
#' [set_selection_likelihood_control()] to change those settings for this
#' post-fit calculation, for example
#' \code{list(integration_control = set_selection_likelihood_control(max_points_per_scramble = 32768))}.
#' This entry is available for Gaussian selection models with a fitted integration plan.
#' The fitted object and posterior draws are unchanged. The maximum point budget
#' controls factor QMC fallback; analytic and deterministic quadrature rules
#' remain unchanged. \code{samples} defaults
#' to \code{500} for qCMDE and \code{1000} for IWMDE density curves and point
#' ordinates. Point ordinates use one fixed state-independent
#' simple random sample chosen before contributions are evaluated. Sample
#' diagnostics do not decide whether a finite ordinate is returned. An unmet
#' relative-MCSE target produces a warning; increase \code{samples} or use
#' \code{Inf} for the census. The
#' normalization entries are used with
#' \code{density_method = "qCMDE"} and \code{density_method = "IWMDE"}.
#' Curve diagnostics apply local reliability gates over the empirical 5--95
#' percent bulk, report the 5 and 95 percent tail checkpoints, and retain a
#' whole-curve absolute MCSE safeguard relative to the density peak. Point
#' ordinates retain separate numerical-stability gates; their sample precision,
#' effective-sample-size, and contribution-concentration checks are warnings.
#' qCMDE/IWMDE are unavailable for non-known-\code{V} \code{brma.mv()}
#' random-formula models, for \code{brma.mv()} models with component-specific
#' scale formulas (a named \code{scale} list), and for derived semantic
#' random-effect quantities. A qCMDE/IWMDE request that the fitted model does
#' not support stops before any density is estimated with an error of class
#' \code{RoBMA_density_method_unavailable} and one class naming the cause:
#' \code{RoBMA_density_method_random_unknown_v} (\code{brma.mv()}
#' random-formula models without known \code{V}),
#' \code{RoBMA_density_method_scale_components} (component-specific scale
#' formulas), or \code{RoBMA_density_method_glmm} (IWMDE for binomial and
#' Poisson GLMMs). A density whose construction fails stops with an error of
#' class \code{RoBMA_density_construction_error} (a \code{RoBMA_density_error});
#' use
#' \code{density_method = "KDE"} to estimate it from the posterior draws. A
#' fitted chain with no eligible row of the target adds the class
#' \code{RoBMA_density_chain_coverage}, and the message names longer chains and
#' their convergence as the other remedy.
#' @inheritParams predict.brma
#' @param ... unused additional arguments. Supplied arguments trigger a warning.
#'
#' @return A list of class \code{marginal_means.brma}. Its stable fields are
#' \code{inference}, \code{parameters}, \code{term_map}, \code{formula},
#' \code{null_hypothesis}, \code{normal_approximation}, \code{n_samples}, \code{conditional_rule},
#' \code{input_measure}, \code{effect_transform}, \code{model_averaged},
#' \code{density_method}, \code{point_ordinate_supported}, \code{bf},
#' \code{name}, and \code{source_object}. qCMDE/IWMDE objects additionally
#' contain \code{density_diagnostics}, \code{ordinate_diagnostics},
#' \code{density_settings}, and \code{ordinate_settings}.
#' Keep the result and its source together when saving or loading it.
#' Recompute marginal means after changing the fitted model. The stored
#' inference, parameter blocks and individual levels belong to the source
#' that produced them.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(yi = yi, vi = vi, mods = ~ alloc, data = dat, measure = "RR")
#'   mm  <- marginal_means(fit)
#'   summary(mm)
#'   plot(mm, parameter = "alloc")
#' }
#' }
#'
#' @seealso [summary()], [plot()], [summary.brma()], [regplot()]
#' @exportS3Method BayesTools::marginal_means
marginal_means.brma <- function(object, null_hypothesis = 0,
                                normal_approximation = FALSE,
                                n_samples = 10000,
                                output_measure = NULL, transform = NULL,
                                bf = NULL,
                                parameter = NULL, type = NULL, levels = NULL,
                                density_method = c(
                                  "KDE", "qCMDE", "IWMDE"
                                ),
                                density_control = NULL, ...) {
  .require_analysis(object)

  if (!.is_mods(object)) {
    stop("'marginal_means' requires a model with moderators.", call. = FALSE)
  }
  if (is.null(object[["fit"]]) || length(object[["fit"]]) == 0L) {
    stop("'marginal_means' requires a fitted brma object.", call. = FALSE)
  }

  BayesTools::check_real(null_hypothesis, "null_hypothesis", check_length = 1)
  BayesTools::check_bool(normal_approximation, "normal_approximation")
  BayesTools::check_int(n_samples, "n_samples", lower = 2)
  .warn_unused_dots(
    dots    = list(...),
    allowed = character(),
    caller  = "marginal_means()"
  )
  density_method <- .density_method_normalize(
    density_method = density_method
  )
  density_control_input <- density_control
  precompute_density <- .density_method_uses_precomputed(density_method)
  if (normal_approximation && precompute_density) {
    stop(
      "'normal_approximation' is only available for 'density_method = \"KDE\"'.",
      call. = FALSE
    )
  }
  if (!precompute_density &&
      (!is.null(parameter) || !is.null(type) || !is.null(levels))) {
    stop(
      "'parameter', 'type', and 'levels' are only used when ",
      "'density_method' is 'qCMDE' or 'IWMDE'.",
      call. = FALSE
    )
  }
  if (precompute_density || !is.null(density_control)) {
    density_control <- .density_control_normalize(
      density_method  = density_method,
      density_control = density_control,
      purpose         = "density"
    )
  }
  ordinate_control <- if (precompute_density) {
    .density_control_normalize(
      density_method  = density_method,
      density_control = density_control_input,
      purpose         = "ordinate"
    )
  } else {
    NULL
  }
  model_averaged      <- .is_RoBMA(object)
  precompute_type     <- .marginal_means_precompute_type(
    type           = type,
    model_averaged = model_averaged
  )
  precompute_levels   <- .marginal_means_precompute_levels(levels)
  precompute_targeted <- !is.null(parameter) || !is.null(type) ||
    !is.null(levels)
  bf                       <- .marginal_means_resolve_bf(model_averaged, bf)
  point_ordinate_supported <- !precompute_density ||
    .iwmde_point_ordinate_supported(object, density_method)
  if (precompute_density) {
    .iwmde_check_density_method_supported(object, density_method)
  }
  effect_transform <- .effect_output_setup(
    object         = object,
    output_measure = output_measure,
    transform      = transform
  )

  design           <- .fitted_formula_design(object, "mu", required = TRUE)
  formula          <- .fitted_formula_evaluable(
    object, design, .fitted_formula_source("mu", object[["data"]])
  )
  terms            <- .marginal_means_terms(design)
  parameters       <- BayesTools::JAGS_parameter_names(
    parameters        = terms,
    formula_parameter = "mu"
  )
  parameter_setup  <- .marginal_means_drop_fixed_zero_intercept(
    object     = object,
    formula    = formula,
    terms      = terms,
    parameters = parameters
  )
  formula    <- parameter_setup[["formula"]]
  terms      <- parameter_setup[["terms"]]
  parameters <- parameter_setup[["parameters"]]
  conditional_list <- .marginal_means_conditional_list(
    object     = object,
    terms      = terms,
    parameters = parameters
  )

  inference <- suppressWarnings(.marginal_means_inference(
    model                = object[["fit"]],
    marginal_parameters = parameters,
    parameters          = parameters,
    conditional_list    = conditional_list,
    conditional_rule    = "OR",
    formula             = formula,
    null_hypothesis     = null_hypothesis,
    normal_approximation = normal_approximation,
    n_samples           = n_samples,
    bf                  = isTRUE(bf) && !precompute_density
  ))

  available_parameters <- Reduce(
    intersect,
    list(
      parameters,
      names(inference[["averaged"]]),
      names(inference[["conditional"]]),
      names(inference[["inference"]])
    )
  )

  if (length(available_parameters) == 0L) {
    stop("No marginal means are available for this model.", call. = FALSE)
  }

  term_map <- data.frame(
    term             = terms,
    parameter        = parameters,
    label            = terms,
    check.names      = FALSE,
    stringsAsFactors = FALSE
  )
  term_map <- term_map[term_map[["parameter"]] %in% available_parameters, , drop = FALSE]

  output <- list(
    inference              = inference,
    parameters             = available_parameters,
    term_map               = term_map,
    formula                = formula,
    null_hypothesis        = null_hypothesis,
    normal_approximation   = normal_approximation,
    n_samples              = n_samples,
    conditional_rule       = "OR",
    input_measure          = .measure(object),
    effect_transform       = effect_transform,
    model_averaged         = model_averaged,
    density_method         = density_method,
    point_ordinate_supported = point_ordinate_supported,
    bf                       = bf,
    name                     = .summary.brma_model_names(object),
    source_object            = object
  )

  class(output) <- c("marginal_means.brma", "marginal_means")

  if (precompute_density) {
    output <- .marginal_means_attach_iwmde(
      object                  = object,
      marginal_means_object   = output,
      n_points                = density_control[["n_points"]],
      sample_budget           = density_control[["samples"]],
      target_relative_mcse    = density_control[["target_relative_mcse"]],
      normalization_points    = density_control[["normalization_points"]],
      normalization_prob      = density_control[["normalization_prob"]],
      integration_control     = density_control[["integration_control"]],
      density_method          = density_method,
      display_grid            = density_control[["display_grid"]],
      null_hypothesis         = null_hypothesis,
      parameter               = parameter,
      type                    = precompute_type,
      levels                  = precompute_levels,
      targeted                = precompute_targeted,
      include_ordinates       = isTRUE(bf) && point_ordinate_supported,
      ordinate_control        = ordinate_control
    )
  }

  .bind_marginal_analysis(output)
}


.marginal_means_inference <- function(
    model, marginal_parameters, parameters, conditional_list,
    conditional_rule, formula, null_hypothesis, normal_approximation,
    n_samples, bf) {

  out <- BayesTools::as_marginal_inference(
    model                 = model,
    marginal_parameters  = marginal_parameters,
    parameters           = parameters,
    conditional_list     = conditional_list,
    conditional_rule     = conditional_rule,
    formula              = formula,
    null_hypothesis      = null_hypothesis,
    normal_approximation = normal_approximation,
    n_samples            = n_samples,
    silent               = TRUE,
    force_plots          = TRUE,
    density_method       = "KDE",
    compute_BF           = FALSE
  )

  available <- intersect(
    marginal_parameters,
    intersect(names(out[["averaged"]]), names(out[["conditional"]]))
  )
  for (parameter in available) {
    out[["inference"]][[parameter]] <- .marginal_means_inclusion_bf(
      posterior            = out[["conditional"]][[parameter]],
      null_hypothesis      = null_hypothesis,
      compute              = bf,
      normal_approximation = normal_approximation
    )
  }

  return(out)
}


.marginal_means_inclusion_bf <- function(posterior, null_hypothesis, compute,
                                         normal_approximation = FALSE) {

  if (!isTRUE(compute)) {
    unavailable <- as.list(rep(NA_real_, length(posterior)))
    return(stats::setNames(unavailable, names(posterior)))
  }

  out <- lapply(seq_along(posterior), function(i) {

    child <- posterior[[i]]
    class(child) <- unique(c(class(child), "marginal_posterior"))
    .marginal_means_inclusion_bf_one(child, null_hypothesis, normal_approximation)
  })
  names(out) <- names(posterior)
  return(out)
}


.marginal_means_inclusion_bf_one <- function(posterior, null_hypothesis,
                                            normal_approximation = FALSE) {

  .marginal_means_row_bf(BayesTools::Savage_Dickey_BF(
    posterior            = posterior,
    null_hypothesis      = null_hypothesis,
    normal_approximation = normal_approximation,
    silent               = TRUE,
    density_method       = "KDE"
  ))
}


# The inclusion Bayes factor of one marginal mean ('bf', evaluated here). A
# marginal mean whose Savage-Dickey Bayes factor at the null is undefined
# does not stop the table: BayesTools' refusals of the ordinates of a point
# hypothesis (class "BayesTools_hypothesis_ordinate": a declared posterior
# point mass at the null, "BayesTools_posterior_point_mass_at_null", which
# may carry only part of the posterior mass; a prior point mass, or a zero,
# infinite, undefined, or inexact prior ordinate at the null, e.g.
# "BayesTools_zero_ordinate" for a null outside a truncated prior) give that
# row an NA Bayes factor with the reason of the refusal's class in its
# "warnings" attribute, which summary tables print after the row's label;
# the other rows are computed. Declared formula-measure unavailability
# (class "BayesTools_formula_measure_unavailable") retains its original
# condition message as the row's reason. Other failures propagate unchanged.
# A point hypothesis on that mean
# (hypothesis()) stops with the class.
.marginal_means_row_bf <- function(bf) {

  tryCatch(
    bf,
    error = function(condition) {
      if (!inherits(condition, c("BayesTools_hypothesis_ordinate",
                                 "BayesTools_formula_measure_unavailable"))) {
        stop(condition)
      }
      .marginal_means_unavailable_bf_scalar(.marginal_means_row_bf_reason(condition), condition)
    }
  )
}


# The reason for an NA inclusion Bayes factor, by the class of BayesTools'
# refusal ('condition').
.marginal_means_row_bf_reason <- function(condition) {

  if (inherits(condition, "BayesTools_formula_measure_unavailable")) {
    return(conditionMessage(condition))
  }
  if (inherits(condition, "BayesTools_hypothesis_numerical_unavailable")) {
    return(conditionMessage(condition))
  }
  if (inherits(condition, "BayesTools_posterior_point_mass_at_null")) {
    return(paste0(
      "The posterior of the marginal mean has a point mass at the null hypothesis; ",
      "its inclusion Bayes factor is undefined."
    ))
  }
  if (inherits(condition, "BayesTools_point_mass_at_null")) {
    return(paste0(
      "The prior of the marginal mean has a point mass at the null ",
      "hypothesis; its inclusion Bayes factor is undefined."
    ))
  }
  behavior <- c(
    BayesTools_zero_ordinate      = "zero",
    BayesTools_infinite_ordinate  = "infinite",
    BayesTools_undefined_ordinate = "undefined"
  )
  known <- names(behavior)[vapply(names(behavior), inherits, logical(1),
                                  x = condition)]
  if (length(known) > 0L) {
    return(paste0(
      "The prior density of the marginal mean at the null hypothesis is ",
      behavior[[known[[1L]]]], "; its inclusion Bayes factor is undefined."
    ))
  }

  paste0(
    "The prior density of the marginal mean at the null hypothesis has no ",
    "exact value; its inclusion Bayes factor is unavailable. Test a region ",
    "hypothesis with 'hypothesis()' instead."
  )
}


.marginal_means_drop_fixed_zero_intercept <- function(object, formula, terms,
                                                       parameters) {

  # marginal means are evaluated on the fitted (standardized) coordinates, whose
  # fixed-zero intercept is structural
  intercept_index <- which(parameters == "mu_intercept")
  if (length(intercept_index) != 1L ||
      !.location_omit_fixed_zero_intercept(object, transform_scaled = FALSE)) {
    return(list(
      formula    = formula,
      terms      = terms,
      parameters = parameters
    ))
  }

  keep <- seq_along(parameters) != intercept_index
  if (!any(keep)) {
    stop("No marginal means are available for this model.", call. = FALSE)
  }

  return(list(
    formula    = stats::update.formula(formula, ~ . - 1),
    terms      = terms[keep],
    parameters = parameters[keep]
  ))
}


#' @title Summarize Estimated Marginal Means
#'
#' @description Summarizes estimated marginal means stored in a
#' \code{marginal_means.brma} object using
#' \code{BayesTools::marginal_estimates_table()}.
#'
#' @param object a \code{marginal_means.brma} object.
#' @param type for RoBMA product-space objects, whether to summarize
#' model-averaged (\code{"averaged"}) or conditional (\code{"conditional"})
#' marginal means. Defaults to \code{"averaged"} and is available only for
#' RoBMA marginal means.
#' @param probs quantiles of the posterior distribution to be displayed.
#' Defaults to \code{c(.025, .50, .975)}.
#' @param logBF whether to show inclusion Bayes factors on the log scale.
#' Defaults to \code{FALSE}.
#' @param BF01 whether to show inverse inclusion Bayes factors. Defaults to
#' \code{FALSE}.
#' @param bf whether to show inclusion Bayes factors. Defaults to the setting
#' stored by \code{marginal_means()}.
#' An explicit \code{TRUE} computes previously skipped KDE Bayes factors from
#' the stored conditional posteriors at the stored null hypothesis.
#' @inheritParams predict.brma
#' @param ... unused additional arguments. Supplied arguments trigger a warning.
#'
#' @return A \code{BayesTools_table} of class
#' \code{summary.marginal_means.brma}.
#'
#' @export
summary.marginal_means.brma <- function(object, type = NULL,
                                        probs = c(.025, .50, .975),
                                        logBF = FALSE, BF01 = FALSE,
                                         bf = NULL,
                                         output_measure = NULL, transform = NULL, ...) {
  .require_analysis(object)

  .warn_unused_dots(
    dots    = list(...),
    allowed = character(),
    caller  = "summary.marginal_means()"
  )
  type <- .marginal_means_type(object = object, type = type)
  BayesTools::check_real(probs, "probs", allow_NULL = TRUE, check_length = 0)
  BayesTools::check_bool(logBF, "logBF")
  BayesTools::check_bool(BF01, "BF01")
  bf <- .marginal_means_resolve_bf(object[["model_averaged"]], bf, object[["bf"]])
  if (isTRUE(bf) && identical(object[["point_ordinate_supported"]], FALSE)) {
    .iwmde_check_point_ordinate_supported(
      object[["source_object"]],
      object[["density_method"]]
    )
  }

  if (missing(output_measure) && missing(transform)) {
    effect_transform <- object[["effect_transform"]]
  } else {
    effect_transform <- .effect_output_setup_measure(
      input_measure  = object[["input_measure"]],
      output_measure = if (missing(output_measure)) NULL else output_measure,
      transform      = if (missing(transform)) NULL else transform
    )
  }

  .require_marginal_values(object, c(type, if (isTRUE(bf)) "conditional"), object[["parameters"]])
  inference_object <- if (isTRUE(bf)) .marginal_means_refresh_iwmde_bf(
    inference            = object[["inference"]],
    parameters           = object[["parameters"]],
    null_hypothesis      = object[["null_hypothesis"]],
    density_method       = if (is.null(object[["density_method"]])) {
      "KDE"
    } else {
      object[["density_method"]]
    },
    object               = object
  ) else object[["inference"]]
  if (isTRUE(bf) && identical(object[["bf"]], FALSE) &&
      identical(object[["density_method"]], "KDE")) {
    parameters <- intersect(object[["parameters"]],
      names(inference_object[["conditional"]]))
    for (parameter in parameters) {
      inference_object[["inference"]][[parameter]] <- .marginal_means_inclusion_bf(
        inference_object[["conditional"]][[parameter]],
        object[["null_hypothesis"]], compute = TRUE,
        normal_approximation = isTRUE(object[["normal_approximation"]])
      )
    }
  }
  samples    <- .transform_marginal_samples_effect(
    samples          = inference_object[[type]],
    effect_transform = effect_transform
  )
  inference  <- inference_object[["inference"]]
  parameters <- object[["parameters"]]
  parameters <- parameters[
    parameters %in% names(samples) &
      parameters %in% names(inference)
  ]

  if (length(parameters) == 0L) {
    stop("No marginal means are available for type = '", type, "'.",
         call. = FALSE)
  }

  estimates <- BayesTools::marginal_estimates_table(
    samples        = samples,
    inference      = inference,
    parameters     = parameters,
    probs          = probs,
    logBF          = logBF,
    BF01           = BF01,
    formula_prefix = FALSE,
    title          = .effect_output_title(
      title = if (isTRUE(object[["model_averaged"]])) {
        switch(
          type,
          "averaged"    = "Model-Averaged Marginal Means:",
          "conditional" = "Conditional Marginal Means:"
        )
      } else {
        "Marginal Means:"
      },
      effect_transform = effect_transform
    ),
    footnotes      = effect_transform[["note"]]
  )

  if (!bf) {
    estimates <- .marginal_means_drop_bf(estimates)
  }

  class(estimates) <- c("summary.marginal_means.brma", class(estimates))
  attr(estimates, "marginal_type") <- type

  return(estimates)
}


#' @title Print Estimated Marginal Means
#'
#' @description Prints the estimated marginal means summary.
#'
#' @param x a \code{marginal_means.brma} object.
#' @param ... additional arguments passed to \code{summary()}.
#'
#' @return Returns \code{x} invisibly.
#'
#' @export
print.marginal_means.brma <- function(x, ...) {
  .require_analysis(x)

  print(summary(x, ...))

  return(invisible(x))
}


#' @title Print Summary of Estimated Marginal Means
#'
#' @description Prints a summary table of estimated marginal means.
#'
#' @param x a \code{summary.marginal_means.brma} object.
#' @param ... unused additional arguments. Supplied arguments trigger a warning.
#'
#' @return Returns \code{x} invisibly.
#'
#' @export
print.summary.marginal_means.brma <- function(x, ...) {

  .warn_unused_dots(
    dots    = list(...),
    allowed = character(),
    caller  = "print.summary.marginal_means()"
  )
  display <- x
  class(display) <- setdiff(class(display), "summary.marginal_means.brma")

  cat("\n")
  print(display)
  cat("\n")

  return(invisible(x))
}


#' @title Convert Marginal Means to a Data Frame
#'
#' @description Converts the summary displayed for a
#' \code{marginal_means.brma} object to a plain long data frame with leading
#' \code{component} and \code{parameter} columns. Printed quantile labels are
#' returned as syntactic \code{CI_} column names.
#'
#' @param x a \code{marginal_means.brma} or
#' \code{summary.marginal_means.brma} object.
#' @param row.names \code{NULL} or a character vector giving the row names.
#' @param optional logical; passed to the final data-frame coercion.
#' @param stringsAsFactors accepted for compatibility with \code{data.frame()}.
#' @param ... additional arguments passed to \code{summary()}.
#'
#' @return A plain long \code{data.frame} containing the displayed
#' marginal-means summary and leading \code{component} and \code{parameter}
#' columns.
#'
#' @export
as.data.frame.marginal_means.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  .require_analysis(x)

  output <- as.data.frame.summary.marginal_means.brma(
    x                = summary(x, ...),
    row.names        = row.names,
    optional         = optional,
    stringsAsFactors = stringsAsFactors
  )

  return(output)
}


#' @rdname as.data.frame.marginal_means.brma
#' @export
as.data.frame.summary.marginal_means.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {

  output <- .output_table_as_long_data_frame(
    table            = x,
    component        = "marginal means",
    row.names        = row.names,
    optional         = optional,
    stringsAsFactors = stringsAsFactors
  )

  return(output)
}


#' @title Plot Estimated Marginal Means
#'
#' @description Plots estimated marginal means stored in a
#' \code{marginal_means.brma} object using \code{BayesTools::plot_marginal()}.
#'
#' @param x a \code{marginal_means.brma} object.
#' @param parameter moderator term to plot. Use the original term name, for
#' example \code{"measure"}, \code{"intercept"} for the intercept when
#' available, \code{"mu"} as an intercept alias, or the internal parameter name,
#' for example \code{"mu_measure"}.
#' @param type for RoBMA product-space objects, whether to plot model-averaged
#' (\code{"averaged"}) or conditional (\code{"conditional"}) marginal means.
#' Defaults to \code{"averaged"} and is available only for RoBMA marginal
#' means.
#' @param prior whether the marginal prior distribution should be added to the
#' plot. Defaults to \code{FALSE}.
#' @param add whether to add the densities to an existing plot. This is used by
#' \code{lines.marginal_means.brma()} and defaults to \code{FALSE}.
#' @param plot_type whether to use base R graphics (\code{"base"}) or ggplot2
#' (\code{"ggplot"}). Defaults to \code{"base"}.
#' @param dots_prior list of additional graphical arguments passed to the prior
#' plotting function.
#' @param density_method posterior density method. The default \code{NULL}
#' reuses the method stored on \code{x}; specify \code{"KDE"} to override a
#' stored qCMDE/IWMDE method. \code{"qCMDE"} and
#' \code{"IWMDE"} compute any missing densities for the plotted marginal means
#' before plotting and never silently mix with KDE. Plot-time qCMDE/IWMDE
#' computation can be slow and is used only for the current plot call; precompute
#' with \code{marginal_means(..., density_method = "qCMDE")} or
#' \code{marginal_means(..., density_method = "IWMDE")} to reuse densities across
#' plots. Prefer qCMDE for likelihood-aware final results; IWMDE can be faster
#' but is more sensitive to its fitted conditional weights. A qCMDE/IWMDE
#' calculation for selected weightfunction models near zero cumulative ordered
#' effects can take more than 10 minutes. A qCMDE/IWMDE
#' request that the source model does not support stops before any density is
#' estimated with an error of class \code{RoBMA_density_method_unavailable}
#' and the class naming its cause (see [marginal_means.brma()]).
#' @param density_control named list of qCMDE/IWMDE density-estimation settings.
#' Supported entries are \code{n_points} (default \code{100}),
#' \code{samples} (default \code{500} for qCMDE and \code{1000} for IWMDE
#' density curves),
#' \code{target_relative_mcse} (default \code{0.05}),
#' \code{display_grid} (default \code{"adaptive"}),
#' \code{normalization_points} (default \code{NULL}, resolved to
#' \code{max(50, n_points)}), and \code{normalization_prob} (default
#' \code{0.999}; see [hypothesis()] for the per-row truncation it permits).
#' \code{integration_control} (default \code{NULL}) accepts
#' [set_selection_likelihood_control()] settings for Gaussian selection models;
#' see [marginal_means.brma()] for an example. The fitted object and posterior
#' draws are unchanged. \code{samples} controls the fixed posterior-row budget for
#' the density curve. \code{target_relative_mcse} is a point-ordinate
#' diagnostic target and does not alter this fixed-budget plot. Curve
#' diagnostics use the empirical 5--95 percent bulk, report the 5 and 95
#' percent tail checkpoints, and retain a whole-curve absolute MCSE safeguard
#' relative to the density peak. Supplying
#' \code{density_control} forces
#' recomputation for the plotted marginal means instead of reusing stored
#' densities. Increase row and normalization budgets when diagnostics report
#' concentrated contributions or unstable normalization.
#' @inheritParams predict.brma
#' @param ... additional graphical arguments passed to
#' \code{BayesTools::plot_marginal()}.
#'
#' @return \code{NULL} invisibly if \code{plot_type = "base"} or a ggplot object
#' if \code{plot_type = "ggplot"}.
#'
#' @export
plot.marginal_means.brma <- function(x, parameter, type = NULL,
                                     prior = FALSE, plot_type = "base",
                                     dots_prior = NULL,
                                     output_measure = NULL, transform = NULL,
                                     density_method = NULL,
                                     density_control = NULL, add = FALSE, ...) {

  .require_analysis(x)
  if (missing(parameter)) parameter <- NULL
  BayesTools::check_bool(prior, "prior")
  BayesTools::check_bool(add, "add")
  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  dots_raw <- list(...)
  .warn_unused_dots(
    dots    = dots_raw,
    allowed = .plot_dots_allowed(),
    caller  = if (add) "lines.marginal_means()" else "plot.marginal_means()"
  )
  dots_raw <- .keep_allowed_dots(dots_raw, .plot_dots_allowed())

  if (!add) {
    args <- list(object = x, kind = "marginal_means", parameter = parameter, type = type,
                 prior = prior, density_method = density_method, density_control = density_control,
                 prior_range = dots_raw[["xlim"]])
    if (!missing(output_measure)) args["output_measure"] <- list(output_measure)
    if (!missing(transform)) args["transform"] <- list(transform)
    prepared <- do.call(prepare_plot, args)
    return(do.call(draw_plot, c(list(data = prepared, plot_type = plot_type, dots_prior = dots_prior), dots_raw),
                   quote = TRUE))
  }

  inputs <- .marginal_plot_inputs(x, parameter, type, output_measure, transform,
    missing(output_measure) && missing(transform), density_method, density_control)
  selected <- inputs$selected
  samples <- inputs$samples
  effect_transform <- inputs$effect
  density_method <- inputs$method
  n_levels <- length(samples[[selected[["parameter"]]]])
  dots     <- do.call(.set_dots_plot, c(dots_raw, list(n_levels = n_levels)))
  if (is.null(dots[["xlab"]])) {
    dots[["xlab"]] <- .plot_parameter_label("mu", effect_transform)
  }
  if (is.null(dots[["legend_title"]])) {
    dots[["legend_title"]] <- selected[["label"]]
  }
  prior_component_counts <- .marginal_means_prior_component_counts(
    samples[[selected[["parameter"]]]]
  )
  dots_prior <- .set_dots_prior_marginal_means(
    dots_prior             = dots_prior,
    n_levels               = n_levels,
    prior_component_counts = prior_component_counts
  )

  args                          <- dots
  args$samples                  <- samples
  args$parameter                <- selected[["parameter"]]
  args$plot_type                <- plot_type
  args$prior                    <- prior
  args$n_points                 <- 1000
  args$transformation           <- .effect_plot_transformation(effect_transform)
  args$transformation_arguments <- NULL
  args$transformation_settings  <- TRUE
  args$par_name                 <- dots[["xlab"]]
  args$dots_prior               <- dots_prior
  args$add                      <- add
  args$density_method           <- if (
    .density_method_uses_precomputed(density_method)
  ) "precomputed" else "KDE"

  plot <- suppressMessages(do.call(BayesTools::plot_marginal, args))

  if (plot_type == "base") {
    return(invisible(plot))
  } else if (plot_type == "ggplot") {
    return(plot)
  }
}


#' @details \code{lines.marginal_means.brma()} adds posterior densities to an
#' existing base plot. With \code{plot_type = "ggplot"}, it returns ggplot2
#' layer(s) that can be added to a marginal-means plot with \code{+}.
#'
#' @rdname plot.marginal_means.brma
#' @export
lines.marginal_means.brma <- function(x, parameter, prior = FALSE, ...) {
  .require_analysis(x)

  BayesTools::check_bool(prior, "prior")
  if (isTRUE(prior)) {
    stop(
      "'lines.marginal_means.brma' adds posterior densities only; use ",
      "'plot.marginal_means.brma(..., prior = TRUE)' for prior overlays.",
      call. = FALSE
    )
  }

  plot.marginal_means.brma(
    x         = x,
    parameter = parameter,
    prior     = FALSE,
    add       = TRUE,
    ...
  )
}


# Extract model terms used by the moderator formula.
.marginal_means_terms <- function(formula) {

  if (inherits(formula, "BayesTools_formula_design")) {
    terms <- .formula_design_term_labels(formula)
  } else {
    formula_terms <- stats::terms(formula)
    terms         <- c(
      if (attr(formula_terms, "intercept") == 1L) "intercept",
      attr(formula_terms, "term.labels")
    )
  }

  if (length(terms) == 0L) {
    stop("No moderator terms found.", call. = FALSE)
  }

  return(terms)
}


# Build BayesTools conditional-list specification for marginal means.
.marginal_means_conditional_list <- function(object, terms, parameters) {

  # A marginal cell can depend on lower-order and interaction coefficients
  # beyond the coefficient naming its displayed term. BayesTools applies this
  # candidate list per cell and removes coefficients with zero linear weight.
  # Only coefficients carrying an inclusion indicator can be conditioned on;
  # coefficients with plain priors are always included in every model and
  # BayesTools rejects them as conditional candidates.
  prior_list  <- attr(object[["fit"]], "prior_list", exact = TRUE)
  conditional <- parameters[vapply(parameters, function(parameter) {
    .marginal_means_prior_is_conditional(prior_list[[parameter]])
  }, logical(1))]

  conditional_list <- rep(list(conditional), length(terms))
  names(conditional_list) <- parameters

  return(conditional_list)
}


# Whether a prior produces an inclusion indicator that BayesTools can condition
# on. Mixtures qualify only with 'null'/'alternative' components.
.marginal_means_prior_is_conditional <- function(prior) {

  if (is.null(prior)) {
    return(FALSE)
  }

  if(BayesTools::is.prior.ordered(prior)){
    return(.marginal_means_prior_is_conditional(prior[["total"]]))
  }

  if (BayesTools::is.prior.spike_and_slab(prior)) {
    return(TRUE)
  }

  if (BayesTools::is.prior.mixture(prior)) {
    components <- attr(prior, "components", exact = TRUE)
    return(length(components) > 0L &&
             all(components %in% c("null", "alternative")))
  }

  return(FALSE)
}


# Resolve whether marginal-means summaries should include inclusion BFs.
.marginal_means_resolve_bf <- function(model_averaged, bf = NULL, default = NULL) {

  if (is.null(default)) {
    default <- isTRUE(model_averaged)
  }

  if (is.null(bf)) {
    return(default)
  }

  BayesTools::check_bool(bf, "bf")

  return(bf)
}


# Remove BF columns and BF-only warnings from marginal-means summaries.
.marginal_means_drop_bf <- function(table) {

  table_type <- attr(table, "type")
  bf_types   <- c("inclusion_BF", "BF_error")
  if (is.null(table_type) || !any(table_type %in% bf_types)) {
    return(table)
  }

  keep        <- !table_type %in% bf_types
  table_attrs <- attributes(table)
  table       <- table[, keep, drop = FALSE]

  class(table)        <- table_attrs[["class"]]
  attr(table, "type") <- table_type[keep]

  copy_attrs <- setdiff(
    names(table_attrs),
    c("names", "row.names", "class", "type")
  )
  for (attr_name in copy_attrs) {
    attr(table, attr_name) <- table_attrs[[attr_name]]
  }

  attr(table, "warnings") <- NULL

  return(table)
}


# Resolve marginal-means summary/plot type.
.marginal_means_type <- function(object, type) {

  if (is.null(type)) {
    return("averaged")
  }

  BayesTools::check_char(type, "type")
  type <- match.arg(type, c("averaged", "conditional"))

  if (!isTRUE(object[["model_averaged"]])) {
    stop("The 'type' argument is available only for RoBMA marginal means.",
         call. = FALSE)
  }

  return(type)
}


# Resolve a marginal-means density method, inheriting the stored method.
.marginal_means_density_method <- function(object, density_method) {

  if (is.null(density_method)) {
    density_method <- object[["density_method"]]
  }
  if (is.null(density_method)) {
    density_method <- "KDE"
  }

  return(.density_method_normalize(density_method))
}


# Select a marginal-means parameter from raw or internal names.
.marginal_means_select_parameter <- function(x, parameter) {

  BayesTools::check_char(parameter, "parameter", check_length = 1)

  term_map <- x[["term_map"]]
  lookup   <- parameter

  if (lookup == "mu") {
    lookup <- "intercept"
  }

  index <- match(lookup, term_map[["parameter"]])

  if (is.na(index)) {
    index <- match(lookup, term_map[["term"]])
  }

  if (is.na(index)) {
    jags_lookup <- BayesTools::JAGS_parameter_names(
      parameters        = lookup,
      formula_parameter = "mu"
    )
    index <- match(jags_lookup, term_map[["parameter"]])
  }

  if (is.na(index)) {
    stop("Unknown marginal means parameter '", parameter,
         "'. Available terms are: ", .marginal_means_available_terms(x),
         ".", call. = FALSE)
  }

  return(as.list(term_map[index, , drop = FALSE]))
}


# Format available marginal-means terms for error messages.
.marginal_means_available_terms <- function(x) {

  term_map <- x[["term_map"]]
  terms    <- unique(term_map[["term"]])

  return(paste0("'", terms, "'", collapse = ", "))
}


# Count prior components plotted for each marginal level.
.marginal_means_prior_component_counts <- function(samples_parameter) {

  if (!is.list(samples_parameter)) {
    samples_parameter <- list(samples_parameter)
  }

  counts <- vapply(samples_parameter, function(sample) {

    prior_density <- BayesTools::posterior_metadata(sample, "prior_density")
    if (is.null(prior_density)) {
      return(1L)
    }

    count <- 0L
    if (!is.null(prior_density[["density"]])) {
      count <- count + 1L
    }
    if (!is.null(prior_density[["points"]]) &&
        NROW(prior_density[["points"]]) > 0L) {
      count <- count + 1L
    }

    return(max(count, 1L))
  }, integer(1))

  return(counts)
}


# Configure prior-line defaults for marginal means plots.
.set_dots_prior_marginal_means <- function(dots_prior, n_levels,
                                           prior_component_counts) {

  if (is.null(dots_prior)) {
    dots_prior <- list()
  }

  n_prior_levels <- sum(prior_component_counts)
  if (is.null(dots_prior[["col"]]) && n_levels == 1L) {
    dots_prior[["col"]] <- rep("black", n_prior_levels)
  } else if (is.null(dots_prior[["col"]]) && n_levels > 1L) {
    level_col <- .plot_level_palette(n_levels)
    dots_prior[["col"]] <- rep(level_col, prior_component_counts)
  } else if (length(dots_prior[["col"]]) == 1L) {
    dots_prior[["col"]] <- rep(dots_prior[["col"]], n_prior_levels)
  } else if (length(dots_prior[["col"]]) == n_levels &&
             n_prior_levels != n_levels) {
    dots_prior[["col"]] <- rep(dots_prior[["col"]], prior_component_counts)
  }
  if (is.null(dots_prior[["lty"]])) {
    dots_prior[["lty"]] <- rep(2, n_prior_levels)
  } else if (length(dots_prior[["lty"]]) == 1L) {
    dots_prior[["lty"]] <- rep(dots_prior[["lty"]], n_prior_levels)
  } else if (length(dots_prior[["lty"]]) == n_levels &&
             n_prior_levels != n_levels) {
    dots_prior[["lty"]] <- rep(dots_prior[["lty"]], prior_component_counts)
  }
  if (!is.null(dots_prior[["linetype"]]) &&
      length(dots_prior[["linetype"]]) == 1L) {
    dots_prior[["linetype"]] <- rep(dots_prior[["linetype"]], n_prior_levels)
  } else if (!is.null(dots_prior[["linetype"]]) &&
             length(dots_prior[["linetype"]]) == n_levels &&
             n_prior_levels != n_levels) {
    dots_prior[["linetype"]] <- rep(
      dots_prior[["linetype"]],
      prior_component_counts
    )
  }

  return(dots_prior)
}

.marginal_plot_inputs <- function(x, parameter, type, output_measure, transform, stored_transform,
                                  density_method, density_control) {
  type <- .marginal_means_type(object = x, type = type)
  density_control_requested <- !is.null(density_control)
  density_method <- .marginal_means_density_method(x, density_method)
  if (is.null(density_control) && .density_method_uses_precomputed(density_method)) {
    display_grid <- x[["density_settings"]][["display_grid"]]
    if (is.null(display_grid)) display_grid <- "adaptive"
    density_control <- .marginal_means_iwmde_settings_control(x, density_method, display_grid)
  }
  if (.density_method_uses_precomputed(density_method) ||
      !is.null(density_control)) {
    density_control <- .density_control_normalize(
      density_method  = density_method,
      density_control = density_control
    )
  }
  if (stored_transform) {
    effect_transform <- x[["effect_transform"]]
  } else {
    effect_transform <- .effect_output_setup_measure(
      input_measure  = x[["input_measure"]],
      output_measure = if (missing(output_measure)) NULL else output_measure,
      transform      = if (missing(transform)) NULL else transform
    )
  }

  if (missing(parameter) || is.null(parameter)) {
    stop("The 'parameter' argument must be specified. Available terms are: ",
         .marginal_means_available_terms(x), ".", call. = FALSE)
  }

  selected <- .marginal_means_select_parameter(x, parameter)
  .require_marginal_values(x, type, selected[["parameter"]])
  samples  <- x[["inference"]][[type]]

  if (!selected[["parameter"]] %in% names(samples)) {
    stop("No marginal means are available for parameter '",
         selected[["term"]], "' and type = '", type, "'.", call. = FALSE)
  }

  if (.density_method_uses_precomputed(density_method)) {
    x <- .marginal_means_plot_prepare_iwmde(
      x               = x,
      selected        = selected,
      type            = type,
      density_method  = density_method,
      density_control = density_control,
      force           = density_control_requested
    )
    samples <- x[["inference"]][[type]]
  }

  list(selected = selected, samples = samples, effect = effect_transform, method = density_method, type = type)
}
