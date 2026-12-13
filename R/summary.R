
#' @title Summarize brma Object
#'
#' @description \code{summary.brma} creates summary tables for a
#' brma object. For RoBMA objects, inclusion summaries are printed before
#' parameter estimates. Random-effect inclusion rows are included in
#' `Component Inclusion`, immediately before `Publication Bias` when present.
#' Their labels prefix the corresponding SD quantity with `Heterogeneity:`, retaining
#' component names where needed. Data-frame exports use the same layout.
#'
#' @param object a fitted brma object
#' @param probs quantiles of the posterior samples to be displayed.
#' Defaults to \code{c(.025, .50, .975)}
#' @param include_mcmc_diagnostics whether to include MCMC diagnostics in the output.
#' Defaults to \code{TRUE}.
#' @param standardized_coefficients whether to show standardized formula
#' coefficients. Defaults to \code{FALSE}. When set to \code{TRUE},
#' meta-regression coefficients and random-component summaries are returned on
#' the standardized scale on which prior distributions are specified by default
#' (i.e., `standardize_continuous_predictors = TRUE`). A random-effect row whose
#' original-scale value the fitted random block cannot represent (for example the
#' intercept of a block with factor-specific slopes of a standardized predictor)
#' is `NA` in the default original-scale table, with a footnote; its value on the
#' fitted scale is shown with `standardized_coefficients = TRUE`. When
#' BayesTools cannot transform the fitted coefficients of a formula to the
#' original predictor scale at all (for example those of `mods = ~ g:x`
#' without the lower-order term `g`), the summary reports that formula on the
#' standardized scale and the other formulas on the original scale; the
#' random-effect quantities follow the location formula, with which BayesTools
#' transforms them. Each table that shows a standardized formula carries a
#' note that names it and the reason, printed below the table: the attribute
#' `warnings` of the table holds the note and the attribute
#' `original_scale_unavailable` the reasons BayesTools gives. The same applies
#' to the summary stored with the fit, which [coef()] reads, and the data
#' frame of [as.data.frame.brma()] keeps the notes in its attribute
#' `original_scale_unavailable` and signals them with a warning of class
#' `RoBMA_original_scale_unavailable`.
#' @param conditional whether to include conditional estimates for RoBMA
#'   product-space objects. Defaults to \code{FALSE}.
#' @param logBF whether to show inclusion Bayes factors on the log scale.
#' Defaults to \code{FALSE}.
#' @param BF01 whether to show inverse inclusion Bayes factors. Defaults to
#' \code{FALSE}.
#' @param ... unused additional arguments. Supplied arguments trigger a warning.
#'
#' @return A list of class `summary.brma` with model name, optional RoBMA
#' inclusion tables, common estimates, moderator estimates, scale estimates,
#' publication-bias estimates, and optional conditional estimates.
#' \code{known_v_backend} records the known-sampling-covariance backend.
#' \code{inclusion_random} contains random-effect inclusion tables;
#' \code{selection_model}, \code{selection_sampling}, and
#' \code{selection_sensitivity_diagnostics} retain selection-target metadata
#' and optional sensitivity diagnostics. The printed
#' form displays the non-empty tables. Objects created with `only_data = TRUE`
#' return the resolved data, and objects created with `only_priors = TRUE`
#' return a `summary.brma` object that prints only the model title, as at 4.0.0,
#' and holds the resolved prior list in its `priors` element, because neither
#' carries a posterior.
#' Intercept-only multivariate location
#' models label their sole coefficient `mu`, consistently with ordinary
#' meta-analysis models. Once location moderators are present, the coefficient
#' is labeled `intercept`; an intercept fixed at zero is omitted.
#' Multivariate models without `mods` or `scale` display location and random
#' estimates together in one `Estimates` table. With predictors, random estimates
#' join `Common Estimates`, location coefficients appear in `Meta-Regression`
#' (or `Location` when `scale` is present), and scale coefficients appear in
#' `Scale`. Without location moderators, `mu` remains in the common table.
#' Conditional estimates follow the same layout. Data-frame conversion follows
#' these displayed sections; the returned list retains its separate raw tables.
#' Scale tables label the baseline SD as `exp(intercept)`; its estimates are
#' already exponentiated. Other scale coefficients remain on the log-SD scale.
#' Multivariate scale rows identify their targeted random-effect heterogeneity
#' (`tau`), total heterogeneity (`tau_total`), or mean-variance allocation scale
#' (`tau_common`). The baseline
#' corresponds to zero non-intercept design columns under the fitted contrasts
#' and the requested predictor standardization.
#' The random table reports variance shares for intercept/slope allocations
#' and variance multipliers for index-level or independent factor-cell SDs.
#' Use [summary_heterogeneity()] for aggregate variances, component SDs and
#' variances, and the corresponding detailed allocation table.
#' This reporting rule is the same for `brma.mv()` and `BMA.mv()`: component
#' `tau` values derived from a variance allocation appear only in
#' [summary_heterogeneity()].
#' Optional selection-conditioning comparisons are inspected explicitly with
#' [selection_sensitivity_diagnostics()]. Printing a model or its summary does
#' not emit sensitivity notifications.
#' Fitted objects store their default summary, so `print()` and `summary()`
#' without further arguments return it without recomputation; [`update()`][update.brma] and
#' [add_selection_sensitivity_diagnostics()] store it again.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit <- bPET(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   summary(fit)
#' }
#' }
#'
#'
#' @seealso [brma()], [brma.glmm()]
#' @export
summary.brma       <- function(
    object, probs = c(.025, .50, .975),
    include_mcmc_diagnostics  = TRUE,
    standardized_coefficients = FALSE,
    conditional               = FALSE,
    logBF                     = FALSE,
    BF01                      = FALSE, ...) {
  .require_analysis(object)

  .warn_unused_dots(list(...), allowed = character(), caller = "summary.brma()")

  # the default summary stored by fitting, update(), and
  # add_selection_sensitivity_diagnostics() (see .brma_store_print_summary()),
  # reused under the package versions and number-formatting options it was
  # computed with
  stored <- object[["print_summary"]]
  if (missing(probs) && missing(include_mcmc_diagnostics) &&
      missing(standardized_coefficients) && missing(conditional) &&
      missing(logBF) && missing(BF01) && ...length() == 0L &&
      identical(stored[["source"]], attr(object, "analysis", exact = TRUE)$source) &&
      inherits(stored[["summary"]], "summary.brma") &&
      identical(stored[["context"]], .summary_stored_context())) {
    return(stored[["summary"]])
  }

  ### model information
  is_mods       <- .is_mods(object)
  is_scale      <- .is_scale(object)
  is_random     <- .is_random(object)
  is_multilevel <- .is_multilevel(object)
  is_bias       <- .is_bias(object)
  is_robma      <- .is_RoBMA(object)
  outcome_type  <- .outcome_type(object)

  BayesTools::check_bool(include_mcmc_diagnostics, "include_mcmc_diagnostics")
  BayesTools::check_bool(standardized_coefficients, "standardized_coefficients")
  BayesTools::check_bool(conditional, "conditional")
  BayesTools::check_bool(logBF, "logBF")
  BayesTools::check_bool(BF01, "BF01")
  if (conditional && !is_robma) {
    stop("'conditional' summaries are available only for RoBMA objects.",
         call. = FALSE)
  }

  ### special cases handling
  # deal with `only_data` fit
  if (.brma_is_only_data(object)) {
    return(object[["data"]])
  }

  # deal with `only_priors` fit: prior resolution stopped before fitting, so
  # there is no posterior to summarize; the summary prints the model title, as
  # at 4.0.0, and keeps the resolved priors.
  if (.brma_is_only_priors(object)) {
    if (is.null(object[["priors"]])) {
      stop("'summary' requires a fitted brma object.", call. = FALSE)
    }
    return(.summary_brma_only_priors(object))
  }

  ### provide the estimates tables: on the original predictor scale unless
  ### 'standardized_coefficients'; formula parameters without BayesTools'
  ### transformation to the original scale on the standardized scale, with a
  ### note on the tables that show them
  fallback <- .with_original_scale_fallback(object, function(object, transform_scaled) {
    .summary_brma_estimate_sections(
      object                    = object,
      probs                     = probs,
      include_mcmc_diagnostics  = include_mcmc_diagnostics,
      standardized_coefficients = !transform_scaled,
      conditional               = conditional,
      is_robma                  = is_robma
    )
  }, original = !standardized_coefficients, per_formula = TRUE)
  sections <- .summary_brma_original_scale_note(object, fallback)

  ### provide RoBMA inclusion summaries
  if (is_robma) {
    inclusion <- .summary.RoBMA_inclusion_tables(
      object                   = object,
      include_mcmc_diagnostics = include_mcmc_diagnostics,
      logBF                    = logBF,
      BF01                     = BF01
    )
  } else {
    inclusion <- list(
      inclusion_components = list(),
      inclusion_mods       = list(),
      inclusion_scale      = list(),
      inclusion_random     = list()
    )
  }

  out <- list(
    name                        = .summary.brma_model_names(object),
    known_v_backend             = .brma_mv_known_v_backend_metadata(object),
    inclusion_components        = inclusion[["inclusion_components"]],
    inclusion_mods              = inclusion[["inclusion_mods"]],
    inclusion_scale             = inclusion[["inclusion_scale"]],
    inclusion_random            = inclusion[["inclusion_random"]],
    estimates                    = sections[["estimates"]],
    estimates_conditional        = sections[["estimates_conditional"]],
    estimates_mods               = sections[["estimates_mods"]],
    estimates_mods_conditional   = sections[["estimates_mods_conditional"]],
    estimates_scale              = sections[["estimates_scale"]],
    estimates_scale_conditional  = sections[["estimates_scale_conditional"]],
    estimates_random             = sections[["estimates_random"]],
    estimates_random_conditional = sections[["estimates_random_conditional"]],
    estimates_bias               = sections[["estimates_bias"]],
    estimates_bias_conditional   = sections[["estimates_bias_conditional"]]
  )
  out[["selection_sensitivity_diagnostics"]] <-
    object[["selection_sensitivity_diagnostics"]]
  out[["selection_model"]] <- .data_selection_model(object[["data"]])
  out[["selection_sampling"]] <- .selection_postfit_target_metadata(
    object[["data"]]
  )[["sampling_structure"]]

  class(out) <- "summary.brma"
  attr(out, "mods")         <- is_mods
  attr(out, "scale")        <- is_scale
  attr(out, "random")       <- is_random
  attr(out, "multilevel")   <- is_multilevel
  attr(out, "bias")         <- is_bias
  attr(out, "RoBMA")        <- is_robma
  attr(out, "outcome_type") <- outcome_type

  return(out)
}


# The estimates tables of summary.brma() (common, location, scale, random,
# and publication-bias estimates, with their conditional versions) with
# formula coefficients and random-effect quantities on the standardized scale
# ('standardized_coefficients') or on the original predictor scale.
.summary_brma_estimate_sections <- function(object, probs, include_mcmc_diagnostics,
                                            standardized_coefficients, conditional,
                                            is_robma) {

  is_mods   <- .is_mods(object)
  is_scale  <- .is_scale(object)
  is_random <- .is_random(object)
  is_bias   <- .is_bias(object)

  ### provide common estimates
  common_parameters <- intersect(
    c("mu", "tau", "rho"),
    names(attr(object[["fit"]], "prior_list"))
  )
  estimates_common_pair <- .summary_estimates_pair(
    enabled                  = length(common_parameters) > 0L,
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma,
    conditional              = conditional,
    main_args                = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_parameters        = common_parameters,
      random_effects_summary = "none",
      title                  = if (is_mods || is_scale) "Common Estimates" else "Estimates"
    ),
    conditional_args         = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_parameters        = common_parameters,
      random_effects_summary = "none",
      title                  = if (is_mods || is_scale) {
        "Conditional Common Estimates"
      } else {
        "Conditional Estimates"
      }
    )
  )
  estimates_common             <- estimates_common_pair[["estimates"]]
  estimates_common_conditional <- estimates_common_pair[["conditional"]]

  ### provide regression estimates for the effect size meta-regression
  location_remove_parameters <- if (
    .location_omit_fixed_zero_intercept(
      object, transform_scaled = !standardized_coefficients
    )
  ) {
    "mu_intercept"
  } else {
    NULL
  }
  estimates_mods_pair <- .summary_estimates_pair(
    enabled                  = is_mods || is_random,
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma,
    conditional              = conditional,
    main_args                = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_formulas          = "mu",
      remove_parameters      = location_remove_parameters,
      random_effects_summary = "none",
      formula_prefix         = FALSE,
      title                  = if (is_scale || is_random) "Location" else "Meta-Regression"
    ),
    conditional_args         = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_formulas          = "mu",
      remove_parameters      = location_remove_parameters,
      random_effects_summary = "none",
      formula_prefix         = FALSE,
      title                  = if (is_scale || is_random) {
        "Conditional Location"
      } else {
        "Conditional Meta-Regression"
      }
    )
  )
  estimates_mods             <- .summary_location_repair_row_labels(
    estimates = estimates_mods_pair[["estimates"]],
    object    = object
  )
  estimates_mods_conditional <- .summary_location_repair_row_labels(
    estimates = estimates_mods_pair[["conditional"]],
    object    = object
  )

  ### provide regression estimates for the scale meta-regression
  scale_footnotes <- .summary_scale_footnotes(object)
  scale_formulas       <- .summary_scale_formula_parameters(object)
  scale_formula_prefix <- is_random || length(scale_formulas) > 1L
  estimates_scale_pair <- .summary_estimates_pair(
    enabled                  = is_scale,
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma,
    conditional              = conditional,
    main_args                = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_formulas          = scale_formulas,
      random_effects_summary = "none",
      formula_prefix         = scale_formula_prefix,
      title                  = "Scale",
      footnotes              = scale_footnotes
    ),
    conditional_args         = list(
      transform_factors      = TRUE,
      transform_scaled       = !standardized_coefficients,
      keep_formulas          = scale_formulas,
      random_effects_summary = "none",
      formula_prefix         = scale_formula_prefix,
      title                  = "Conditional Scale",
      footnotes              = scale_footnotes
    )
  )
  estimates_scale             <- .summary_scale_row_labels(
    estimates      = estimates_scale_pair[["estimates"]],
    object         = object,
    formula_prefix = scale_formula_prefix
  )
  estimates_scale_conditional <- .summary_scale_row_labels(
    estimates      = estimates_scale_pair[["conditional"]],
    object         = object,
    formula_prefix = scale_formula_prefix
  )

  ### provide publication bias estimates
  bias_footnotes <- if (.is_weightfunction(object)) "P-value intervals for publication bias weights omega correspond to one-sided p-values."
  estimates_bias_pair <- .summary_estimates_pair(
    enabled                  = is_bias,
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma,
    conditional              = conditional,
    main_args                = list(
      keep_parameters        = c("bias", "omega", "PET", "PEESE"),
      random_effects_summary = "none",
      title                  = "Publication Bias",
      footnotes              = bias_footnotes
    ),
    conditional_args         = list(
      keep_parameters        = c("bias", "omega", "PET", "PEESE"),
      random_effects_summary = "none",
      title                  = "Conditional Publication Bias",
      footnotes              = bias_footnotes
    )
  )
  estimates_bias             <- estimates_bias_pair[["estimates"]]
  estimates_bias_conditional <- estimates_bias_pair[["conditional"]]

  ### provide random-effect component estimates
  estimates_random_pair <- .summary_estimates_pair(
    enabled                  = .summary_random_components_enabled(object),
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma,
    conditional              = conditional,
    main_args                = list(
      keep_parameters         = "random",
      transform_scaled        = !standardized_coefficients,
      random_effects_summary  = "standard",
      random_effects_metadata = TRUE,
      formula_prefix          = FALSE,
      title                   = "Random"
    ),
    conditional_args         = list(
      keep_parameters         = "random",
      transform_scaled        = !standardized_coefficients,
      random_effects_summary  = "standard",
      random_effects_metadata = TRUE,
      formula_prefix          = FALSE,
      title                   = "Conditional Random"
    )
  )
  estimates_random <- .summary_random_repair_parameter_names(
    estimates = estimates_random_pair[["estimates"]],
    object    = object
  )
  estimates_random_conditional <- .summary_random_repair_parameter_names(
    estimates = estimates_random_pair[["conditional"]],
    object    = object
  )

  return(list(
    estimates                    = estimates_common,
    estimates_conditional        = estimates_common_conditional,
    estimates_mods               = estimates_mods,
    estimates_mods_conditional   = estimates_mods_conditional,
    estimates_scale              = estimates_scale,
    estimates_scale_conditional  = estimates_scale_conditional,
    estimates_random             = estimates_random,
    estimates_random_conditional = estimates_random_conditional,
    estimates_bias               = estimates_bias,
    estimates_bias_conditional   = estimates_bias_conditional
  ))
}

# The estimates sections of a summary computed by
# .with_original_scale_fallback(): the location, scale and random-effect
# tables (and their conditional versions) that show a standardized formula
# parameter carry the note that names it. The random-effect blocks are
# converted with the location formula.
.summary_brma_original_scale_note <- function(object, fallback) {

  sections <- fallback[["value"]]
  if (is.null(fallback[["parts"]])) {
    return(sections)
  }

  # (without moderators, the location table holds the intercept only, which
  # the standardization of random-effect slopes does not change)
  notes <- list(
    estimates_mods   = .original_scale_output_note(
      object, fallback, if (.is_mods(object)) "mu" else character()
    ),
    estimates_scale  = .original_scale_output_note(
      object, fallback, .summary_scale_formula_parameters(object)
    ),
    estimates_random = .original_scale_output_note(
      object, fallback, .original_scale_random_parameters(object),
      shown = "random-effect quantities are reported for the standardized predictors"
    )
  )
  for (section in names(notes)) {
    for (table in c(section, paste0(section, "_conditional"))) {
      sections[[table]] <- .attach_original_scale_note(sections[[table]], notes[[section]])
    }
  }

  sections
}

#' @rdname summary.brma
#' @param x a `summary.brma` or fitted `brma` object.
#' @export
print.summary.brma <- function(x, ...) {

  x_print <- .summary_brma_prepare_print_sections(x)

  cat("\n")
  cat(x_print[["name"]])
  cat("\n")

  for (type in .summary_brma_sections) {
    if (length(x_print[[type]]) > 0) {
      cat("\n")
      print(x_print[[type]])
    }
  }


  cat("\n")

  return(invisible(x))
}


# The table sections of a summary.brma object in print order: the single
# definition behind printing, the data-frame export and the summary of an
# `only_priors` object. The construction of a fitted summary fills the same
# elements.
.summary_brma_sections <- c(
  "inclusion_components", "inclusion_mods", "inclusion_scale",
  "inclusion_random",
  "estimates", "estimates_conditional",
  "estimates_mods", "estimates_mods_conditional",
  "estimates_scale", "estimates_scale_conditional",
  "estimates_random", "estimates_random_conditional",
  "estimates_bias", "estimates_bias_conditional"
)

# The summary of an `only_priors` object: the model title and no table, as the
# release printed it, with the resolved priors in the `priors` element.
.summary_brma_only_priors <- function(object) {

  out <- list(name = .summary.brma_model_names(object))
  for (type in .summary_brma_sections) {
    out[[type]] <- list()
  }
  out[["priors"]] <- object[["priors"]]

  class(out) <- "summary.brma"
  attr(out, "mods")         <- .is_mods(object)
  attr(out, "scale")        <- .is_scale(object)
  attr(out, "random")       <- .is_random(object)
  attr(out, "multilevel")   <- .is_multilevel(object)
  attr(out, "bias")         <- .is_bias(object)
  attr(out, "RoBMA")        <- .is_RoBMA(object)
  attr(out, "outcome_type") <- .outcome_type(object)

  return(out)
}


# The constructions without a fitted model: an `only_data` object (no priors,
# no fit), which summary() shows as its data, and an `only_priors` object
# without a BayesTools fit, which summary() shows by its title.
.brma_is_only_data <- function(object) {

  return(identical(attr(object, "analysis", exact = TRUE)$state, "data"))
}

.brma_is_only_priors <- function(object) {

  return(identical(attr(object, "analysis", exact = TRUE)$state, "priors"))
}


#' @title Convert brma Summaries to a Data Frame
#'
#' @description Converts the non-empty tables displayed by a fitted
#' \code{brma} object or its \code{summary.brma} result to one plain,
#' long-form data frame. The leading
#' \code{component} column identifies the summary section and
#' \code{parameter} retains the displayed row label. Printed quantile labels
#' are returned as syntactic \code{CI_} column names.
#'
#' @param x a fitted \code{brma} or \code{summary.brma} object.
#' @param row.names \code{NULL} or a character vector giving the row names.
#' @param optional logical; passed to the final data-frame coercion.
#' @param stringsAsFactors accepted for compatibility with \code{data.frame()}.
#' @param ... for a fitted object, additional arguments passed to
#' \code{summary.brma()}; otherwise unused.
#'
#' @return A plain \code{data.frame} containing all displayed summary rows.
#' Notes of tables reported on the standardized scale because their
#' original-scale coefficients are unavailable (see [summary.brma()]) are kept
#' in the attribute \code{original_scale_unavailable}, named by component, and
#' signalled once with a warning of class \code{RoBMA_original_scale_unavailable}.
#' An object created with \code{only_data = TRUE} or \code{only_priors = TRUE}
#' has no fitted model to export and stops with an error of class
#' \code{RoBMA_unfitted_object} (also of class
#' \code{RoBMA_unsupported_request}); \code{summary()} shows the data of an
#' \code{only_data} object, and the summary of an \code{only_priors} object
#' shows the priors in its \code{priors} element.
#'
#' @export
as.data.frame.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  .require_analysis(x)

  # the constructions that summary() returns as data or priors (see there)
  if (.brma_is_only_data(x) || .brma_is_only_priors(x)) {
    stop(structure(
      class = c("RoBMA_unfitted_object", "RoBMA_unsupported_request",
                "error", "condition"),
      list(message = paste0(
        "An object created with 'only_data = TRUE' or 'only_priors = TRUE' has ",
        "no fitted model to export. Use summary() to show its data, or the ",
        "'priors' element of its summary to show its priors."
      ), call = NULL)
    ))
  }

  output <- as.data.frame.summary.brma(
    x                = summary(x, ...),
    row.names        = row.names,
    optional         = optional,
    stringsAsFactors = stringsAsFactors
  )

  return(output)
}


#' @rdname as.data.frame.brma
#' @export
as.data.frame.summary.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {

  x_data <- .summary_brma_prepare_print_sections(x)
  # the labels of .summary_brma_sections, in the same order
  components <- stats::setNames(
    c("inclusion", "inclusion location", "inclusion scale", "inclusion random",
      "common", "conditional common", "location", "conditional location",
      "scale", "conditional scale", "random", "conditional random",
      "bias", "conditional bias"),
    .summary_brma_sections
  )

  tables <- lapply(names(components), function(section) {
    table <- x_data[[section]]
    if (length(table) == 0L) {
      return(NULL)
    }

    .output_table_as_long_data_frame(
      table            = table,
      component        = components[[section]],
      stringsAsFactors = stringsAsFactors
    )
  })

  output <- .output_bind_long_data_frames(
    tables    = tables,
    row.names = row.names,
    optional  = optional
  )
  output <- .export_original_scale_note(output, stats::setNames(lapply(names(components), function(section) {
    attr(x[[section]], "original_scale_unavailable", exact = TRUE)
  }), components))

  return(output)
}

.summary_brma_component_inclusion <- function(x) {

  random_inclusion <- x[["inclusion_random"]]
  if (length(random_inclusion) > 0L && nrow(random_inclusion) > 0L) {
    labels <- .summary_random_component_labels(rownames(random_inclusion))
    random_inclusion <- .summary_inclusion_relabel_warnings(random_inclusion, labels)
    rownames(random_inclusion) <- labels
    inclusion <- .summary_brma_combine_tables(
      tables = list(x[["inclusion_components"]], random_inclusion),
      title = "Component Inclusion"
    )
    indices <- order(rownames(inclusion) == "Publication Bias")
    return(.summary.inclusion_subtable(
      table = inclusion, indices = indices,
      row_labels = rownames(inclusion)[indices], title = "Component Inclusion"
    ))
  }

  return(x[["inclusion_components"]])
}

.summary_random_component_labels <- function(labels) {

  paste0("Heterogeneity: ", labels)
}

.summary_brma_prepare_print_sections <- function(x) {

  x[["inclusion_components"]] <- .summary_brma_component_inclusion(x)
  random_inclusion <- x[["inclusion_random"]]
  if (length(random_inclusion) > 0L && nrow(random_inclusion) > 0L) {
    x[["inclusion_random"]] <- list()
  }

  x[["estimates_random"]] <- .summary_brma_random_section_for_print(
    random = x[["estimates_random"]],
    title  = "Random"
  )
  x[["estimates_random_conditional"]] <- .summary_brma_random_section_for_print(
    random = x[["estimates_random_conditional"]],
    title  = "Conditional Random"
  )

  if (isTRUE(attr(x, "random", exact = TRUE))) {
    mods  <- isTRUE(attr(x, "mods", exact = TRUE))
    scale <- isTRUE(attr(x, "scale", exact = TRUE))
    for (suffix in c("", "_conditional")) {
      prefix <- if (nzchar(suffix)) "Conditional " else ""
      sections <- paste0(c("estimates", if (!mods) "estimates_mods", "estimates_random"), suffix)
      common <- paste0("estimates", suffix)
      x[[common]] <- .summary_brma_combine_tables(
        tables = x[sections],
        title = paste0(prefix, if (mods || scale) "Common Estimates" else "Estimates")
      )
      for (section in setdiff(sections, common)) x[[section]] <- list()
      location <- paste0("estimates_mods", suffix)
      if (mods && length(x[[location]]) > 0L) {
        attr(x[[location]], "title") <- paste0(prefix, if (scale) "Location" else "Meta-Regression")
      }
    }
  }

  return(x)
}

.summary_brma_combine_tables <- function(tables, title) {

  tables <- Filter(function(table) length(table) > 0L && nrow(table) > 0L, tables)
  if (length(tables) == 0L) return(list())
  out <- .output_bind_long_data_frames(
    tables = lapply(tables, .output_plain_data_frame),
    row.names = make.unique(unlist(lapply(tables, rownames), use.names = FALSE))
  )
  class(out) <- class(tables[[1L]])
  for (column in colnames(out)) {
    sources <- lapply(tables, function(table) table[[column]])
    present <- which(!vapply(sources, is.null, logical(1L)))
    column_attributes <- attributes(sources[[present[[1L]]]])
    for (attribute in setdiff(names(column_attributes), c("names", "bound_operator"))) {
      attr(out[[column]], attribute) <- column_attributes[[attribute]]
    }
    out[[column]] <- .output_bind_bf_attributes(
      out[[column]], sources, vapply(tables, nrow, integer(1L))
    )
  }
  for (attribute in "type") {
    values <- unlist(unname(lapply(tables, function(table) {
      value <- attr(table, attribute, exact = TRUE)
      if (is.null(value)) return(NULL)
      stats::setNames(value, colnames(table))
    })))
    attr(out, attribute) <- if (length(values)) unname(values[colnames(out)]) else NULL
  }
  row_offset <- 0L
  for (i in seq_along(tables)) {
    rows <- row_offset + seq_len(nrow(tables[[i]]))
    tables[[i]] <- .summary_inclusion_relabel_warnings(tables[[i]], rownames(out)[rows])
    row_offset <- row_offset + nrow(tables[[i]])
  }
  for (attribute in c("parameters", "footnotes", "warnings")) {
    values <- unlist(unname(lapply(tables, attr, which = attribute, exact = TRUE)),
                     use.names = attribute %in% c("warnings", "footnotes"))
    attr(out, attribute) <- if (attribute == "footnotes") {
      BayesTools::hypothesis_unique_named_warnings(values)
    } else values
  }
  attr(out, "title") <- title
  attr(out, "rownames") <- attr(tables[[1L]], "rownames", exact = TRUE)
  out
}

.summary_brma_random_section_for_print <- function(random, title) {

  if (length(random) == 0L) {
    return(random)
  }

  out <- .summary_brma_random_estimates_for_print(random)
  if (length(out) == 0L) {
    return(out)
  }
  attr(out, "title") <- title
  attr(out, "rownames") <- attr(random, "rownames", exact = TRUE)

  return(out)
}

.summary_brma_random_estimates_for_print <- function(random) {

  metadata_cols <- c("Random name", "Random grouping", "Random structure")
  estimate_cols <- setdiff(colnames(random), metadata_cols)
  if (length(estimate_cols) == 0L) {
    return(list())
  }

  out <- random[, estimate_cols, drop = FALSE]

  return(out)
}

#' @rdname summary.brma
#' @export
print.brma <- function(x, ...) {
  .require_analysis(x)
  print(summary(x, ...))
}

# Store the default summary that print() and summary() show, so printing a fit
# does not recompute it. Every function that changes what summary() reads (the
# fit, data, priors, or selection-sensitivity diagnostics) stores it again. The
# package versions that computed it and the number-formatting options of its
# labels (quantiles, selection intervals) are stored beside it, so a fit saved
# under other versions or options is summarized anew. A summary that fails is
# not stored; summary() then gives the same error.
.brma_store_print_summary <- function(object) {

  object[["print_summary"]] <- NULL
  if (.brma_is_only_data(object) || .brma_is_only_priors(object)) {
    return(object)
  }

  stored_summary <- tryCatch(
    summary.brma(object),
    error = function(error) NULL
  )
  if (!is.null(stored_summary)) {
    object[["print_summary"]] <- list(
      source = attr(object, "analysis", exact = TRUE)$source,
      summary = stored_summary,
      context = .summary_stored_context()
    )
  }

  return(object)
}

# What a stored summary depends on besides the fitted object.
.summary_stored_context <- function() {

  return(list(
    RoBMA      = as.character(utils::packageVersion("RoBMA")),
    BayesTools = as.character(utils::packageVersion("BayesTools")),
    OutDec     = getOption("OutDec"),
    scipen     = getOption("scipen")
  ))
}

.summary_scale_formula_parameters <- function(object) {

  parameters <- .data_scale_formula_parameters(object[["data"]])
  if (length(parameters) == 0L) {
    return("log_tau")
  }

  parameters
}

.summary_scale_footnotes <- function(object) {

  if (!.is_random(object)) {
    return(paste0(
      "exp(intercept) corresponds to the between-study heterogeneity tau; ",
      "the meta-regression coefficients correspond to the multiplicative ",
      "effects on log-scale."
    ))
  }

  paste0(
    "exp(intercept) is the baseline heterogeneity SD (tau) of the indicated ",
    "target, already exponentiated. Other coefficients are changes in ",
    "log(SD); exp(coefficient) is an SD multiplier."
  )
}

# Scale rows are labelled from the label parts of the table rows (the
# 'quantities' attribute of BayesTools estimates tables), with the scale
# formula shown by its display name and the intercept, which log-intercept
# scale formulas sample as the baseline SD, as 'exp(intercept)'.
.summary_scale_row_labels <- function(estimates, object, formula_prefix) {

  if (length(estimates) == 0L || is.null(rownames(estimates))) {
    return(estimates)
  }

  quantities <- attr(estimates, "quantities", exact = TRUE)
  rows       <- match(rownames(estimates), quantities[["row"]])
  parts      <- quantities[["label_parts"]][rows]
  if (anyNA(rows) || any(vapply(parts, is.null, logical(1)))) {
    .stop_refit_required(
      "Scale summary rows have no catalog label parts. Refit the model with ",
      "the current RoBMA/BayesTools build."
    )
  }
  scale_names <- .summary_scale_display_names(object)
  parts <- lapply(parts, function(parts) {
    formula_parameter <- parts[["formula_parameter"]]
    if (formula_parameter %in% names(scale_names)) {
      parts[["formula_parameter"]] <- scale_names[[formula_parameter]]
    }
    if (identical(parts[["components"]], "intercept") &&
        length(parts[["levels"]]) == 0L) {
      parts[["transformation"]][[1L]] <- "exp"
    }
    parts
  })
  labels <- BayesTools::parameter_labels(
    parts,
    style          = "table",
    formula_prefix = formula_prefix
  )
  quantities[["row"]][rows] <- labels
  rownames(estimates)       <- labels
  attr(estimates, "quantities") <- quantities

  estimates
}

# Random-effect rows are labelled by RoBMA's quantity names, rendered from the
# label parts of their catalog quantities as BayesTools renders the rows
# (without the formula prefix, simplified).
.summary_random_repair_parameter_names <- function(estimates, object) {

  estimates  <- .summary_translate_scale_advice(estimates)
  parameters <- attr(estimates, "parameters", exact = TRUE)
  if (length(estimates) == 0L || is.null(parameters) ||
      is.null(rownames(estimates)) || is.null(object[["fit"]])) {
    return(estimates)
  }

  quantities <- BayesTools::parameter_catalog(object[["fit"]], apply_modifiers = FALSE)[["quantities"]]
  rows       <- match(parameters, quantities[["canonical_name"]])
  matched    <- !is.na(rows) & startsWith(quantities[["role"]][rows], "random_")
  if (!any(matched)) {
    return(estimates)
  }

  selected <- quantities[rows[matched], , drop = FALSE]
  labels <- rownames(estimates)
  labels[matched] <- .brma_random_parameter_io_labels(selected, "label")
  estimates <- .summary_inclusion_relabel_warnings(estimates, labels)
  rownames(estimates) <- labels
  parameters[matched] <- .brma_random_parameter_io_labels(selected, "selector")
  attr(estimates, "parameters") <- parameters

  estimates
}

# BayesTools explains a row it reports as NA on the original scale with its own
# argument, 'transform_scaled = FALSE'. summary() has no such argument: the
# fitted-scale values of the random table are those of
# 'standardized_coefficients = TRUE'.
.summary_translate_scale_advice <- function(estimates) {

  footnotes <- attr(estimates, "footnotes", exact = TRUE)
  if (length(footnotes) > 0L) {
    attr(estimates, "footnotes") <- sub(
      "'transform_scaled = FALSE'", "'standardized_coefficients = TRUE'",
      footnotes, fixed = TRUE
    )
  }

  return(estimates)
}

.summary_location_repair_row_labels <- function(estimates, object) {

  if (length(estimates) == 0L || is.null(rownames(estimates))) {
    return(estimates)
  }

  rownames(estimates) <- .location_repair_intercept_labels(
    labels = rownames(estimates),
    object = object
  )
  return(estimates)
}

.summary_scale_display_names <- function(object) {

  scale_specs <- .data_scale_component_specs(object[["data"]])
  if (length(scale_specs) == 0L) {
    return(character(0))
  }

  design <- .fitted_formula_design(object, "mu", required = FALSE)
  out <- vapply(scale_specs, function(spec) {

    for (allocation in design[["random_allocations"]]) {
      # The scale formula owns the root source. Its descendants inherit that
      # source and apply their own allocation factors.
      if (is.null(allocation[["parent"]]) &&
          identical(allocation[["source"]][["name"]], spec[["source"]])) {
        quantity <- if (isTRUE(allocation[["gate_only"]])) {
          "sd"
        } else {
          .brma_mv_allocation_aggregate_quantities(allocation)[["sd"]]
        }
        return(.brma_mv_allocation_parameter_name(
          .brma_mv_allocation_public_name(allocation),
          .brma_random_parameter_io_quantity(quantity)
        ))
      }
    }
    for (term in design[["random_effects"]]) {
      if (identical(term[["sd_binding"]][["source"]][["name"]],
                    spec[["source"]])) {
        owner <- if (identical(term[["block_name"]],
                               term[["component_label"]])) {
          term[["component"]]
        } else {
          term[["block_name"]]
        }
        return(.brma_mv_allocation_parameter_name(owner, "tau"))
      }
    }
    spec[["display_name"]]
  }, character(1))
  stats::setNames(out, vapply(scale_specs, `[[`, character(1), "parameter"))
}

.summary_estimates_table <- function(object, probs, include_mcmc_diagnostics,
                                     is_robma, conditional = FALSE, ...) {

  args <- list(
    fit                = object[["fit"]],
    apply_modifiers    = FALSE,
    conditional        = conditional,
    simplify_names     = TRUE,
    remove_diagnostics = !include_mcmc_diagnostics,
    remove_inclusion   = if (conditional) TRUE else is_robma,
    remove_spike_0     = FALSE,
    probs              = probs,
    diagnostic_columns = .summary_estimates_diagnostic_columns(
      include_mcmc_diagnostics
    )
  )
  args <- c(args, list(...))

  return(do.call(BayesTools::JAGS_estimates_table, args))
}

.summary_random_components_enabled <- function(object) {

  if (!.is_random(object)) {
    return(FALSE)
  }

  design <- .fitted_formula_design(object, "mu", required = FALSE)
  if (is.null(design) || length(design[["random_effects"]]) == 0L) {
    return(FALSE)
  }
  if (!.is_scale(object)) {
    return(TRUE)
  }

  quantities <- BayesTools::parameter_catalog(object[["fit"]], apply_modifiers = FALSE)[["quantities"]]
  if (any(quantities[["role"]] == "random_correlation" & !quantities[["internal"]])) {
    return(TRUE)
  }

  any(vapply(design[["random_effects"]], function(term) {
    binding <- term[["sd_binding"]]
    if (is.null(binding)) {
      return(TRUE)
    }
    length(binding[["factors_by_column"]]) > 0L ||
      length(binding[["allocations"]]) > 0L ||
      is.null(binding[["source"]])
  }, logical(1)))
}

.summary_estimates_pair <- function(enabled, object, probs,
                                    include_mcmc_diagnostics, is_robma,
                                    conditional, main_args,
                                    conditional_args = main_args) {

  if (!enabled) {
    return(list(estimates = list(), conditional = list()))
  }

  shared_args <- list(
    object                   = object,
    probs                    = probs,
    include_mcmc_diagnostics = include_mcmc_diagnostics,
    is_robma                 = is_robma
  )

  estimates <- do.call(
    .summary_estimates_table,
    c(shared_args, main_args)
  )

  if (conditional) {
    estimates_conditional <- do.call(
      .summary_estimates_table,
      c(shared_args, list(conditional = TRUE), conditional_args)
    )
  } else {
    estimates_conditional <- list()
  }

  return(list(
    estimates   = estimates,
    conditional = estimates_conditional
  ))
}

.summary.brma_model_names <- function(object) {

  is_mods       <- .is_mods(object)
  is_scale      <- .is_scale(object)
  is_multilevel <- .is_multilevel(object)

  if (.is_robust_RoBMA(object)) {
    model_name <- "Robust Bayesian Model-Averaged"
  } else if (.is_BMA(object)) {
    model_name <- "Bayesian Model-Averaged"
  } else {
    model_name <- "Bayesian"
  }

  if (inherits(object, "brma.mv")) {
    model_name <- paste(model_name, "Multivariate")
  }

  if (is_multilevel) {
    model_name <- paste(model_name, "Multilevel")
  }

  if (is_scale) {
    model_name <- paste(model_name, "Location-Scale")
  } else if (is_mods) {
    model_name <- paste(model_name, "Mixed-Effect")
  } else if (!.is_random(object) &&
             isTRUE(.fixed_tau_prior_value(object[["priors"]]) == 0)) {
    model_name <- paste(model_name, "Fixed-Effect")
  } else if (!is_mods && !is_scale) {
    model_name <- paste(model_name, "Random-Effects")
  }

  if ("bselmodel" %in% class(object)) {
    model_name <- paste(model_name, "Selection")
  } else if ("bPET" %in% class(object)) {
    model_name <- paste(model_name, "PET")
  } else if ("bPEESE" %in% class(object)) {
    model_name <- paste(model_name, "PEESE")
  }

  n_effects <- nrow(object[["data"]][["outcome"]])

  model_name <- paste(model_name, "Model")
  if (is_multilevel) {
    n_clusters <- length(unique(object[["data"]][["outcome"]][["cluster"]]))
    model_name <- paste(model_name, sprintf("(k = %1$i, clusters = %2$i)", n_effects, n_clusters))
  } else {
    model_name <- paste(model_name, sprintf("(k = %1$i)", n_effects))
  }

  return(model_name)
}

# Split product-space inclusion inference into summary sections.
.summary.RoBMA_inclusion_tables <- function(object, include_mcmc_diagnostics,
                                            logBF, BF01) {

  args <- list(
    fit                   = object[["fit"]],
    formula_prefix        = TRUE,
    logBF                 = logBF,
    BF01                  = BF01,
    BF_diagnostic_columns = .summary_BF_diagnostic_columns(
      include_mcmc_diagnostics
    )
  )

  inclusion <- do.call(BayesTools::JAGS_inference_table, args)

  parameters <- attr(inclusion, "parameters")
  parameter_roles <- attr(inclusion, "parameter_roles", exact = TRUE)
  row_labels <- rownames(inclusion)
  row_terms  <- .summary_formula_prior_terms(object, parameters)

  core_map <- c(
    mu                = "Effect",
    mu_intercept      = "Effect",
    tau               = "Heterogeneity",
    log_tau_intercept = "Heterogeneity",
    bias              = "Publication Bias"
  )
  core_parameters <- names(core_map)[names(core_map) %in% parameters]
  core_indices    <- match(core_parameters, parameters)

  random_indices      <- which(parameter_roles == "random_inclusion")
  random_slab_indices <- which(parameter_roles == "random_slab")

  mods_indices <- which(
    row_terms[["formula_parameter"]] == "mu" &
      !row_terms[["term"]] %in% c("", "intercept")
  )
  mods_indices <- setdiff(
    mods_indices,
    c(random_indices, random_slab_indices)
  )

  scale_indices <- which(
    row_terms[["formula_parameter"]] %in%
      .summary_scale_formula_parameters(object) &
      nzchar(row_terms[["term"]]) &
      !(row_terms[["formula_parameter"]] == "log_tau" &
          row_terms[["term"]] == "intercept")
  )
  scale_indices <- setdiff(
    scale_indices,
    c(random_indices, random_slab_indices)
  )

  output <- list(
    inclusion_components = .summary.inclusion_subtable(
      table      = inclusion,
      indices    = core_indices,
      row_labels = unname(core_map[core_parameters]),
      title      = "Component Inclusion"
    ),
    inclusion_mods = .summary.inclusion_subtable(
      table      = inclusion,
      indices    = mods_indices,
      row_labels = .summary_formula_term_label(
        object,
        row_terms[["formula_parameter"]][mods_indices],
        row_terms[["term"]][mods_indices]
      ),
      title      = if (.is_scale(object)) {
        "Location Inclusion"
      } else {
        "Meta-Regression Inclusion"
      }
    ),
    inclusion_scale = .summary.inclusion_subtable(
      table      = inclusion,
      indices    = scale_indices,
      row_labels = .summary_formula_term_label(
        object,
        row_terms[["formula_parameter"]][scale_indices],
        row_terms[["term"]][scale_indices]
      ),
      title      = "Scale Inclusion"
    ),
    inclusion_random = .summary.inclusion_subtable(
      table      = inclusion,
      indices    = random_indices,
      row_labels = .summary_random_inclusion_labels(
        object,
        parameters[random_indices],
        row_labels[random_indices]
      ),
      title      = "Random-Effect Inclusion"
    )
  )

  return(output)
}

# Random-effect inclusion rows are labelled by the SD they include, or by the
# component their gate includes (the arguments of its label parts).
.summary_random_inclusion_labels <- function(object, parameters, labels) {

  if (length(parameters) == 0L) {
    return(labels)
  }
  quantities <- BayesTools::parameter_catalog(object[["fit"]], apply_modifiers = FALSE)[["quantities"]]
  keys       <- quantities[["extraction_key"]]
  sd_names   <- .random_inclusion_sd_names(object)

  for (i in seq_along(parameters)) {
    gate <- match(parameters[[i]], quantities[["canonical_name"]])
    if (is.na(gate) || !identical(quantities[["role"]][[gate]], "random_inclusion")) {
      next
    }
    source <- keys[[gate]][["source_parameter"]]
    if (length(source) == 1L && !is.na(source) && source %in% names(sd_names)) {
      labels[[i]] <- sd_names[[source]]
    } else {
      labels[[i]] <- paste(
        quantities[["label_parts"]][[gate]][["random"]][["arguments"]],
        collapse = ","
      )
    }
  }

  labels
}


# The formula parameter and formula-syntax term of fitted prior-list entries
# that are fixed formula coefficients ("" for other entries), from the fitted
# formula name maps.
.summary_formula_prior_terms <- function(object, parameters) {

  prior_list <- attr(object[["fit"]], "prior_list", exact = TRUE)
  formula_parameters <- vapply(parameters, function(parameter) {
    formula_parameter <- if (parameter %in% names(prior_list)) {
      attr(prior_list[[parameter]], "parameter", exact = TRUE)
    }
    if (is.character(formula_parameter) && length(formula_parameter) == 1L &&
        !is.na(formula_parameter)) formula_parameter else ""
  }, character(1), USE.NAMES = FALSE)
  terms <- rep("", length(parameters))
  for (formula_parameter in setdiff(unique(formula_parameters), "")) {
    name_map <- .fitted_formula_name_map(object, formula_parameter, required = FALSE)
    fixed    <- name_map[name_map[["kind"]] == "fixed", , drop = FALSE]
    rows     <- which(formula_parameters == formula_parameter)
    matched  <- fixed[["term"]][match(parameters[rows], fixed[["jags_name"]])]
    terms[rows] <- ifelse(is.na(matched), "", matched)
  }
  formula_parameters[!nzchar(terms)] <- ""

  data.frame(
    parameter         = parameters,
    formula_parameter = formula_parameters,
    term              = terms,
    stringsAsFactors  = FALSE
  )
}


# Summary label of a formula term: the term, prefixed by the display name of
# its scale formula when the model has several scale formulas.
.summary_formula_term_label <- function(object, formula_parameter, term) {

  scale_names <- .summary_scale_display_names(object)
  prefixed    <- length(scale_names) > 1L &
    formula_parameter %in% names(scale_names)
  term[prefixed] <- paste0(
    "(", scale_names[formula_parameter[prefixed]], ") ", term[prefixed]
  )

  term
}

.summary_estimates_diagnostic_columns <- function(include_mcmc_diagnostics) {

  if (isTRUE(include_mcmc_diagnostics)) {
    return(c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  }

  return("none")
}

.summary_BF_diagnostic_columns <- function(include_mcmc_diagnostics) {

  if (isTRUE(include_mcmc_diagnostics)) {
    return("BF_error_percent")
  }

  return("none")
}

# Create a labelled BayesTools inclusion subtable.
.summary.inclusion_subtable <- function(table, indices, row_labels, title) {

  if (length(indices) == 0) {
    return(list())
  }

  output <- table[indices, , drop = FALSE]
  output <- .summary.inclusion_subtable_restore_BF_attributes(
    output  = output,
    table   = table,
    indices = indices
  )
  output <- .summary_inclusion_relabel_warnings(output, row_labels)
  rownames(output) <- row_labels

  attr(output, "parameters") <- row_labels
  attr(output, "title")      <- title

  return(output)
}

.summary_inclusion_relabel_warnings <- function(table, row_labels) {

  for (attribute in c("warnings", "footnotes")) {
    notes <- attr(table, attribute, exact = TRUE)
    keys <- names(notes)
    if (is.null(keys)) next
    indices <- match(keys, rownames(table))
    missing <- is.na(indices)
    indices[missing] <- match(keys[missing], attr(table, "parameters", exact = TRUE))
    matched <- !is.na(indices) & !is.na(keys) & nzchar(keys)
    if (attribute == "footnotes") {
      for (i in which(matched)) {
        prefix <- paste0(rownames(table)[[indices[[i]]]], ": ")
        if (startsWith(notes[[i]], prefix)) {
          notes[[i]] <- paste0(row_labels[[indices[[i]]]], ": ",
            substring(notes[[i]], nchar(prefix) + 1L))
        }
      }
    } else {
      # Conditional sample-count warnings declare their parameter key. Only
      # translate its field at the start of the standard warning sentence.
      for (i in which(matched)) {
        prefix <- paste0("Conditional summary for ", keys[[i]], " ")
        if (startsWith(notes[[i]], prefix)) {
          notes[[i]] <- paste0("Conditional summary for ", row_labels[[indices[[i]]]], " ",
            substring(notes[[i]], nchar(prefix) + 1L))
        }
      }
    }
    keys[matched] <- row_labels[indices[matched]]
    names(notes) <- keys
    attr(table, attribute) <- notes
  }
  table
}


# Restore row-level bounds after table subsetting. Unbounded BF columns also
# carry all-NA bound metadata even though they do not have BayesTools_BF class.
.summary.inclusion_subtable_restore_BF_attributes <- function(output, table,
                                                              indices) {

  for (column in intersect(colnames(output), colnames(table))) {
    if (inherits(table[[column]], "BayesTools_BF")) {
      output[[column]] <- table[[column]][indices]
    }
    bounds <- attr(table[[column]], "bound_operator", exact = TRUE)
    if (!is.null(bounds)) {
      attr(output[[column]], "bound_operator") <-
        .output_bf_bound_operators(bounds, nrow(table))[indices]
    }
  }

  return(output)
}
