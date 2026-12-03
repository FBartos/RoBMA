# ============================================================================ #
# original-scale-fallback.R
# ============================================================================ #
#
# A model with standardized continuous predictors is fitted, and its
# coefficients are summarized, on the standardized scale; by default the
# summaries report them on the original predictor scale, which BayesTools
# derives from the fitted design. For some designs this transformation does
# not exist (BayesTools stops with a condition of class
# BayesTools_formula_transform_unavailable whose reason names a structural
# property of the design, such as '~ g:x' without 'g'). Such a model keeps its
# fit: each output that is reported on the original scale by default (or on
# request) is computed on the standardized scale instead and carries a note
# that says so.
#
# ============================================================================ #


# BayesTools' reasons for an original-scale transformation that the fitted
# design does not admit. They depend on the design only, not on the draws.
.original_scale_unavailable_reasons <- c(
  "original_scale_not_representable",
  "original_scale_not_identified"
)

.is_original_scale_unavailable <- function(condition) {

  inherits(condition, "BayesTools_formula_transform_unavailable") &&
    isTRUE(condition[["reason"]] %in% .original_scale_unavailable_reasons)
}


# 'compute(transform_scaled)' on the original scale when 'original' is TRUE.
# When BayesTools' original-scale transformation is unavailable for the fit
# (.original_scale_unavailable_reasons, by class and reason), 'compute(FALSE)'
# on the standardized scale instead. Returns the 'value' and the BayesTools
# condition of the unavailable transformation ('unavailable', NULL when the
# requested scale was computed). Other conditions propagate unchanged; when
# the standardized computation stops for the same cause too (BayesTools builds
# the original-scale map also for some standardized outputs), the condition of
# the original-scale computation is signalled.
.with_original_scale_fallback <- function(compute, original = TRUE) {

  if (!isTRUE(original)) {
    return(list(value = compute(FALSE), unavailable = NULL))
  }

  unavailable <- NULL
  value <- tryCatch(
    compute(TRUE),
    BayesTools_formula_transform_unavailable = function(condition) {
      if (!.is_original_scale_unavailable(condition)) {
        stop(condition)
      }
      unavailable <<- condition
      NULL
    }
  )
  if (is.null(unavailable)) {
    return(list(value = value, unavailable = NULL))
  }

  value <- tryCatch(
    compute(FALSE),
    BayesTools_formula_transform_unavailable = function(condition) {
      stop(if (.is_original_scale_unavailable(condition)) unavailable else condition)
    }
  )

  return(list(value = value, unavailable = unavailable))
}


# The note of an output computed on the standardized scale because the
# original-scale transformation is unavailable ('condition', from
# .with_original_scale_fallback()), with a few words on the cause: the formula
# (by its argument) and, where BayesTools names them, the terms. 'shown' says
# what the output reports instead.
.original_scale_note <- function(object, condition,
                                 shown = "coefficients are reported for the standardized predictors") {

  terms   <- condition[["terms"]]
  # BayesTools names terms of a fixed formula only
  formula <- .original_scale_formula_label(object, condition[["parameter"]], fixed = length(terms) > 0L)
  quoted  <- function(names) paste0("'", names, "'", collapse = ", ")
  cause   <- switch(
    condition[["reason"]],
    original_scale_not_representable = if (length(terms) > 0L) {
      paste0(
        if (length(terms) > 1L) "the terms " else "the term ", quoted(terms), " of ", formula,
        if (length(terms) > 1L) " lack" else " lacks", " lower-order terms"
      )
    } else {
      paste0(formula, " lacks lower-order terms of its standardized predictors")
    },
    original_scale_not_identified = paste0(
      "the original-scale coefficients of ", formula, " are not identified"
    )
  )

  paste0("Original-scale summary unavailable (", cause, "); ", shown, ".")
}

# The formula argument of a formula parameter, for the note: 'mods' (or the
# 'yi' formula) for "mu", 'scale' for "log_tau", and the component formula of
# a named list of scale formulas. The random-effect blocks of 'random' belong to
# the "mu" formula parameter too (BayesTools names no block in its condition),
# unless the cause is known to lie in the 'fixed' formula.
.original_scale_formula_label <- function(object, parameter, fixed = FALSE) {

  data <- object[["data"]]
  if (identical(parameter, "mu")) {
    location <- if (.is_mods(object)) .formula_parsing_formula_label("mods", data, NULL)
    if (fixed || !.is_random(object)) {
      return(if (is.null(location)) "the location formula" else location)
    }
    # whether the fixed coefficients have their map (then the cause lies in a
    # random-effect block); NA when BayesTools cannot tell
    fixed_map <- tryCatch(
      {
        BayesTools::JAGS_formula_coefficient_transform(object[["fit"]], "mu")
        TRUE
      },
      error = function(condition) if (.is_original_scale_unavailable(condition)) FALSE else NA
    )
    if (isTRUE(fixed_map) || is.null(location)) {
      return("'random'")
    }
    return(if (isFALSE(fixed_map)) location else paste(location, "or 'random'"))
  }
  for (component in names(.data_scale_component_specs(data))) {
    spec <- .data_scale_component_specs(data)[[component]]
    if (identical(spec[["parameter"]], parameter)) {
      return(.formula_parsing_formula_label(
        "scale", data, if (!identical(parameter, "log_tau")) component
      ))
    }
  }

  paste0("the '", parameter, "' formula")
}


# A BayesTools table with the note of the original-scale fallback: printed
# with the table warnings and readable from its attributes 'warnings' and
# 'original_scale_unavailable' (BayesTools' reason, formula parameter and
# terms, and the note).
.attach_original_scale_note <- function(table, note, condition) {

  if (is.null(note) || length(table) == 0L) {
    return(table)
  }
  attr(table, "warnings") <- c(attr(table, "warnings", exact = TRUE), note)
  attr(table, "original_scale_unavailable") <- list(
    reason    = condition[["reason"]],
    parameter = condition[["parameter"]],
    terms     = condition[["terms"]],
    note      = note
  )

  table
}


# The note of a fallback without a table to carry it (plots, draws): a warning
# of class RoBMA_original_scale_unavailable with BayesTools' reason, formula
# parameter and terms as fields.
.warn_original_scale_unavailable <- function(note, condition) {

  warning(structure(
    class = c("RoBMA_original_scale_unavailable", "warning", "condition"),
    list(
      message   = note,
      call      = NULL,
      reason    = condition[["reason"]],
      parameter = condition[["parameter"]],
      terms     = condition[["terms"]]
    )
  ))
}
