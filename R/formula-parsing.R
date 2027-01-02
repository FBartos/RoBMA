# The formula and the contrasts of its factors are settled for the whole call. Reject
# contradictory formula attributes rather than allowing single predictors to switch.
.formula_choice <- function(value) {
  if (!is.character(value) || length(value) != 1L || !value %in% c("declared", "R")) {
    .invalid("Use formula_parsing = 'declared' or 'R'.")
  }
  unname(value)
}

.check_formula_source <- function(formula, key, parsing) {
  if (is.null(formula)) return(invisible(NULL))
  value <- attr(formula, "coding", exact = TRUE)
  if (!is.null(value) && (!identical(value, "declared") || parsing == "R")) {
    stop(errorCondition(paste("Remove the coding attribute from", key, "and set formula_parsing on the call."),
                        class = c("RoBMA_formula_coding", "RoBMA_data_error", "RoBMA_input_error"),
                        argument = key, call = NULL))
  }
  if (is.list(formula) && !inherits(formula, "formula")) {
    for (f in formula) .check_formula_source(f, key, parsing)
  }
  invisible(NULL)
}

# A prior of several terms with one shrinkage scale
.shrinkage_group <- function(law) {
  inherits(law, "bt_law") && identical(law$distribution, "regularized") && is.null(law$factor_law)
}

# A mistyped term or the name of a coefficient must not become a shrinkage group.
.check_prior_names <- function(input, formula, data, argument) {
  if (!is.list(input) || inherits(input, "bt_law")) return(invisible(NULL))
  object <- stats::terms(formula, data = data)
  terms <- attr(object, "term.labels")
  variables <- c(all.vars(formula), if (attr(object, "intercept") != 1L) "intercept")
  for (key in setdiff(names(input), terms)) {
    if (grepl("^[[:alnum:] ._-]+$", key) && !grepl("^(mu|log_tau)_", key) && !key %in% variables) next
    .invalid(sprintf("'%s' in '%s' is not a term of the formula. Its terms are %s. A shrinkage group needs a plain name, as in list(shrinkage = ).",
                     key, argument, paste0("'", terms, "'", collapse = ", ")))
  }
  for (key in intersect(names(input), terms)) {
    law <- input[[key]]
    if (.shrinkage_group(law) && !is.null(law$terms) && !identical(as.character(law$terms), key)) {
      .invalid(sprintf("'%s' in '%s' is a term of the formula and cannot be the name of a shrinkage group of other terms. Use another name, as in list(shrinkage = ).",
                       key, argument))
    }
  }
  invisible(NULL)
}

# The terms of a shrinkage group. Without 'terms' these are its own term or all
# that no other prior or group has.
.group_members <- function(input, key, terms) {
  if (!is.null(input[[key]]$terms)) return(input[[key]]$terms)
  if (key %in% terms) return(key)
  setdiff(terms, c(names(input), unlist(lapply(input, function(law) if (inherits(law, "bt_law")) law$terms))))
}

.formula_term_prior <- function(input, term, terms) {
  if (inherits(input, "bt_law")) {
    if (!is.null(input$terms) && !term %in% input$terms) return(NULL)
    return(input)
  }
  if (!is.list(input)) return(NULL)
  if (term %in% names(input)) return(input[[term]])
  for (key in names(input)) {
    law <- input[[key]]
    if (inherits(law, "structured_law") && term %in% law$terms) return(law)
    if (.shrinkage_group(law) && !key %in% terms && term %in% .group_members(input, key, terms)) return(law)
  }
  NULL
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Contrasts of the factors of a formula
#'
#' `.fixed_design()` passes them to `BayesTools::bt_design()`.
#'
#' @section Model and estimand of the contrast of a factor:
#' The contrast matrix fixes the design columns \eqn{X_t} for term \eqn{t}.
#' Its coefficient prior induces a law on the contribution \eqn{X_t\beta_t}.
#' All terms and both hypotheses have the same contrast of a factor.
#'
#' @section Derivation:
#' 1. Collect the prior of each main effect under both hypotheses. It can be a prior
#'    of all terms or that of a shrinkage group (`.formula_term_prior()`).
#' 2. `BayesTools::bt_factor_contrasts()` takes the contrast of these priors, or else
#'    `set_contrast_factor_predictors`.
#' 3. `.check_group_contrasts()` compares the contrast of a shrinkage group with those of its
#'    terms. `BayesTools::bt_expand_priors()` checks the other priors in `.group_priors()`.
#'
#' @section What must not change:
#' The prior of an interaction sets no contrast, also where a factor has no main effect.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-formula-parsing.R` and `tests/testthat/test-joint-priors.R`
#'
#' @param formula Formula of the location or of a log SD.
#' @param data Predictors.
#' @param setting One contrast, or a named one for each factor.
#' @param alternative,null Stated priors of the terms.
#' @param axes Names of the factors.
#' @return Named contrasts of the factors.
#' @noRd
.factor_contrasts <- function(formula, data, setting, alternative = NULL, null = NULL, axes = .formula_factors(formula, data)) {
  terms <- attr(stats::terms(formula, data = data), "term.labels")
  stated <- lapply(list(alternative, null), function(input) {
    Filter(function(law) inherits(law, c("bt_law", "bt_gate")),
           lapply(stats::setNames(nm = intersect(axes, terms)), .formula_term_prior, input = input, terms = terms))
  })
  tryCatch(BayesTools::bt_factor_contrasts(axes, setting, stated), BayesTools_design_error = function(e) {
    if (!inherits(e, "BayesTools_contrast_conflict")) .invalid(paste0(conditionMessage(e), " See set_contrast_factor_predictors."))
    stop(errorCondition(conditionMessage(e), class = unique(c("RoBMA_prior_contrast_conflict", "RoBMA_prior_error", "RoBMA_input_error", "RoBMA_error", class(e))), call = NULL))
  })
}

# The categorical predictors of a formula, also those made by a function, as factor(x)
.formula_factors <- function(formula, data) {
  names(Filter(function(axis) isTRUE(axis$categorical), BayesTools::bt_formula_axes(formula, data)))
}

# The contrast of a shrinkage group is that of its terms. A group of all other
# terms states it for its main effects, and can have interactions with other factors.
.check_group_contrasts <- function(design, input) {
  if (inherits(input, "bt_law")) input <- list(input)
  terms <- setdiff(unique(design$terms), "intercept")
  for (key in seq_along(input)) {
    law <- input[[key]]
    if (!.shrinkage_group(law) || is.null(law$contrast)) next
    members <- if (is.null(names(input))) (if (is.null(law$terms)) terms else law$terms) else .group_members(input, names(input)[key], terms)
    named <- !is.null(law$terms) || isTRUE(names(input)[key] %in% terms)
    fits <- unlist(lapply(intersect(members, terms), function(term) {
      coding <- design$term_contrast[[term]]
      # Independent contrasts that R parsing gives a treatment factor
      coding == law$contrast | names(coding) %in% design$promoted[[term]] & law$contrast == "treatment"
    }))
    if (length(fits) && (if (named) !all(fits) else !any(fits))) {
      stop(errorCondition(paste0("The shrinkage group has ", law$contrast, " contrasts and its terms have others. Omit the contrast of the group to use those of its factors."),
        class = c("BayesTools_formula_transform_unavailable", "RoBMA_input_error"), reason = "regularized_contrast_conflict", call = NULL))
    }
  }
}

.fixed_design <- function(formula, data, prefix, standardize, setting, alternative, null, parsing) {
  argument <- if (prefix == "mu") "prior_mods" else "prior_scale"
  .check_prior_names(alternative, formula, data, argument)
  .check_prior_names(null, formula, data, paste0(argument, "_null"))
  .flag(standardize, "standardize_continuous_predictors")
  contrast <- .factor_contrasts(formula, data, setting, alternative, null)
  design <- bt_design(formula, data, prefix = prefix, scale = standardize,
                      contrast = if (length(contrast)) contrast else "treatment", formula_parsing = parsing)
  .check_group_contrasts(design, alternative)
  .check_group_contrasts(design, null)
  overlap <- .r_overlapping_terms(design)
  if (length(overlap)) warning(warningCondition(
    paste("The formula is overspecified by R's coding in", paste(overlap, collapse = ", "),
          "because level indicators span another term."),
    class = "RoBMA_formula_parsing_overspecified", call = NULL))
  design
}

# An R-coded collection of level indicators can already span a lower
# order term. Detect this on the declared columns rather than sample rank.
.r_overlapping_terms <- function(design) {
  terms <- unique(design$terms)
  if (length(terms) < 2L) return(character())
  axes <- strsplit(terms, ":", fixed = TRUE)
  axes[terms == "intercept"] <- list(character())
  result <- logical(length(terms))
  for (j in seq_along(terms)) {
    if (!length(design$promoted[[terms[j]]])) next
    coded <- design$term_contrast[[terms[j]]]
    required <- setdiff(axes[[j]], names(coded)[coded == "independent"])
    result[j] <- any(vapply(axes[-j], function(lower) {
      all(lower %in% axes[[j]]) && all(required %in% lower)
    }, logical(1)))
  }
  terms[result]
}

# One message per model about the effects that its formulas leave out and that
# contrasts or centered predictors fix at zero. Terms that are absent from every
# model have none.
.restriction_note <- function(design, scale, random, component_scale, priors, nulls, parsing) {
  zero <- function(law) is.null(law) || (identical(law$distribution, "point") && law$lower == 0)
  cases <- function(d, where = "", block = NULL, correlated = TRUE, others = list()) {
    if (is.null(d)) return(NULL)
    found <- BayesTools::bt_restrictions(d, block, correlated, parsing == "declared", "standardize_continuous_predictors = FALSE", others)
    if (is.null(block)) {
      keep <- vapply(found$term, function(term) {
        ids <- c(term, d$ids[d$terms == term])
        !all(vapply(priors[ids], zero, NA)) || !all(vapply(nulls[ids], zero, NA))
      }, NA)
      found <- found[keep, , drop = FALSE]
    }
    if (!nrow(found)) return(NULL)
    found$message <- paste0(where, found$message)
    cbind(block = if (is.null(block)) NA_character_ else block, found)
  }
  plans <- if (length(random$components)) random$components else list(random$structure)
  blocks <- names(random$blocks)
  labels <- .component_labels(random, blocks)
  # Terms of one grouping factor complete each other.
  groups <- lapply(blocks, function(block) random$prediction_groups[[block]]$columns)
  scales <- if (isTRUE(component_scale$explicit)) list() else component_scale$roots
  all <- do.call(rbind, c(
    list(cases(design), cases(scale, "Scale formula: ")),
    lapply(unname(scales), function(root) cases(root$design, paste0("Scale formula of ", root$label, ": "))),
    lapply(seq_len(min(length(blocks), length(plans))), function(j) {
      same <- vapply(seq_along(plans), function(k) k != j && identical(groups[[j]], groups[[k]]), NA)
      # A random intercept has no design of its own
      others <- lapply(plans[same], function(plan) if (is.null(plan$design)) BayesTools::bt_design(~ 1, data.frame(row = 1)) else plan$design)
      cases(plans[[j]]$design, block = labels[j], correlated = plans[[j]]$type == "us", others = others)
    })))
  if (is.null(all)) return(invisible())
  message(structure(class = c("RoBMA_formula_restriction", "BayesTools_formula_restriction", "message", "condition"),
                    list(message = paste0(paste(unique(all$message), collapse = "\n"), "\n"), call = NULL, cases = all)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficients in original units
#'
#' Records the conversion of a location or scale formula for all outputs.
#'
#' @section Model and estimand of coefficients in original units:
#' For fitted columns \eqn{X} and coefficients \eqn{\beta} report \eqn{B\beta}
#' with \eqn{X_0B=X} for the columns \eqn{X_0} of the predictors in their own units.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_original_design()` returns the design of \eqn{X_0} and \eqn{B}. Its
#'    formula has the lower-order terms of all products of centered predictors, also
#'    those that the formula leaves out. They follow from the fitted coefficients.
#' 2. `added` are the terms with such rows. They have no prior inclusion of their own:
#'    `.contributor_event()` and the projections with an event of `NULL` use the union of the
#'    terms with a nonzero weight.
#'
#' @section What must not change:
#' The fitted model has no added coefficients. A note names the added terms.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-formula-parsing.R`
#'
#' @param design Fitted design.
#' @param data Its predictors.
#' @param subject Start of the note.
#' @return The original design with its `basis`, the `added` terms and a `note`.
#' @noRd
.original_record <- function(design, data, subject = "The formula leaves out") {
  original <- BayesTools::bt_original_design(design, data)
  added <- BayesTools::bt_added_terms(original, design, subject)
  c(original, list(added = added$added, note = added$note))
}

# The design and the map of the coefficients in the requested units
# Model and estimand in `.original_record()`.
.reporting <- function(a, d, standardized) {
  if (!standardized) return(a$original[[d$prefix]])
  basis <- diag(length(d$ids))
  dimnames(basis) <- list(d$ids, d$ids)
  list(design = d, basis = basis)
}

# The terms of a formula, and those that its original units add
# Model and estimand in `.original_record()`.
.term_names <- function(a, d = a$design) {
  if (!is.null(d)) c(unique(d$terms), a$original[[d$prefix]]$added)
}

# The design with all terms of `.term_names()`, which has the cells of their factors
# Model and estimand in `.original_record()`.
.full_design <- function(a, d = a$design) a$original[[d$prefix]]$design

# Posterior rows in which a fitted coefficient with a nonzero weight is included
# Model and estimand in `.original_record()`.
.contributor_event <- function(a, weights) {
  weights <- weights[rowSums(weights != 0) > 0, , drop = FALSE]
  if (!nrow(weights)) return(rep(TRUE, nrow(a$draws)))
  rowSums(BayesTools::bt_project(a$fit, weights)$included) > 0
}

# Notes on the coefficients in original units that the formula does not have, and on
# those that have a part of an interaction in models without their term
# Model and estimand in `.original_record()`.
.coefficient_notes <- function(a, d, standardized, prefix = "") {
  if (standardized || is.null(d)) return(character())
  own <- a$original[[d$prefix]]
  key <- paste0(prefix, unique(d$terms))
  chance <- vapply(key, function(id) if (id %in% names(a$model$inclusion)) a$model$inclusion[[id]] else 1, 0)
  possible <- d$terms %in% unique(d$terms)[chance > 0]
  optional <- unique(d$terms)[chance > 0 & chance < 1]
  moved <- vapply(seq_along(own$design$ids), function(i) any(own$basis[i, possible & d$terms != own$design$terms[i]] != 0), NA)
  mixed <- setdiff(unique(own$design$terms[moved & own$design$terms %in% optional]), "intercept")
  c(own$note, if (length(mixed)) paste0(
    "The inclusion of ", paste(mixed, collapse = ", "), " refers to the means of the other predictors. In original units ",
    if (length(mixed) > 1L) "these coefficients have parts of their interactions" else "this coefficient has a part of its interactions",
    ", also in models without ", if (length(mixed) > 1L) "these terms." else "this term."))
}
