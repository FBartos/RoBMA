# Formula coding is a call-level choice. Reject contradictory formula
# attributes rather than allowing individual predictors to switch parsers.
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

# The contrasts that a shrinkage group states for a named interaction are those
# of the fitted factors.
.check_pooled_contrast <- function(stated, fitted) {
  if (any(fitted != stated)) {
    stop(errorCondition("A pooled interaction must preserve its fitted factor contrasts. Omit the contrast of the group to use them.",
      class = c("BayesTools_formula_transform_unavailable", "RoBMA_input_error"),
      reason = "regularized_contrast_conflict", call = NULL))
  }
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

# All terms that a shrinkage group of one hypothesis has
.grouped_terms <- function(input, terms) {
  if (.shrinkage_group(input)) return(if (is.null(input$terms)) terms else input$terms)
  if (!is.list(input) || inherits(input, "bt_law")) return(character())
  unlist(lapply(names(input), function(key) if (.shrinkage_group(input[[key]])) .group_members(input, key, terms)))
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

.formula_prior_error <- function(term, factors, contrast, argument, source) {
  text <- sprintf("With formula_parsing = \"R\", the term '%s' of %s codes %s by level indicators. Use a treatment or independent prior in '%s' instead of '%s', or use formula_parsing = \"declared\".",
                  term, source, paste(sprintf("'%s'", factors), collapse = " and "), argument, contrast)
  stop(errorCondition(text, class = c("RoBMA_formula_parsing_prior", "RoBMA_prior_error"),
                      term = term, predictors = factors, argument = argument, call = NULL))
}

.fixed_design <- function(formula, data, prefix, standardize, coding, alternative, null, parsing,
                          source, validate = TRUE) {
  terms <- attr(stats::terms(formula, data = data), "term.labels")
  argument <- if (prefix == "mu") "prior_mods" else "prior_scale"
  .check_prior_names(alternative, formula, data, argument)
  .check_prior_names(null, formula, data, paste0(argument, "_null"))
  if (parsing == "declared") {
    contrast <- .resolve_contrasts(formula, data, coding, alternative, null)
    return(bt_design(formula, data, prefix = prefix, scale = standardize, contrast = contrast))
  }
  .flag(standardize, "standardize_continuous_predictors")
  categorical <- vapply(data, function(x) .categorical(x) && !(standardize && is.logical(x)), logical(1))
  factors <- c(intersect(all.vars(formula), names(data)[categorical]), .derived_factors(formula, data))
  factors <- intersect(factors, names(BayesTools::bt_formula_axes(formula, data)))
  if (!length(factors)) {
    return(bt_design(formula, data, prefix = prefix, scale = standardize,
                     contrast = "treatment", formula_parsing = "R"))
  }
  if (is.null(names(coding))) {
    if (length(coding) != 1L) .invalid("Name each categorical predictor's coding.")
    coding <- setNames(rep(coding, length(factors)), factors)
  }
  assigned <- .assign_contrasts(terms, factors, coding, alternative, null, by_term = TRUE)
  declared <- assigned$coding
  # A prior of a term sets the contrasts of this term, unless a shrinkage group
  # of the other hypothesis has it.
  overrides <- character()
  for (term in setdiff(terms, c(.grouped_terms(alternative, terms), .grouped_terms(null, terms)))) {
    axes <- intersect(factors, strsplit(term, ":", fixed = TRUE)[[1L]])
    if (!length(axes)) next
    stated <- list(.formula_term_prior(alternative, term, terms), .formula_term_prior(null, term, terms))
    value <- unique(unlist(lapply(stated, function(law) if (inherits(law, "bt_law")) law$contrast)))
    if (length(value) > 1L) .contrast_conflict(term)
    # An ordered prior of an interaction does not order its other factors.
    ordered <- any(vapply(stated, function(law) inherits(law, "structured_law") && identical(law$distribution, "ordered"), NA))
    if (length(value) && !(ordered && length(axes) > 1L)) overrides[term] <- value
  }
  design <- tryCatch(bt_design(formula, data, prefix = prefix, scale = standardize, contrast = declared,
                                formula_parsing = "R", term_contrasts = if (length(overrides)) overrides),
    BayesTools_formula_logical_indicator = function(e) {
      stop(errorCondition(conditionMessage(e), class = c("RoBMA_formula_parsing_logical",
        "BayesTools_formula_transform_unavailable", "RoBMA_prior_error"),
        reason = "logical_indicator_coding", argument = argument, call = NULL))
    })
  if (!validate) return(design)
  for (term in names(design$promoted)) {
    axes <- design$promoted[[term]]
    if (!length(axes)) next
    check <- function(law, key, fallback) {
      if (identical(law, FALSE) || (inherits(law, "bt_law") &&
          law$distribution == "point" && law$lower == 0)) return(invisible(NULL))
      # A stated univariate prior fits the level indicators of the term.
      if (inherits(law, "bt_law") && is.null(law$contrast) && !term %in% names(overrides)) return(invisible(NULL))
      value <- if (inherits(law, "bt_law") && !is.null(law$contrast)) law$contrast else fallback
      bad <- setdiff(value, c("treatment", "independent"))
      if (length(bad)) {
        if (inherits(law, "structured_law") && law$distribution == "ordered") bad <- "ordered"
        .formula_prior_error(term, axes, bad[[1L]], key, source)
      }
    }
    on <- .formula_term_prior(alternative, term, terms)
    off <- .formula_term_prior(null, term, terms)
    fallback <- if (term %in% names(overrides)) overrides[[term]] else declared[axes]
    if (!(is.list(alternative) && term %in% names(alternative) && is.null(on))) check(on, argument, fallback)
    if (!is.null(off)) check(off, paste0(argument, "_null"), fallback)
  }
  .check_interactions(assigned$interactions, function(entry) {
    # An unknown name of a term is refused with the priors.
    if (!entry$term %in% terms) return(entry$law$contrast)
    coded <- design$term_contrast[[entry$term]][entry$axes]
    # Level indicators fit every prior that passed the check above.
    coded[intersect(entry$axes, design$promoted[[entry$term]])] <- entry$law$contrast
    coded
  })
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

# One note per model of the coefficients of reference levels that its
# formulas fix at zero. Terms that are absent from every model have none.
.reference_zero_note <- function(design, scale, random, component_scale, priors, nulls) {
  zero <- function(law) is.null(law) || (identical(law$distribution, "point") && law$lower == 0)
  cases <- function(d, where, block = NA_character_) {
    if (is.null(d)) return(NULL)
    found <- BayesTools::bt_reference_zero(d)
    if (is.na(block)) {
      keep <- vapply(found$term, function(term) {
        ids <- c(term, d$ids[d$terms == term])
        !all(vapply(priors[ids], zero, NA)) || !all(vapply(nulls[ids], zero, NA))
      }, NA)
      found <- found[keep, , drop = FALSE]
    }
    if (nrow(found)) data.frame(where = where, block = block, found)
  }
  plans <- if (length(random$components)) random$components else list(random$structure)
  blocks <- names(random$blocks)
  scales <- if (isTRUE(component_scale$explicit)) list() else component_scale$roots
  all <- do.call(rbind, c(
    list(cases(design, "the location formula"), cases(scale, "the scale formula")),
    lapply(scales, function(root) cases(root$design, paste0("the scale formula of ", root$label))),
    lapply(seq_len(min(length(blocks), length(plans))), function(j) {
      cases(plans[[j]]$design, paste0("the random-effect block '", blocks[j], "'"), block = blocks[j])
    })))
  if (is.null(all)) return(invisible())
  main <- all$omitted == "intercept"
  text <- sprintf("'%s' has treatment contrasts%s and %s has no %s, so the %sreference level '%s' %s.",
    all$term, ifelse(main, "", paste0(" of '", all$factor, "'")), all$where,
    ifelse(main, "intercept", paste0("term '", all$omitted, "'")),
    ifelse(main, "", paste0("'", all$omitted, "' coefficient of the ")), all$reference,
    ifelse(is.na(all$block), "is fixed at zero", "has no random effect"))
  remedy <- paste("Add the missing term, use independent contrasts for a coefficient of every level,",
                  "or use formula_parsing = \"R\".")
  message(structure(class = c("RoBMA_formula_reference_zero", "BayesTools_formula_reference_zero", "message", "condition"),
                    list(message = paste0(paste(c(text, remedy), collapse = "\n"), "\n"), call = NULL, cases = all)))
}

# A likelihood remains identified by the fitted design even when a
# coefficient on the original scale has no unique representation. Retain
# the fitted basis for the affected formula and record which one it was.
.report_standardized <- function(design, requested) {
  if (requested || is.null(design) || !any(design$center != 0)) return(requested)
  tryCatch({
    bt_basis(design)
    FALSE
  }, BayesTools_design_basis_unavailable = function(e) TRUE)
}

# The coefficients of one term in original units, for a test or a plot
.original_basis <- function(design) {
  tryCatch(bt_basis(design), BayesTools_design_basis_unavailable = function(e) {
    stop(errorCondition(paste("The formula leaves out a lower-order term of an interaction, so its coefficients have no value in original units.",
                              "Use standardized_coefficients = TRUE."),
                        class = c("BayesTools_design_basis_unavailable", "RoBMA_unavailable", "RoBMA_error"), call = NULL))
  })
}

.report_note <- function(blocks) {
  affected <- attr(blocks, "standardized", exact = TRUE)
  if (length(affected)) {
    paste("Showing standardized coefficients for", paste(affected, collapse = ", "),
          "because their original-unit representation is unavailable.")
  }
}
