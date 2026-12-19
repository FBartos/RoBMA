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

.formula_term_prior <- function(input, term) {
  if (inherits(input, "bt_law")) {
    if (!is.null(input$terms) && !term %in% input$terms) return(NULL)
    return(input)
  }
  if (!is.list(input)) return(NULL)
  if (term %in% names(input)) return(input[[term]])
  for (law in input) {
    if (inherits(law, "structured_law") && term %in% law$terms) return(law)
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
  if (parsing == "declared") {
    contrast <- .resolve_contrasts(formula, data, coding, alternative, null)
    return(bt_design(formula, data, prefix = prefix, scale = standardize, contrast = contrast))
  }
  .flag(standardize, "standardize_continuous_predictors")
  terms <- attr(stats::terms(formula, data = data), "term.labels")
  categorical <- vapply(data, function(x) .categorical(x) && !(standardize && is.logical(x)), logical(1))
  factors <- intersect(all.vars(formula), names(data)[categorical])
  if (!length(factors)) {
    return(bt_design(formula, data, prefix = prefix, scale = standardize,
                     contrast = "treatment", formula_parsing = "R"))
  }
  if (is.null(names(coding))) {
    if (length(coding) != 1L) .invalid("Name each categorical predictor's coding.")
    coding <- setNames(rep(coding, length(factors)), factors)
  }
  if (!all(factors %in% names(coding))) .invalid("Name each categorical predictor's coding.")
  declared <- coding[factors]
  overrides <- character()
  argument <- if (prefix == "mu") "prior_mods" else "prior_scale"
  for (term in terms) {
    axes <- intersect(factors, strsplit(term, ":", fixed = TRUE)[[1L]])
    if (!length(axes)) next
    on <- .formula_term_prior(alternative, term)
    off <- .formula_term_prior(null, term)
    selected <- if (inherits(on, "bt_law")) on$contrast
    absent <- if (inherits(off, "bt_law")) off$contrast
    if (!is.null(selected) && !is.null(absent) && !identical(selected, absent)) {
      stop(errorCondition(paste("Conflicting prior contrasts for", term),
                          class = c("RoBMA_prior_contrast_conflict", "RoBMA_prior_error"), call = NULL))
    }
    value <- if (!is.null(selected)) selected else absent
    if (!is.null(value)) {
      if (term %in% factors) declared[term] <- value
      overrides[term] <- value
    }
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
      value <- if (inherits(law, "bt_law") && !is.null(law$contrast)) law$contrast else fallback
      bad <- setdiff(value, c("treatment", "independent"))
      if (length(bad)) {
        if (inherits(law, "structured_law") && law$distribution == "ordered") bad <- "ordered"
        .formula_prior_error(term, axes, bad[[1L]], key, source)
      }
    }
    on <- .formula_term_prior(alternative, term)
    off <- .formula_term_prior(null, term)
    fallback <- if (term %in% names(overrides)) overrides[[term]] else declared[axes]
    if (!(is.list(alternative) && term %in% names(alternative) && is.null(on))) check(on, argument, fallback)
    if (!is.null(off)) check(off, paste0(argument, "_null"), fallback)
  }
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

.report_note <- function(blocks) {
  affected <- attr(blocks, "standardized", exact = TRUE)
  if (length(affected)) {
    paste("Showing standardized coefficients for", paste(affected, collapse = ", "),
          "because their original-unit representation is unavailable.")
  }
}
