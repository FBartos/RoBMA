# ============================================================================ #
# formula-reference-zero.R
# ============================================================================ #
#
# The note of treatment-coded terms whose lower-order term a formula omits
# (`~ g + g:x`, `us(1 + g:x | id)`). BayesTools signals a message of class
# 'BayesTools_formula_reference_zero' each time it compiles such a formula,
# and a constructor compiles its formulas several times (prior assignment,
# random-effect and selection preparation, fitting). Each constructor collects
# the cases of its own compilations and signals one note per call, built from
# the cases, with the remedies that work through RoBMA's arguments.
#
# The collection is explicit: the constructor opens a collection, which
# travels with the data of the object under construction until the
# constructor closes it and signals the note, and RoBMA's
# compilations of formulas (.formula_reference_zero_compile()) add their cases
# to the collection of the data they compile. Code that runs meanwhile without
# being part of the construction (a lazily evaluated prior argument, a calling
# handler) cannot add to it: another constructor collects its own cases and
# gives its own note, and the recompilation of an existing object, whose data
# carries no open collection, is quiet. The collection is not part of the
# model: the identity of a stored marginal likelihood (.marglik_identity()),
# which the constructor may compute, excludes it.
#
# ============================================================================ #


# Opens the collection of the construction of 'object' (its data checked,
# before its priors): returns the object whose data carries the collection.
.open_formula_reference_zero_note <- function(object) {

  collection <- new.env(parent = emptyenv())
  collection[["cases"]] <- list()
  collection[["open"]]  <- TRUE
  attr(object[["data"]], "formula_reference_zero_collection") <- collection

  return(object)
}


# Closes the collection of the built 'object', returns the object without it
# and signals one note of class 'RoBMA_formula_reference_zero' (keeping the
# BayesTools classes) for the distinct cases of the compilations of its
# formulas; none without a case. A construction that fails gives no note.
.close_formula_reference_zero_note <- function(object) {

  collection <- attr(object[["data"]], "formula_reference_zero_collection", exact = TRUE)
  if (!is.environment(collection) || !isTRUE(collection[["open"]])) {
    stop(
      "Internal error: the construction did not keep the collection of the ",
      "notes of treatment-coded terms with its data.",
      call. = FALSE
    )
  }
  collection[["open"]] <- FALSE
  attr(object[["data"]], "formula_reference_zero_collection") <- NULL

  note <- .formula_reference_zero_note(
    cases  = do.call(rbind, collection[["cases"]]),
    data   = object[["data"]],
    priors = object[["priors"]]
  )
  if (!is.null(note)) {
    message(note)
  }

  return(object)
}


# Evaluates 'expr', a BayesTools compilation of formulas of 'data' (the data
# of an object), and adds the cases of its BayesTools notes to the collection
# that the data carries while its object is constructed; otherwise (the data
# of an existing object) the notes are muffled. A note of class
# 'RoBMA_formula_reference_zero' was given by another construction and passes.
.formula_reference_zero_compile <- function(data, expr) {

  collection <- attr(data, "formula_reference_zero_collection", exact = TRUE)
  withCallingHandlers(
    expr,
    BayesTools_formula_reference_zero = function(condition) {
      if (inherits(condition, "RoBMA_formula_reference_zero")) {
        return()
      }
      if (is.environment(collection) && isTRUE(collection[["open"]])) {
        collection[["cases"]][[length(collection[["cases"]]) + 1L]] <- data.frame(
          parameter        = condition[["parameter"]],
          condition[["cases"]],
          stringsAsFactors = FALSE
        )
      }
      invokeRestart("muffleMessage")
    }
  )
}


# The note for the collected 'cases' (rows of the BayesTools field 'cases'
# with the formula parameter), NULL without a case. One paragraph per formula
# and random-effect block, and a last one with the remedy for the whole call,
# formula_parsing = "R" (R's coding gives no such case: BayesTools signals
# them only under the declared coding), which needs the assigned 'priors' of
# the call. The fields hold the distinct cases and the pooled fixed-effect
# terms, factors and blocks.
.formula_reference_zero_note <- function(cases, data, priors) {

  if (is.null(cases) || nrow(cases) == 0L) {
    return(NULL)
  }
  cases <- unique(cases)
  rownames(cases) <- NULL

  fixed  <- is.na(cases[["block"]])
  groups <- paste(cases[["parameter"]], ifelse(fixed, "", cases[["block"]]), sep = "\r")
  paragraphs <- vapply(
    split(cases, factor(groups, levels = unique(groups))),
    .formula_reference_zero_paragraph,
    character(1),
    data = data
  )

  structure(
    class = c(
      "RoBMA_formula_reference_zero", "BayesTools_formula_reference_zero",
      "BayesTools_formula_message", "message", "condition"
    ),
    list(
      message    = paste0(paste0(c(paragraphs, .formula_reference_zero_parsing_remedy(data, priors)), collapse = "\n"), "\n"),
      call       = NULL,
      cases      = cases,
      terms      = unique(cases[["term"]][fixed]),
      predictors = unique(cases[["factor"]]),
      blocks     = unique(cases[["block"]][!fixed])
    )
  )
}


# The paragraph of the cases of one formula or random-effect block: what is
# fixed at zero and why, then the remedies available through RoBMA's
# arguments: the lower-order terms whose addition leaves no case (omitted
# when they cannot be established) and the independent coding of the terms
# (of the factors, in a block).
.formula_reference_zero_paragraph <- function(cases, data) {

  block     <- cases[["block"]][[1L]]
  random    <- !is.na(block)
  sentences <- vapply(seq_len(nrow(cases)), function(i) {
    .formula_reference_zero_sentence(cases[i, , drop = FALSE], random = random)
  }, character(1))
  additions <- .formula_reference_zero_additions(
    cases   = cases,
    formula = .formula_reference_zero_formula(cases, data)
  )
  additions <- if (length(additions) > 0L) .formula_reference_zero_listing(additions)
  several   <- nrow(unique(cases[c("factor", "reference")])) > 1L

  if (random) {
    # the block and factor names as R argument names of the printed call
    factors  <- unique(cases[["factor"]])
    remedies <- paste0(c(
      if (!is.null(additions)) paste0("add ", additions, " to the block"),
      paste0(
        "use prior_heterogeneity = prior_random(", .formula_reference_zero_tag(block),
        " = random_block(contrasts = c(",
        paste0(.formula_reference_zero_tag(factors), " = \"independent\"", collapse = ", "),
        ")))"
      )
    ), collapse = ", or ")
    return(paste0(
      "In random-effect block '", block, "', ",
      paste0(sentences, collapse = "; "), ". ",
      toupper(substr(remedies, 1L, 1L)), substr(remedies, 2L, nchar(remedies)),
      if (several) {
        ", so that the reference levels have random effects."
      } else {
        ", so that the reference level has a random effect."
      }
    ))
  }

  argument <- .formula_reference_zero_argument(cases[["parameter"]][[1L]], data)
  terms    <- unique(cases[["term"]])
  remedies <- paste0(c(
    if (!is.null(additions)) paste0("add ", additions, " to ", argument[["formula"]]),
    paste0(
      "give ", paste0("'", terms, "'", collapse = " and "),
      if (length(terms) > 1L) " independent priors" else " an independent prior",
      " in ", argument[["prior"]], " (prior_factor(..., contrast = \"independent\"))"
    )
  ), collapse = " or ")

  paste0(
    "In ", argument[["formula"]], ", ", paste0(sentences, collapse = "; "), ". ",
    toupper(substr(remedies, 1L, 1L)), substr(remedies, 2L, nchar(remedies)),
    ", so that no coefficient of the reference level", if (several) "s",
    " is fixed at zero."
  )
}


# The remedy for every case of a call: R's coding of all its formulas. R's
# coding may also code other terms of the call by level indicators, whose
# mean-difference, orthonormal or ordered priors it refuses: the remedy names
# those priors, which have to change too. With the call's priors, R's coding
# of a location formula without an intercept may leave the original-scale
# coefficients of a standardized predictor unavailable
# (.formula_parsing_scale_offence()): the remedy then also names
# standardize_continuous_predictors = FALSE. It is withheld when R's coding of
# a formula of the call is unavailable for another reason.
.formula_reference_zero_parsing_remedy <- function(data, priors) {

  unavailable <- .formula_parsing_unavailable_priors(data, priors)
  if (is.null(unavailable)) {
    return(NULL)
  }
  scale <- if (nrow(unavailable) == 0L && isTRUE(.data_standardize_continuous_predictors(data))) {
    tryCatch(.formula_parsing_scale_offence(data, priors), error = function(condition) NULL)
  }

  paste0(
    "Alternatively, formula_parsing = \"R\" codes these terms by level indicators, ",
    "as stats::model.matrix() does; it applies R's coding to every formula of the call",
    if (nrow(unavailable) == 0L) "." else paste0(
      ", which then also needs a treatment or independent prior in place of the ",
      "mean-difference, orthonormal or ordered prior of each further term that it codes ",
      "by level indicators: ", paste0("'", unavailable[["term"]], "' in ", unavailable[["where"]], collapse = ", "), "."
    ),
    if (!is.null(scale)) paste0(
      " Here it also needs standardize_continuous_predictors = FALSE, since R's coding of ",
      .formula_parsing_formula_label("mods", data, NULL), " without an intercept leaves the ",
      "original-scale coefficients of the term '", scale[["term"]], "' unavailable."
    )
  )
}


# Names as R argument names (tags) in printed code: backquoted when not
# syntactic, such as a block named 'if'.
.formula_reference_zero_tag <- function(names) {

  vapply(names, function(name) deparse(as.name(name), backtick = TRUE), character(1), USE.NAMES = FALSE)
}


# The lower-order terms that 'formula' (of the cases of one formula or
# random-effect block) needs so that no case is left: a case term is coded by
# treatment contrasts in the factors of the paragraph's cases, and each term
# without one or more of these factors needs its own lower-order terms, down
# to the intercept ("1"). Terms the formula has are not listed. NULL when they
# cannot be established: no formula, or a case factor that is not a variable
# of its term.
.formula_reference_zero_additions <- function(cases, formula) {

  if (is.null(formula)) {
    return(NULL)
  }
  formula_terms <- stats::terms(formula)
  has_intercept <- identical(as.integer(attr(formula_terms, "intercept")), 1L)
  key           <- function(variables) paste0(sort(variables), collapse = ":")
  written       <- vapply(
    strsplit(attr(formula_terms, "term.labels"), ":", fixed = TRUE),
    key, character(1)
  )
  treatment     <- unique(cases[["factor"]])

  additions <- character()
  added     <- character()
  for (term in unique(cases[["term"]])) {
    variables <- strsplit(term, ":", fixed = TRUE)[[1L]]
    if (!all(cases[["factor"]][cases[["term"]] == term] %in% variables)) {
      return(NULL)
    }
    factors <- intersect(variables, treatment)
    for (size in seq_along(factors)) {
      for (removed in utils::combn(length(factors), size, simplify = FALSE)) {
        remaining <- setdiff(variables, factors[removed])
        if (length(remaining) == 0L) {
          if (has_intercept || "1" %in% added) next
          additions <- c(additions, "1")
          added     <- c(added, "1")
        } else if (!key(remaining) %in% c(written, added)) {
          additions <- c(additions, paste0(remaining, collapse = ":"))
          added     <- c(added, key(remaining))
        }
      }
    }
  }

  return(additions)
}


# The formula of the cases of one formula or random-effect block: 'mods' (or
# the right side of the 'yi' formula), a 'scale' formula, or the formula of
# the block's terms. NULL when the data have none.
.formula_reference_zero_formula <- function(cases, data) {

  parameter <- cases[["parameter"]][[1L]]
  block     <- cases[["block"]][[1L]]
  if (!is.na(block)) {
    for (term in attr(data[["location"]], "random_effects")[["terms"]]) {
      if (identical(term[["block_name"]], block)) {
        return(term[["term_formula"]])
      }
    }
    return(NULL)
  }
  if (identical(parameter, "mu")) {
    return(attr(data[["mods"]], "formula", exact = TRUE))
  }
  for (spec in .data_scale_component_specs(data)) {
    if (identical(spec[["parameter"]], parameter)) {
      return(spec[["formula"]])
    }
  }

  return(NULL)
}


# Terms as listed in the note: "1" is the intercept, the others are quoted,
# joined by commas and a final 'and'.
.formula_reference_zero_listing <- function(terms) {

  terms <- ifelse(terms == "1", "the intercept", paste0("'", terms, "'"))
  if (length(terms) == 1L) {
    return(terms)
  }

  paste0(paste0(terms[-length(terms)], collapse = ", "), " and ", terms[[length(terms)]])
}


# Why a case fixes a coefficient at zero (no random effect, in a block), from
# its fields, as BayesTools states it.
.formula_reference_zero_sentence <- function(case, random) {

  holder <- if (random) "the block" else "the formula"
  if (identical(case[["omitted"]], "1")) {
    return(paste0(
      "'", case[["term"]], "' is coded by treatment contrasts and ", holder,
      " has no intercept, so the reference level '", case[["reference"]], "' ",
      if (random) "has no random effect" else "is fixed at zero"
    ))
  }

  several <- isTRUE(case[["omitted_factor"]])
  paste0(
    "'", case[["term"]], "' codes '", case[["factor"]], "' by treatment ",
    "contrasts and ", holder, " has no term '", case[["omitted"]], "', so the '",
    case[["omitted"]], "' coefficient", if (several) "s", " of the reference ",
    "level '", case[["reference"]], "' ",
    if (random) {
      if (several) "have no random effect" else "has no random effect"
    } else {
      if (several) "are fixed at zero" else "is fixed at zero"
    }
  )
}


# The RoBMA arguments of a fixed-effect formula parameter: the formula ('mods'
# or the moderators of a 'yi' formula) and its prior argument.
.formula_reference_zero_argument <- function(parameter, data) {

  if (identical(parameter, "mu")) {
    return(list(
      formula = if (is.null(attr(data[["mods"]], "formula_yi", exact = TRUE))) "'mods'" else "the 'yi' formula",
      prior   = "'prior_mods'"
    ))
  }

  component <- NULL
  for (spec in .data_scale_component_specs(data)) {
    if (identical(spec[["parameter"]], parameter)) {
      component <- spec[["display_name"]]
    }
  }
  if (is.null(component)) {
    stop(
      "Internal error: no formula argument for the formula parameter '",
      parameter, "'.",
      call. = FALSE
    )
  }
  if (identical(parameter, "log_tau")) {
    return(list(
      formula = "'scale'",
      prior   = "'prior_scale'"
    ))
  }

  list(
    formula = paste0("the '", component, "' formula of 'scale'"),
    prior   = paste0("'prior_scale' for '", component, "'")
  )
}
