# ============================================================================ #
# formula-reference-zero.R
# ============================================================================ #
#
# The note of treatment-coded terms whose lower-order term a formula omits
# (`~ g + g:x`, `us(1 + g:x | id)`). BayesTools signals a message of class
# 'BayesTools_formula_reference_zero' each time it compiles such a formula,
# and a constructor compiles its formulas several times (prior assignment,
# random-effect and selection preparation, fitting). The constructors collect
# these messages and signal one note per call, built from the cases, with the
# remedies that work through RoBMA's arguments. Recompiling the formulas of an
# existing object is quiet: the note was given when the object was built.
#
# ============================================================================ #


# Evaluates 'expr', the construction of a model that returns the object, and
# signals one note of class 'RoBMA_formula_reference_zero' (keeping the
# BayesTools classes) for the distinct cases of the BayesTools notes signalled
# meanwhile, which are muffled. The restart marks the collection for
# .without_formula_reference_zero_note().
.with_formula_reference_zero_note <- function(expr) {

  cases  <- list()
  object <- withRestarts(
    withCallingHandlers(
      expr,
      BayesTools_formula_reference_zero = function(condition) {
        cases[[length(cases) + 1L]] <<- data.frame(
          parameter        = condition[["parameter"]],
          condition[["cases"]],
          stringsAsFactors = FALSE
        )
        invokeRestart("muffleMessage")
      }
    ),
    RoBMA_formula_reference_zero_collection = function() NULL
  )

  note <- .formula_reference_zero_note(
    cases = do.call(rbind, cases),
    data  = object[["data"]]
  )
  if (!is.null(note)) {
    message(note)
  }

  return(object)
}


# Evaluates 'expr', which recompiles formulas of an existing object, without
# the BayesTools note; during a construction the note goes to its collection.
.without_formula_reference_zero_note <- function(expr) {

  withCallingHandlers(
    expr,
    BayesTools_formula_reference_zero = function(condition) {
      if (is.null(findRestart("RoBMA_formula_reference_zero_collection"))) {
        invokeRestart("muffleMessage")
      }
    }
  )
}


# The note for the collected 'cases' (rows of the BayesTools field 'cases'
# with the formula parameter), NULL without a case. One paragraph per formula
# and random-effect block. The fields hold the distinct cases and the pooled
# fixed-effect terms, factors and blocks.
.formula_reference_zero_note <- function(cases, data) {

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
      message    = paste0(paste0(paragraphs, collapse = "\n"), "\n"),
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
# arguments.
.formula_reference_zero_paragraph <- function(cases, data) {

  block     <- cases[["block"]][[1L]]
  random    <- !is.na(block)
  sentences <- vapply(seq_len(nrow(cases)), function(i) {
    .formula_reference_zero_sentence(cases[i, , drop = FALSE], random = random)
  }, character(1))
  omitted   <- unique(cases[["omitted"]])
  omitted   <- ifelse(omitted == "1", "the intercept", paste0("'", omitted, "'"))
  omitted   <- paste0(omitted, collapse = " and ")

  if (random) {
    factors <- unique(cases[["factor"]])
    return(paste0(
      "In random-effect block '", block, "', ",
      paste0(sentences, collapse = "; "), ". ",
      "Add ", omitted, " to the block, or use prior_heterogeneity = ",
      "prior_random(", block, " = random_block(contrasts = c(",
      paste0(factors, " = \"independent\"", collapse = ", "), "))), ",
      "so that the reference level has a random effect."
    ))
  }

  argument <- .formula_reference_zero_argument(cases[["parameter"]][[1L]], data)
  terms    <- unique(cases[["term"]])
  remedies <- c(
    paste0("add ", omitted, " to ", argument[["formula"]]),
    paste0(
      "give ", paste0("'", terms, "'", collapse = " and "),
      if (length(terms) > 1L) " independent priors" else " an independent prior",
      " in ", argument[["prior"]], " (prior_factor(..., contrast = \"independent\"))"
    ),
    if (argument[["coding"]]) {
      paste0("use R's coding via attr(", argument[["object"]], ", \"coding\") <- \"R\"")
    }
  )
  remedies <- if (length(remedies) == 2L) {
    paste0(remedies, collapse = " or ")
  } else {
    paste0(
      paste0(remedies[-length(remedies)], collapse = ", "), ", or ",
      remedies[[length(remedies)]]
    )
  }

  paste0(
    "In ", argument[["formula"]], ", ", paste0(sentences, collapse = "; "), ". ",
    toupper(substr(remedies, 1L, 1L)), substr(remedies, 2L, nchar(remedies)),
    ", so that no coefficient of the reference level is fixed at zero."
  )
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


# The RoBMA arguments of a fixed-effect formula parameter: the formula, its
# prior argument, the object that carries a "coding" attribute, and whether
# RoBMA honours that attribute. 'mods' keeps it unless a 'random' formula is
# combined with it into the location formula, which is rebuilt without it.
.formula_reference_zero_argument <- function(parameter, data) {

  if (identical(parameter, "mu")) {
    return(list(
      formula = "'mods'",
      prior   = "'prior_mods'",
      object  = "mods",
      coding  = !.is_data_random(data)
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
      prior   = "'prior_scale'",
      object  = "scale",
      coding  = TRUE
    ))
  }

  list(
    formula = paste0("the '", component, "' formula of 'scale'"),
    prior   = paste0("'prior_scale' for '", component, "'"),
    object  = paste0("scale[[\"", component, "\"]]"),
    coding  = TRUE
  )
}
