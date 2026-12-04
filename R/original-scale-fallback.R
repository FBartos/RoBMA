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
# fit. Each formula parameter (the location formula with its random-effect
# blocks, the scale formula, each scale component) is converted on its own:
# outputs that BayesTools can compute for a subset of the formula parameters
# keep the convertible ones on the original scale and report the others on
# the standardized scale; other outputs are computed on the standardized scale
# as a whole. Either way the output carries a note that names every
# standardized part with its reason.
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


# 'compute(object, transform_scaled)' on the original scale when 'original' is
# TRUE. When BayesTools' original-scale transformation is unavailable
# (.original_scale_unavailable_reasons, by class and reason), the parts of the
# model without it are found (.original_scale_parts()) and
# - with 'per_formula', 'compute()' runs on the original scale with only the
#   formula parameters whose transformation exists converted
#   (.original_scale_restrict()); use it only for outputs whose BayesTools
#   computation honours that restriction;
# - otherwise, or when that computation is unavailable too, 'compute(object,
#   FALSE)' runs on the standardized scale.
# Returns the 'value', the standardized 'parts' (NULL when the requested scale
# was computed) and 'whole': whether the whole output is on the standardized
# scale although some formula parameters have their transformation. Other
# conditions propagate unchanged.
.with_original_scale_fallback <- function(object, compute, original = TRUE, per_formula = FALSE) {

  if (!isTRUE(original)) {
    return(list(value = compute(object, FALSE), parts = NULL, whole = FALSE))
  }

  attempt <- function(object) {
    unavailable <- NULL
    value <- tryCatch(
      compute(object, TRUE),
      BayesTools_formula_transform_unavailable = function(condition) {
        if (!.is_original_scale_unavailable(condition)) {
          stop(condition)
        }
        unavailable <<- condition
        NULL
      }
    )
    list(value = value, unavailable = unavailable)
  }

  first <- attempt(object)
  if (is.null(first[["unavailable"]])) {
    return(list(value = first[["value"]], parts = NULL, whole = FALSE))
  }

  parts <- .original_scale_parts(object, first[["unavailable"]])
  kept  <- setdiff(
    names(attr(object[["fit"]], "formula_scale", exact = TRUE)),
    vapply(parts, `[[`, character(1L), "parameter")
  )
  if (per_formula && length(kept) > 0L) {
    partial <- attempt(.original_scale_restrict(object, kept))
    if (is.null(partial[["unavailable"]])) {
      return(list(value = partial[["value"]], parts = parts, whole = FALSE))
    }
  }

  return(list(value = compute(object, FALSE), parts = parts, whole = length(kept) > 0L))
}


# The formula parameters of a fit whose original-scale transformation is
# unavailable, each with BayesTools' condition: the coefficient transform of
# the formula parameter (BayesTools::JAGS_formula_coefficient_transform()) and,
# where that exists and the formula has random-effect blocks, the
# transformation of the parameter with its blocks
# (BayesTools::transform_scale_samples() restricted to it, on a few draws:
# the reasons depend on the design only). 'random' marks a part whose fixed
# coefficients have their transformation but whose random-effect blocks do
# not; BayesTools converts both with the one standardization of the formula
# parameter and names the blocks in the condition ('blocks', with their
# 'terms'). 'unavailable' is the condition of the output
# itself; when no formula parameter is found, it is the part ('random' NA:
# not located).
.original_scale_parts <- function(object, unavailable) {

  fit     <- object[["fit"]]
  scales  <- attr(fit, "formula_scale", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  check   <- function(expr) {
    tryCatch(
      {
        force(expr)
        NULL
      },
      BayesTools_formula_transform_unavailable = function(condition) {
        if (.is_original_scale_unavailable(condition)) condition
      }
    )
  }

  few   <- NULL
  parts <- list()
  for (parameter in names(scales)) {
    condition <- check(BayesTools::JAGS_formula_coefficient_transform(fit, parameter))
    random    <- FALSE
    if (is.null(condition) && length(designs[[parameter]][["random_effects"]]) > 0L) {
      if (is.null(few)) {
        few <- .original_scale_few_draws(fit)
      }
      condition <- check(BayesTools::transform_scale_samples(few, formula_scale = scales[parameter]))
      random    <- !is.null(condition)
    }
    if (!is.null(condition)) {
      parts[[length(parts) + 1L]] <- list(parameter = parameter, random = random, condition = condition)
    }
  }

  parameter <- unavailable[["parameter"]]
  if (length(parameter) != 1L || !is.character(parameter)) {
    parameter <- NA_character_
  }
  if (!parameter %in% vapply(parts, `[[`, character(1L), "parameter")) {
    parts[[length(parts) + 1L]] <- list(parameter = parameter, random = NA, condition = unavailable)
  }

  return(parts)
}

.original_scale_few_draws <- function(fit, n_draws = 3L) {

  draws <- as.matrix(.get_posterior_samples(fit))
  keep  <- unique(round(seq(1, nrow(draws), length.out = min(nrow(draws), n_draws))))

  BayesTools::JAGS_with_draws(fit, coda::mcmc.list(coda::mcmc(draws[keep, , drop = FALSE])))
}

# The object with the standardization of the formula parameters 'parameters'
# only: BayesTools' summaries convert those formula parameters to the original
# scale and report the others on the fitted scale (the formula_scale override
# that BayesTools::transform_scale_samples() takes as an argument).
.original_scale_restrict <- function(object, parameters) {

  scales <- attr(object[["fit"]], "formula_scale", exact = TRUE)
  attr(object[["fit"]], "formula_scale") <- scales[parameters]

  return(object)
}


# The formula parameter of the random-effect quantities ("mu", whose
# standardization BayesTools converts them with) when a random-effect block
# uses a standardized predictor; otherwise none (character()): the design of a
# block without standardized predictors, such as '1 | id', and so its
# quantities do not depend on the scale. A block without its term formula
# counts as using one.
.original_scale_random_parameters <- function(object) {

  fit        <- object[["fit"]]
  predictors <- sub("^mu_", "", names(attr(fit, "formula_scale", exact = TRUE)[["mu"]]))
  blocks     <- attr(fit, "formula_design", exact = TRUE)[["mu"]][["random_effects"]]
  if (!.is_random(object) || length(predictors) == 0L || length(blocks) == 0L) {
    return(character())
  }
  scaled <- vapply(blocks, function(block) {
    formula <- block[["term_formula"]]
    !inherits(formula, "formula") || any(all.vars(formula) %in% predictors)
  }, logical(1L))

  if (any(scaled)) "mu" else character()
}


# The record of the note (.original_scale_record()) of an output, or of a
# table of it, that shows the formula parameters 'parameters' (all when NULL)
# of a fallback ('fallback', from .with_original_scale_fallback()), or NULL
# when nothing it shows is standardized. The note names the standardized parts
# it shows with their causes; 'shown' says what the output reports when all
# of it is standardized ("all ..." when the whole output is, although some
# parts have their transformation); when only some of its formula parameters
# are, 'some' (a function of the labels of the standardized parts) says it.
.original_scale_output_note <- function(object, fallback, parameters = NULL,
                                        shown = "coefficients are reported for the standardized predictors",
                                        some = function(labels) {
                                          paste0("the coefficients of ", labels, " are reported for the standardized predictors")
                                        }) {

  parts <- fallback[["parts"]]
  if (is.null(parts)) {
    return(NULL)
  }
  # an output without standardized formula parameters does not change
  scaled <- names(attr(object[["fit"]], "formula_scale", exact = TRUE))
  shows  <- if (is.null(parameters)) scaled else intersect(parameters, scaled)
  if (length(shows) == 0L) {
    return(NULL)
  }
  if (isTRUE(fallback[["whole"]])) {
    shown <- paste("all", shown)
  } else {
    # parts without a located formula parameter concern every output
    parts <- Filter(function(part) {
      is.na(part[["parameter"]]) || is.null(parameters) || part[["parameter"]] %in% parameters
    }, parts)
    if (length(parts) == 0L) {
      return(NULL)
    }
    failing <- vapply(parts, `[[`, character(1L), "parameter")
    if (!all(shows %in% failing)) {
      shown <- some(.original_scale_part_labels(object, parts))
    }
  }

  return(.original_scale_record(object, parts, .original_scale_note(object, parts, shown), fallback[["whole"]]))
}


# The note of an output computed on the standardized scale because the
# original-scale transformation of 'parts' is unavailable, with a few words on
# each cause: the formula (by its argument) or the random-effect blocks and,
# where BayesTools names them, the terms. 'shown' says what the output reports
# instead.
.original_scale_note <- function(object, parts,
                                 shown = "coefficients are reported for the standardized predictors") {

  causes <- unique(vapply(parts, function(part) .original_scale_cause(object, part), character(1L)))

  paste0("Original-scale summary unavailable (", paste(causes, collapse = "; "), "); ", shown, ".")
}

.original_scale_cause <- function(object, part) {

  condition <- part[["condition"]]
  terms     <- condition[["terms"]]
  # the terms are those of the fixed formula unless BayesTools names blocks
  label     <- .original_scale_part_label(
    object, part, fixed = length(terms) > 0L && length(condition[["blocks"]]) == 0L
  )
  quoted    <- function(names) paste0("'", names, "'", collapse = ", ")

  switch(
    condition[["reason"]],
    original_scale_not_representable = if (length(terms) > 0L) {
      paste0(
        if (length(terms) > 1L) "the terms " else "the term ", quoted(terms), " of ", label,
        if (length(terms) > 1L) " lack" else " lacks", " lower-order terms"
      )
    } else {
      paste0(label, " lacks lower-order terms of its standardized predictors")
    },
    original_scale_not_identified = paste0(
      "the original-scale coefficients of ", label, " are not identified"
    )
  )
}

# The formula argument of a part, for the note: 'mods' (or the 'yi' formula)
# for "mu", 'random' for its random-effect blocks (the blocks BayesTools names
# in the condition, or 'random' TRUE; "'mods' or 'random'" when the cause is
# not located), 'scale' for "log_tau", and the component formula of a named
# list of scale formulas.
.original_scale_part_label <- function(object, part, fixed = FALSE) {

  data      <- object[["data"]]
  parameter <- part[["parameter"]]
  if (identical(parameter, "mu")) {
    location <- if (.is_mods(object)) .formula_parsing_formula_label("mods", data, NULL)
    blocks   <- part[["condition"]][["blocks"]]
    if (length(blocks) > 0L && !fixed) {
      return(paste0(
        "the ", paste0("'", blocks, "'", collapse = ", "),
        if (length(blocks) > 1L) " blocks" else " block", " of 'random'"
      ))
    }
    if (isTRUE(part[["random"]]) && !fixed) {
      return("'random'")
    }
    if (fixed || !.is_random(object) || isFALSE(part[["random"]])) {
      return(if (is.null(location)) "the location formula" else location)
    }
    return(if (is.null(location)) "'random'" else paste(location, "or 'random'"))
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

# The standardized parts as the text of a note: "'mods'", "'mods' and the 'a'
# formula of 'scale'", ...; the location formula also names 'random' when its
# random-effect blocks are standardized with it.
.original_scale_part_labels <- function(object, parts) {

  labels <- unlist(lapply(parts, function(part) {
    if (identical(part[["parameter"]], "mu")) {
      location <- if (.is_mods(object)) .formula_parsing_formula_label("mods", object[["data"]], NULL)
      c(location, if (length(.original_scale_random_parameters(object)) > 0L) "'random'")
    } else {
      .original_scale_part_label(object, part)
    }
  }), use.names = FALSE)
  labels <- unique(labels)
  if (length(labels) <= 1L) {
    return(labels)
  }

  paste(paste(labels[-length(labels)], collapse = ", "), "and", labels[length(labels)])
}


# The record of a standardized output: BayesTools' reasons, formula
# parameters and terms of the standardized parts (one element each; 'random'
# marks random-effect blocks), whether the whole output is standardized, and
# the note.
.original_scale_record <- function(object, parts, note, whole = FALSE) {

  list(
    reason    = vapply(parts, function(part) part[["condition"]][["reason"]], character(1L)),
    parameter = vapply(parts, `[[`, character(1L), "parameter"),
    random    = vapply(parts, function(part) isTRUE(part[["random"]]), logical(1L)),
    terms     = lapply(parts, function(part) part[["condition"]][["terms"]]),
    whole     = isTRUE(whole),
    note      = note
  )
}


# A BayesTools table with the note of the original-scale fallback ('record',
# from .original_scale_record(), or NULL): printed with the table warnings and
# readable from its attributes 'warnings' and 'original_scale_unavailable'.
.attach_original_scale_note <- function(table, record) {

  if (is.null(record) || length(table) == 0L || NROW(table) == 0L) {
    return(table)
  }
  attr(table, "warnings") <- c(attr(table, "warnings", exact = TRUE), record[["note"]])
  attr(table, "original_scale_unavailable") <- record

  table
}


# The note of a fallback without a table to carry it (plots, draws, data-frame
# exports): a warning of class RoBMA_original_scale_unavailable with the
# fields of the records (BayesTools' reasons, formula parameters and terms).
.warn_original_scale_unavailable <- function(records) {

  if (!is.null(records[["note"]])) {
    records <- list(records)
  }
  warning(structure(
    class = c("RoBMA_original_scale_unavailable", "warning", "condition"),
    list(
      message   = paste(unique(vapply(records, `[[`, character(1L), "note")), collapse = " "),
      call      = NULL,
      reason    = unlist(lapply(records, `[[`, "reason"), use.names = FALSE),
      parameter = unlist(lapply(records, `[[`, "parameter"), use.names = FALSE),
      terms     = unique(unlist(lapply(records, `[[`, "terms"), use.names = FALSE))
    )
  ))
}


# A plain data frame exported from outputs that carry the note of the
# original-scale fallback ('records', by exported component): the notes stay
# in the attribute 'original_scale_unavailable' (named by component), and the
# export signals the warning once, since a printed data frame cannot show it.
.export_original_scale_note <- function(output, records) {

  records <- Filter(Negate(is.null), records)
  if (length(records) == 0L) {
    return(output)
  }
  notes <- vapply(records, `[[`, character(1L), "note")
  keep  <- !duplicated(notes)
  attr(output, "original_scale_unavailable") <- notes[keep]
  .warn_original_scale_unavailable(unname(records[keep]))

  return(output)
}
