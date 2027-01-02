# The term of a coefficient name with factor levels, such as f[dif: b]:x or
# mu_f[b], with the axes in any order. NULL if the name has no level.
.parse_cell <- function(label, terms) {
  if (!grepl("[", label, fixed = TRUE)) return(NULL)
  body <- sub("^scale:", "", label)
  parsed <- tryCatch(BayesTools::bt_parse_cell(body), BayesTools_cell_error = function(e) NULL)
  if (is.null(parsed) || !any(vapply(parsed$axes, `[[`, NA, "has_value"))) return(NULL)
  axes <- vapply(parsed$axes, `[[`, "", "predictor")
  terms <- unique(terms)
  known <- strsplit(terms, ":", fixed = TRUE)
  for (prefix in if (body == label) c("", "log_tau_", "mu_") else "") {
    if (!startsWith(axes[1L], prefix)) next
    own <- c(substring(axes[1L], nchar(prefix) + 1L), axes[-1L])
    hit <- terms[vapply(known, function(term) length(term) == length(own) && setequal(term, own), NA)]
    if (length(hit) == 1L) {
      return(list(term = hit, name = paste0(if (body != label) "scale:" else prefix, hit), cell = substring(body, nchar(prefix) + 1L)))
    }
  }
  term <- paste(axes, collapse = ":")
  list(term = term, name = paste0(if (body != label) "scale:", term), cell = body)
}

# The row of `labels` with the name of a cell
.level_selector <- function(cell, labels, cells) {
  if (cell %in% labels) return(cell)
  if (is.null(cells)) .invalid(paste("Unknown or ambiguous level", cell))
  labels[tryCatch(BayesTools::bt_resolve_cell(cell, cells), BayesTools_cell_error = function(e) .invalid(conditionMessage(e)))]
}

.split_component_scale_prefix <- function(a, label) {
  if (is.null(a$component_scale) || isTRUE(a$component_scale$explicit) || !length(a$component_scale$roots)) {
    return(NULL)
  }
  for (root in a$component_scale$roots) {
    suffix <- sub("^tau_", "", root$id)
    pub_lbl <- .scale_root_label(a, root)
    lbl_variants <- unique(c(as.character(root$label), pub_lbl))
    prefixes <- unique(c(
      paste0("log_", root$id, "_"),
      root$prefix,
      paste0("(log_", root$id, ") "),
      paste0(lbl_variants, ": "),
      paste0(suffix, ":")
    ))
    prefixes <- prefixes[order(nchar(prefixes), decreasing = TRUE)]
    for (pref in prefixes) {
      # study:f[b] is a cell of the interaction if the moderators have one
      if (startsWith(label, pref) && !(pref == paste0(suffix, ":") && gsub("\\[[^]]*\\]", "", label) %in% .term_names(a))) {
        rest <- trimws(substring(label, nchar(pref) + 1L))
        if (nzchar(rest)) return(list(root = root, rest = rest, prefix = pref))
      }
    }
  }
  NULL
}

# The coefficients by the names that the tables print, such as
# poly(x, 2)[1]:f[b], or x[0SD] for the marginal means of log(x).
.printed_coefficients <- function(a, object = NULL, scales = TRUE) {
  if (inherits(object, "marginal_means.brma")) {
    return(.printed_rows(object$terms, function(term) if (is.null(object$levels)) .grid(a, term)$labels else object$levels, all = TRUE))
  }
  roots <- if (scales) unname(Filter(function(root) !length(root$axis_ids), a$component_scale$roots))
  c(.printed_terms(a, a$design), if (scales && !is.null(a$scale)) .printed_terms(a, a$scale),
    unlist(lapply(roots, function(root) {
      c(.printed_terms(a, root$design, root$prefix), .printed_terms(a, root$design, root$prefix, paste0(.scale_root_label(a, root), ": ")))
    }), recursive = FALSE))
}

.printed_target <- function(object, term, label, standardized, component) {
  target <- .target(object, term, standardized, component = component, keep_reference = TRUE)
  target$weights <- .contrast_row(target$weights, label)
  target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
  target$offset <- 0
  target
}

.printed_terms <- function(a, d, prefix = "", shown = prefix) {
  .printed_rows(.term_names(a, d), function(term) {
    cells <- .term_cells(.full_design(a, d), term, keep_reference = TRUE)
    if (is.null(cells)) term else cells$labels
  }, prefix, shown)
}

.printed_rows <- function(terms, labels, prefix = "", shown = prefix, all = FALSE) {
  unlist(lapply(setdiff(terms, if (!all) "intercept"), function(term) {
    own <- labels(term)
    setNames(lapply(own, function(label) list(term = paste0(prefix, term), label = label)), paste0(shown, own))
  }), recursive = FALSE)
}

.cluster_names <- c("tau [within]", "tau [between]", "tau2 [within]", "tau2 [between]")

# The names that a hypothesis can contain, also as coef() writes them, such as
# (mu) x and (log_tau) study: x, and as the tables of a single scale do.
.statement_names <- function(object) {
  if (inherits(object, "scalar_posterior")) return(NULL)
  a <- .analysis(object)
  printed <- names(.printed_coefficients(a, object))
  if (inherits(object, "marginal_means.brma")) return(printed)
  raw <- function(design) if (!is.null(design)) {
    grep(.column_pattern, unique(unlist(lapply(c(FALSE, TRUE), function(standardized) .raw_coefficients(a, design, standardized)$labels))), value = TRUE)
  }
  columns <- lapply(.coefficient_sides(a), function(side) raw(side$design))
  owned <- lapply(a$component_scale$roots, function(root) if (!length(root$axis_ids)) {
    outer(c(root$prefix, paste0("log_", root$id, "_"), paste0(.scale_root_label(a, root), ": ")), raw(root$design), paste0)
  })
  printed <- unique(c(printed, unlist(columns), unlist(owned)))
  within <- unlist(lapply(a$component_scale$roots, function(root) if (!length(root$axis_ids)) names(.printed_terms(a, root$design))))
  roots <- vapply(a$component_scale$roots, function(root) .scale_root_label(a, root), "", USE.NAMES = FALSE)
  intercepts <- c("exp(intercept)", if (length(roots)) paste0(roots, ": exp(intercept)"))
  c(printed, within, intercepts, "(log_tau) exp(intercept)", .cluster_names,
    outer(c("(mu) ", "(log_tau) ", "scale:", "mu_", "log_tau_"), printed, paste0))
}

# scale:poly(x, 2)[1] and mu_poly(x, 2)[1] are coefficients of a term, unless the
# model gives the name another meaning: mu_f[b] can be a level of a factor mu_f.
.operand <- function(object, label, standardized, component) {
  if (!inherits(object, c("marginal_means.brma", "scalar_posterior"))) {
    named <- .check_prefix(.inference_context(object), label, component, standardized)
    label <- named$label
    component <- named$component
  }
  tryCatch(.declared_operand(object, label, standardized, component), RoBMA_input_error = function(e) {
    if (inherits(object, c("marginal_means.brma", "scalar_posterior"))) stop(e)
    a <- .inference_context(object)
    label <- sub("^\\(log_tau\\) ", "scale:", label)
    prefix <- regmatches(label, regexpr("^(scale:|log_tau_|mu_)", label))
    if (!length(prefix)) stop(e)
    own <- if (prefix == "mu_") "mods" else "scale"
    bare <- substring(label, nchar(prefix) + 1L)
    row <- .printed_terms(a, if (own == "mods") a$design else a$scale)[[bare]]
    # f[b] is no such coefficient, and mu_f[b] with an unknown level b stays an error
    if (is.null(row) || gsub('\\[("([^"\\\\]|\\\\.)*"|[^]"])*\\]', "", bare) == row$term || !component %in% c("auto", own, if (own == "mods") "location")) stop(e)
    .printed_target(object, paste0(if (own == "scale") "scale:", row$term), row$label, standardized, own)
  })
}

# The formulas of a model with the names that a coefficient can have before its own, the
# location first. `lead` is the one that `.target()` reads.
# Model and estimand in `.declared_operand()`.
.coefficient_sides <- function(a) {
  c(list(list(component = "mods", design = a$design, lead = "mu_", leads = "mu_")),
    if (!is.null(a$scale)) list(list(component = "scale", design = a$scale, lead = "scale:", leads = c("scale:", "log_tau_"))))
}

# The terms, printed rows and design columns of a formula in the requested units, without a prefix.
# f[a] is a short form of f[dif: a].
# Model and estimand in `.declared_operand()`.
.side_names <- function(a, design, standardized) {
  raw <- .raw_coefficients(a, design, standardized)
  terms <- if (standardized) unique(design$terms) else .term_names(a, design)
  printed <- .printed_terms(a, design)
  printed <- names(printed)[vapply(printed, function(row) row$term %in% terms, NA)]
  setdiff(unique(c(terms, printed, gsub("[dif: ", "[", printed, fixed = TRUE), raw$labels, raw$shares$label)), "intercept")
}

.axis_keys <- function(labels) unique(vapply(labels, .axis_key, "", USE.NAMES = FALSE))

# A predictor mu_x next to x gives two coefficients the name mu_x, as the draws write that of x.
# With a component a name is one of its formula. mu_f[c] is a level of f if a factor mu_f does not have it.
# Model and estimand in `.declared_operand()`.
.check_prefix <- function(a, label, component, standardized) {
  given <- list(label = label, component = component)
  if (!identical(component, "auto") || !grepl("^(mu|log_tau)_", label)) return(given)
  sides <- c(lapply(.coefficient_sides(a), function(side) {
    c(side, list(own = utils::tail(side$leads, 1L), other = paste0("with component = \"", side$component, "\"")))
  }), lapply(Filter(function(root) !length(root$axis_ids), a$component_scale$roots), function(root) {
    shown <- paste0(.scale_root_label(a, root), ": ")
    list(design = root$design, leads = paste0("log_", root$id, "_"), own = shown, shown = shown)
  }))
  key <- .axis_key(label)
  names <- lapply(sides, function(side) .axis_keys(.side_names(a, side$design, standardized)))
  plain <- which(vapply(names, function(own) key %in% own, NA))
  for (j in seq_along(sides)) for (lead in setdiff(sides[[j]]$leads, "scale:")) if (startsWith(label, lead)) {
    rest <- substring(label, nchar(lead) + 1L)
    if (!.axis_key(rest) %in% names[[j]]) next
    if (length(plain)) {
      stop(errorCondition(paste0("Ambiguous coefficient '", label, "'. Write '", sides[[plain[1L]]]$own, label, "' for that of a predictor with this prefix in its name, or '",
                                 sides[[j]]$shown, rest, "'", if (!is.null(sides[[j]]$other)) paste0(" ", sides[[j]]$other), " for the other one."), call = NULL,
                          class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_input_error", "RoBMA_error")))
    }
    if (.axis_key(gsub("\\[[^]]*\\]", "", label)) %in% unlist(names)) {
      given <- list(label = paste0(sides[[j]]$shown, rest), component = if (is.null(sides[[j]]$component)) "auto" else sides[[j]]$component)
    }
  }
  given
}

# The name and component of a coefficient that coef() prints with the component in front
# Model and estimand in `.declared_operand()`.
.printed_component <- function(a, label, component) {
  if (startsWith(label, "(mu) ") && !grepl(": (tau|rho)", label)) {
    if (!component %in% c("auto", "location", "mods")) .invalid("A location label needs the location component.")
    return(list(label = sub("^\\(mu\\) ", "", label), component = "mods"))
  }
  if (startsWith(label, "(log_tau) ")) {
    if (!component %in% c("auto", "scale")) .invalid("A scale label needs the scale component.")
    label <- sub("^\\(log_tau\\) ", "", label)
    if (label != "exp(intercept)" && is.null(.split_component_scale_prefix(a, label))) label <- paste0("scale:", label)
    return(list(label = label, component = "scale"))
  }
  list(label = label, component = component)
}

# The names of all design columns as coefficient_coding = "raw" shows them
# Model and estimand in `.declared_operand()`.
.raw_coefficients <- function(a, design, standardized) {
  reporting <- .reporting(a, design, standardized)
  c(BayesTools::bt_coefficients(reporting$design, "raw", a$model$structured$units, reporting$basis), list(design = reporting$design))
}

# The parts of an interaction, which have no order
.axis_key <- function(label) paste(sort(trimws(BayesTools::bt_tokens(label, ":", outside = TRUE)$terms)), collapse = ":")

.column_pattern <- "[{]([1-9][0-9]*|total)[}]|\\[share: "

# The side, row and names of the design column f{1}, f{1}:h[b] or poly(x, 2)[1]:f{1}, or the
# coordinate `share` of o[share: b]. NULL if the
# name has no number of a column or belongs to no formula of the component.
# Model and estimand in `.declared_operand()`.
.find_column <- function(a, label, standardized, component) {
  if (is.null(component)) component <- "auto"
  if (!grepl(.column_pattern, gsub('"[^"]*"', "", label))) return(NULL)
  owner <- .split_component_scale_prefix(a, label)
  sides <- if (is.null(owner)) .coefficient_sides(a) else
    list(list(component = "scale", design = owner$root$design, lead = owner$root$prefix, leads = owner$prefix))
  allowed <- switch(component, auto = c("mods", "scale"), location = "mods", component)
  sides <- Filter(function(side) side$component %in% allowed, sides)
  # A name without a prefix comes first, as of a factor mu_f. See `.check_prefix()` for names with two meanings.
  unknown <- NULL
  for (bare in if (is.null(owner)) c(TRUE, FALSE) else FALSE) {
    found <- unlist(lapply(sides, function(side) {
      leads <- if (bare) "" else side$leads[startsWith(label, side$leads)]
      lapply(leads, function(lead) {
        rest <- substring(label, nchar(lead) + 1L)
        if (!nzchar(trimws(rest))) return(NULL)
        raw <- .raw_coefficients(a, side$design, standardized)
        terms <- unique(raw$terms)
        row <- which(vapply(raw$labels, .axis_key, "") == .axis_key(rest))
        share <- raw$shares[which(vapply(raw$shares$label, .axis_key, "") == .axis_key(rest)), ]
        # the term of a column that it does not have
        plain <- gsub("([{][^{}]*[}]|\\[[^]]*\\])(?=:|$)", "", .axis_key(rest), perl = TRUE)
        term <- if (length(row)) raw$terms[row] else if (NROW(share)) share$term else terms[vapply(terms, .axis_key, "") == .axis_key(plain)]
        if (length(term)) {
          list(side = side, raw = raw, row = row, share = if (NROW(share)) share$id[1L], term = term[1L], shown = if (!is.null(owner)) paste0(.scale_root_label(a, owner$root), ": "),
               name = paste0(if (side$component == "scale") side$lead, if (length(row)) raw$labels[row] else if (NROW(share)) share$label[1L] else rest))
        }
      })
    }), recursive = FALSE)
    found <- Filter(Negate(is.null), found)
    known <- Filter(function(one) length(one$row) || !is.null(one$share), found)
    if (length(known) > 1L) {
      stop(errorCondition(paste0("Ambiguous coefficient '", label, "'. Write 'mu_", label, "' or 'log_tau_", label, "' or select component."), call = NULL,
                          class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
    }
    if (length(known)) return(known[[1L]])
    if (is.null(unknown) && length(found)) unknown <- found[[1L]]
  }
  unknown
}

# The target of one design column
# Model and estimand in `.declared_operand()`.
.column_target <- function(object, label, column, standardized, allow_prior = FALSE) {
  a <- .analysis(object, allow_prior)
  raw <- column$raw
  if (!is.null(column$share)) .density_stop(paste0("The share '", label, "' has the density_method \"KDE\" only."), kind = "method")
  if (!length(column$row)) {
    own <- c(raw$labels[raw$terms == column$term], raw$shares$label[raw$shares$term == column$term])
    .invalid(paste0("Unknown coefficient '", label, "'. The columns of ", column$term, " are ", paste(own, collapse = ", "), "."))
  }
  side <- column$side
  target <- .target(object, paste0(if (side$component == "scale") side$lead, column$term), standardized, component = side$component, allow_prior = allow_prior)
  weights <- raw$matrix[column$row, , drop = FALSE]
  if (!standardized && side$component == "mods") weights <- .map_contributions(a, weights, if (column$term %in% side$design$terms) column$term)$weights
  target$weights <- weights[, colnames(target$weights), drop = FALSE]
  rownames(target$weights) <- paste0(column$shown, raw$labels[column$row])
  target
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Target of a share of an ordered factor
#'
#' Resolves `o[share: b]` for tests, plots and priors.
#'
#' @section Model and estimand of a share of an ordered factor:
#' The differences between adjacent levels are \eqn{T s_k} for the total \eqn{T} and
#' \eqn{s\sim\mathrm{Dirichlet}(\alpha)}. The target is the fraction \eqn{s_k}.
#'
#' @section Derivation:
#' 1. The marginal prior of \eqn{s_k} is \eqn{\mathrm{Beta}(\alpha_k,\sum_{j\ne k}\alpha_j)}, with and without the term in the model.
#' 2. Draws without the term are those of this prior, as in `.reported_terms()`. A conditional
#'    test keeps the draws with the term.
#' 3. In a scale formula the share has a value in the draws with heterogeneity only.
#' 4. The likelihood depends on \eqn{s} through the differences \eqn{Ts_k}, so that a move of one share alone is no move of a
#'    coordinate of the model. The posterior density at a point is the kernel estimate (`density_method = "KDE"`).
#' 5. Shares of different factors or formulas have names of their own in `weights`, which `.affine_sum()` does not add up.
#'
#' @section What must not change:
#' Tests and plots use the draws that `as_draws()` returns.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-names.R`
#'
#' @param a Prepared analysis.
#' @param label,standardized,component Requested name, units and component.
#' @return A target in the form of `.scalar_target()`, or `NULL` for other names.
#' @noRd
.share_target <- function(a, label, standardized, component) {
  if (!grepl("[share: ", label, fixed = TRUE)) return(NULL)
  column <- .find_column(a, label, standardized, component)
  if (is.null(column$share)) return(NULL)
  side <- column$side
  design <- side$design
  label <- column$raw$shares$label[match(column$share, column$raw$shares$id)]
  for (unit in a$model$structured$units) for (own in unit$factors) {
    k <- match(column$share, own$shares)
    if (!is.na(k)) alpha <- c(a$model$structured$allocations[[own$split]]$alpha[k], sum(a$model$structured$allocations[[own$split]]$alpha[-k]))
  }
  law <- prior("beta", list(alpha[1L], alpha[2L]))
  gate <- a$model$groups[[design$ids[match(column$term, design$terms)]]]
  rows <- rep(TRUE, NROW(a$events))
  root <- Find(function(root) identical(root$design, design), a$component_scale$roots)
  partial <- if (side$component == "scale") .partial_rows(.scale_rows(a, root))
  if (!is.null(partial)) rows <- partial
  on <- if (is.null(a$events)) logical() else a$events[, gate]
  # The laws with and without the term are equal, so that the probabilities of these states have no role.
  cases <- if (!gate %in% names(a$model$gates)) list(.scalar_case(column$share, law, rows, 1)) else
    list(.scalar_case(column$share, law, rows & on, .5), .scalar_case(column$share, law, rows & !on, .5, FALSE))
  list(weights = setNames(1, column$share), gate = gate, term = paste0(column$shown, label), component = side$component,
       cases = lapply(cases, c, list(share = TRUE)), power = 1L, offset = 0, condition_text = if (!is.null(partial)) {
         .scale_condition(a, if (is.null(root)) "tau" else paste0("tau(", .scale_root_label(a, root), ")"), gate, paste0(if (is.null(root)) "scale:", column$term))
       })
}

# The columns of poly(x, 2) are poly(x, 2)[1] and poly(x, 2)[2], not poly(x, 2)1 as in lm().
.check_columns <- function(a, text) {
  designs <- Filter(Negate(is.null), c(lapply(.coefficient_sides(a), `[[`, "design"), lapply(a$component_scale$roots, `[[`, "design")))
  # dose2 can be a predictor next to the columns of dose
  known <- unlist(lapply(designs, function(design) .axis_keys(c(.side_names(a, design, FALSE), .side_names(a, design, TRUE)))))
  for (design in designs) {
    raw <- .raw_coefficients(a, design, FALSE)
    for (term in setdiff(raw$terms, names(design$levels))) {
      own <- raw$labels[raw$terms == term]
      if (!paste0(term, "[1]") %in% own) next
      name <- gsub("\\s+", "\\\\s*", gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", term))
      hit <- regmatches(text, regexec(paste0(name, "(\\[([0-9]+)\\]|[0-9]+(?![[:alnum:]_.]))"), text, perl = TRUE))[[1L]]
      if (length(hit) && !.axis_key(hit[1L]) %in% known && (!nzchar(hit[3L]) || !as.numeric(hit[3L]) %in% seq_along(own))) {
        .invalid(paste0("There is no ", hit[1L], ". The columns of ", term, " are ", paste(own, collapse = ", "), "."))
      }
    }
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Quantity named by a hypothesis
#'
#' Resolves one operand before arithmetic or selection of the test event.
#'
#' @section Model and estimand of a hypothesis operand:
#' A named coefficient or level is a scalar \eqn{w^\top\beta} in the
#' requested predictor units. The name `mu` (or `effect`) is the location intercept
#' of the fitted design, and `intercept` is the one in the requested units. A marginal level is the entire fitted
#' location \eqn{W(u)\gamma} from `.grid()`. A derived scalar has the
#' law specified by `.scalar_target()` on the states where it is defined.
#' Standalone draws represent one scalar with the supplied prior.
#'
#' @section Derivation:
#' 1. For a fitted term, `.target()` supplies the coefficient map from
#'    `.term_matrix()`. For a named cell or printed row, extract its row
#'    with `.contrast_row()`. For the name of a design column, `.column_target()` takes the
#'    row of the map of `.reporting()` before cell expansion.
#'    For a marginal object take the selected grid row instead.
#' 2. For a derived quantity retain its branch declarations. These cover
#'    SDs, variances, log SDs, allocations, multipliers, correlations and
#'    bias slopes. For example, an SD times the square root of a variance
#'    share gives a component SD. Squaring gives its variance. An absent
#'    PET or PEESE slope contributes zero to an averaged test.
#' 3. `.scalar_hypothesis()` supplies one sample with prior weight one
#'    and offset zero. For mixed discrete and continuous priors only the
#'    prior calculation separates components, so the posterior density
#'    estimate incorrectly includes spike draws.
#'
#' @section What must not change:
#' Use the declared component and basis. `mu` and the names of an SD do not depend
#' on `standardized`, so that they equal `summary_heterogeneity()`. Only the SDs of the
#' coefficients next to random slopes follow it. Keep selection weights and the
#' bias model indicator out of scalar tests.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' `tests/testthat/test-restored-behaviour.R` and `tests/testthat/test-hypothesis-allocations.R`
#' @noRd
.declared_operand <- function(object, label, standardized, component) {
  a <- .inference_context(object)
  if (inherits(object, "scalar_posterior")) {
    if (!identical(label, a$parameter)) .invalid("The named parameter does not match the scalar posterior.")
    branch <- .scalar_case(label, a$law, rep(TRUE, nrow(a$draws)), 1)
    return(list(weights = setNames(1, label), gate = label, term = label, component = "draws",
                cases = list(branch), power = 1L, offset = 0))
  }
  if (.is_mean_effect(label)) standardized <- TRUE
  named <- .printed_component(a, label, component)
  label <- named$label
  component <- named$component
  if (!inherits(object, "marginal_means.brma")) {
    if (component %in% c("auto", "random") && !label %in% .term_names(a)) label <- .random_name(a, label)
    label <- .scale_name(a, label, component)
    if (grepl("^(omega|bias)($|\\[)", label) && !label %in% c(.term_names(a), .term_names(a, a$scale))) {
      .invalid("Selection weights and the type of publication bias cannot be tested. See summary() for their estimates and inclusion.")
    }
    if (component == "auto" && label %in% .term_names(a) &&
        (!is.null(.random_id(a, label)) || (label == "rho" && .has_random_rho(a)) || label %in% .scalar_catalog(a))) {
      stop(errorCondition(paste0("Ambiguous term '", label, "'. Specify component = 'mods' or component = 'random'."),
                          call = NULL, class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
    }
    scalar <- .scalar_target(a, label, standardized, component)
    if (!is.null(scalar)) return(scalar)
  }
  id <- .random_id(a, label)
  if (!is.null(id)) {
    target <- .target(object, label, standardized, component = component)
    target$weights <- .contrast_row(target$weights, 1L)
    target$offset <- 0
    return(target)
  }
  printed <- .printed_coefficients(a, object)
  if (!inherits(object, "marginal_means.brma") && !label %in% names(printed)) {
    column <- .find_column(a, label, standardized, component)
    if (!is.null(column)) {
      target <- .column_target(object, label, column, standardized)
      target$weights <- .contrast_row(target$weights, 1L)
      target$offset <- 0
      return(target)
    }
  }
  if (label %in% names(printed) && !label %in% c(.term_names(a), .term_names(a, a$scale))) {
    # Two functions of x can have rows at different values with one rounded label.
    rows <- printed[names(printed) == label]
    own <- vapply(rows, function(row) identical(row$term, object$preferred), NA)
    if (any(own)) rows <- rows[own]
    if (inherits(object, "marginal_means.brma") && length(rows) > 1L) {
      weights <- lapply(rows, function(row) .printed_target(object, row$term, row$label, standardized, component)$weights)
      if (!all(vapply(weights[-1L], identical, NA, weights[[1L]]))) {
        .invalid(paste0("The terms ", paste0("'", vapply(rows, `[[`, "", "term"), "'", collapse = ", "), " have different rows with the label '",
                        label, "'. Select a term with 'parameter'."))
      }
    }
    return(.printed_target(object, rows[[1L]]$term, rows[[1L]]$label, standardized, component))
  }
  owner <- if (!inherits(object, "marginal_means.brma") && component %in% c("auto", "scale", "random")) {
    .split_component_scale_prefix(a, label)
  }
  cell <- if (is.null(owner)) .parse_cell(label, c(.term_names(a), .term_names(a, a$scale))) else
    .parse_cell(owner$rest, .term_names(a, owner$root$design))
  level <- !is.null(cell)
  name <- if (level) paste0(owner$root$prefix, cell$name) else label
  target <- .target(object, name, standardized, component = component, keep_reference = level)
  map <- target$weights
  if (level) {
    matcher <- .level_selector(cell$cell, rownames(map), target$cells)
    target$weights <- .contrast_row(map, matcher)
  } else {
    if (nrow(map) != 1L) .invalid("Use a named factor level.")
    target$weights <- .contrast_row(map, 1L)
  }
  target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
  target$offset <- 0
  target
}

# Accumulate the coefficient vector separately for each reported term.
# Centering can make an interaction contribute to a slope without making
# the interaction's gate part of the hypothesis on that slope.
.affine_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$parts <- lapply(x$parts, function(w) w * multiple)
  if (!is.null(x$declared_base)) {
    if (multiple == 0) {
      x$declared_base <- numeric(0)
      x$declared_scale <- 1
    } else {
      x$declared_scale <- x$declared_scale * multiple
    }
  }
  x$offset <- x$offset * multiple
  x
}

# Drop only arithmetic cancellation at the precision of the operands.
# An isolated small coefficient remains a contributor on its own scale.
.add_coordinates <- function(x, y) {
  z <- x + y
  cancel <- sign(x) != sign(y) & abs(z) <= 4 * .Machine$double.eps * pmax(abs(x), abs(y))
  z[cancel] <- 0
  z
}

.affine_sum <- function(a, b) {
  if (!length(a$weights)) {
    b$offset <- BayesTools::bt_add_constants(b$offset, a$offset)
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- BayesTools::bt_add_constants(a$offset, b$offset)
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("A test cannot add or compare these quantities, because they do not depend on the same parameters. Test each of them, or compare their draws from 'as_draws()'.")
  a$offset <- BayesTools::bt_add_constants(a$offset, b$offset)
  if (!is.null(a$declared_base) && !is.null(b$declared_base)) {
    if (!length(a$declared_base)) {
      a$declared_base <- b$declared_base
      a$declared_scale <- b$declared_scale
    } else if (length(b$declared_base)) {
      if (identical(a$declared_base, b$declared_base)) {
        sc_sum <- a$declared_scale + b$declared_scale
        if (abs(sc_sum) <= 4 * .Machine$double.eps * max(abs(a$declared_scale), abs(b$declared_scale))) {
          a$declared_base <- numeric(0)
          a$declared_scale <- 1
        } else {
          a$declared_scale <- sc_sum
        }
      } else {
        keys <- union(names(a$declared_base), names(b$declared_base))
        va <- setNames(numeric(length(keys)), keys)
        va[names(a$declared_base)] <- a$declared_base * a$declared_scale
        vb <- setNames(numeric(length(keys)), keys)
        vb[names(b$declared_base)] <- b$declared_base * b$declared_scale
        decl <- .add_coordinates(va, vb)
        decl <- decl[decl != 0]
        a$declared_base <- if (length(decl)) decl[order(names(decl))] else numeric(0)
        a$declared_scale <- 1
      }
    }
  } else {
    a$declared_base <- NULL
    a$declared_scale <- NULL
  }
  if (!length(a$parts) || !length(b$parts)) {
    # Marginal levels use inclusion of the final projected coefficients.
    a$dynamic <- c(a$dynamic, b$dynamic)
    a$weights <- .add_coordinates(a$weights, b$weights)
    return(a)
  }
  for (key in names(b$parts)) {
    old <- a$parts[[key]]
    a$parts[[key]] <- if (is.null(old)) b$parts[[key]] else .add_coordinates(old, b$parts[[key]])
  }
  a$weights <- Reduce(.add_coordinates, a$parts)
  used <- names(a$parts)[vapply(a$parts, function(w) any(w != 0), logical(1))]
  a$gate <- if (length(used) == 1L) used else NULL
  a
}

# Parse the expression but never evaluate it in R. Only affine arithmetic
# and literal scalar references can become target coordinates.
# 'row' is the marginal mean that "." refers to
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Affine contrast and its inclusion event
#'
#' Combines the two sides of a comparison in common coordinates.
#'
#' @section Model and estimand of a contrast:
#' Under either the prior or posterior, each side is
#' \eqn{c+w^\top\theta}, where \eqn{\theta} holds fitted coordinates
#' or a single declared scalar. For relation \eqn{\mathcal R} between
#' left and right, test
#' \deqn{(w_L-w_R)^\top\theta\ \mathcal R\ (c_R-c_L).}
#' For an interval subtract the middle expression's offset from both bounds.
#' A conditional test concerns inclusion of the resulting quantity.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_affine()` uses the operand resolver `label`, including
#'    the current marginal `row` for the dot. Store `weights`, `offset`
#'    and, for named gates, separate coefficient vectors in `parts`.
#'    Keep the declared operand identities and their multipliers in
#'    `declared_base` and `declared_scale` to recognize changes of units.
#' 2. `.affine_scale()` multiplies coefficients and offset by a scalar.
#'    `.affine_sum()` adds offsets and combines like coordinates. In
#'    `.add_coordinates()`, opposing terms cancel numerically if
#'    \eqn{|x+y|\le 4\epsilon\max(|x|,|y|)} for machine precision
#'    \eqn{\epsilon}. An isolated small coefficient remains.
#' 3. Add `parts` within each term before summing across terms. If exactly
#'    one named term remains, retain its `gate` even if changing the origin
#'    added other coordinates. Otherwise let the final nonzero coordinates
#'    determine contributors. Marginal cells use the final weights directly.
#' 4. `.hypothesis_source()` subtracts the right side by scaling it by
#'    minus one. It drops cancelled dynamic coordinates before checking
#'    for products requiring a joint prior.
#'
#' @section What must not change:
#' Subtract levels within the same joint draw. For two marginal rows with
#' a common intercept, the intercept cancels and cannot open the event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-target-identity.R` and `tests/testthat/test-maths-marginal-means.R`
#' @noRd
.affine <- function(text, object, standardized, component, row = NULL) {
  label <- function(name) {
    item <- if (name == "." && !is.null(row)) row else .operand(object, name, standardized, component)
    if (!is.null(item$gate)) item$parts <- setNames(list(item$weights), item$gate)
    leaf_id <- paste(
      if (is.null(item$component)) "" else item$component,
      paste(names(item$weights), sprintf("%.17g", unname(item$weights)), sep = "=", collapse = ","),
      if (!is.null(item$cases)) paste0("scalar:", item$term) else "",
      sep = "|"
    )
    item$declared_base <- setNames(1, leaf_id)
    item$declared_scale <- 1
    item
  }
  text <- trimws(text)
  context <- .inference_context(object)
  if (!inherits(object, c("scalar_posterior", "marginal_means.brma"))) {
    # before a name of a scale formula gets the name of its random effect
    .check_prefix(context, text, component, standardized)
    if (component %in% c("auto", "random")) text <- .random_name(context, text)
    text <- .scale_name(context, text, component)
  }
  if (!is.null(context$component_scale) && !is.null(.scale_reference(context, text))) return(label(text))
  text_canon <- .component_coordinate(context$mv, text)
  text_stripped <- .label_strip_mu(text_canon)
  if (text_stripped %in% .scalar_catalog(context) ||
      !is.null(.block_label(context, .block_sd_label(context, text_stripped))) ||
      text %in% names(.component_scale_local_map(context)) ||
      text_stripped %in% names(.component_scale_local_map(context)) ||
      !is.null(.random_id(context, text))) {
    return(label(text))
  }
  if (!inherits(object, "scalar_posterior")) {
    .check_columns(context, text)
    text <- BayesTools::bt_quote_labels(text, c(.statement_names(object), .random_labels(text, context)))
  }
  has_arith <- length(tryCatch(BayesTools::bt_tokens(text, "[+\\-*/]", outside = TRUE)$op,
                               error = function(e) character(0))) > 0L
  if (!has_arith && grepl("^\\((mu|log_tau)\\) ", text)) return(label(text))
  if (has_arith && grepl("\\((mu|log_tau)\\)\\s+", text)) {
    br <- '\\[(?:"(?:\\\\.|[^"\\\\])*"|[^][])*\\]'
    id_seg <- paste0('[[:alpha:]_.][[:alnum:]_.]*(?:', br, ')?')
    pat <- paste0('(?<!`)\\((?:mu|log_tau)\\)\\s+', id_seg,
                  '(?:\\s*:\\s*', id_seg, ')*(?:\\{[1-9][0-9]*\\})?')
    at <- gregexpr(pat, text, perl = TRUE)
    toks <- regmatches(text, at)[[1L]]
    if (length(toks)) {
      regmatches(text, at) <- list(paste0("\u0060", toks, "\u0060"))
    }
  }
  tryCatch(BayesTools::bt_affine(text, label, .affine_scale, .affine_sum,
    calls=c("tau","tau2","tau2_prop","tau_mult","tau2_mult","rho","rho_total")),
    BayesTools_hypothesis_statement = function(e) {
      # Only convert syntax failures from the shared parser. A condition
      # raised by the domain resolver already identifies the target error.
      if (inherits(e, "bt_error")) .invalid(conditionMessage(e))
      stop(e)
    })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior and posterior of the same projected quantity
#'
#' Provides draws and single-threshold prior evaluations for inference.
#'
#' @section Model and estimand of an eligible contrast:
#' Write \eqn{T=w^\top\theta} without its constant offset. Let \eqn{D}
#' be the domain of the quantity and \eqn{I} its inclusion event.
#' Use \eqn{E=D\cap I} for a conditional test and \eqn{E=D} otherwise.
#' The target laws are \eqn{P(T\in A\mid E)} and
#' \eqn{P(T\in A\mid E,y)}. Each retained draw has equal posterior weight.
#'
#' @section Derivation:
#' 1. For linear targets pass `a$fit`, a one-row weight matrix,
#'    `conditional` and `target$gate` to `BayesTools::bt_project()`.
#'    A specified gate selects its inclusion event. Otherwise use the
#'    union of contributing groups after cancellation. A constant without
#'    a gate shifts the value without requiring inclusion. An ungated
#'    continuous contributor keeps all rows.
#' 2. Intersect the event with `defined` and, if conditional, `given`.
#'    Apply the same restriction to the projected values and atom mask.
#'    For direct correlations this removes zero-variation branches.
#' 3. `.prior_at()` passes the model, weights, threshold, conditioning
#'    flag and gate to `BayesTools::bt_linear_probability()` for the
#'    density, strict tails and mass at the threshold. Additional domain
#'    restrictions on nuisance states must leave that prior law intact.
#' 4. For scalar branches `.scalar_projection()` and `.scalar_prior()`
#'    use the same case selection. The former keeps the sampled rows of
#'    eligible cases. The latter renormalizes their declared prior weights.
#'
#' @section What must not change:
#' Membership is structural. A zero draw alone identifies neither exclusion
#' nor an atom. Undefined rows never become zero observations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-mixture-membership.R`
#' @noRd
.project_target <- function(a, target, conditional) {
  if (!is.null(target$cases)) return(.scalar_projection(a, target, conditional))
  w <- target$weights
  result <- bt_project(a$fit, matrix(w, nrow = 1L, dimnames = list(NULL, names(w))),
                       conditional = conditional, event = target$gate)
  result$contributors <- .contributors(a, target, result$contributors)
  valid <- target$defined
  # A condition beyond the inclusion of the tested coefficient
  if (conditional && !is.null(target$given)) valid <- if (is.null(valid)) target$given else valid & target$given
  if (!is.null(valid) && !all(valid)) {
    keep <- valid[result$event]
    if (!any(keep)) .density_stop(paste0("No posterior draw has a value of ", target$term, ", which needs a positive heterogeneity SD."), kind = "method")
    result$event <- result$event & valid
    result$atom <- result$atom[keep, , drop = FALSE]
    result$values <- result$values[keep, , drop = FALSE]
  }
  result
}

# The notes of a test name a random-effect quantity as the tables do
.contributors <- function(a, target, groups) {
  if (!identical(target$component, "random") || length(groups[[1L]]) != 1L) return(groups)
  list(.component_coordinate(a$mv, target$term, public = TRUE))
}

.prior_at <- function(a, target, threshold, conditional, need = "all") {
  if (!is.null(target$cases)) return(.scalar_prior(target, threshold, conditional, need = need))
  BayesTools::bt_linear_probability(a$fit$model, target$weights, threshold, conditional, target$gate)
}

# One row per point with its total mass. Points that differ only by rounding,
# as .1 * sqrt(.81) and .3 * sqrt(.09), are one.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Grouped spike masses for display
#'
#' @section Model and estimand of displayed atoms:
#' Display each group \eqn{G} of nearby atoms as one spike of mass
#' \eqn{\sum_{j\in G}m_j} at its smallest location. Distinct points can
#' share a spike.
#'
#' @section Derivation:
#' Group adjacent sorted locations separated by at most
#' \eqn{10^{-12}\max_j |x_j|}, then sum `mass` at each group's first location.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-marginal-means.R`
#' @noRd
.point_masses <- function(x, mass) {
  sorted <- sort(unique(x))
  first <- c(TRUE, diff(sorted) > 1e-12 * max(abs(sorted)))
  x <- sorted[first][cumsum(first)[match(x, sorted)]]
  points <- unique(x)
  data.frame(x = points, mass = vapply(points, function(at) sum(mass[x == at]), 0))
}

# Partition probabilities on target's OWN raw scale at strictly increasing
# thresholds t_1 < ... < t_m (no /pivot * pivot round-trip). Deterministic
# scalar branches are evaluated forward in output coordinates without threshold
# inversion. When separate_atoms = TRUE, continuous cells and discrete atoms
# are returned separately so logical regions can test atoms per leaf.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior probabilities of intervals and boundary points
#'
#' Partitions the target in its own units for directional and logical tests.
#'
#' @section Model and estimand of a prior partition:
#' For increasing thresholds \eqn{t_1,\ldots,t_m}, return the prior
#' probabilities under the test event \eqn{E} of the ordered cells
#' \deqn{(-\infty,t_1),\{t_1\},(t_1,t_2),\ldots,\{t_m\},(t_m,\infty).}
#' A scalar case \eqn{k} has raw quantity \eqn{X_k}, prior weight
#' \eqn{p_k} and target \eqn{T=w h(X_k)} with \eqn{h(x)=x},
#' \eqn{x^2} for a nonnegative SD, or \eqn{\log x} for a positive SD.
#'
#' @section Derivation:
#' 1. For a linear target `BayesTools::bt_linear_partition()` takes the
#'    model, weights, thresholds, conditioning flag and gate, with optional
#'    separate atoms and `eval_weights` for individual logical comparisons.
#' 2. For scalar targets `.scalar_prior_cases()` supplies eligible cases,
#'    expanding scale shifts. With `wt_vec` equal to
#'    \eqn{\pi_k=p_k/\sum_{j\in E}p_j}, each cell \eqn{C} has mass
#' \deqn{P(T\in C\mid E)=\sum_{k\in E}\pi_k P(w h(X_k)\in C\mid k).}
#' 3. For a fixed case evaluate `.scalar_forward_value()` and use
#'    `BayesTools::bt_on_bounds()` to resolve boundary roundoff.
#'    For separate atoms retain the raw point and its probability so
#'    each logical comparison evaluates that same point in its own units.
#' 4. Otherwise put \eqn{y=t_i/w}. Use `.scalar_probability()` at
#'    \eqn{y}, \eqn{\sqrt y} for nonnegative variance bounds, or
#'    \eqn{\exp y} for log SD. A negative variance bound lies below
#'    support. Swap strict tails when \eqn{w<0}, retaining equality mass.
#'    `BayesTools::bt_partition_cells()` takes the below, above and atom
#'    vectors. Sum its cells with weights \eqn{\pi_k}.
#'
#' @section What must not change:
#' Keep endpoints separate until strictness is known. A probability needs
#' no density Jacobian. With separate atoms the remaining cells alone
#' need not sum to one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-marginal-means.R` and `tests/testthat/test-ordered-levels.R`
#' @noRd
.prior_partition_masses <- function(a, target, thresholds, conditional, separate_atoms = FALSE,
                                    eval_weights = NULL) {
  m_b <- length(thresholds)
  if (m_b == 0L && !separate_atoms) return(1)
  if (!is.null(target$cases)) {
    branches <- .scalar_prior_cases(target, conditional, expand_scale_shift = TRUE)
    probs <- vapply(branches, function(x) x$probability, 0)
    wt_vec <- probs / sum(probs)
    w <- unname(target$weights[1L])
    pos_w <- w > 0
    y_vec <- thresholds / w
    if (isTRUE(target$logged)) y_vec <- exp(y_vec)
    x_vec <- if (target$power == 2L) ifelse(y_vec >= 0, sqrt(pmax(0, y_vec)), y_vec) else y_vec
    mass <- numeric(2L * m_b + 1L)
    atoms <- list()
    for (k in seq_along(branches)) {
      s <- branches[[k]]
      raw_val <- .scalar_raw_point_value(s)
      if (!is.null(raw_val)) {
        if (separate_atoms) {
          atoms[[length(atoms) + 1L]] <- list(probability = wt_vec[k], raw_value = raw_val)
        } else {
          out_val <- BayesTools::bt_on_bounds(.scalar_forward_value(raw_val, target), thresholds)
          mass <- mass + wt_vec[k] * BayesTools::bt_partition_cells(
            as.numeric(out_val < thresholds),
            as.numeric(out_val > thresholds),
            as.numeric(out_val == thresholds)
          )
        }
        next
      }
      if (m_b == 0L) {
        mass[1L] <- mass[1L] + wt_vec[k]
        next
      }
      bel_v <- abv_v <- atm_v <- numeric(m_b)
      for (i in seq_len(m_b)) {
        p <- .scalar_probability(s, x_vec[i], need = "probability")
        bel_v[i] <- if (pos_w) p$below else p$above
        abv_v[i] <- if (pos_w) p$above else p$below
        atm_v[i] <- p$atom
      }
      mass <- mass + wt_vec[k] * BayesTools::bt_partition_cells(bel_v, abv_v, atm_v)
    }
    if (separate_atoms) return(list(continuous = mass, atoms = atoms))
    return(mass)
  }
  BayesTools::bt_linear_partition(a$fit$model, target$weights, thresholds, conditional, target$gate,
                                  separate_atoms = separate_atoms, eval_weights = eval_weights)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence against a continuous point null
#'
#' Returns the log Bayes factor and both continuous heights in the units
#' of the comparison.
#'
#' @section Model and estimand of a point comparison:
#' Under the unrestricted model \eqn{M_1} and test event \eqn{E}, let
#' \eqn{f} and \eqn{f_y} be the prior and posterior continuous densities
#' of \eqn{T}. The null \eqn{M_0} sets \eqn{T=t} and takes the nuisance
#' prior induced by \eqn{M_1} given \eqn{T=t,E}. The requested ratio is
#' \eqn{BF_{10}=p(y\mid M_1,E)/p(y\mid M_0,E)}.
#'
#' @section Derivation:
#' 1. Integrating the likelihood against that conditional prior gives
#'    \eqn{p(y\mid M_0,E)=p(y\mid T=t,M_1,E)}. Bayes' rule gives
#' \deqn{f_y(t)=\frac{p(y\mid M_0,E)}{p(y\mid M_1,E)}f(t),\qquad \log BF_{10}=\log f(t)-\log f_y(t).}
#'    `.prior_at()` supplies `prior$density` in requested units.
#'    Require a positive finite height and no prior atom at the null.
#'    With `.total_division()` a moderator or the remaining SD at zero has no test.
#'    Such a zero can come from the total, from the share or, for a term with several
#'    coefficients, from its direction, and the null does not state which.
#' 2. `.project_target()` supplies retained draws `z`. For linear targets
#'    use their projected values and `jacobian` one. For a scalar
#'    \eqn{T=w h(X)}, put \eqn{u=t/w}. The raw evaluation point
#'    \eqn{x_*} and forward absolute derivative \eqn{J} are
#' \deqn{(x_*,J)=(u,|w|),\quad(\sqrt u,2|w|\sqrt u),\quad(\exp u,|w|/\exp u)}
#'    for identity, positive variance and log SD respectively.
#'    At zero variance the square map is singular. Use the variance
#'    coordinate itself with `variance_zero` and \eqn{J=|w|}.
#'    Require continuous draws. `.check_point_null()` rejects improper
#'    nulls under singular sampling covariance. With a Jeffreys prior on
#'    heterogeneity, the data must still inform it under a scale restriction.
#'    This prior rules out random-effect boundaries except zero correlation
#'    and rank-preserving endpoints of a two-intercept allocation.
#' 3. Let \eqn{A} denote continuous membership among eligible draws.
#'    The required posterior height is
#' \deqn{f_y(t)=P(A\mid E,y)\,f_{X\mid A,E,y}(x_*)/J.}
#'    For KDE or a Normal approximation, `BayesTools::bt_draws_log_density()`
#'    takes the active sample `x`, raw threshold, method and bounds.
#'    KDE uses `.scalar_bounds()` or `BayesTools::bt_continuous_support()`.
#'    The Normal approximation uses unbounded support. Add `log(mean(active))`.
#'    If the support of a contrast has several parts, use the draws and limits of the part
#'    with the point, times their fraction.
#' 4. For qCMDE or IWMDE, `.ordinate_result()` passes the evaluation plan,
#'    point, active row IDs, chains and eligible population to
#'    `BayesTools::bt_ordinate()`. This height already includes the
#'    continuous fraction. Divide the resulting height by `jacobian`
#'    once and report the requested threshold and heights in diagnostics.
#'
#' @section What must not change:
#' An atom elsewhere still affects the continuous fraction. Keep the
#' boundary and precision warnings. A density ratio requires the induced
#' null nuisance prior even after changing units.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R`, `tests/testthat/test-jeffreys.R`,
#' `tests/testthat/test-maths-marginal-means.R`, `tests/testthat/test-maths-marginal-means-jacobian.R`
#' and `maths/checks/variance-jacobian.wl`
#' @noRd
.point_evidence <- function(a, target, threshold, conditional, method, control, label) {
  prior <- .prior_at(a, target, threshold, conditional, need = "density")
  if (prior$atom > 0) {
    stop(errorCondition("A point mass at this null precludes a Savage-Dickey comparison. Resolve inclusion first.",
      class = c("BayesTools_point_mass_at_null", "BayesTools_linear_target_unavailable", "BayesTools_hypothesis_ordinate",
                "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  at_zero <- if (is.null(target$cases)) is.na(prior$density) && any(names(target$weights) %in% a$budget$ids) else {
    threshold == 0 && !isTRUE(target$logged) && any(vapply(target$cases, function(s) inherits(s$law, "budget_law") && s$law$id == a$budget$id, NA))
  }
  if (at_zero) {
    stop(errorCondition(paste("Parts of the total heterogeneity have no Bayes factor of a point at zero, because a zero can come from the total, from the share of the part or from the direction of several coefficients.",
                              "Compare models with and without the term by BMA(), or test a region."),
      class = c("RoBMA_total_heterogeneity_point", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (is.infinite(prior$density)) {
    stop(errorCondition("A point test needs a finite prior ordinate. Test an interior point or an interval.",
      class = c("BayesTools_infinite_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.finite(prior$density) || prior$density <= 0 || identical(prior$error, Inf)) {
    stop(errorCondition(if (identical(prior$error, Inf)) "The prior density jumps at this point, such as at the end of its values. Test another point or an interval." else
                          "The prior density must be finite and positive at this point.",
      class = c("BayesTools_zero_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"),
      call = NULL))
  }
  z <- .project_target(a, target, conditional)
  active <- !as.logical(z$atom)
  requested <- threshold
  jacobian <- 1
  variance_zero <- FALSE
  if (is.null(target$cases)) {
    x <- as.numeric(z$values)[active]
  } else {
    x <- z$raw[active]
    multiplier <- unname(target$weights[1L])
    threshold <- threshold / multiplier
    jacobian <- abs(multiplier)
    if (isTRUE(target$logged)) {
      threshold <- exp(threshold)
      jacobian <- jacobian / threshold
    }
    if (target$power == 2L) {
      if (threshold == 0) {
        variance_zero <- TRUE
        x <- x^2
      } else {
        threshold <- sqrt(threshold)
        jacobian <- jacobian * 2 * threshold
      }
    }
  }
  if (!length(x)) .density_stop("No continuous draws under the requested event.")
  .check_point_null(a, target, z, threshold)
  diagnostics <- NULL
  log_density <- NULL
  warnings <- character()
  if (!is.null(prior$error) && isTRUE(prior$error > .05 * prior$density)) {
    warnings <- c(warnings, paste0("The prior density at the null hypothesis has a numerical error of ", signif(100 * prior$error / prior$density, 2), "% or more. The Bayes factor is as imprecise."))
  }
  if (method %in% c("qCMDE", "IWMDE")) {
    estimate <- .ordinate_result(a, target, z, threshold, method, control, label,
                                 variance_scale = variance_zero)
    density <- estimate$density
    diagnostics <- estimate$diagnostics
  } else {
    if (length(x) < 2L || !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      .density_stop("Continuous density estimation requires varying draws.")
    }
    bounds <- if (!is.null(target$cases)) .scalar_bounds(z) else {
      BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate, at = threshold)
    }
    share <- mean(active)
    if (is.null(target$cases)) {
      # Only the part of the support around the point contributes.
      x <- BayesTools::bt_on_bounds(x, bounds)
      inside <- x >= bounds[1L] & x <= bounds[2L]
      if (sum(inside) < 2L) .density_stop("The posterior has no draws around the point.")
      share <- share * mean(inside)
      x <- x[inside]
    }
    if (variance_zero) bounds <- pmax(0, bounds)^2
    x_range <- range(x)
    null_at_boundary <- any(is.finite(bounds) & threshold == bounds)
    if ((threshold < x_range[1L] || threshold > x_range[2L]) && !null_at_boundary) {
      warnings <- c(warnings, paste0(
        "Posterior samples do not span both sides of the null hypothesis. ",
        "The Savage-Dickey density ratio is likely to be overestimated."
      ))
    }
    if (method == "normal" && null_at_boundary) {
      warnings <- c(warnings, paste0(
        "The normal approximation can be inaccurate at a limit of the parameter. ",
        if (inherits(a, "scalar_posterior")) "Use density_method = \"KDE\"." else "Use density_method = \"qCMDE\"."
      ))
    }
    if (method == "KDE" && (threshold < bounds[1L] || threshold > bounds[2L])) {
      .density_stop("The posterior density is unavailable at the point.")
    }
    log_density <- log(share) +
      BayesTools::bt_draws_log_density(x, threshold, method, if (method == "KDE") bounds else c(-Inf, Inf))
    if (!is.finite(log_density)) .density_stop("The posterior density is unavailable at the point.")
    density <- exp(log_density)
  }
  if (jacobian <= 0) .density_stop("The point transformation is singular.", kind = "method")
  density <- density / jacobian
  log_density <- if (is.null(log_density)) log(density) else log_density - log(jacobian)
  if (!is.null(diagnostics)) {
    diagnostics$requested_value <- requested
    diagnostics$ordinate <- density
    diagnostics$log_ordinate <- log_density
  }
  list(log_bf = log(prior$density) - log_density, prior_density = prior$density,
       posterior_density = density, diagnostics = diagnostics, warnings = warnings,
       event = z$event, contributors = z$contributors[[1L]])
}

# Expand a whole factor through the same level selectors as an explicit
# comparison. A structural reference row cannot support a point density,
# but that does not remove any estimable sibling from the output.
.factor_hypotheses <- function(object, statement, standardized, component) {
  if (inherits(object, "scalar_posterior")) return(NULL)
  a <- .analysis(object)
  terms <- unique(c(.term_names(a), .term_names(a, a$scale)))
  factors <- union(names(a$design$levels), names(a$scale$levels))
  if (!length(factors)) return(NULL)
  terms <- terms[vapply(strsplit(terms, ":", fixed = TRUE), function(x) any(x %in% factors), logical(1))]
  names <- .statement_names(object)
  sides <- BayesTools::bt_tokens(statement, "\\s+vs\\s+", labels = names)$terms
  operands <- lapply(sides, function(x) BayesTools::bt_tokens(x, "(<=|>=|==|!=|=|<|>)", labels = names))
  bare <- unique(unlist(lapply(operands, function(x) x$terms), use.names = FALSE))
  unquoted <- ifelse(startsWith(bare, "\u0060") & endsWith(bare, "\u0060") & nchar(bare) >= 2L,
                     substr(bare, 2L, nchar(bare) - 1L), bare)
  clean <- ifelse(unquoted %in% terms, unquoted,
                  BayesTools::bt_term_label(sub("^(\\(mu\\) |\\(log_tau\\) |mu_|scale:|log_tau_)", "", unquoted)))
  which_term <- which(clean %in% terms)
  if (length(which_term) != 1L) return(NULL)
  raw_name <- bare[which_term]
  name <- unquoted[which_term]
  quoted <- !identical(raw_name, name)
  target_name <- name
  target_component <- component
  if (startsWith(target_name, "(mu) ")) {
    if (!target_component %in% c("auto", "location", "mods")) .invalid("A location label needs the location component.")
    target_name <- sub("^\\(mu\\) ", "", target_name)
    target_component <- "mods"
  } else if (startsWith(target_name, "(log_tau) ")) {
    if (!target_component %in% c("auto", "scale")) .invalid("A scale label needs the scale component.")
    target_name <- paste0("scale:", sub("^\\(log_tau\\) ", "", target_name))
    target_component <- "scale"
  }
  requested <- .target(object, target_name, standardized, component = target_component, keep_reference = TRUE)
  labels <- rownames(requested$weights)
  if (!length(labels)) return(NULL)
  prefix_str <- ""
  if (startsWith(name, "(mu) ")) prefix_str <- "(mu) "
  else if (startsWith(name, "(log_tau) ")) prefix_str <- "(log_tau) "
  else if (startsWith(name, "scale:")) prefix_str <- "scale:"
  else if (startsWith(name, "log_tau_") && !name %in% terms) prefix_str <- "log_tau_"
  else if (startsWith(name, "mu_") && !name %in% terms) prefix_str <- "mu_"
  replacement <- paste0(prefix_str, labels)
  display_token <- if (quoted) paste0("\u0060", replacement, "\u0060") else replacement
  values <- vapply(display_token, function(label) {
    comparisons <- vapply(operands, function(part) {
      tokens <- part$terms
      tokens[tokens == raw_name] <- label
      left <- paste(c(rbind(tokens[-length(tokens)], part$op)), collapse = " ")
      trimws(paste(left, tokens[length(tokens)]))
    }, "")
    paste(comparisons, collapse = " vs ")
  }, "", USE.NAMES = FALSE)
  setNames(values, replacement)
}

.inference_context <- function(object) {
  if (inherits(object, "scalar_posterior")) return(object)
  .analysis(object)
}

# The prior and the posterior of the contrasts for the tests of BayesTools
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Point, region and multiple hypothesis comparisons
#'
#' Supplies one prior and posterior population to the hypothesis engine.
#'
#' @section Model and estimand of hypothesis evidence:
#' For a scalar contrast \eqn{T} and common event \eqn{E} from
#' `.project_target()`, write \eqn{P} and \eqn{Q} for its prior and
#' posterior laws given \eqn{E}. A region \eqn{A} restricts the prior to
#' \eqn{P(\cdot\mid A)}. A point has the induced nuisance prior of
#' `.point_evidence()`. Relative to the unrestricted model, their
#' marginal likelihood ratios are
#' \deqn{S(A)=Q(A)/P(A),\qquad S(t)=f_y(t)/f(t),\qquad S(\mathrm{unconstrained})=1.}
#' Use \eqn{BF_{10}=S(H_1)/S(H_0)}. Statements about marginal levels
#' use the fitted linear predictor even when displayed in other units.
#'
#' @section Derivation:
#' 1. `contrast` builds `.affine()` differences. For a region,
#'    restricting the prior multiplies its density or mass by
#'    \eqn{\mathbf{1}_A/P(A)}. Its posterior expectation gives
#'    \eqn{S(A)}. `prior` supplies `.prior_partition_masses()` and
#'    `draws` supplies projected values, atom flags, event and groups.
#'    Thus \eqn{Q(A)} is estimated by the fraction of retained rows in
#'    the region.
#' 2. For directions and intervals, include a boundary atom only for a
#'    closed end. Logical negation, intersection and union apply to the
#'    same scalar. For separate atoms evaluate each leaf's own weights
#'    before combining truth values. A lone region compares against its
#'    complement, giving posterior odds divided by prior odds. Every
#'    compared region, including that complement, needs positive prior mass.
#' 3. `point` supplies `.point_evidence()`, the negative log of the
#'    point score. A lone equality or inequality written with `!=`
#'    tests the point as null against the unrestricted model. With
#'    explicit `vs` the left side is the alternative. The complement
#'    of an atom-free point has score one.
#' 4. For \eqn{K>2} use disjoint points, directions or intervals on the
#'    same contrast and event. Logical regions, `!=` and `unconstrained`
#'    are excluded. Compare each to the equal mixture of the others and
#'    optionally to each competitor separately.
#' \deqn{BF_{i,-i}=\frac{(K-1)S_i}{\sum_{j\ne i} S_j},\qquad BF_{ij}=\frac{S_i}{S_j}.}
#' 5. `BayesTools::bt_hypothesis_source()` binds callbacks, chain IDs and
#'    labels. `.run_hypothesis()` passes this source, the statement and the
#'    pairwise flag to `BayesTools::bt_hypothesis()`. An unsupported side
#'    yields a warning and a ratio of zero or infinity. Two unsupported
#'    sides yield a warning and `NA`.
#' 6. For log ratios use weight \eqn{w_j=1} for the numerator and
#'    \eqn{-1} for a single denominator, or minus each competitor's share
#'    of their total score. For retained fraction \eqn{r}, sum over regions
#'    with nonzero weight on each retained draw.
#' \deqn{Z=\frac{1}{r}\sum_j w_j\left(\frac{\mathbf{1}_{A_j}}{\widehat Q(A_j)}-1\right).}
#'    Set \eqn{Z=0} elsewhere. With exact prior masses, `BF_error` is 100
#'    times the sum of the chain-aware MCSE of the mean of \eqn{Z} and
#'    the relative point MCSEs weighted by \eqn{|w_j|}. A nonzero weight
#'    on a region with no hits or a point without diagnostics gives `NA`.
#'
#' @section What must not change:
#' Use the same event on both sides. Average competing model scores on the
#' likelihood scale. Preserve point masses in region tests, including
#' when a point test would be unavailable.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-region-precision.R` and `tests/testthat/test-maths-marginal-means.R`
#' @noRd
.hypothesis_source <- function(object, standardized, conditional, method, control, component, parameter, row = NULL, text = NULL) {
  a <- .inference_context(object)
  contrast <- function(left, right = NULL) {
    target <- .affine(left, object, standardized, component, row)
    label <- left
    if (!is.null(right)) {
      subtracted <- .affine(right, object, standardized, component, row)
      if (length(subtracted$weights)) label <- if (length(target$weights)) paste(left, "-", right) else right
      target <- .affine_sum(target, .affine_scale(subtracted, -1))
    }
    used <- names(target$weights)[target$weights != 0]
    if (length(target$dynamic)) {
      target$dynamic <- target$dynamic[names(target$dynamic) %in% used]
      .require_affine(target)
    }
    if (length(used) && !is.null(parameter) && !identical(parameter, target$term)) {
      .invalid("The hypothesis does not refer to the selected parameter.")
    }
    target$label <- label
    target
  }
  prior <- function(target, bounds, contrasts = NULL) {
    out <- .prior_partition_masses(a, target, bounds, conditional, separate_atoms = !is.null(contrasts),
                                   eval_weights = if (is.null(target$cases)) lapply(contrasts, `[[`, "weights"))
    if (!is.null(contrasts) && !is.null(target$cases)) out$atoms <- lapply(out$atoms, function(atom) {
      list(probability = atom$probability, values = vapply(contrasts, function(x) .scalar_forward_value(atom$raw_value, x), 0))
    })
    out
  }
  draws <- function(target, bounds) {
    z <- .project_target(a, target, conditional)
    list(values = z$values, atom = z$atom, event = z$event, groups = z$contributors[[1L]])
  }
  point <- function(target, at, label) {
    result <- .point_evidence(a, target, at, conditional, method, control, label)
    c(result, list(groups = result$contributors, method = method))
  }
  BayesTools::bt_hypothesis_source(contrast, prior, draws, point, a$chain,
                                   c(.statement_names(object), if (!inherits(object, "scalar_posterior")) .random_labels(text, a)))
}

.run_hypothesis <- function(statement, source, pairwise = FALSE) {
  tryCatch(BayesTools::bt_hypothesis(statement, source, pairwise), BayesTools_hypothesis_statement = function(e) {
    stop(errorCondition(conditionMessage(e), class = unique(c("RoBMA_input_error", "RoBMA_error", setdiff(class(e), c("error", "condition")))), call = NULL))
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Populations and orientation of hypothesis tables
#'
#' @section Model and estimand of the reported Bayes factor:
#' Each statement compares the two models defined by `.hypothesis_source()`.
#' Fitted and marginal tests default to the inclusion event of the contrast.
#' Averaged tests, single-model spike mixtures and standalone samples retain
#' all defined states. For canonical log evidence \eqn{b=\log BF_{10}},
#' the displayed result is \eqn{\exp(s b)} or \eqn{s b} on the log scale,
#' where \eqn{s=-1} for `BF01` and \eqn{s=1} otherwise.
#'
#' @section Derivation:
#' 1. Resolve `conditional` before building a common source. Marginal tests
#'    inherit the stored density method and controls unless overridden.
#'    Standalone draws admit KDE and the Normal approximation.
#' 2. `.factor_hypotheses()` substitutes each factor cell for the whole
#'    term. Run one comparison per cell, retaining an unavailable row for
#'    an untestable structural reference.
#' 3. Pass the tests and pairs in statement order to
#'    `BayesTools::bt_hypothesis_table()` with the conditioning, orientation,
#'    log and detail flags. Display changes leave canonical evidence intact.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-marginal-method.R` and `tests/testthat/test-region-precision.R`
#' @noRd
.hypothesis_table <- function(object, statements, standardized, conditional, logBF, BF01, method,
                              control, component, parameter, densities, probabilities, methods, pairwise) {
  a <- .inference_context(object)
  .flag(standardized, "standardized_coefficients")
  .flag(conditional, "conditional")
  if (.averages_spikes(a)) conditional <- FALSE
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(densities, "include_densities")
  .flag(probabilities, "include_probabilities")
  .flag(methods, "include_method")
  .flag(pairwise, "include_pairwise")
  if (!is.character(statements) || !length(statements) || anyNA(statements) || any(!nzchar(statements))) {
    .invalid("Use one or more hypothesis strings.")
  }
  if (!is.character(component) || length(component) != 1L || !component %in% c("auto", "mods", "location", "scale", "random", "bias")) {
    .unsupported("This hypothesis component")
  }
  method <- .density_method(method)
  control <- .density_controls(method, control)
  source <- .hypothesis_source(object, standardized, conditional, method, control, component, parameter, text = statements)
  run <- function(statement) .run_hypothesis(statement, source, pairwise)
  batches <- list()
  for (statement in statements) {
    levels <- .factor_hypotheses(object, statement, standardized, component)
    if (is.null(levels)) {
      batches[[length(batches) + 1L]] <- run(statement)
    } else for (j in seq_along(levels)) {
      missing <- function(e) {
        row <- list(parameter = names(levels)[j], component = component, warning = conditionMessage(e),
                    alternative = levels[[j]], null = NA_character_, log_bf = NA_real_, method = "unavailable")
        list(tests = list(row), pairs = list())
      }
      batches[[length(batches) + 1L]] <- tryCatch(run(levels[[j]]),
        BayesTools_linear_target_unavailable = missing, BayesTools_hypothesis_ordinate = missing)
    }
  }
  collect <- function(part) do.call(c, unname(lapply(batches, "[[", part)))
  BayesTools::bt_hypothesis_table(collect("tests"), collect("pairs"), conditional, logBF, BF01,
                                  densities, probabilities, methods)
}

hypothesis <- function(object, ...) UseMethod("hypothesis")
hypothesis.default <- function(object, hypothesis, ...) {
  .invalid("'hypothesis()' needs a fitted model or the result of 'marginal_means()'.")
}

# The test of one parameter from its draws and its declared prior

.scalar_hypothesis <- function(object, hypothesis, prior = NULL, parameter = NULL,
                               logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = "KDE",
                               include_densities = FALSE, include_probabilities = FALSE,
                               include_method = FALSE, include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (is.matrix(object) && ncol(object) == 1L) {
    if (is.null(parameter)) parameter <- colnames(object)
    object <- as.numeric(object)
  }
  if (!is.numeric(object) || !is.null(dim(object)) || length(object) < 2L || any(!is.finite(object)) ||
      !inherits(prior, "bt_law") || inherits(prior, "structured_law")) {
    .invalid("Supply numeric scalar posterior draws and a declared scalar prior.")
  }
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter) || !nzchar(parameter)) {
    .invalid("Name the scalar posterior using parameter.")
  }
  if (any(object < prior$lower | object > prior$upper)) .invalid("Posterior draws are outside the declared prior support.")
  method <- .density_method(density_method)
  if (!method %in% c("KDE", "normal")) .density_stop("Likelihood-aware density estimation needs a fitted model.", kind = "method")
  target <- structure(list(draws = matrix(object, ncol = 1L, dimnames = list(NULL, parameter)),
                           parameter = parameter, law = prior), class = "scalar_posterior")
  .hypothesis_table(target, hypothesis, FALSE, FALSE, logBF, BF01, method, NULL, "auto", parameter,
                    include_densities, include_probabilities, include_method, include_pairwise)
}
bf_hypothesis <- function(object, ...) hypothesis(object, ...)
BF_hypothesis <- function(object, ...) hypothesis(object, ...)

hypothesis.brma <- function(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
                            conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
                            density_method = RoBMA.get_option("default_density_method.hypothesis"),
                            density_control = NULL, n_samples = 10000,
                            include_densities = FALSE, include_probabilities = FALSE, include_method = FALSE,
                            include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (!.positive(n_samples) || n_samples < 2 || n_samples != floor(n_samples) || n_samples > .Machine$integer.max) {
    .invalid("Use a whole number of at least two for 'n_samples'.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed)!=1L || !is.finite(seed) ||
                        seed<0 || seed!=floor(seed) || seed>.Machine$integer.max)) {
    .invalid("Supply a nonnegative integer for 'seed'.")
  }
  .hypothesis_table(object, hypothesis, standardized_coefficients, conditional, logBF, BF01,
                    density_method, density_control, component, NULL, include_densities,
                    include_probabilities, include_method, include_pairwise)
}

hypothesis.marginal_means.brma <- function(object, hypothesis, parameter = NULL, conditional = TRUE,
                                             logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = NULL,
                                             density_control = NULL, include_densities = FALSE,
                                             include_probabilities = FALSE, include_method = FALSE,
                                             include_pairwise = FALSE, ...) {
  .inference_context(object)
  .no_dots(...)
  if (is.null(density_method)) {
    density_method <- object$test$density_method
    if (is.null(density_control)) density_control <- object$test$density_control
  }
  # A label can belong to rows of several terms. The other terms stay available for contrasts.
  if (is.character(parameter) && length(parameter) == 1L && parameter %in% object$terms) {
    fields <- as.list.environment(object)
    fields$preferred <- parameter
    object <- bt_record("marginal_means.brma", fields)
  }
  .hypothesis_table(object, hypothesis, FALSE, conditional, logBF, BF01, density_method,
                    density_control, "mods", parameter, include_densities, include_probabilities,
                    include_method, include_pairwise)
}

# Priors on several single values have regions to compare, but no density.
# A test conditions on the inclusion of its target only.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Support checks for candidate hypotheses
#'
#' Screens declared priors for the catalogue from `hypothesis_quantities.brma()`.
#'
#' @section Model and estimand of a discrete candidate:
#' A distribution on a finite set \eqn{S} with \eqn{|S|>1} can assign
#' positive mass to both sides of a cut but has no continuous density.
#' The catalogue reports candidate tests, before a threshold is supplied.
#'
#' @section Derivation:
#' 1. For each contributing ID, collect the alternative and, where
#'    averaged, null laws. Expand mixture components. If all are point
#'    laws, count distinct support values. Return true when every count
#'    is known and at least one exceeds one.
#' 2. The catalogue separately probes each static contrast with
#'    `BayesTools::bt_linear_probability()` at zero and
#'    `BayesTools::bt_continuous_support()` with `conditional = TRUE`.
#'    A row with continuous support and no atom at zero makes the term
#'    a candidate if the target has defined draws. The actual test averages
#'    over single-model spikes and can still refuse zero.
#' 3. For additional scalars inspect included branches for continuous
#'    variation, distinct fixed shifts and varying scale shifts. Improper
#'    laws and unsupported density methods limit the tests listed.
#'
#' @section What must not change:
#' These checks cannot establish a finite positive ordinate for a
#' specific null. `.point_evidence()` checks the requested point.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-jeffreys.R`
#' @noRd
.several_values <- function(a, ids, gate = NULL) {
  counts <- vapply(ids, function(id) {
    averaged <- .averages_spikes(a) || !a$fit$model$groups[[id]] %in% gate
    laws <- c(a$priors[id], if (averaged) a$nulls[id])
    laws <- unlist(lapply(laws, function(law) if (inherits(law, "bt_mixture")) law$laws else list(law)), recursive = FALSE)
    laws <- Filter(Negate(is.null), laws)
    if (!length(laws) || any(vapply(laws, function(law) law$distribution != "point", NA))) return(NA_integer_)
    length(unique(vapply(laws, function(law) law$lower, 0)))
  }, 0L)
  !anyNA(counts) && any(counts > 1L)
}

hypothesis_quantities <- function(object, ...) UseMethod("hypothesis_quantities")
hypothesis_quantities.brma <- function(object, transform_scaled = NULL, ...) {
  a <- .inference_context(object)
  .no_dots(...)
  if (is.null(transform_scaled)) transform_scaled <- TRUE
  standardized <- !.flag(transform_scaled, "transform_scaled")
  random <- intersect(c("rho", a$mv$structure$cor_id), names(a$fit$model$priors))
  if (!standardized) random <- random[!vapply(random, function(id) .transformed_correlation(a, id), logical(1))]
  component_ids <- unlist(lapply(a$component_scale$roots, function(root) {
    unique(BayesTools::bt_term_label(sub("\\[[0-9]+\\]$", "", root$ids)))
  }), use.names = FALSE)
  names_of <- function(d) if (standardized) unique(d$terms) else .term_names(a, d)
  scale_terms <- setdiff(names_of(a$scale), "intercept")
  loc_terms <- names_of(a$design)
  scalar_cat <- .scalar_catalog(a)
  regions_only <- "Only regions are available for a prior on single values."
  entries <- c(
    if (a$has_mods && "intercept" %in% loc_terms) list(list(term = "mu", alias = "mu", comp = "mods", scale = FALSE)),
    lapply(loc_terms, function(t) {
      al <- if (t == "intercept" && !a$has_mods) "mu"
      else if (t %in% c(scale_terms, random, scalar_cat, paste0("mu_", loc_terms), if (length(scale_terms)) paste0("log_tau_", scale_terms))) paste0("(mu) ", t)
      else t
      list(term = t, alias = al, comp = "mods", scale = FALSE)
    }),
    if (is.null(a$component_scale)) list(list(term = "tau", alias = "tau", comp = "auto", scale = FALSE)),
    lapply(random, function(t) list(term = t, alias = t, comp = "random", scale = FALSE)),
    lapply(component_ids, function(t) list(term = t, alias = t, comp = "scale", scale = TRUE)),
    lapply(scale_terms, function(t) {
      cand <- paste0("log_tau_", t)
      al <- if (cand %in% c(loc_terms, scale_terms)) paste0("scale:", t) else cand
      list(term = t, alias = al, comp = "scale", scale = TRUE)
    })
  )
  terms <- vapply(entries, function(e) e$alias, "", USE.NAMES = FALSE)
  result <- lapply(entries, function(entry) {
    term <- entry$term
    alias <- entry$alias
    scale <- entry$scale
    tau_unavail <- NULL
    if (identical(term, "tau") && !identical(entry$comp, "mods") && is.null(a$component_scale) &&
        !is.null(.allocation_axis(a))) {
      tau_unavail <- tryCatch({
        .allocation_cases(a, .allocation_axis(a), "tau_total")
        NULL
      }, RoBMA_density_method_unavailable = function(e) conditionMessage(e), RoBMA_unavailable = function(e) NULL)
    }
    if (!is.null(tau_unavail)) {
      return(data.frame(alias = alias, parameter = term, component = "random", term = term,
                        bracket = FALSE, point_test = FALSE, direction_test = FALSE,
                        contrast_test = NA, point_test_methods = "",
                        contrast_test_methods = NA_character_, reason = tau_unavail))
    }
    target <- .target(object, term, standardized || .is_mean_effect(term), component = entry$comp)
    design <- if (!is.null(target$design)) target$design else if (scale) a$scale else a$design
    factors <- intersect(strsplit(target$term, ":", fixed = TRUE)[[1L]], names(design$levels))
    bracket <- length(factors) > 0L
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    map <- target$weights
    available <- vapply(seq_len(nrow(map)), function(i) {
      w <- .contrast_row(map, i)
      if (any(names(w)[w != 0] %in% names(target$dynamic))) return(FALSE)
      tryCatch({
        law <- BayesTools::bt_linear_probability(a$fit$model, w, 0, TRUE, target$gate)
        bounds <- BayesTools::bt_continuous_support(a$fit$model, w, TRUE, target$gate, connected = FALSE)
        all(!is.na(bounds)) && law$atom == 0
      }, error = function(e) FALSE)
    }, logical(1))
    point <- any(available) && (is.null(target$defined) || any(target$defined))
    ids <- colnames(map)[colSums(map != 0) > 0]
    regions <- !point && (is.null(target$defined) || any(target$defined)) && .several_values(a, ids, target$gate)
    names <- paste(methods, collapse = ", ")
    data.frame(alias = alias, parameter = if (term %in% c("tau", random) && !identical(entry$comp, "mods")) term else {
      if (term == "mu" || term == "intercept" && !a$has_mods) "mu" else BayesTools::bt_term_id(target$term, design$prefix)
    }, component = target$component, term = target$term, bracket = bracket, point_test = point,
    direction_test = point || regions, contrast_test = if (bracket) point else NA,
    point_test_methods = if (point) names else "",
    contrast_test_methods = if (!bracket) NA_character_ else if (point) names else "",
    reason = if (point && !all(available)) {
      paste("Only available levels:", paste(rownames(map)[available], collapse = ", "))
    } else if (point) "" else if (regions) regions_only else if (!is.null(target$defined) && !any(target$defined)) {
      "The correlation is undefined in every retained state."
    } else "No supported atom-free conditional law.")
  })
  roots <- a$component_scale$roots
  totals <- if (length(roots) == 1L && !length(roots[[1L]]$axis_ids)) {
    c("tau", "tau2", if (length(a$mv$blocks) > 1L) c("tau_total", "tau2_total"))
  }
  extra <- setdiff(c(totals, .scalar_catalog(a)), terms)
  for (name in extra) {
    t <- tryCatch(.scalar_target(a, if (name %in% totals) .scale_name(a, name) else name, standardized),
                  RoBMA_density_method_unavailable = function(e) NULL,
                  RoBMA_unavailable = function(e) NULL,
                  BayesTools_linear_target_unavailable = function(e) NULL)
    if (is.null(t)) next
    cont <- any(vapply(t$cases, function(s) {
      s$include && (!s$fixed || any(s$scale_shift$prior$sd > 0))
    }, logical(1)))
    counted <- Filter(function(s) s$include || .averages_spikes(a), t$cases)
    improper <- any(vapply(t$cases, function(s) s$include && .improper_law(s$law), NA))
    varies <- cont || length(unique(vapply(counted, function(s) s$shift, 0))) > 1L ||
      any(vapply(counted, function(s) length(unique(s$scale_shift$prior$mean)) > 1L, NA))
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    nested_nonbeta <- any(vapply(t$cases, function(s) {
      length(s$additional) > 0L && is.null(.extract_beta_shapes(c(list(s$split, s$secondary), s$additional)))
    }, logical(1)))
    if (any(vapply(t$cases, function(s) !is.null(s$projected), logical(1)))) {
      methods <- c("KDE","normal")
    }
    cont <- cont && !improper
    varies <- varies && !improper
    point <- cont && !nested_nonbeta
    pub_name <- .component_coordinate(a$mv, name, public = TRUE)
    has_owner <- !is.null(.parse_parameter_ref(pub_name)$owner)
    selector <- if (t$component == "random" && has_owner) paste0("(mu) ", pub_name) else pub_name
    result[[length(result) + 1L]] <- data.frame(alias = pub_name, parameter = selector, component = t$component,
      term = pub_name, bracket = FALSE, point_test = point, direction_test = varies, contrast_test = NA,
      point_test_methods = if (point) paste(methods, collapse = ", ") else "",
      contrast_test_methods = NA_character_, reason = if (improper) "The prior is improper." else if (nested_nonbeta) "Only regions are available for this nested variance allocation." else if (cont) "" else if (varies) regions_only else "The quantity is fixed.")
  }
  do.call(rbind, result)
}
