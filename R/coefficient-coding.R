# The coefficients that summaries, draws and diagnostics report: effects of factor
# levels or columns of the design.

.check_coding <- function(coding) {
  if (!is.character(coding) || length(coding) != 1L || !coding %in% c("effects", "raw")) {
    .invalid("Use coefficient_coding = \"effects\" or \"raw\".")
  }
  coding
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Draws of the reported regression coefficients
#'
#' Evaluates the rows of each term for tables, draws and influence diagnostics.
#'
#' @section Model and estimand of reported regression coefficients:
#' For fitted coefficients \eqn{\beta} of `design` with contributions
#' \eqn{\gamma_j=m_j\beta_j} report \eqn{LB\gamma}. The map \eqn{B} gives the
#' requested predictor units and \eqn{L} the effects of factor levels or the
#' design columns. In a scale formula \eqn{\gamma=\beta} are changes in log SD.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_coefficients()` returns \eqn{LB} as `matrix`, with the names
#'    and axes of its rows. `.reporting()` gives the design and \eqn{B}, with rows for
#'    terms that the formula leaves out and original units need.
#' 2. In original units `.map_contributions()` multiplies the location columns by
#'    \eqn{m_j} and `.mapped_projection()` the draws by these weights.
#' 3. A share of an ordered factor is not linear in the coefficients. Its draws are
#'    those of its monitor. They come from the prior where the term is excluded.
#'
#' @section What must not change:
#' Transform the draws of all coefficients jointly.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`
#'
#' @section Checks:
#' * `tests/testthat/test-coefficient-coding.R`
#' * `tests/testthat/test-draws.R`
#'
#' @param a Prepared analysis.
#' @param d Design of the location or of a log SD.
#' @param standardized Keep the fitted predictor units.
#' @param coding Effects of levels or design columns.
#' @return For each term `values` with a column for each of `labels`, their
#'   `role`, the inclusion `event` and the metadata of their axes.
#' @noRd
.reported_terms <- function(a, d, standardized, coding = "effects") {
  reporting <- .reporting(a, d, standardized)
  own <- BayesTools::bt_coefficients(reporting$design, coding, a$fit$model$structured$units, reporting$basis)
  location <- identical(d, a$design)
  # A scale predictor has no effect and no value without heterogeneity
  defined <- if (!location) .scale_rows(a, Find(function(root) identical(root$design, d), a$component_scale$roots))
  partial <- length(defined) > 0L && !all(defined)
  terms <- intersect(unique(own$terms), c(.term_names(a, d), if (location) "intercept"))
  lapply(stats::setNames(nm = setdiff(terms, if (!location) "intercept")), function(term) {
    rows <- which(own$terms == term)
    weights <- own$matrix[rows, if (location) d$ids else d$ids[d$terms != "intercept"], drop = FALSE]
    values <- if (location) {
      map <- if (standardized) list(weights = weights) else .map_contributions(a, weights, if (term %in% d$terms) term)
      .mapped_projection(a, map$weights, dynamic = map$dynamic)$values
    } else a$draws[, colnames(weights), drop = FALSE] %*% t(weights)
    shares <- own$shares[own$shares$term == term, ]
    labels <- if (term == "intercept" && !a$has_mods) "mu" else own$labels[rows]
    cells <- own$cells[own$cells$row %in% rows, , drop = FALSE]
    cells$row <- match(cells$row, rows)
    id <- d$ids[match(term, d$terms)]
    values <- unname(cbind(values, a$draws[, shares$id, drop = FALSE]))
    event <- if (is.na(id)) .contributor_event(a, weights) else a$events[, a$fit$model$groups[[id]]]
    if (partial) {
      values[!defined, ] <- NA_real_
      event <- event & defined
    }
    list(values = values, labels = c(labels, shares$label),
         role = rep(c("coefficient", "share"), c(length(rows), NROW(shares))),
         event = event, defined = if (partial) defined,
         axes = if (any(c("level", "column") %in% cells$role) || length(rows) > 1L) cells)
  })
}

# The quantities of `BayesTools::bt_random_coefficients()` by their names, such as
# tau(f), rho(intercept,f[dif: a]) and rho_total(intercept,f). The coefficients of
# an index have no design, and their correlation is a parameter of its own.
# 'basis' gives the fitted coefficients other units than the original ones.
.plan_quantities <- function(plan, standardized = TRUE, coding = "effects", basis = NULL) {
  name <- function(quantity) {
    paste0(switch(quantity$type, sd = "tau", cor = "rho", total = "rho_total"), "(", paste(quantity$term, collapse = ","), ")")
  }
  if (is.null(plan$design)) {
    p <- length(plan$labels)
    quantities <- lapply(seq_len(p), function(j) list(type = "sd", term = plan$labels[j], left = diag(p)[j, , drop = FALSE], own = list(j), added = FALSE))
    return(setNames(quantities, vapply(quantities, name, "")))
  }
  design <- plan$design
  if (!standardized && is.null(basis)) {
    design <- plan$original$design
    basis <- plan$original$basis
  }
  quantities <- BayesTools::bt_random_coefficients(design, plan$type, coding, basis, fitted = list(plan$design))
  setNames(quantities, vapply(quantities, name, ""))
}

# The quantities of both codings by name, as tests and plots accept them. Those of the design columns have braces.
.any_quantities <- function(plan, standardized = TRUE) {
  effects <- .plan_quantities(plan, standardized)
  if (is.null(plan$design)) return(effects)
  raw <- .plan_quantities(plan, standardized, "raw")
  c(effects, raw[setdiff(names(raw), names(effects))])
}

# The units of the predictors with the origin of the fitted model. The basis has the centers off its diagonal.
.mean_basis <- function(plan) {
  own <- match(plan$design$ids, rownames(plan$original$basis))
  diag(plan$original$basis[cbind(own, seq_along(own))], length(own))
}

# The effects of one SD in their fitted units
.unit_sds <- function(plan) Filter(function(quantity) quantity$type == "sd", .plan_quantities(plan))

# The SDs by the names of their coefficients. Those of a homogeneous block are
# multiples of one SD.
.sd_labels <- function(plan) {
  if (plan$type == "id" && !is.null(plan$design)) return(vapply(unname(.unit_sds(plan)), `[[`, "", "term"))
  if (is.null(plan$sd_labels)) plan$labels else plan$sd_labels
}

.sd_columns <- function(plan) {
  if (plan$type == "id" && !is.null(plan$design)) return(vapply(unname(.unit_sds(plan)), function(quantity) quantity$own[[1L]][1L], 0L))
  if (is.null(plan$sd_index)) seq_along(plan$labels) else which(!duplicated(plan$sd_index))
}

# The reported SD, such as tau(x), as a multiple of one fitted SD, the `component` of
# `.sd_labels()`. Without `component` it mixes several of them.
.sd_source <- function(plan, label, standardized) {
  label <- sub("^tau2", "tau", label)
  quantity <- .any_quantities(plan, standardized)[[label]]
  if (is.null(quantity)) {
    other <- grep("^tau[(]", names(.plan_quantities(plan, standardized)), value = TRUE)
    converted <- !is.null(plan$design) && label %in% names(.any_quantities(plan, !standardized))
    .density_stop(paste0("The random effects have no ", label, " in ", if (standardized) "standardized" else "original", " units. Use ",
                         if (converted) paste0("standardized_coefficients = ", !standardized, " or "), "one of ",
                         paste(other, collapse = ", "), "."), kind = "method")
  }
  if (is.null(plan$design)) return(list(quantity = quantity, component = quantity$own[[1L]], multiplier = 1))
  c(list(quantity = quantity), BayesTools::bt_random_law(quantity, plan, .zero_effects(plan))[c("component", "multiplier")])
}

# The coefficients whose own SD is zero in every model
.zero_effects <- function(plan) {
  p <- length(plan$labels)
  if (!length(plan$axis_ids)) return(logical(p))
  zero <- vapply(plan$laws[plan$axis_ids], function(law) identical(law$distribution, "point") && law$lower == 0, NA)
  unname(zero)[if (is.null(plan$sd_index)) seq_len(p) else plan$sd_index]
}

# Whether the coefficients of id() have SDs that differ from its common one
.unequal_effects <- function(plan, standardized, coding) {
  sds <- Filter(function(quantity) quantity$type == "sd", .plan_quantities(plan, standardized, coding))
  any(abs(vapply(sds, function(quantity) sum(quantity$left^2), 0) - 1) > 1e-8)
}

# The names of all SDs of a block, in the units of the fit and in original ones
.sd_fields <- function(plan, fields = "tau") {
  if (is.null(plan)) return(character())
  own <- c(paste0("tau(", .sd_labels(plan), ")"), if (!is.null(plan$design)) grep("^tau[(]", names(.any_quantities(plan, FALSE)), value = TRUE))
  unlist(lapply(fields, function(field) sub("^tau", field, unique(own))))
}

# The correlations that several fitted parameters determine: those with a factor, and those
# of coefficients that a change of units mixes
.projected_labels <- function(plan, standardized) {
  if (is.null(plan$design)) return(character())
  quantities <- Filter(function(quantity) quantity$type != "sd", .any_quantities(plan, standardized))
  if (!length(plan$units) && plan$type == "us") {
    # The others are the correlations of two fitted coefficients
    own <- c(names(.cpc_labels(plan)), if (!is.null(plan$cor_id)) .pair_label(plan, plan$cor_label))
    single <- function(weights) nrow(weights) == 1L && sum(weights != 0) == 1L
    fitted <- vapply(quantities, function(quantity) {
      single(quantity$left) && single(quantity$right) && sum(quantity$left) * sum(quantity$right) > 0
    }, NA)
    quantities <- quantities[!fitted | !names(quantities) %in% own]
  }
  as.character(names(quantities))
}

# The names of the SDs of a block
.sd_names <- function(plan, coding = "effects", standardized = TRUE) {
  grep("^tau[(]", names(.plan_quantities(plan, standardized, coding)), value = TRUE)
}

# The printed name of a random-effect SD or correlation that is written with its
# group, as tau(f | study) and rho(1, f[a] | study), or with the plain level, as
# rho(intercept,f[a]). Other names stay as they are.
.random_name <- function(a, label) {
  plain <- .label_strip_mu(label)
  parts <- regmatches(plain, regexec("^(?:(.*): )?(tau2?|rho|rho_total)[(](.+)[)]$", plain, perl = TRUE))[[1L]]
  keys <- names(a$mv$blocks)
  if (!length(parts) || !length(keys)) return(label)
  labels <- .component_labels(a$mv, keys)
  block <- function(name) {
    columns <- vapply(a$mv$prediction_groups, function(group) paste(group$columns, collapse = ":"), "")
    for (known in list(labels, keys, unname(columns))) if (sum(known == name) == 1L) return(match(name, known))
    NA_integer_
  }
  owner <- parts[2L]
  effects <- parts[4L]
  grouped <- regmatches(effects, regexec("^(.*\\S)\\s*[|]\\s*(.+)$", effects))[[1L]]
  if (!nzchar(owner) && length(grouped) && !is.na(block(grouped[3L]))) {
    owner <- grouped[3L]
    effects <- grouped[2L]
  }
  j <- if (nzchar(owner)) block(owner) else if (length(keys) == 1L) 1L else NA_integer_
  if (is.na(j)) return(label)
  prefix <- if (length(keys) > 1L) paste0(keys[j], ": ") else ""
  plan <- .effect_plan(a, j)
  if (is.null(plan)) {
    if (!startsWith(parts[3L], "tau") || !effects %in% c("1", "intercept")) return(label)
    return(if (length(keys) > 1L) paste0(parts[3L], "(", keys[j], ")") else parts[3L])
  }
  # Spaces outside levels can be left out, and the axes of an interaction have no order.
  spaced <- function(x) vapply(x, function(name) {
    terms <- tryCatch(BayesTools::bt_tokens(name, ",", outside = TRUE)$terms, BayesTools_hypothesis_statement = function(e) NULL)
    # the name of a random effect can contain a parenthesis
    if (is.null(terms)) name else paste(vapply(terms, .axis_key, ""), collapse = ",")
  }, "", USE.NAMES = FALSE)
  # So can the mark of a deviation.
  short <- function(x) gsub("\\[\\s*(dif:)?\\s*", "[", x, perl = TRUE)
  type <- switch(parts[3L], rho = "cor", rho_total = "total", "sd")
  known <- c(.any_quantities(plan), if (!is.null(plan$design)) .any_quantities(plan, FALSE))
  spelled <- lapply(Filter(function(quantity) quantity$type == type, known), function(quantity) {
    names <- expand.grid(lapply(quantity$term, function(x) if (x == "intercept") c(x, "1") else x), stringsAsFactors = FALSE)
    c(do.call(paste, c(names, sep = ",")), do.call(paste, c(rev(names), sep = ",")))
  })
  spelled <- spelled[!duplicated(lapply(spelled, `[`, 1L))]
  hit <- Filter(function(names) effects %in% names, spelled)
  if (!length(hit)) hit <- Filter(function(names) spaced(effects) %in% spaced(names), spelled)
  if (!length(hit)) hit <- Filter(function(names) short(spaced(effects)) %in% short(spaced(names)), spelled)
  if (!length(hit)) return(label)
  own <- paste0(prefix, parts[3L], "(", vapply(hit, `[[`, "", 1L), ")")
  if (length(own) > 1L) .invalid(paste0("'", label, "' can be ", paste(own, collapse = " or "), ". Write its full name."))
  own
}
