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
#'    and axes of its rows.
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
#'   `role` and the metadata of their axes.
#' @noRd
.reported_terms <- function(a, d, standardized, coding = "effects") {
  basis <- if (!standardized) .original_basis(d)[d$ids, , drop = FALSE]
  own <- BayesTools::bt_coefficients(d, coding, a$fit$model$structured$units, basis)
  location <- identical(d, a$design)
  lapply(stats::setNames(nm = setdiff(unique(d$terms), if (!location) "intercept")), function(term) {
    rows <- which(own$terms == term)
    weights <- own$matrix[rows, , drop = FALSE]
    values <- if (location) {
      map <- if (standardized) list(weights = weights) else .map_contributions(a, weights, term)
      .mapped_projection(a, map$weights, dynamic = map$dynamic)$values
    } else {
      slopes <- d$ids[d$terms != "intercept"]
      a$draws[, slopes, drop = FALSE] %*% t(weights[, slopes, drop = FALSE])
    }
    shares <- own$shares[own$shares$term == term, ]
    labels <- if (term == "intercept" && !a$has_mods) "mu" else own$labels[rows]
    cells <- own$cells[own$cells$row %in% rows, , drop = FALSE]
    cells$row <- match(cells$row, rows)
    list(values = unname(cbind(values, a$draws[, shares$id, drop = FALSE])), labels = c(labels, shares$label),
         role = rep(c("coefficient", "share"), c(length(rows), NROW(shares))),
         axes = if (any(c("level", "column") %in% cells$role) || length(rows) > 1L) cells)
  })
}

# The quantities of `BayesTools::bt_random_coefficients()` by their names, such as
# tau(f), rho(intercept,f[dif: a]) and rho_total(intercept,f). The coefficients of
# an index have no design, and their correlation is a parameter of its own.
# `omitted` names the quantities without one value in original units.
.plan_quantities <- function(plan, standardized = TRUE, coding = "effects") {
  name <- function(quantity) {
    paste0(switch(quantity$type, sd = "tau", cor = "rho", total = "rho_total"), "(", paste(quantity$term, collapse = ","), ")")
  }
  if (is.null(plan$design)) {
    p <- length(plan$labels)
    quantities <- lapply(seq_len(p), function(j) list(type = "sd", term = plan$labels[j], left = diag(p)[j, , drop = FALSE], own = list(j)))
    return(setNames(quantities, vapply(quantities, name, "")))
  }
  basis <- if (standardized) diag(length(plan$labels)) else .random_basis(plan$design)
  quantities <- BayesTools::bt_random_coefficients(plan$design, plan$type, coding, basis)
  omitted <- vapply(attr(quantities, "omitted"), name, "")
  # Correlations that only the units of uncorrelated effects induce are not reported.
  if (plan$type != "us") quantities <- Filter(function(quantity) quantity$type == "sd", quantities)
  structure(setNames(quantities, vapply(quantities, name, "")), omitted = grep(if (plan$type == "us") "" else "^tau", omitted, value = TRUE))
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

# The fitted SDs in a reported one, as the weight of each SD with a law of its own
# See `.plan_quantities()` for the reported SDs. Several nonzero weights mix SDs.
.sd_row <- function(plan, position, standardized = FALSE) {
  if (is.na(position)) return(NA_real_)
  quantity <- .plan_quantities(plan, standardized)[[paste0("tau(", .sd_labels(plan)[position], ")")]]
  if (is.null(quantity)) .no_common_sd(.sd_labels(plan)[position])
  index <- if (plan$type %in% c("us", "diag", "id") && !is.null(plan$design)) {
    if (plan$type == "id") rep(1L, length(plan$labels)) else plan$sd_index
  } else seq_along(plan$labels)
  weights <- split(quantity$left[1L, ], index)
  row <- unname(vapply(weights, function(own) if (length(own) == 1L) own else sqrt(sum(own^2)), 0))
  if (plan$type == "us" && .mixes(row) && any(lengths(weights) > 1L & row != 0)) .no_common_sd(quantity$term)
  row
}

# The reported SD as a multiple of one fitted SD
.sd_multiple <- function(plan, position, standardized) {
  row <- .sd_row(plan, position, standardized)
  if (.mixes(row)) .density_stop("The coefficient SD mixes random axes. Use standardized_coefficients = TRUE.", kind = "method")
  sum(abs(row))
}

.mixes <- function(row) sum(row != 0) > 1L

.no_common_sd <- function(label) {
  .density_stop(paste0("The levels of '", label, "' have different SDs in original units. Use standardized_coefficients = TRUE."), kind = "method")
}

# The names of the correlations of a block with a centered factor
.projected_labels <- function(plan, coding = "effects") {
  if (!length(plan$units) || plan$type != "us") return(character())
  quantities <- .plan_quantities(plan, coding = coding)
  names(quantities)[vapply(quantities, function(quantity) quantity$type != "sd", NA)]
}

# The names of the SDs of a block
.sd_names <- function(plan, coding = "effects") {
  if (coding == "effects" || !length(plan$units)) return(paste0("tau(", .sd_labels(plan), ")"))
  grep("^tau[(]", names(.plan_quantities(plan, coding = coding)), value = TRUE)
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
  short <- function(x) gsub("dif:", "", gsub("\\s", "", x), fixed = TRUE)
  type <- switch(parts[3L], rho = "cor", rho_total = "total", "sd")
  for (quantity in Filter(function(quantity) quantity$type == type, .plan_quantities(plan))) {
    term <- quantity$term
    names <- expand.grid(lapply(term, function(x) if (x == "intercept") c(x, "1") else x), stringsAsFactors = FALSE)
    names <- c(do.call(paste, c(names, sep = ",")), do.call(paste, c(rev(names), sep = ",")))
    if (short(effects) %in% short(names)) return(paste0(prefix, parts[3L], "(", paste(term, collapse = ","), ")"))
  }
  label
}

# The quantities of the random effects without one value in original units
.omitted_quantities <- function(a, coding = "effects") {
  keys <- .component_labels(a$mv, names(a$mv$blocks))
  unlist(lapply(seq_along(keys), function(j) {
    plan <- .effect_plan(a, j)
    omitted <- if (!is.null(plan$design)) attr(.plan_quantities(plan, FALSE, coding), "omitted")
    if (length(omitted)) paste0(if (length(keys) > 1L) paste0(keys[j], ": "), omitted)
  }))
}

.omitted_note <- function(labels) {
  paste(paste0("'", labels, "'", collapse = ", "), if (length(labels) > 1L) "have" else "has",
        "no single value in original units, because it differs between the levels of the factor.",
        "Use standardized_coefficients = TRUE in summary().")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of a correlation with a centered factor
#'
#' `.projected_prior()` maps this law for display. `.projected_target()` associates
#' it with the posterior draws of the same quantity from `.random_measures()`.
#'
#' @section Model and estimand of projected correlation probabilities:
#' The targets are the correlation of a random coefficient with the deviation of
#' one factor level, and its multiple correlation \eqn{T} with all deviations.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_random_law()` returns `law` of a variable \eqn{U} with the
#'    quantity equal to \eqn{a+bU}, or \eqn{T=\sqrt U} if `root` is true.
#' 2. `.projected_probability()` passes `law`, threshold, `slope` and `shift` to
#'    `BayesTools::bt_law_probability()` for affine density, tails and atom.
#'    For a square root it passes \eqn{t^2} and multiplies the density by \eqn{2t}.
#'    With \eqn{U\sim\mathrm{Beta}(k/2,b)} the density of \eqn{T} at zero has the
#'    right limit \eqn{2/B(1/2,b)} for \eqn{k=1} and zero otherwise. Negative
#'    thresholds lie below the support of \eqn{T}.
#'
#' @section What must not change:
#' Preserve atoms and exclude undefined correlations. A quantity that mixes
#' coefficients with different SDs in original units has no prior of its own.
#'
#' @section Decisions:
#' * `2026-10-30-centered-factors-are-exchangeable-units`
#' * `2027-01-01-two-modes-of-factor-summaries`
#'
#' @section Checks:
#' * `tests/testthat/test-coefficient-coding.R`
#' * `tests/testthat/test-maths-likelihood.R`
#' * `maths/checks/shared-factor.wl`
#' * `maths/checks/projected-correlation.wl`
#'
#' @param plan Covariance specification.
#' @param label Name of the correlation.
#' @param standardized Whether to use fitted coordinates.
#' @return Base prior with its affine or square-root map and the limits of the quantity.
#' @noRd
.projected_law <- function(plan, label, standardized) {
  quantity <- .plan_quantities(plan, standardized)[[label]]
  if (is.null(quantity)) {
    if (!label %in% .projected_labels(plan)) .invalid(paste0("The random effects have no correlation '", label, "'."))
    .density_stop(paste0("'", label, "' has no single value in original units. Use standardized_coefficients = TRUE."), kind = "method")
  }
  info <- tryCatch(BayesTools::bt_random_law(quantity, plan), BayesTools_random_prior_unavailable = function(e) {
    .density_stop(paste(c(conditionMessage(e), if (!standardized) "Use standardized_coefficients = TRUE."), collapse = " "), kind = "method")
  })
  info$limits <- if (quantity$type == "total") c(0, 1) else c(-1, 1)
  info
}

# See `.projected_law()` for the mapped prior.
.projected_prior <- function(plan, label, standardized) {
  info <- .projected_law(plan, label, standardized)
  if (info$root) return(.mapped_prior(info$law, "sqrt"))
  if (info$slope == 1 && info$shift == 0) return(info$law)
  .mapped_prior(info$law, "affine", info$slope, info$shift)
}

# See `.projected_law()` for the corresponding posterior population.
.projected_target <- function(a, plan, field, name, standardized, block = 1L) {
  info <- .projected_law(plan, field, standardized)
  values <- if (!is.null(a$draws)) {
    scale <- .block_sd(.prediction_scales(a), block)
    if (!is.null(a$mv$components) && is.null(a$component_scale)) {
      scale <- scale * sqrt(.mv_shares(a, a$draws)[, block])
    }
    .random_measures(a, scale, standardized, all_coordinates = TRUE, block = block)[[field]]
  }
  if (!is.null(a$draws) && !length(values)) .invalid("Missing correlation of a random effect.")
  state <- list(id = NULL, law = info$law, rows = is.finite(values), probability = 1, include = TRUE,
                fixed = info$law$distribution == "point", projected = list(info = info, values = values))
  list(weights = setNames(1, name), gate = name, term = name, component = "random", cases = list(state),
       power = 1L, offset = 0)
}

# See `.projected_law()` for tail probabilities and the density Jacobian.
.projected_probability <- function(info, at) {
  if (!info$root) return(BayesTools::bt_law_probability(info$law, at, info$slope, info$shift))
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  p <- BayesTools::bt_law_probability(info$law, at^2)
  p$density <- if (at == 0) {
    shapes <- info$law$parameters
    if (shapes$alpha == .5) 2 / beta(.5, shapes$beta) else 0
  } else 2 * at * p$density
  p
}
