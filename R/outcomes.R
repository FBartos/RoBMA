# Normalize each observation family exactly once before compiling predictors.
.numeric_rows <- function(x, n, name, positive = FALSE, counts = FALSE) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)) ||
      (positive && any(x <= 0)) || (counts && any(x < 0 | x != floor(x)))) {
    .invalid(paste("Invalid", name, "values. Supply one valid value per row."))
  }
  as.numeric(x)
}

.count_data <- function(column, measure) {
  bin <- identical(measure, "OR")
  if (!bin && measure != "IRR") .invalid("GLMMs require OR or IRR.")
  one <- column(if (bin) "ai" else "x1i")
  n <- length(one)
  if (!n) .invalid("Missing paired count data.")
  arm <- function(key, denom, other) {
    y <- .numeric_rows(column(key), n, key, counts = TRUE)
    size <- column(denom)
    if (bin) {
      complement <- column(other)
      if (!is.null(complement)) {
        total <- y + .numeric_rows(complement, n, other, counts = TRUE)
        if (!is.null(size) && !identical(as.numeric(size), total)) .invalid("Counts disagree with arm totals.")
        size <- total
      }
    }
    size <- .numeric_rows(size, n, denom, positive = TRUE, counts = bin)
    if (bin && any(y > size)) .invalid("More events than trials.")
    list(x = y, n = size)
  }
  a <- if (bin) arm("ai", "n1i", "bi") else arm("x1i", "t1i", NULL)
  b <- if (bin) arm("ci", "n2i", "di") else arm("x2i", "t2i", NULL)
  # A continuity correction is confined to the descriptive effect sizes.
  if (bin) {
    cells <- cbind(a$x, a$n - a$x, b$x, b$n - b$x)
    cells <- cells + .5 * (rowSums(cells == 0) > 0)
    y <- drop(log(cells) %*% c(1,-1,-1,1))
    se <- sqrt(rowSums(1 / cells))
  } else {
    x <- cbind(a$x,b$x) + .5 * (a$x == 0 | b$x == 0)
    y <- log(x[,1] / a$n) - log(x[,2] / b$n)
    se <- sqrt(rowSums(1 / x))
  }
  list(y = y, se = se, counts = data.frame(x1 = a$x, x2 = b$x, n1 = a$n, n2 = b$n),
       family = if (bin) "binomial" else "poisson")
}

.midpoint <- function(counts, family, get_arg) {
  if (family == "normal") return(NULL)
  if (family == "binomial") {
    law <- get_arg("prior_baserate")
    if (is.null(law) || (inherits(law, "bt_law") && law$distribution == "uniform" &&
                         identical(c(law$lower, law$upper), c(0,1)))) law <- prior("beta", list(1,1))
    if (!inherits(law, "bt_law") || inherits(law, "structured_law") ||
        (law$distribution == "point" && !.positive(law$lower * (1-law$lower)))) {
      .invalid("Supply a scalar baseline probability prior with any fixed value strictly inside (0,1).")
    }
    if (law$lower < 0 || law$upper > 1) {
      if ((law$lower < 0 && is.finite(law$lower)) || (law$upper > 1 && is.finite(law$upper))) {
        .invalid("Finite baseline probability bounds must be inside [0,1].")
      }
      warning("The baseline probability prior was restricted to [0,1].", call. = FALSE)
      law$lower <- max(0, law$lower)
      law$upper <- min(1, law$upper)
    }
  } else {
    law <- get_arg("prior_lograte")
    if (is.null(law)) {
      total <- sum(counts$x1 + counts$x2)
      if (!total) .invalid("No events. Specify prior_lograte explicitly.")
      center <- log(total) - log(sum(counts$n1 + counts$n2))
      law <- prior("normal", list(center, RoBMA.get_option("default_lograte.sd")))
    }
    if (!inherits(law, "bt_law") || inherits(law, "structured_law")) .invalid("Supply a scalar log-rate prior.")
  }
  bt_law_jags(law, "midpoint")
  law
}

known_v_factor <- function(diagonal, loading) {
  if (!is.numeric(diagonal) || !is.null(dim(diagonal)) || !length(diagonal) ||
      any(!is.finite(diagonal) | diagonal < 0) || !is.matrix(loading) ||
      !is.numeric(loading) || nrow(loading) != length(diagonal) || any(!is.finite(loading))) {
    .invalid("Supply nonnegative sampling variances and an aligned finite loading matrix.")
  }
  structure(list(diagonal = diagonal, loading = loading), class = "known_v_factor")
}

.outcomes <- function(column, measure, glmm, mv) {
  if (glmm) return(.count_data(column, measure))
  y <- column("yi")
  n <- length(y)
  if (!n || !is.numeric(y) || !is.null(dim(y))) .invalid("Supply a numeric effect vector.")
  V <- column("V")
  vi <- column("vi")
  se <- column("sei")
  if (sum(!vapply(list(V, vi, se), is.null, logical(1))) != 1L) .invalid("Supply one sampling variance source.")
  factor <- if (inherits(V, "known_v_factor")) V
  if (!is.null(factor)) V <- diag(V$diagonal, nrow = length(V$diagonal)) + tcrossprod(V$loading)
  if (!is.null(V) && !is.matrix(V)) {
    vi <- V
    V <- NULL
  }
  if (!is.null(V)) {
    if (!is.numeric(V) || !identical(dim(V),c(n,n))) .invalid("Supply a square V aligned with yi.")
    vi <- diag(V)
  }
  if (!is.null(vi)) {
    if (!is.numeric(vi) || !is.null(dim(vi)) || length(vi) != n) .invalid("Supply one variance per study.")
    se <- suppressWarnings(sqrt(vi))
  }
  if (mv && is.null(V)) V <- diag(se^2, nrow = n)
  # vcalc matrices may carry a data-source class. Only their numeric entries
  # and dimensions are part of the sampling law.
  if (!is.null(V)) V <- matrix(as.numeric(V), n, n)
  list(y = as.numeric(y), se = se, V = V, family = "normal", factor = factor)
}

# Freeze a declaration once per term. A named pool takes all unassigned
# slopes or its declared set. Explicit omissions still own the named term.
.group_priors <- function(design, input) {
  if (is.null(input)) return(NULL)
  terms <- setdiff(unique(design$terms), "intercept")
  scalar <- inherits(input, "bt_law")
  if (scalar) {
    if (!length(terms)) .invalid("A slope prior needs at least one fitted slope.")
    if (identical(input$distribution, "regularized") && is.null(input$factor_law)) {
      if (is.null(input$terms)) input$terms <- terms
      if (!all(input$terms %in% terms)) .invalid("Unknown member of a shrinkage group.")
      input <- setNames(rep(list(input), length(input$terms)), input$terms)
    } else {
      input <- setNames(rep(list(input), length(terms)), terms)
    }
  }
  if (!is.list(input) || (length(input) && (is.null(names(input)) || anyNA(names(input)) ||
      any(!nzchar(names(input))) || anyDuplicated(names(input))))) {
    .invalid("Supply a scalar law or distinct named term and pool declarations.")
  }
  if (!length(input)) return(NULL)
  omitted <- vapply(input, function(x) is.null(x) || identical(x, FALSE), logical(1))
  if (!all(names(input)[omitted] %in% terms)) .invalid("Unknown omitted formula term.")
  declared <- input
  declared[omitted] <- list(prior("point", list(0)))
  expanded <- BayesTools::bt_expand_priors(design, declared)
  if (!all(names(expanded) %in% design$ids)) .invalid("Unknown formula prior or shrinkage group.")
  assigned <- unique(design$terms[design$ids %in% names(expanded)])
  setNames(lapply(assigned, function(term) {
    if (term %in% names(input)[omitted]) return(NULL)
    coordinates <- design$ids[design$terms == term]
    law <- expanded[[coordinates[1L]]]
    if (is.null(law) || !all(vapply(expanded[coordinates], identical, logical(1), law))) {
      .invalid("Declare one prior for the whole formula term.")
    }
    axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
    coding <- design$term_contrast[[term]]
    centered <- intersect(axes, names(coding)[coding %in% c("orthonormal", "meandif")])
    if (length(centered) && is.null(law$contrast) && !inherits(law, "structured_law")) {
      if (law$distribution == "laplace") {
        .invalid('Use prior_regularized("lasso", scale = ...) for a centered factor.')
      }
      if (law$distribution %in% c("t", "cauchy")) {
        converted <- prior_factor(if (law$distribution == "t") "mt" else "mcauchy",
          law$parameters, list(law$lower, law$upper), law$weight, coding[[centered[1L]]])
        attr(converted, "multiply_by") <- attr(law, "multiply_by", exact = TRUE)
        return(converted)
      }
      if (!law$distribution %in% c("normal", "point") || law$parameters[[1L]] != 0 ||
          (law$distribution == "normal" && (law$lower != -Inf || law$upper != Inf))) {
        .invalid("Use a zero-centered joint factor prior for a centered contrast.")
      }
    }
    if (!is.null(law$contrast) && !any(axes %in% names(design$levels))) {
      if (!scalar && !identical(law$distribution, "regularized")) .invalid("A factor prior needs a categorical axis.")
      if (identical(law$distribution, "ordered")) .invalid("Use a named ordered term and separate numeric priors.")
      if (!is.null(law$factor_law)) return(law$factor_law)
      if (!identical(law$distribution, "regularized")) law$contrast <- NULL
    }
    law
  }), assigned)
}

.scale_intercept <- function(law, multiplier) {
  if (!inherits(law, "bt_law") || inherits(law, "structured_law") ||
      inherits(law, "bt_dirichlet") || !is.null(law$contrast) || law$upper <= 0 ||
      (is.finite(law$lower) && law$lower < 0)) {
    stop(errorCondition("A prior_scale intercept must be a strictly positive SD prior.",
                        class = c("RoBMA_prior_error", "RoBMA_input_error"), call = NULL))
  }
  if (law$lower < 0) {
    warning("The prior_scale intercept was truncated to positive standard deviations.", call. = FALSE)
    law$lower <- 0
  }
  .rescale_law(law, multiplier)
}

.scale_plan <- function(formula, data, multiplier, get_arg, scale, coding, multiple, prefix = "log_tau") {
  if (is.null(formula)) return(NULL)
  if (!inherits(formula, "formula")) .invalid("Supply scale as a one-sided formula.")
  if (attr(stats::terms(formula), "intercept") == 0L) {
    warning("Intercept cannot be omitted from the scale regression. Adding the scale intercept.", call. = FALSE)
    formula <- stats::update.formula(formula, ~ . + 1)
  }
  supplied <- get_arg("prior_scale")
  excluded <- get_arg("prior_scale_null")
  conflict <- function(key) {
    stop(errorCondition(paste("The scale intercept conflicts with", key),
                        class = c("RoBMA_prior_intercept_conflict", "RoBMA_input_error"), call = NULL))
  }
  intercept <- NULL
  if ("intercept" %in% names(excluded)) conflict("prior_scale_null")
  if ("intercept" %in% names(supplied)) {
    sentinel <- new.env(parent = emptyenv())
    for (key in c("prior_heterogeneity", "prior_heterogeneity_null")) {
      if (!identical(get_arg(key, sentinel), sentinel)) conflict(key)
    }
    intercept <- .scale_intercept(supplied$intercept, multiplier)
    supplied$intercept <- NULL
  }
  design <- .fixed_design(formula, data, prefix, scale, coding, supplied, excluded,
                          get_arg("formula_parsing", "declared"), "'scale'")
  if (!"intercept" %in% design$terms) .invalid("Scale regression needs a positive scale intercept.")
  slopes <- which(design$terms != "intercept")
  laws <- function(null) {
    input <- .group_priors(design, if (null) excluded else supplied)
    result <- setNames(lapply(slopes, function(i) {
      key <- design$terms[i]
      law <- if (inherits(input, "bt_law")) input else input[[key]]
      if (!null && key %in% names(input) && (is.null(law) || identical(law, FALSE))) return(NULL)
      if (null && (identical(law, FALSE) || (is.null(law) && key %in% names(input)))) return(NULL)
      if (is.null(law)) {
        setting <- if (is.null(get_arg("prior_informed_field"))) "default_UISD.scale" else "default_informed_priors.scale"
        law <- if (null) prior("point", list(0)) else prior("normal", list(0, RoBMA.get_option(setting)))
      }
      if (!inherits(law, "bt_law")) .invalid("Expected a prior for each scale term.")
      .rescale_law(law, multiplier)
    }), design$ids[slopes])
    Filter(Negate(is.null), result)
  }
  priors <- laws(FALSE)
  nulls <- if (multiple) laws(TRUE) else list()
  for (id in setdiff(design$ids[slopes], names(priors))) {
    if (multiple && is.null(nulls[[id]])) .invalid("A scale term needs an alternative or null prior.")
    priors[[id]] <- if (multiple) nulls[[id]] else prior("point", list(0))
    nulls[[id]] <- NULL
  }
  list(design = design, intercept = intercept, priors = priors[design$ids[slopes]], nulls = nulls,
       group = if (length(slopes)) paste0("scale:",design$terms[slopes]) else character())
}

.categorical <- function(x) is.factor(x) || is.character(x) || is.logical(x)

.resolve_contrasts <- function(formula, data, coding, alternative, null) {
  factors <- intersect(all.vars(formula), names(data)[vapply(data, .categorical, logical(1))])
  if (!length(factors)) return("treatment")
  if (is.null(names(coding))) {
    if (length(coding) != 1L) .invalid("Use a single coding or name each categorical predictor.")
    coding <- setNames(rep(coding, length(factors)), factors)
  }
  # A main effect owns its own axis. A mixed interaction may carry
  # either factor's scalar law without recoding the other factor.
  declared <- list()
  interactions <- list()
  labels <- attr(stats::terms(formula), "term.labels")
  for (input in list(alternative, null)) {
    if (is.null(input)) next
    if (inherits(input, "bt_law")) input <- setNames(rep(list(input), length(factors)), factors)
    for (term in names(input)) {
      law <- input[[term]]
      if (!inherits(law, "bt_law") || is.null(law$contrast)) next
      keys <- if (!is.null(law$terms)) law$terms else if (identical(law$distribution, "regularized") &&
          !term %in% labels) setdiff(factors, names(input)) else term
      for (key in keys) {
        axes <- intersect(factors, strsplit(key, ":", fixed = TRUE)[[1L]])
        if (!length(axes)) next
        if (length(axes) > 1L) {
          interactions[[length(interactions) + 1L]] <- list(axes = axes, law = law)
          next
        }
        axis <- axes[[1L]]
        if (!is.null(declared[[axis]]) && !identical(declared[[axis]], law$contrast)) {
          .invalid(paste("Conflicting prior contrasts for", axis))
        }
        declared[[axis]] <- law$contrast
        coding[axis] <- law$contrast
      }
    }
  }
  for (entry in interactions) {
    law <- entry$law
    fitted <- coding[entry$axes]
    if (identical(law$distribution, "regularized") && is.null(law$factor_law) &&
        any(fitted != law$contrast)) {
      stop(errorCondition("A pooled interaction must preserve its fitted factor contrasts.",
        class = c("BayesTools_formula_transform_unavailable", "RoBMA_input_error"),
        reason = "regularized_contrast_conflict", call = NULL))
    }
    if (!law$contrast %in% fitted) .invalid("The interaction prior conflicts with both fitted axes.")
  }
  if (!all(factors %in% names(coding))) .invalid("Name each categorical predictor's coding.")
  coding[factors]
}
