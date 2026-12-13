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
    if (!inherits(law,"bt_law") || !law$distribution %in% c("beta","point") ||
        (law$distribution == "point" && !.positive(law$parameters$location * (1-law$parameters$location)))) {
      .invalid("Supply a Beta baseline or a fixed probability strictly between zero and one.")
    }
  } else {
    law <- get_arg("prior_lograte")
    if (is.null(law)) {
      total <- sum(counts$x1 + counts$x2)
      if (!total) .invalid("No events. Specify prior_lograte explicitly.")
      center <- log(total) - log(sum(counts$n1 + counts$n2))
      law <- prior("normal", list(center, RoBMA.get_option("default_lograte.sd")))
    }
    if (!inherits(law, "bt_law") || !law$distribution %in% c("normal","point")) {
      .invalid("Supply a Normal or fixed log-rate prior.")
    }
  }
  if (law$distribution != "point" && !identical(c(law$lower, law$upper),
      if (family == "binomial") c(0,1) else c(-Inf,Inf))) .unsupported("Truncated midpoint priors")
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

.scale_plan <- function(formula, data, multiplier, get_arg, scale, coding, multiple) {
  if (is.null(formula)) return(NULL)
  if (!inherits(formula, "formula")) .invalid("Supply scale as a one-sided formula.")
  coding <- .resolve_contrasts(formula, data, coding, get_arg("prior_scale"), get_arg("prior_scale_null"))
  design <- bt_design(formula, data, prefix = "log_tau", scale = scale, contrast = coding)
  if (!"intercept" %in% design$terms) .invalid("Scale regression needs a positive scale intercept.")
  slopes <- which(design$terms != "intercept")
  laws <- function(null) {
    input <- get_arg(if (null) "prior_scale_null" else "prior_scale")
    if (!is.null(input) && !inherits(input, "bt_law") && (!is.list(input) || is.null(names(input)) ||
        anyDuplicated(names(input)) || !all(names(input) %in% design$terms[slopes]))) {
      .invalid("Specify prior_scale by scale term.")
    }
    result <- setNames(lapply(slopes, function(i) {
      key <- design$terms[i]
      law <- if (inherits(input, "bt_law")) input else input[[key]]
      if (!null && key %in% names(input) && (is.null(law) || identical(law, FALSE))) return(NULL)
      if (null && (identical(law, FALSE) || (is.null(law) && key %in% names(input)))) return(NULL)
      if (is.null(law)) law <- if (null) prior("point", list(0)) else prior("normal", list(0, RoBMA.get_option("default_UISD.scale")))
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
  list(design = design, priors = priors[design$ids[slopes]], nulls = nulls,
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
  declared <- list()
  for (input in list(alternative, null)) {
    if (is.null(input)) next
    if (inherits(input, "bt_law")) input <- setNames(rep(list(input), length(factors)), factors)
    for (term in names(input)) {
      law <- input[[term]]
      if (!inherits(law, "bt_law") || is.null(law$contrast)) next
      keys <- if (!is.null(law$terms)) law$terms else if (identical(law$distribution, "regularized") &&
          !term %in% attr(stats::terms(formula), "term.labels")) setdiff(factors, names(input)) else term
      axes <- intersect(factors, unlist(strsplit(keys, ":", fixed = TRUE)))
      for (key in axes) {
        if (!is.null(declared[[key]]) && !identical(declared[[key]], law$contrast)) {
          .invalid(paste("Conflicting prior contrasts for", key))
        }
        declared[[key]] <- law$contrast
        coding[key] <- law$contrast
      }
    }
  }
  if (!all(factors %in% names(coding))) .invalid("Name each categorical predictor's coding.")
  coding[factors]
}
