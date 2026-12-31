
.sanitize_frame <- function(df) {
  if (!is.data.frame(df)) return(df)
  strip_env <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.environment(x) || typeof(x) == "externalptr" || is.function(x) ||
        is.language(x) || is.expression(x)) return(NULL)
    if (inherits(x, "formula") || inherits(x, "terms")) return(NULL)
    if (is.data.frame(x)) return(.sanitize_frame(x))
    at <- attributes(x)
    keep <- list()
    if (length(at)) {
      for (nm in names(at)) {
        val <- at[[nm]]
        if (nm %in% c("terms", ".Environment")) next
        if (is.environment(val) || typeof(val) == "externalptr" || is.function(val) ||
            is.language(val) || is.expression(val)) next
        if (inherits(val, "formula") || inherits(val, "terms")) next
        val <- strip_env(val)
        if (is.null(val)) next
        keep[[nm]] <- val
      }
    }
    if (is.list(x)) {
      raw <- unclass(x)
      for (i in seq_along(raw)) {
        el <- raw[[i]]
        if (is.null(el) || is.environment(el) || typeof(el) == "externalptr" || is.function(el) ||
            is.language(el) || is.expression(el) ||
            inherits(el, "formula") || inherits(el, "terms")) {
          raw[i] <- list(NULL)
        } else {
          raw[i] <- list(strip_env(el))
        }
      }
      attributes(raw) <- if (length(keep)) keep else NULL
      return(raw)
    }
    attributes(x) <- if (length(keep)) keep else NULL
    x
  }
  cols <- lapply(unclass(df), strip_env)
  out <- structure(cols, names = names(df), row.names = attr(df, "row.names", exact = TRUE),
                   class = "data.frame")
  df_attrs <- attributes(df)
  for (nm in setdiff(names(df_attrs), c("names", "row.names", "class", "terms", ".Environment"))) {
    val <- strip_env(df_attrs[[nm]])
    if (!is.null(val)) attr(out, nm) <- val
  }
  out
}

# Resolve retention once on the original rows. A numeric subset is a set
# of row indices. Missing values in unused columns must have no effect.

.row_selection <- function(subset, n) {
  if (is.null(subset)) return(rep(TRUE, n))
  if (is.null(dim(subset)) && !anyNA(subset)) {
    if (is.logical(subset) && length(subset) == n) return(subset)
    if (is.numeric(subset) && all(is.finite(subset) & subset == floor(subset) &
                                  subset >= 1 & subset <= n)) return(seq_len(n) %in% subset)
  }
  .invalid("Supply a complete logical mask or positive row indices in 'subset'.")
}

# Normalize each predictor source independently. A table supplies raw
# variables for an additive model and is never a pre-expanded design.

.predictor_input <- function(value, key, n, parsing) {
  if (inherits(value, "formula")) {
    .check_formula_source(value, key, parsing)
    if (length(value) == 3L) {
      warning(warningCondition(sprintf("The left-hand side of '%s' was ignored. Use a one-sided formula.", key),
                               class = "RoBMA_predictor_response_ignored", call = NULL))
      value <- stats::as.formula(call("~", value[[3L]]), env = environment(value))
    }
    return(list(formula = value))
  }
  if (!is.matrix(value) && !is.data.frame(value)) {
    .invalid(sprintf("Supply a formula, matrix or data frame for '%s'.", key))
  }
  if (nrow(value) != n) {
    .invalid(sprintf("The number of rows in '%s' must equal the number of input observations.", key))
  }
  if (is.matrix(value)) value <- as.data.frame(value, optional = FALSE)
  ids <- names(value)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) || "." %in% ids) {
    .invalid(sprintf("Use distinct, nonempty predictor names in '%s' and avoid '.'.", key))
  }
  if (!all(vapply(value, function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
    .invalid(sprintf("Use one vector per predictor column in '%s'.", key))
  }
  # Construct symbols directly. An operator in a column name must not
  # implicitly create a transformation or interaction.
  rhs <- if (length(ids)) Reduce(function(left, right) call("+", left, right),
                                 lapply(ids, as.name)) else 1
  list(formula = stats::as.formula(call("~", rhs), env = baseenv()), table = value)
}


.predictor_inputs <- function(mods, scale, n, mv, parsing) {
  location <- .predictor_input(if (is.null(mods)) ~1 else mods, "mods", n, parsing)
  separate <- is.list(scale) && !is.null(scale) && !is.data.frame(scale) && !inherits(scale, "formula")
  if (separate) {
    if (!mv) .invalid("Named component scales require a random formula.")
    if (!length(scale) || is.null(names(scale)) || anyNA(names(scale)) ||
        any(!nzchar(names(scale))) || anyDuplicated(names(scale))) {
      .invalid("Supply distinct, nonempty names for the scale components.")
    }
    scales <- setNames(lapply(names(scale), function(key) {
      .predictor_input(scale[[key]], paste0("scale$", key), n, parsing)
    }), names(scale))
  } else scales <- if (is.null(scale)) list() else list(.predictor_input(scale, "scale", n, parsing))
  list(location = location, scales = scales, separate = separate)
}


.same_predictor <- function(x, y) {
  if (is.numeric(x) && is.numeric(y)) return(identical(as.numeric(x), as.numeric(y)))
  identical(unname(x), unname(y))
}


.training_frame <- function(data, n, use, missing, predictors, random, env) {
  if (!ncol(data)) data <- data.frame(row.names = seq_len(n))
  if (nrow(data) != n) .invalid("The data and response lengths differ.")
  formulas <- function(x) if (inherits(x, "formula")) list(x) else x
  random <- formulas(random)
  fixed <- c(list(predictors$location), predictors$scales)
  variables <- required <- character()
  for (input in fixed) {
    ids <- all.vars(input$formula)
    variables <- union(variables, ids)
    if (is.null(input$table)) {
      required <- union(required, ids)
    } else {
      for (x in input$table) missing <- missing | is.na(x)
    }
  }
  random_names <- character()
  indices <- character()
  if (!is.null(random) && !is.list(random)) .invalid("Supply random formulas.")
  for (f in random) {
    parsed <- .random_syntax(f)
    if (parsed$kind %in% c("ar", "cs", "hcs", "har") && is.name(parsed$expr)) {
      indices <- union(indices, as.character(parsed$expr))
    }
    random_names <- union(random_names, all.vars(f))
  }
  required <- union(required, random_names)
  for (nm in setdiff(required, names(data))) {
    value <- get0(nm, envir = env, inherits = TRUE)
    if (is.null(value) || length(value) != n || !is.null(dim(value)) || !is.atomic(value)) {
      .invalid(paste("Unknown moderator or grouping variable", nm))
    }
    data[[nm]] <- value
  }
  for (nm in required) {
    x <- data[[nm]]
    if (!is.atomic(x) || !is.null(dim(x))) .invalid(paste("Use a single vector for", nm))
    missing <- missing | is.na(x)
  }
  omitted <- which(use & missing)
  dropped <- length(omitted)
  use <- use & !missing
  if (!any(use)) .invalid("No observations remain after subsetting and missing-value removal.")
  result <- .sanitize_frame(droplevels(data[use, , drop = FALSE]))
  for (nm in indices) {
    x <- data[[nm]]
    if (!is.factor(x)) next
    lost <- setdiff(as.character(x[!is.na(x)]), as.character(x[use]))
    if (length(lost) && nm %in% variables) {
      stop(errorCondition(sprintf(paste0("Row selection removes level(s) %s of '%s', used both as a ",
        "structured index and a predictor. Use separate columns to keep the original index distances."),
        paste(lost, collapse = ", "), nm), class = c("RoBMA_structured_index_level_removed",
        "RoBMA_data_error", "RoBMA_input_error", "RoBMA_error"), call = NULL))
    }
    result[[nm]] <- x[use]
  }
  if (dropped) warning(warningCondition(
    sprintf("%d observation(s) removed due to missing values.", dropped),
    class = "RoBMA_missing_rows", rows = omitted, call = NULL))
  # Every design sees the same retained observations but draws named
  # variables from its own source. In particular a table in mods cannot
  # overwrite a scale variable of the same name, or vice versa.
  retained <- function(input) {
    if (is.null(input$table)) return(result)
    .sanitize_frame(droplevels(input$table[use, , drop = FALSE]))
  }
  location <- retained(predictors$location)
  for (id in intersect(random_names, names(predictors$location$table))) {
    if (!.same_predictor(location[[id]], result[[id]])) {
      .invalid(sprintf("'%s' has different values in 'mods' and 'random'. Use distinct names.", id))
    }
  }
  scales <- lapply(predictors$scales, retained)
  # A regression grid uses one column per name. Detect incompatible
  # axes here while the retained role-specific covariates are available.
  plot_data <- NULL
  if (any(vapply(fixed, function(input) !is.null(input$table), logical(1)))) {
    frames <- c(list(location), scales)
    values <- list()
    conflicts <- character()
    for (i in seq_along(fixed)) {
      for (id in all.vars(fixed[[i]]$formula)) {
        x <- frames[[i]][[id]]
        if (is.null(values[[id]])) values[[id]] <- x
        else if (!.same_predictor(values[[id]], x)) conflicts <- union(conflicts, id)
      }
    }
    plot_data <- list(values = values, conflicts = conflicts)
  }
  list(data = result, use = use, location = location, scales = scales, plot_data = plot_data)
}

# A flat inspection table cannot show two different columns under one
# name. Keep the aligned inputs by role when the flat view loses values.

.inspect_predictors <- function(data, frame, predictors) {
  plotted <- frame$plot_data
  if (is.null(plotted)) return(data)
  replaced <- Filter(function(id) !.same_predictor(data[[id]], plotted$values[[id]]),
                     names(plotted$values))
  conflicts <- union(plotted$conflicts, replaced)
  if (!length(conflicts)) return(data)
  select <- function(input, rows) rows[intersect(conflicts, all.vars(input$formula))]
  attr(data, "predictor_inputs") <- list(
    mods = select(predictors$location, frame$location),
    scale = Map(select, predictors$scales, frame$scales))
  warning(warningCondition(paste0("Distinct inputs share the name(s) ", paste(conflicts, collapse = ", "),
    ". Inspect attr(result, 'predictor_inputs') for the retained moderator and scale values."),
    class = "RoBMA_predictor_name_conflict", call = NULL))
  data
}

# The covariance matrix with the matrices of a list on its diagonal, as in metafor.
# See `.gaussian_inputs()` for independent covariance blocks.
.block_diagonal <- function(V) {
  square <- vapply(V, function(x) is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && nrow(x) > 0L, NA)
  if (!all(square)) .invalid("A list 'V' needs numeric square matrices.")
  size <- vapply(V, nrow, 0L)
  start <- cumsum(size) - size
  result <- matrix(0, sum(size), sum(size))
  for (j in seq_along(V)) {
    rows <- start[j] + seq_len(size[j])
    result[rows, rows] <- V[[j]]
  }
  result
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Sampling covariance on retained Gaussian rows
#'
#' Used during model preparation before adding random-effect covariance.
#'
#' @section Model and estimand of sampling uncertainty:
#' Conditional on true effects \eqn{\theta}, pre-selection sampling has law
#' \eqn{Y\sim N(\theta,V)}. For the common row selection matrix \eqn{S}, the
#' fitted observations have mean \eqn{S\theta} and covariance \eqn{SVS^\top}.
#'
#' @section Derivation:
#' 1. For a known factor write the error as \eqn{Lz+e} with independent
#'    standard normal factors and residual covariance \eqn{\mathrm{diag}(d)}.
#'    Thus `V` is `tcrossprod(loading)` plus `diag(diagonal)`.
#'    A list gives independent diagonal blocks. Variance vectors specify
#'    diagonal covariance.
#' 2. `.training_frame()` intersects the subset with complete required
#'    inputs, omitting rows missing both uncertainty measures.
#'    `.retained_gaussian_rows()` restricts both axes of \eqn{V} to the same
#'    rows and uses \eqn{se_i=\sqrt{V_{ii}}}. With separate `vi` and `sei`,
#'    `.gaussian_se()` checks agreement wherever both are observed and
#'    uses `sqrt(vi)` when available, falling back to `sei`.
#'
#' @section What must not change:
#' Preserve original order and structured index distances. Standard errors
#' are marginal even when observations are correlated.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-retained-rows.R`
#' * `tests/testthat/test-model-resolution.R`
#'
#' @param column Input accessor.
#' @param n Original observation count.
#' @return Sampling inputs and missingness before selection.
#' @noRd
.gaussian_inputs <- function(column, n) {
  V <- column("V")
  vi <- column("vi")
  se <- column("sei")
  if (is.null(V) == (is.null(vi) && is.null(se))) .invalid("Supply either 'V' or 'vi'/'sei'.")
  factor <- if (inherits(V, "known_v_factor")) V
  if (!is.null(factor)) V <- diag(factor$diagonal, nrow = length(factor$diagonal)) + tcrossprod(factor$loading)
  if (is.list(V) && !is.data.frame(V) && length(V)) V <- .block_diagonal(V)
  if (is.matrix(V)) {
    if (!is.numeric(V) || !identical(dim(V),c(n,n))) .invalid("Supply a square V aligned with yi.")
    vi <- diag(V)
  } else if (!is.null(V)) {
    vi <- V
    V <- NULL
  }
  for (x in list(vi,se)) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != n || !is.null(dim(x)))) {
      .invalid("Supply one numeric sampling uncertainty per observation.")
    }
  }
  missing <- if (is.null(vi)) is.na(se) else if (is.null(se)) is.na(vi) else is.na(vi) & is.na(se)
  list(V=V, vi=vi, se=se, factor=factor, missing=missing)
}


.gaussian_domain <- function(x, id, measure, rows = seq_along(x), allow_zero = FALSE) {
  maximum <- if (measure=="GEN") 1e9 else 1000
  lo <- switch(id,yi=-maximum,sei=1e-6,1e-12)
  hi <- if (id %in% c("yi","sei")) maximum else maximum^2
  if (is.null(x)) return(invisible(NULL))
  bad <- which(!is.na(x) & (!is.finite(x) | (x < lo & (!allow_zero | x != 0)) | x > hi))
  if (length(bad)) {
    i <- bad[1L]
    remedy <- if (measure=="GEN") "Rescale effects, uncertainties and priors consistently." else
      "Check the effect measure, its analysis scale and sampling uncertainty."
    stop(errorCondition(sprintf("Input row %d has '%s' = %.17g outside the supported range [%g, %g] for measure '%s'. %s",
      rows[i],id,x[i],lo,hi,measure,remedy),
      class=c("RoBMA_data_outside_numerical_domain","RoBMA_data_error","RoBMA_input_error","RoBMA_error"),
      row=rows[i], quantity=id, value=x[i], lower=lo, upper=hi, measure=measure, call=NULL))
  }
  invisible(NULL)
}

# See `.gaussian_inputs()` for covariance restriction.

.retained_gaussian_rows <- function(y, sampling, use, measure, mv) {
  rows <- which(use)
  y <- as.numeric(y[use])
  vi <- sampling$vi[use]
  se <- sampling$se[use]
  .gaussian_domain(y,"yi",measure,rows)
  .gaussian_domain(se,"sei",measure,rows)
  .gaussian_domain(vi,if (is.null(sampling$V)) "vi" else "diag(V)",measure,rows)
  se <- .gaussian_se(vi,se)
  V <- if (mv) {
    if (is.null(sampling$V)) diag(se^2, length(y)) else
      matrix(as.numeric(sampling$V[use,use,drop=FALSE]), length(y), length(y))
  }
  list(y=y, se=as.numeric(se), V=V, family="normal", factor=sampling$factor)
}


.count_inputs <- function(column, n, measure) {
  keys <- if (measure=="OR") c("ai","bi","ci","di","n1i","n2i") else c("x1i","x2i","t1i","t2i")
  values <- setNames(lapply(keys, column), keys)
  missing <- rep(FALSE,n)
  for (key in keys) {
    x <- values[[key]]
    if (is.null(x)) next
    if (!is.numeric(x) || !is.null(dim(x)) || length(x)!=n) .invalid(paste("Invalid arm data for",key))
    if (!key %in% c("t1i","t2i") &&
        any(!is.na(x) & (!is.finite(x) | x < 0 | x != floor(x) | x > .Machine$integer.max))) {
      .invalid(paste("Use nonnegative integer counts for",key))
    }
    missing <- missing | is.na(x)
  }
  list(values=values, missing=missing)
}

# See `.gaussian_inputs()` for marginal SDs.

.gaussian_se <- function(vi,se) {
  if (is.null(se)) se <- sqrt(vi)
  if (!is.null(vi)) {
    both <- !is.na(se) & !is.na(vi)
    if (any(abs(se[both]-sqrt(vi[both])) > .Machine$double.eps * pmax(se[both],sqrt(vi[both])))) {
      .invalid("The provided 'vi' and 'sei' values are inconsistent.")
    }
    se[!is.na(vi)] <- sqrt(vi[!is.na(vi)])
  }
  se
}
