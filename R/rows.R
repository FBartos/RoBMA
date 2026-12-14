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

.training_frame <- function(data, n, use, missing, formula, scale, random, env) {
  if (!ncol(data)) data <- data.frame(row.names = seq_len(n))
  if (nrow(data) != n) .invalid("The data and response lengths differ.")
  formulas <- function(x) if (inherits(x, "formula")) list(x) else x
  random <- formulas(random)
  fixed <- c(list(formula), formulas(scale))
  variables <- unique(unlist(lapply(fixed, all.vars), use.names = FALSE))
  required <- variables
  indices <- character()
  if (!is.null(random) && !is.list(random)) .invalid("Supply random formulas.")
  for (f in random) {
    parsed <- .random_syntax(f)
    if (parsed$kind %in% c("ar", "cs", "hcs", "har") && is.name(parsed$expr)) {
      indices <- union(indices, as.character(parsed$expr))
    }
    required <- union(required, all.vars(f))
  }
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
  result <- droplevels(data[use, , drop = FALSE])
  for (nm in indices) {
    x <- data[[nm]]
    if (!is.factor(x)) next
    lost <- setdiff(as.character(x[!is.na(x)]), as.character(x[use]))
    if (length(lost) && nm %in% variables) {
      stop(errorCondition(sprintf(paste0("Row selection removes level(s) %s of '%s', used both as a ",
        "structured index and a predictor. Use separate columns to keep the original index distances."),
        paste(lost, collapse = ", "), nm), class = c("RoBMA_structured_index_level_removed",
        "RoBMA_data_error", "RoBMA_input_error"), call = NULL))
    }
    result[[nm]] <- x[use]
  }
  if (dropped) warning(warningCondition(
    sprintf("%d observation(s) removed due to missing values.", dropped),
    class = "RoBMA_missing_rows", rows = omitted, call = NULL))
  list(data = result, use = use)
}

.gaussian_inputs <- function(column, n) {
  V <- column("V")
  vi <- column("vi")
  se <- column("sei")
  if (is.null(V) == (is.null(vi) && is.null(se))) .invalid("Supply either 'V' or 'vi'/'sei'.")
  factor <- if (inherits(V, "known_v_factor")) V
  if (!is.null(factor)) V <- diag(factor$diagonal, nrow = length(factor$diagonal)) + tcrossprod(factor$loading)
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
      class=c("RoBMA_data_outside_numerical_domain","RoBMA_data_error","RoBMA_input_error"),
      row=rows[i], quantity=id, value=x[i], lower=lo, upper=hi, measure=measure, call=NULL))
  }
  invisible(NULL)
}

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
