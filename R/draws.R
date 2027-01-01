.public_random_draws <- function(a, include_auxiliary, standardized = FALSE, coding = "effects") {
  draws <- .random_quantities(a, standardized, public = TRUE, coding = coding)
  if (include_auxiliary) return(draws)
  # A single coefficient block reports its independent SDs or its
  # allocation, never both. Projection to levels conceals the arbitrary
  # choice of contrast coordinates in the fitted graph.
  plan <- a$mv$structure
  if (length(plan$units)) {
    labels <- .sd_labels(plan)
    cor <- .projected_labels(plan, coding)
    visible <- if (length(plan$axis_ids) || length(labels)==1L) {
      # The overall SD accompanies an SD that differs between the levels.
      sds <- .sd_names(plan, coding)
      c(if (!standardized && any(sds %in% .omitted_quantities(a, coding))) c("tau","tau_common"),sds,cor)
    } else c(cor,"tau_common",paste0("tau2_prop(",labels,")"))
    return(draws[,intersect(visible,colnames(draws)),drop=FALSE])
  }
  # Show variance shares on the fitted coefficient basis and variance
  # multipliers for indexed SDs. The complementary coordinates and absolute
  # variances are auxiliary views of the same sampled population.
  keys <- .component_labels(a$mv, names(a$mv$blocks))
  names <- colnames(draws)
  owners <- .random_owners(a)
  labels <- vapply(names, function(name) .format_parameter_ref(.parse_parameter_ref(name, blocks = owners), include_owner = FALSE), "")
  visible <- !grepl("^tau2($|[(]|_common$|_total$)|^tau_mult[(]|^tau2_mult[(]", labels)
  for (j in seq_along(keys)) {
    plan <- .effect_plan(a, j)
    if (is.null(plan)) next
    if (.is_independent_cell_plan(plan)) {
      prefix <- if (length(keys) > 1L) paste0(keys[j], ": ") else ""
      visible[names %in% paste0(prefix, "tau2_mult(", .sd_labels(plan), ")")] <- TRUE
      visible[names %in% paste0(prefix, "tau2_prop(", .sd_labels(plan), ")")] <- FALSE
    }
  }
  draws[, visible, drop = FALSE]
}

# The fitted layout supplies public variables. The row plan supplies chain
# identity. A conditional prediction declares its flattened chain at creation.
.draw_shape <- function(x, chains) {

  ids <- colnames(x)
  if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x) ||
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .invalid("Supply a numeric draw matrix with unique, nonempty variable names.")
  }
  if (!is.numeric(chains) || !is.null(dim(chains)) || length(chains) != nrow(x) ||
      any(!is.finite(chains))) .invalid("Invalid brma_samples chain metadata.")
  blocks <- rle(chains)
  if (any(blocks$values != seq_along(blocks$values)) || any(blocks$lengths != blocks$lengths[1L])) {
    .invalid("Rows must form complete, consecutive, equally sized chains in chain order.")
  }
  c(unname(blocks$lengths[1L]), length(blocks$lengths), ncol(x))
}

.draw_array <- function(x, chains) {

  shape <- .draw_shape(x, chains)
  if (inherits(x, "brma_samples") &&
      (!identical(attr(x, "niter", exact = TRUE), shape[1L]) ||
       !identical(attr(x, "nchains", exact = TRUE), shape[2L]))) {
    .invalid("Invalid brma_samples chain metadata.")
  }
  array(as.numeric(x), shape, dimnames = list(NULL, NULL, colnames(x)))
}

.fit_array <- function(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional) {

  record <- .analysis(x)
  .flag(include_auxiliary, "include_auxiliary")
  .flag(standardized_coefficients, "standardized_coefficients")
  .check_coding(coefficient_coding)
  if (.flag(conditional, "conditional") && !record$averaged) {
    .invalid("'conditional' draws are available only for model-averaged objects.")
  }
  draws <- .public_draws(x, record, include_auxiliary, standardized_coefficients, conditional, coefficient_coding)
  .draw_array(draws, record$chain)
}

.sample_array <- function(x) .draw_array(x, attr(x, "chains", exact = TRUE))

# An indexed coordinate and a different scalar with the same base name
# cannot both occupy a single entry of a draws_rvars list.
.as_rvars <- function(values, ...) {

  ids <- dimnames(values)[[3L]]
  # Posterior interprets brackets as array indices. Ordered level labels
  # and covariance labels can contain arbitrary brackets, even numeric
  # levels. Encode those as opaque scalar names until grouping finishes.
  scalar <- grepl("^(mu|log_tau)_.*\\[", ids) | grepl("\\(.*\\[", ids)
  if (any(scalar)) {
    originals <- ids[scalar]
    encoded <- make.unique(c(ids, rep(".label", length(originals))))
    safe <- encoded[length(ids) + seq_along(originals)]
    ids[scalar] <- safe
    dimnames(values)[[3L]] <- ids
  }
  base <- sub("\\[[^][]+\\]$", "", ids)
  if (any(ids %in% base[ids != base])) {
    .invalid("Scalar and indexed variable names conflict in the rvars format.")
  }
  result <- posterior::as_draws_rvars(posterior::as_draws_array(values), ...)
  if (any(scalar)) names(result)[match(safe, names(result))] <- originals
  result
}

#' @title Extract posterior draws from an analysis
#'
#' @description Convert retained draws to posterior formats, preserving the
#' parameter and chain order and the model indicators.
#'
#' @details Random component switches are Bernoulli indicators (zero or one).
#' For an ordinary binary inclusion gate the state index is one for exclusion
#' and two for inclusion. The publication indicator identifies the sampled
#' branch. Internal allocation sticks and partial correlations require
#' `include_auxiliary = TRUE`. For a single independent Gaussian intercept
#' block with diagonal sampling covariance, no selection and latent monitoring
#' enabled, the standardized group effects are actual conditional Normal draws
#' retained with the same posterior row. Their conditional law includes all
#' observed rows of that group. They are integrated out in the marginal
#' likelihood. With `known_v_parameterization = "latent"` they are drawn given
#' sampled errors and can differ from this law. The random effects of [ranef()]
#' are not affected. For two multivariate variance components the latent allocation
#' rho is missing where its parent variance is absent or a switch disables a
#' component. Use the component variance proportions for the allocation after
#' switching. Scalar prior mixtures use branch indices starting at one. The
#' coefficients of a factor have separate branches, and the indicator of the
#' factor records its inclusion. When a scale-regression intercept is excluded
#' its logarithm is missing.
#'
#' Chain-major storage places all iterations of one chain before those of the
#' next. The array axes are iteration, chain and variable.
#'
#' When centered predictors imply an intercept that the formula omits, the
#' draws in original units include it as \code{mu_intercept}. When a formula
#' cannot be represented in original units, the affected coefficients remain on
#' the fitted scale with a `RoBMA_original_scale_unavailable` warning.
#'
#' Coefficients have the names of [summary.brma()] after `mu_` or `log_tau_`, as
#' `mu_f[dif: a]` or, with `coefficient_coding = "raw"`, `mu_f{1}`. The raw
#' coefficients of an ordered predictor are the signed total `mu_o{total}` on
#' the requested scale and the sampled shares `mu_o[share: b]` of the steps on
#' the fitted scale. In an interaction with a centered predictor, the shares do
#' not divide the total in original units. Shares remain defined when the total
#' is zero. Fixed allocations do not create sampled shares.
#' Use \code{include_auxiliary = TRUE} to retain the
#' underlying increments and monitored coordinates. With a scale formula, the
#' standard deviations, variances and variance shares of formula random effects
#' are the adjusted ones of \code{\link{summary_heterogeneity}} for both values of
#' \code{standardized_coefficients}. Continuous predictors are at their mean if the
#' fitting call scaled them. \code{log_tau_intercept}, and next to random slopes the
#' standard deviations, variances and correlations of the coefficients such as
#' \code{tau(intercept)}, are in the units of the coefficients.
#' Use \code{\link{pooled_heterogeneity}} for the average over the sample.
#' Correlation and variance-share columns for formula random effects can
#' contain \code{NA} when the relevant variance is zero. Summarize them on
#' defined rows. A continuous random slope exposes its variance share by
#' default. Indexed levels expose variance multipliers. Auxiliary exports add
#' the remaining shares, multipliers, absolute variances, and sampled latent
#' coordinates when present. Integrating out a latent effect does not create a
#' posterior monitor for it. To obtain fitted conditional draws use
#' \code{predict(type = "estimate", conditioning_depth = "estimate")}. Use
#' \code{as_draws_rvars()} to group indexed variables into random vectors. The
#' coefficients of factors remain separate scalar variables.
#'
#' Use `as_draws_matrix()` for one row per draw, `as_draws_df()` for explicit
#' chain and iteration indices, and `as_draws_list()` for per-chain lists. A
#' scalar and an indexed variable with the same base name cannot share a single
#' random-vector entry.
#'
#' @param x A fitted analysis. Other objects dispatch to their registered
#' posterior methods.
#'
#' @param include_auxiliary Include available auxiliary coordinates from the
#' fitted layout. Model inclusion indicators are retained in both modes.
#'
#' @param standardized_coefficients Return the coefficients of the fitted,
#' standardized predictors. The default, \code{FALSE}, returns coefficients in
#' the original units of the predictors, as \code{summary()} does.
#'
#' @param coefficient_coding Return the effects of factor levels (`"effects"`) or
#' the coefficients of the design columns (`"raw"`). See [summary.brma()].
#'
#' @param conditional Set the draws of each coefficient, standard deviation,
#' correlation, variance share and bias parameter to \code{NA} where its term
#' is not included, as summarized by \code{summary(x, conditional = TRUE)}. The
#' chains keep their length. The inclusion filter leaves model indicators and
#' auxiliary sampled coordinates intact. Undefined correlations can still be
#' missing. For PET and PEESE the event selects their own branch. For selection
#' weights it selects the weight-function branches. Available for
#' model-averaged analyses.
#'
#' @param ... Additional arguments passed to the corresponding \pkg{posterior}
#' conversion.
#'
#' @return A `posterior` draws object in the requested format. `as_draws()`
#' returns a `draws_array`.
#'
#' @seealso [posterior::draws], [as_draws.brma_samples()], [summary.brma()]
#'
#' @aliases as_draws as_draws_array as_draws_matrix as_draws_list as_draws_df as_draws_rvars
#' @order 1
#' @rdname as_draws.brma
#' @method as_draws brma
as_draws.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                          coefficient_coding = "effects", conditional = FALSE, ...) {
  as_draws_array.brma(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional, ...)
}

#' @rdname as_draws.brma
#' @method as_draws_array brma
#' @order 2
as_draws_array.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                coefficient_coding = "effects", conditional = FALSE, ...) {
  posterior::as_draws_array(.fit_array(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional), ...)
}

#' @rdname as_draws.brma
#' @method as_draws_matrix brma
#' @order 2
as_draws_matrix.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                 coefficient_coding = "effects", conditional = FALSE, ...) {
  posterior::as_draws_matrix(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional), ...)
}

#' @rdname as_draws.brma
#' @method as_draws_df brma
#' @order 2
as_draws_df.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                             coefficient_coding = "effects", conditional = FALSE, ...) {
  posterior::as_draws_df(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional), ...)
}

#' @rdname as_draws.brma
#' @method as_draws_list brma
#' @order 2
as_draws_list.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                               coefficient_coding = "effects", conditional = FALSE, ...) {
  posterior::as_draws_list(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional), ...)
}

#' @rdname as_draws.brma
#' @method as_draws_rvars brma
#' @order 2
as_draws_rvars.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                coefficient_coding = "effects", conditional = FALSE, ...) {
  .as_rvars(.fit_array(x, include_auxiliary, standardized_coefficients, coefficient_coding, conditional), ...)
}

#' @title Convert prediction draws to posterior formats
#'
#' @description Convert a prediction matrix to the requested posterior format,
#' retaining its chain information.
#'
#' @details All iterations of one chain precede those of the next. Predictions
#' conditional on a subset of iterations use a single pooled chain. Between-chain
#' diagnostics are unavailable for a pooled chain.
#'
#' A prediction has one variable per output column. Use
#' [as.matrix.brma_samples()] for a plain matrix or [summary.brma_samples()] for
#' the interval table.
#'
#' @param x A `brma_samples` prediction.
#'
#' @param ... Additional arguments passed to the corresponding \pkg{posterior}
#' conversion.
#'
#' @return A `posterior` draws object. `as_draws()` returns a `draws_matrix`. The
#' array dimensions are iteration, chain and output.
#'
#' @seealso [as_draws.brma()], [brma_samples]
#' @order 1
#' @rdname as_draws.brma_samples
#' @method as_draws brma_samples
as_draws.brma_samples <- function(x, ...) as_draws_matrix.brma_samples(x, ...)

#' @rdname as_draws.brma_samples
#' @method as_draws_array brma_samples
#' @order 2
as_draws_array.brma_samples <- function(x, ...) {
  posterior::as_draws_array(.sample_array(x), ...)
}

#' @rdname as_draws.brma_samples
#' @method as_draws_matrix brma_samples
#' @order 2
as_draws_matrix.brma_samples <- function(x, ...) {
  posterior::as_draws_matrix(as_draws_array.brma_samples(x), ...)
}

#' @rdname as_draws.brma_samples
#' @method as_draws_df brma_samples
#' @order 2
as_draws_df.brma_samples <- function(x, ...) {
  posterior::as_draws_df(as_draws_array.brma_samples(x), ...)
}

#' @rdname as_draws.brma_samples
#' @method as_draws_list brma_samples
#' @order 2
as_draws_list.brma_samples <- function(x, ...) {
  posterior::as_draws_list(as_draws_array.brma_samples(x), ...)
}

#' @rdname as_draws.brma_samples
#' @method as_draws_rvars brma_samples
#' @order 2
as_draws_rvars.brma_samples <- function(x, ...) {
  .as_rvars(.sample_array(x), ...)
}

.sample_probs <- function(probs) {
  if (!is.numeric(probs) || !is.null(dim(probs)) || !length(probs) ||
      any(!is.finite(probs) | probs < 0 | probs > 1) || anyDuplicated(as.character(probs))) {
    .invalid("Supply distinct quantile probabilities in [0,1].")
  }
  unname(probs)
}

.new_brma_samples <- function(samples, chains, probs = c(.025, .5, .975),
                              component = "prediction", title = NULL,
                              prediction_intervals = NULL, predictive_draws = NULL,
                              prediction_mixture = NULL) {

  shape <- .draw_shape(samples, chains)
  probs <- .sample_probs(probs)
  if (!is.character(component) || length(component) != 1L || is.na(component) || !nzchar(component)) {
    .invalid("A prediction requires one component name.")
  }
  if (sum(!is.null(prediction_intervals), !is.null(predictive_draws), !is.null(prediction_mixture)) > 1L) {
    .invalid("Choose one source of predictive intervals.")
  }
  if (!is.null(prediction_mixture)) {
    if (!is.list(prediction_mixture) ||
        !all(vapply(prediction_mixture[c("location", "scale")], function(x) {
          is.matrix(x) && is.numeric(x) && identical(dim(x), dim(samples)) && all(is.finite(x)) &&
            (is.null(colnames(x)) || identical(colnames(x), colnames(samples)))
        }, logical(1))) || any(prediction_mixture$scale < 0)) {
      .invalid("Supply aligned locations and nonnegative scales for the predictive mixture.")
    }
  }
  if (!is.null(prediction_intervals)) {
    pi <- prediction_intervals
    if (!is.matrix(pi) || !is.numeric(pi) || nrow(pi) != ncol(samples) || !ncol(pi) ||
        anyNA(pi) || (!is.null(rownames(pi)) && !identical(rownames(pi), colnames(samples)))) {
      .invalid("Prediction intervals require one aligned row per output.")
    }
    id <- colnames(pi)
    if (is.null(id) && ncol(pi) != length(probs)) .invalid("Name each prediction interval probability.")
    p <- if (is.null(id)) probs else .sample_probs(suppressWarnings(as.numeric(sub("^PI_", "", id))))
    if (any(apply(pi[, order(p), drop = FALSE], 1L, is.unsorted))) .invalid("Reversed prediction interval.")
    colnames(prediction_intervals) <- paste0("PI_", p)
  }
  if (!is.null(predictive_draws) &&
      (!is.matrix(predictive_draws) || !is.numeric(predictive_draws) || !nrow(predictive_draws) ||
       ncol(predictive_draws) != ncol(samples) || anyNA(predictive_draws) ||
       (!is.null(colnames(predictive_draws)) && !identical(colnames(predictive_draws), colnames(samples))))) {
    .invalid("Predictive draws must align with the sample columns.")
  }
  structure(samples, class = c("brma_samples", "matrix", "array"), chains = chains,
            nchains = shape[2L], niter = shape[1L], probs = probs, component = component, title = title,
            prediction_intervals = prediction_intervals, predictive_draws = predictive_draws,
            prediction_mixture = prediction_mixture)
}

#' @title Extract the prediction matrix
#'
#' @description Converts a \code{brma_samples} object to a plain matrix, removing
#' all brma_samples-specific attributes.
#'
#' @param x A `brma_samples` prediction matrix.
#'
#' @param ... Unused.
#'
#' @return A numeric matrix with one row per draw and one column per output.
#'
#' @seealso [brma_samples]
#' @method as.matrix brma_samples
as.matrix.brma_samples <- function(x, ...) {
  attributes(x) <- list(dim = dim(x), dimnames = dimnames(x))
  x
}

#' @title Convert brma_samples Results to Data Frames
#'
#' @description \code{as.data.frame()} and \code{data.frame()} of a
#' \code{brma_samples} result return its posterior draws (one row per draw, one
#' column per parameter), as for the underlying matrix. The posterior summary
#' table displayed by \code{print()} is \code{as.data.frame(summary(x))}: a long
#' data frame with component and parameter identifiers (multi-component paths use
#' \code{/} as a separator), which is also the result for a multi-component
#' \code{brma_samples_list}. Printed quantile labels such as \code{0.025} and
#' \code{PI 0.025} are returned as the syntactic column names \code{CI_0.025} and
#' \code{PI_0.025}, respectively.
#'
#' @details The prefix \code{CI_} identifies a quantile of the posterior draws.
#' \code{PI_} identifies an interval of the corresponding predictive law when
#' available. Missing interval columns at a leaf are returned as numeric
#' \code{NA} in a combined table. Nested component names use a slash separator.
#'
#' @param x A prediction, its summary or a named component list.
#'
#' @param row.names Optional row names for one output data frame.
#'
#' @param optional Logical flag for compatibility with the generic.
#'
#' @param ... For a prediction, arguments to `as.data.frame.matrix()`. For lists,
#' arguments to `summary()` on each leaf. Leave empty for a summary.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param format One long table or a named list mirroring the component
#' hierarchy.
#'
#' @return For an individual \code{brma_samples} object, a \code{data.frame} of
#' the posterior draws. For a \code{summary.brma_samples} object, a plain long
#' \code{data.frame} containing the displayed posterior summary statistics and
#' leading \code{component} and \code{parameter} columns. For a
#' \code{brma_samples_list}, a long data frame by default or, with \code{format =
#' "list"}, a named, possibly nested list of such data frames.
#'
#' @seealso [brma_samples]
#' @order 1
#' @rdname as.data.frame.brma_samples
#' @method as.data.frame brma_samples
as.data.frame.brma_samples <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame.matrix(as.matrix(x), row.names = row.names, optional = optional, ...)
}

.sample_quantiles <- function(x, probs, prefix) {
  result <- unname(BayesTools::bt_quantiles(x, probs))
  colnames(result) <- paste0(prefix, probs)
  result
}

#' @title Summarize posterior predictions
#'
#' @description Summarize each output column of a prediction matrix. Draws must
#' be complete.
#'
#' @details The prefix \code{CI_} identifies a quantile of the posterior draws.
#' \code{PI_} identifies an interval of the corresponding predictive law when
#' available. Missing interval columns at a leaf are returned as numeric
#' \code{NA} in a combined table. Nested component names use a slash separator.
#' When intervals are stored at fixed probabilities, request those
#' probabilities or recompute the prediction. For stored predictive draws,
#' quantiles are computed from those draws. For a stored normal mixture, the
#' summary inverts its distribution at the requested probabilities.
#'
#' @param object A `brma_samples` matrix.
#'
#' @param probs Distinct probabilities between zero and one. The default uses the
#' probabilities stored with the prediction.
#'
#' @param ... Unused.
#'
#' @return A `summary.brma_samples` data frame with `component`, `parameter`,
#' `Mean`, `SD`, `CI_` and any `PI_` columns. The `title` attribute is
#' retained.
#'
#' @seealso [as.data.frame.brma_samples()], [as_draws.brma_samples()]
#' @method summary brma_samples
summary.brma_samples <- function(object, probs = NULL, ...) {

  .no_dots(...)
  if (is.null(probs)) probs <- attr(object, "probs", exact = TRUE)
  probs <- .sample_probs(probs)
  x <- as.matrix(object)
  if (anyNA(x)) .invalid("A predictive summary requires complete draws.")
  ci <- .sample_quantiles(x, probs, "CI_")
  pi <- attr(object, "prediction_intervals", exact = TRUE)
  draws <- attr(object, "predictive_draws", exact = TRUE)
  mix <- attr(object, "prediction_mixture", exact = TRUE)
  if (!is.null(mix)) pi <- .mixture_intervals(mix$location, mix$scale, probs, transform = mix$transform)
  if (!is.null(draws)) pi <- .sample_quantiles(draws, probs, "PI_")
  if (!is.null(pi)) {
    index <- match(paste0("PI_", probs), colnames(pi))
    if (anyNA(index)) .invalid("Recompute the prediction for the requested interval probabilities.")
    ci <- cbind(ci, pi[, index, drop = FALSE])
  }
  frame <- data.frame(component = attr(object, "component", exact = TRUE), parameter = colnames(x),
                      Mean = colMeans(x), SD = apply(x, 2L, stats::sd),
                      ci, row.names = NULL, check.names = FALSE)
  structure(frame, class = c("summary.brma_samples", "data.frame"), title = attr(object, "title", exact = TRUE))
}

#' @rdname as.data.frame.brma_samples
#' @method as.data.frame summary.brma_samples
#' @order 2
as.data.frame.summary.brma_samples <- function(x, row.names = NULL, optional = FALSE,
                                               stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(optional, "optional")
  class(x) <- "data.frame"
  attr(x, "title") <- NULL
  if (!is.null(row.names)) rownames(x) <- row.names
  if (.flag(stringsAsFactors, "stringsAsFactors")) {
    x$component <- factor(x$component)
    x$parameter <- factor(x$parameter)
  }
  x
}

#' @title Print brma_samples Object
#'
#' @description Display the means, standard deviations and intervals for each
#' output.
#'
#' @param x The object to print, a prediction matrix.
#'
#' @param probs Distinct probabilities in the unit interval. The default uses the
#' probabilities stored with the prediction. For a computed summary, select from
#' the interval columns already present.
#'
#' @param digits Number of decimal places for printed values.
#'
#' @param ... Table display options, such as `na.print`.
#'
#' @return The print method returns its input invisibly.
#'
#' @seealso [summary.brma_samples()]
#' @method print brma_samples
print.brma_samples <- function(x, probs = NULL, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  do.call(print, c(list(summary(x, probs = probs), digits = digits), dots))
  invisible(x)
}

#' @title Print summary.brma_samples Object
#'
#' @description Display the means, standard deviations and intervals for each
#' output.
#'
#' @param x The object to print, a prediction summary.
#'
#' @param probs Distinct probabilities in the unit interval. The default uses the
#' probabilities stored with the prediction. For a computed summary, select from
#' the interval columns already present.
#'
#' @param digits Number of decimal places for printed values.
#'
#' @param ... Table display options, such as `na.print`.
#'
#' @return The print method returns its input invisibly.
#'
#' @seealso [summary.brma_samples()]
#' @method print summary.brma_samples
print.summary.brma_samples <- function(x, probs = NULL, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  title <- attr(x, "title", exact = TRUE)
  table <- as.data.frame(x)
  if (!is.null(probs)) {
    p <- .sample_probs(probs)
    wanted <- c(paste0("CI_", p), if (any(startsWith(names(table), "PI_"))) paste0("PI_", p))
    if (!all(wanted %in% names(table))) .invalid("Request these probabilities when summarizing the samples.")
    keep_cols <- intersect(c("component", "parameter", "Mean", "SD", wanted), names(table))
    table <- table[keep_cols]
  }
  names(table) <- sub("^PI_", "PI ", sub("^CI_", "", names(table)))
  remaining <- setdiff(names(table), c("component", "parameter"))
  use_rownames <- !is.null(table$parameter) && !anyNA(table$parameter) && !anyDuplicated(table$parameter) &&
    length(unique(table$component)) <= 1L &&
    !identical(dots$row.names, FALSE) && length(remaining) > 0L
  if (use_rownames) {
    rownames(table) <- table$parameter
    table <- table[remaining]
  }
  display <- .format_plain_df(table, digits = digits, na = na_str)
  if (!is.null(title)) cat("\n", sub(":$", "", title), "\n", sep = "")
  .print_formatted_table(display, default_row_names = use_rownames, dots = dots)
  invisible(x)
}

.new_brma_samples_list <- function(x) {
  structure(x, class = c("brma_samples_list", "list"))
}

#' @rdname as.data.frame.brma_samples
#' @method as.data.frame brma_samples_list
#' @order 2
as.data.frame.brma_samples_list <- function(x, row.names = NULL, optional = FALSE,
                                            format = c("long", "list"), stringsAsFactors = FALSE, ...) {

  format <- match.arg(format)
  .flag(optional, "optional")
  .flag(stringsAsFactors, "stringsAsFactors")
  if (format == "list" && !is.null(row.names)) .invalid("Row names require a single data frame.")
  leaves <- list()
  visit <- function(branch, path, ...) {
    if (inherits(branch, "brma_samples")) {
      frame <- as.data.frame(summary(branch, ...))
      frame$component <- paste(path, collapse = "/")
      if (format == "list" && stringsAsFactors) {
        frame$component <- factor(frame$component)
        frame$parameter <- factor(frame$parameter)
      }
      leaves[[length(leaves) + 1L]] <<- frame
      return(frame)
    }
    labels <- names(branch)
    is_leaf_vec <- if (is.list(branch) && length(branch)) {
      vapply(branch, inherits, logical(1L), "brma_samples")
    } else logical(0)
    has_nested <- length(path) > 0L || any(!is_leaf_vec)
    if (!is.list(branch) || !length(branch) || is.null(labels) || anyNA(labels) ||
        any(!nzchar(labels)) || anyDuplicated(labels) ||
        (has_nested && any(grepl("/", labels, fixed = TRUE)))) {
      .invalid("Sample lists require distinct component names without slashes and brma_samples leaves.")
    }
    setNames(lapply(labels, function(label) visit(branch[[label]], c(path, label), ...)), labels)
  }
  tree <- visit(x, character(), ...)
  if (format == "list") return(tree)
  fields <- unique(unlist(lapply(leaves, names), use.names = FALSE))
  fields <- c(setdiff(fields, grep("^PI_", fields, value = TRUE)), grep("^PI_", fields, value = TRUE))
  tables <- lapply(leaves, function(frame) {
    for (field in setdiff(fields, names(frame))) frame[[field]] <- NA_real_
    frame[fields]
  })
  frame <- do.call(rbind, tables)
  rownames(frame) <- row.names
  if (stringsAsFactors) {
    frame$component <- factor(frame$component)
    frame$parameter <- factor(frame$parameter)
  }
  frame
}

#' @name brma_samples
#' @title Posterior prediction matrices and component lists
#'
#' @description Inspect prediction draws or summarize each output separately. A
#' list of components can hold predictions on distinct subsets of the posterior.
#'
#' @details The prefix \code{CI_} identifies a quantile of the posterior draws.
#' \code{PI_} identifies an interval of the corresponding predictive law when
#' available. Missing interval columns at a leaf are returned as numeric
#' \code{NA} in a combined table. Nested component names use a slash separator.
#'
#' @param x A named list of predictions.
#'
#' @param digits Number of decimal places for printed values.
#'
#' @param ... Named conversion and display options, such as `format`, `probs` and
#' `na.print`.
#'
#' @return Printing returns the list invisibly.
#'
#' @seealso [summary.brma_samples()], [as.matrix.brma_samples()], [as.data.frame.brma_samples()], [as_draws.brma_samples()]
#' @rdname draws
#' @method print brma_samples_list
print.brma_samples_list <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- list(...)
  keys <- names(dots)
  if (length(dots) && (is.null(keys) || any(!nzchar(keys)))) .invalid("Supply print options by name.")
  if (length(dots) && anyDuplicated(keys)) .invalid("Specify each option once.")
  df_keys <- c("probs", "optional", "format", "stringsAsFactors")
  disp_keys <- unique(c(.print_display_args, "scientific"))
  df_dots <- list()
  print_dots <- list()
  for (i in seq_along(dots)) {
    k <- keys[i]
    fm <- pmatch(k, df_keys)
    dm <- pmatch(k, disp_keys)
    if (!is.na(fm) && !is.na(dm)) .invalid(paste0("Ambiguous argument '", k, "'."))
    if (!is.na(fm)) {
      canon <- df_keys[fm]
      if (canon %in% names(df_dots)) .invalid(paste0("Specify '", canon, "' once."))
      df_dots[[canon]] <- dots[[i]]
    } else if (!is.na(dm)) {
      canon <- disp_keys[dm]
      if (canon %in% names(print_dots)) .invalid(paste0("Specify '", canon, "' once."))
      print_dots[[canon]] <- dots[[i]]
    } else {
      .invalid(paste0("Unsupported print argument '", k, "'."))
    }
  }
  na_str <- if (is.null(print_dots$na.print)) "-" else print_dots$na.print
  table <- do.call(as.data.frame, c(list(x), df_dots))
  format_leaf <- function(node) {
    if (is.data.frame(node)) {
      names(node) <- sub("^PI_", "PI ", sub("^CI_", "", names(node)))
      return(.format_plain_df(node, digits = digits, na = na_str))
    }
    lapply(node, format_leaf)
  }
  display <- format_leaf(table)
  # 'Pooled Heterogeneity (study)' of a component, which has its own column here
  titles <- unique(lapply(unclass(x), function(leaf) sub(" \\([^()]*\\)$", "", attr(leaf, "title", exact = TRUE))))
  if (is.data.frame(display)) {
    if (length(titles) == 1L && is.character(titles[[1L]])) cat("\n", sub(":$", "", titles[[1L]]), "\n", sep = "")
    .print_formatted_table(display, default_row_names = FALSE, dots = print_dots)
  } else {
    print_dots$digits <- NULL
    print_dots$scientific <- NULL
    if (is.null(print_dots$quote)) print_dots$quote <- FALSE
    if (is.null(print_dots$right)) print_dots$right <- TRUE
    if (is.null(print_dots$row.names)) print_dots$row.names <- FALSE
    do.call(print, c(list(display), print_dots))
  }
  invisible(x)
}
