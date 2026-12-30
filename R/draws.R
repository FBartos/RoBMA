.public_random_draws <- function(a, include_auxiliary, standardized = FALSE) {
  draws <- .random_quantities(a, standardized, public = TRUE)
  if (include_auxiliary) return(draws)
  # A single coefficient block reports its independent SDs or its
  # allocation, never both. Projection to levels conceals the arbitrary
  # choice of contrast coordinates in the fitted graph.
  plan <- a$mv$structure
  if (length(plan$units)) {
    labels <- .sd_labels(plan)
    cor <- .exchangeable_labels(plan)
    visible <- if (length(plan$axis_ids) || length(labels)==1L) {
      # An SD without a common unit is left out, and the overall SD stands for it.
      sds <- paste0("tau(",labels,")")
      c(if (!all(sds %in% colnames(draws))) c("tau","tau_common"),sds,cor)
    } else c(cor,"tau_common",paste0("tau2_prop(",labels,")"))
    return(draws[,intersect(visible,colnames(draws)),drop=FALSE])
  }
  # Show variance shares on the fitted coefficient basis and variance
  # multipliers for indexed SDs. The complementary coordinates and absolute
  # variances are auxiliary views of the same sampled population.
  keys <- .component_labels(a$mv, names(a$mv$blocks))
  names <- colnames(draws)
  owners <- c(keys, .canonical_parent_names(a$mv), vapply(a$component_scale$roots, function(root) .scale_root_label(a, root), ""))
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

.fit_array <- function(x, include_auxiliary, standardized_coefficients, conditional) {

  record <- .analysis(x)
  .flag(include_auxiliary, "include_auxiliary")
  .flag(standardized_coefficients, "standardized_coefficients")
  if (.flag(conditional, "conditional") && !record$averaged) {
    .invalid("'conditional' draws are available only for model-averaged objects.")
  }
  .draw_array(.public_draws(x, record, include_auxiliary, standardized_coefficients, conditional), record$chain)
}

.sample_array <- function(x) .draw_array(x, attr(x, "chains", exact = TRUE))

# An indexed coordinate and a different scalar with the same base name
# cannot both occupy a single entry of a draws_rvars list.
.as_rvars <- function(values, ...) {

  ids <- dimnames(values)[[3L]]
  # Posterior interprets brackets as array indices. Ordered level labels
  # and covariance labels can contain arbitrary brackets, even numeric
  # levels. Encode those as opaque scalar names until grouping finishes.
  scalar <- grepl("_ordered_allocation\\[", ids) | grepl("\\(.*\\[", ids)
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

as_draws.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                          conditional = FALSE, ...) {
  as_draws_array.brma(x, include_auxiliary, standardized_coefficients, conditional, ...)
}

as_draws_array.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                conditional = FALSE, ...) {
  posterior::as_draws_array(.fit_array(x, include_auxiliary, standardized_coefficients, conditional), ...)
}

as_draws_matrix.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                 conditional = FALSE, ...) {
  posterior::as_draws_matrix(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, conditional), ...)
}

as_draws_df.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                             conditional = FALSE, ...) {
  posterior::as_draws_df(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, conditional), ...)
}

as_draws_list.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                               conditional = FALSE, ...) {
  posterior::as_draws_list(as_draws_array.brma(x, include_auxiliary, standardized_coefficients, conditional), ...)
}

as_draws_rvars.brma <- function(x, include_auxiliary = FALSE, standardized_coefficients = FALSE,
                                conditional = FALSE, ...) {
  .as_rvars(.fit_array(x, include_auxiliary, standardized_coefficients, conditional), ...)
}

as_draws.brma_samples <- function(x, ...) as_draws_matrix.brma_samples(x, ...)

as_draws_array.brma_samples <- function(x, ...) {
  posterior::as_draws_array(.sample_array(x), ...)
}

as_draws_matrix.brma_samples <- function(x, ...) {
  posterior::as_draws_matrix(as_draws_array.brma_samples(x), ...)
}

as_draws_df.brma_samples <- function(x, ...) {
  posterior::as_draws_df(as_draws_array.brma_samples(x), ...)
}

as_draws_list.brma_samples <- function(x, ...) {
  posterior::as_draws_list(as_draws_array.brma_samples(x), ...)
}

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

as.matrix.brma_samples <- function(x, ...) {
  attributes(x) <- list(dim = dim(x), dimnames = dimnames(x))
  x
}

as.data.frame.brma_samples <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame.matrix(as.matrix(x), row.names = row.names, optional = optional, ...)
}

.sample_quantiles <- function(x, probs, prefix) {
  q <- vapply(seq_len(ncol(x)), function(i) {
    stats::quantile(x[, i], probs, type = 7L, names = FALSE)
  }, numeric(length(probs)))
  result <- t(matrix(q, nrow = length(probs), ncol = ncol(x)))
  colnames(result) <- paste0(prefix, probs)
  result
}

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

print.brma_samples <- function(x, probs = NULL, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  do.call(print, c(list(summary(x, probs = probs), digits = digits), dots))
  invisible(x)
}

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
