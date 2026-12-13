# ============================================================================ #
# brma.summary_heterogeneity.R
# ============================================================================ #
#
# This file contains the summary_heterogeneity method for brma model fits.
# It computes absolute and relative heterogeneity measures:
# - tau, tau^2: Absolute heterogeneity (SD and variance)
# - I^2: Percentage of total variance due to heterogeneity
# - H^2: Ratio of total variance to sampling variance
#
# For multilevel (3-level) models, heterogeneity is partitioned into:
# - tau [within]: Estimate-level heterogeneity
# - tau [between]: Cluster-level heterogeneity
# - I^2 [within], I^2 [between]: Partitioned relative heterogeneity
#
# Formulas follow metafor documentation and Higgins & Thompson (2002).
#
# ============================================================================ #


# ---------------------------------------------------------------------------- #
# summary_heterogeneity generic
# ---------------------------------------------------------------------------- #

#' @title Summary of Heterogeneity
#'
#' @description Computes method-specific absolute and relative heterogeneity
#' summaries for a fitted model.
#'
#' @param object a fitted model object
#' @param ... additional arguments passed to methods
#'
#' @return Method-specific return value containing heterogeneity estimates.
#'
#' @seealso [pooled_heterogeneity()], [summary.brma()]
#' @export
summary_heterogeneity <- function(object, ...) {

  UseMethod("summary_heterogeneity")
}


# ---------------------------------------------------------------------------- #
# summary_heterogeneity.brma
# ---------------------------------------------------------------------------- #

#' @title Summary of Heterogeneity for brma Objects
#'
#' @description Computes the absolute heterogeneity (tau, tau^2) and
#' relative measures of heterogeneity (I^2, H^2) for a fitted brma object.
#'
#' @param object a fitted brma object
#' @param probs quantiles of the posterior distribution to be displayed.
#' Defaults to \code{c(.025, .975)} for 95% credible intervals.
#' @param component heterogeneity component to return for \code{brma.mv()}
#' models. Defaults to \code{"all"}. Use \code{"total"} for the
#' variance-additive total heterogeneity. Random-formula allocation nodes can
#' be selected by their displayed name, such as \code{"study/esid"}.
#' @param ... additional arguments (currently ignored)
#'
#' @details
#' For standard (2-level) random-effects models, the function reports:
#' \itemize{
#'   \item \code{tau}: Between-study standard deviation
#'   \item \code{tau2}: Between-study variance
#'   \item \code{I2}: Percentage of total variance due to heterogeneity
#'   \item \code{H2}: Ratio of total to sampling variance
#' }
#'
#' For multilevel (3-level) models with nested effects, the function additionally
#' partitions heterogeneity into estimate-level and cluster-level components:
#' \itemize{
#'   \item \code{rho}: Proportion of heterogeneity variance allocated to clusters
#'   \item \code{tau [within]}: Estimate-level standard deviation
#'   \item \code{tau [between]}: Cluster-level standard deviation
#'   \item \code{tau2 [within]}: Estimate-level variance
#'   \item \code{tau2 [between]}: Cluster-level variance
#'   \item \code{I2 [within]}: Percentage of variance due to estimate-level heterogeneity
#'   \item \code{I2 [between]}: Percentage of variance due to cluster-level heterogeneity
#' }
#'
#' For location-scale models, \code{tau2} aggregates the observation-specific
#' heterogeneity variances \eqn{\tau_i^2}; the corresponding \code{tau} summary
#' is the square root of this aggregate variance. The relative \eqn{I^2} and
#' \eqn{H^2} measures average the observation-specific indices.
#'
#' The I^2 and H^2 statistics are computed following the metafor package
#' implementation, using the "typical" sampling variance formula from
#' \insertCite{higgins2002quantifying;textual}{RoBMA}. For multilevel models,
#' the partitioned I^2 follows the approach described in the metafor documentation.
#' For \code{RoBMA()} ensembles whose members differ in their PET and PEESE
#' terms, each draw uses the typical sampling variance of its member's design
#' (see \code{\link{hatvalues.brma}}).
#'
#' For \code{brma.mv()} models, the method reports \code{tau} and \code{tau2}
#' for each selected random-effect component. A genuine variance-additive
#' aggregate is reported as \code{tau_total} and \code{tau2_total}; a
#' mean-variance allocation scale is reported as \code{tau_common} and
#' \code{tau2_common}. These RoBMA I/O names map to BayesTools' general
#' random-effect names without changing the fitted quantities. Formula-random
#' summaries are present only when a
#' \code{random} formula is declared.
#' A random-effect quantity that the fitted block cannot represent on the
#' original predictor scale (for example the intercept SD, variance and
#' correlations of a block with factor-specific slopes of a standardized
#' predictor) is \code{NA}, with a row note, in the row that shows it. This
#' table shows the SDs, variances and correlations, so all of them can be
#' \code{NA} here. The allocation quantities use the fitted design.
#' Public random-effect correlations (`rho`) are included in their component's
#' table,
#' including homogeneous structures such as \code{ar()}, \code{cs()}, and
#' \code{car()}. A variance-additive total across multiple components has no
#' single correlation parameter and reports only its total SD and variance.
#' When a known group covariance \eqn{R} is supplied, \code{tau} is the fitted
#' base multiplier of that covariance kernel. It need not equal every row's
#' marginal standard deviation when \eqn{\mathrm{diag}(R)} is not one.
#' Row-specific marginal standard deviations remain available from
#' \code{predict(type = "terms.scale")} and in covariance-based prediction and
#' diagnostics.
#' \eqn{I^2} and \eqn{H^2} use the original sampling variances and the fitted
#' location design to define the typical sampling variance. Likelihood weights
#' affect these summaries through the posterior heterogeneity but do not
#' replace the sampling variances \eqn{v_i} by \eqn{v_i / w_i}, so rescaling all
#' weights does not change the reference variance (as in \pkg{metafor}).
#' Relative \eqn{I^2} and \eqn{H^2} summaries are not reported for general
#' known-V covariance structures, nor for a meta-regression whose location
#' design leaves no residual degrees of freedom (as many estimable coefficients
#' as estimates), where the typical sampling variance is undefined. For \code{component = "total"}, independent
#' component variances are summed before reporting \code{tau2_total};
#' \code{tau_total} is the square root of this variance draw.
#' When a random-formula model uses a shared total-SD plus variance-allocation
#' node, \code{component = "all"} also includes an allocation-node table with
#' the appropriate aggregate SD and variance plus
#' \code{tau2_prop(<block>)} rows. For gated allocations, the aggregate is the
#' realized model-averaged total and includes the all-off zero branch;
#' proportions are realized shares conditional on positive total variance.
#' For nested formulas
#' such as \code{random = ~ 1 | study / esid}, this table is displayed under
#' the user-facing path \code{"study/esid"}.
#' For heterogeneous structured random effects, such as
#' \code{random = ~ har(time | study)}, the allocation table reports
#' the aggregate SD and variance, level-specific SDs and variances,
#' correlations, SD multipliers and variance multipliers. This also applies
#' to level-specific SDs of an independent factor in a US or DIAG block.
#' For a random-intercept and slope allocation the table instead displays
#' the coefficient variance shares \code{tau2_prop(...)} on the fitted
#' random-coefficient basis, conditional on positive block variance.
#' A row note gives the number of defined draws when some shares are missing.
#' For row-shaped scale sources, absolute level SDs and
#' variances use the observed rows assigned to each level; their aggregate uses
#' the observed-source RMS. When a row-specific SD source has no declaration of
#' strict positivity and the default display requests shares, the table
#' reports the available quantities with a footnote explaining their omission.
#' A redundant block owner is omitted for a bare formula or
#' unnamed one-entry list and retained for explicitly named one-entry lists and
#' multiple components.
#'
#' @return A list of class \code{summary_heterogeneity.brma} containing:
#' \itemize{
#'   \item \code{estimates}: A \code{BayesTools_table} with heterogeneity statistics
#'   \item \code{component}: The public heterogeneity-component name
#' }
#' For decomposed \code{brma.mv()} models with multiple selected components,
#' a named list of such summary objects is returned.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   summary_heterogeneity(fit)
#' }
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [pooled_heterogeneity()], [summary.brma()]
#' @export
summary_heterogeneity.brma <- function(object, probs = c(.025, .975),
                                       component = "all", ...) {
  .require_analysis(object)

  # input validation
  BayesTools::check_real(probs, "probs", allow_NULL = TRUE, check_length = 0)
  if (inherits(object, "brma.mv")) {
    return(
      .summary_heterogeneity_brma_mv(
        object    = object,
        probs     = probs,
        component = component,
        ...
      )
    )
  }

  .check_univariate_heterogeneity_component(component)

  # extract model characteristics
  is_multilevel <- .is_multilevel(object)
  is_scale      <- .is_scale(object)

  # extract sampling variances using helper
  vi <- .outcome_data_vi(object)
  K  <- length(vi)

  # compute typical sampling variance (v_tilde)
  # following metafor formula (Higgins & Thompson, 2002, eq. 9)
  # using the generalized formula with projection matrix for meta-regression
  X <- .get_model_matrix(object)

  posterior_samples <- .get_posterior_samples(object[["fit"]])

  # the typical sampling variance depends on the design, which differs between
  # the bias members of an ensemble (NULL: one design for every draw)
  bias_classes <- .bias_design_classes(
    object,
    X                 = X,
    posterior_samples = posterior_samples
  )

  # extract tau samples using the evaluate helper
  tau_result <- .evaluate.brma.tau(
    fit               = object[["fit"]],
    scale_data        = object[["data"]][["scale"]],
    scale_formula     = if (is_scale) .create_fit_formula_list(data = object[["data"]], "scale") else NULL,
    scale_priors      = object[["priors"]][["scale"]],
    is_scale          = is_scale,
    is_multilevel     = is_multilevel,
    is_random         = .is_random(object),
    K                 = K,
    posterior_samples = posterior_samples,
    fixed_tau         = .fixed_tau_prior_value(object[["priors"]]),
    fixed_rho         = .fixed_rho_prior_value(object[["priors"]])
  )

  if (is.null(bias_classes)) {
    samples_list <- .summary_heterogeneity_samples(
      tau_within_samples  = tau_result[["tau_within"]],
      tau_between_samples = tau_result[["tau_between"]],
      rho_samples         = if (is_multilevel) tau_result[["rho"]] else NULL,
      v_tilde             = .heterogeneity_typical_variance(X, vi),
      is_multilevel       = is_multilevel
    )
  } else {
    samples_list <- NULL
    active_classes <- which(bias_classes[["n_draws"]] > 0L)
    v_tilde_classes <- vapply(active_classes, function(design_class) {
      .heterogeneity_typical_variance(bias_classes[["designs"]][[design_class]], vi)
    }, numeric(1L))
    # the relative summaries are defined for every draw or reported for none
    if (anyNA(v_tilde_classes)) {
      v_tilde_classes[] <- NA_real_
    }
    for (design_class in active_classes) {
      rows <- which(bias_classes[["class"]] == design_class)
      class_samples <- .summary_heterogeneity_samples(
        tau_within_samples  = tau_result[["tau_within"]][rows, , drop = FALSE],
        tau_between_samples = if (!is.null(tau_result[["tau_between"]])) {
          tau_result[["tau_between"]][rows, , drop = FALSE]
        },
        rho_samples         = if (is_multilevel && !is.null(tau_result[["rho"]])) {
          .resolve_heterogeneity_allocation(
            rho       = tau_result[["rho"]],
            n_samples = nrow(tau_result[["tau_within"]]),
            context   = "Heterogeneity summary"
          )[rows]
        },
        v_tilde             = v_tilde_classes[[match(design_class, active_classes)]],
        is_multilevel       = is_multilevel
      )
      if (is.null(samples_list)) {
        samples_list <- rep(
          list(numeric(nrow(tau_result[["tau_within"]]))),
          length(class_samples)
        )
        names(samples_list) <- names(class_samples)
      }
      for (name in names(class_samples)) {
        samples_list[[name]][rows] <- class_samples[[name]]
      }
    }
  }

  # generate summary table
  estimates <- BayesTools::ensemble_estimates_table(
    samples    = samples_list,
    apply_modifiers = FALSE,
    parameters = names(samples_list),
    probs      = probs,
    title      = "Heterogeneity Estimates:"
  )

  # create output object
  output <- list(
    estimates = estimates,
    component = "heterogeneity"
  )

  class(output) <- "summary_heterogeneity.brma"

  return(output)
}


# ---------------------------------------------------------------------------- #
# .heterogeneity_typical_variance
# ---------------------------------------------------------------------------- #
#
# Typical sampling variance (Higgins & Thompson, 2002, eq. 9) of a design,
# generalized to meta-regression with the projection matrix. Returns NA when
# the design has no residual degrees of freedom.
#
# ---------------------------------------------------------------------------- #
.heterogeneity_typical_variance <- function(X, vi) {

  K    <- length(vi)
  qr_X <- qr(X)
  p    <- qr_X[["rank"]]

  # the projection needs residual degrees of freedom: a saturated design fits
  # every estimate exactly and leaves the typical variance undefined
  if (K - p <= 0) {
    return(NA_real_)
  }

  # aliased columns span no additional directions; project onto the rest
  X <- X[, qr_X[["pivot"]][seq_len(p)], drop = FALSE]
  W <- diag(1/vi, nrow = K)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W

  return((K - p) / sum(diag(P)))
}


# ---------------------------------------------------------------------------- #
# .summary_heterogeneity_samples
# ---------------------------------------------------------------------------- #
#
# Compute heterogeneity summaries from observation-level tau samples.
#
.summary_heterogeneity_samples <- function(tau_within_samples, tau_between_samples,
                                           v_tilde, is_multilevel,
                                           rho_samples = NULL) {

  if (is.null(tau_between_samples)) {
    tau_between_samples <- matrix(0, nrow = nrow(tau_within_samples),
                                  ncol = ncol(tau_within_samples))
  }

  if (!is.matrix(tau_within_samples) || !is.matrix(tau_between_samples)) {
    stop("'tau_within_samples' and 'tau_between_samples' must be matrices.",
         call. = FALSE)
  }
  if (!identical(dim(tau_within_samples), dim(tau_between_samples))) {
    stop("'tau_within_samples' and 'tau_between_samples' must have matching dimensions.",
         call. = FALSE)
  }
  # NA marks an undefined typical variance (saturated design): no I2 and H2
  if (!is.numeric(v_tilde) || length(v_tilde) != 1 ||
      (!is.na(v_tilde) && (!is.finite(v_tilde) || v_tilde <= 0))) {
    stop("'v_tilde' must be a positive finite number or NA.", call. = FALSE)
  }
  relative <- !is.na(v_tilde)
  sigma2_within_matrix  <- tau_within_samples^2
  sigma2_between_matrix <- tau_between_samples^2
  sigma2_total_matrix   <- sigma2_within_matrix + sigma2_between_matrix

  sigma2_within  <- rowMeans(sigma2_within_matrix)
  sigma2_between <- rowMeans(sigma2_between_matrix)
  sigma2_total   <- sigma2_within + sigma2_between

  denominator_matrix <- sigma2_total_matrix + v_tilde

  I2_total <- rowMeans(100 * sigma2_total_matrix / denominator_matrix)
  H2       <- rowMeans(denominator_matrix / v_tilde)
  relative_names <- c("I2", "I2 [within]", "I2 [between]", "H2")

  if (is_multilevel) {

    I2_within  <- rowMeans(100 * sigma2_within_matrix / denominator_matrix)
    I2_between <- rowMeans(100 * sigma2_between_matrix / denominator_matrix)
    if (is.null(rho_samples)) {
      rho_samples <- rep(NA_real_, length(sigma2_total))
      identified  <- sigma2_total > 0
      rho_samples[identified] <- sigma2_between[identified] /
        sigma2_total[identified]
    } else {
      rho_samples <- .resolve_heterogeneity_allocation(
        rho       = rho_samples,
        n_samples = nrow(tau_within_samples),
        context   = "Heterogeneity summary"
      )
    }

    out <- list(
      "tau"             = sqrt(sigma2_total),
      "rho"             = rho_samples,
      "tau [within]"    = sqrt(sigma2_within),
      "tau [between]"   = sqrt(sigma2_between),
      "tau2"            = sigma2_total,
      "tau2 [within]"   = sigma2_within,
      "tau2 [between]"  = sigma2_between,
      "I2"              = I2_total,
      "I2 [within]"     = I2_within,
      "I2 [between]"    = I2_between,
      "H2"              = H2
    )
  } else {
    out <- list(
      "tau"  = sqrt(sigma2_total),
      "tau2" = sigma2_total,
      "I2"   = I2_total,
      "H2"   = H2
    )
  }

  if (!relative) {
    out <- out[!names(out) %in% relative_names]
  }

  return(out)
}


# ---------------------------------------------------------------------------- #
# print method for summary.brma_heterogeneity
# ---------------------------------------------------------------------------- #

#' @title Print Summary of Heterogeneity
#'
#' @description Prints the heterogeneity summary table.
#'
#' @param x a \code{summary_heterogeneity.brma} object
#' @param ... additional arguments (currently ignored)
#'
#' @return Returns \code{x} invisibly.
#'
#' @export
print.summary_heterogeneity.brma <- function(x, ...) {

  cat("\n")
  print(x$estimates)
  cat("\n")

  return(invisible(x))
}


#' @rdname summary_heterogeneity.brma
#' @param x a \code{summary_heterogeneity.brma_list} object
#' @export
print.summary_heterogeneity.brma_list <- function(x, ...) {

  cat("\n")
  for (i in seq_along(x)) {
    print(x[[i]][["estimates"]])
    cat("\n")
  }

  return(invisible(x))
}


#' @title Convert Heterogeneity Summaries to Data Frames
#'
#' @description Converts heterogeneity summaries to plain long data frames with
#' leading \code{component} and \code{parameter} columns. A multi-component
#' result can instead be returned as a named list with
#' \code{format = "list"}.
#'
#' @param x a \code{summary_heterogeneity.brma} or
#' \code{summary_heterogeneity.brma_list} object.
#' @param row.names \code{NULL} or a character vector giving the row names for
#' the result. Custom row names are unsupported when \code{format = "list"}.
#' @param optional logical; passed to the final data-frame coercion.
#' @param format for multi-component results, whether to return one
#' \code{"long"} data frame or a named \code{"list"} of data frames.
#' @param stringsAsFactors accepted for compatibility with \code{data.frame()}.
#' @param ... unused additional arguments.
#'
#' @return A plain \code{data.frame}, or a named list of data frames when
#' \code{format = "list"}. The note of quantities reported on the
#' standardized scale because their original-scale transformation is
#' unavailable is kept in the attribute \code{original_scale_unavailable} and
#' signalled once with a warning of class \code{RoBMA_original_scale_unavailable}.
#'
#' @export
as.data.frame.summary_heterogeneity.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {

  component <- x[["component"]]
  if (!is.character(component) || length(component) != 1L ||
      is.na(component) || !nzchar(component)) {
    component <- "heterogeneity"
  }
  output <- .output_table_as_long_data_frame(
    table            = x[["estimates"]],
    component        = component,
    row.names        = row.names,
    optional         = optional,
    stringsAsFactors = stringsAsFactors
  )
  output <- .export_original_scale_note(output, stats::setNames(
    list(attr(x[["estimates"]], "original_scale_unavailable", exact = TRUE)), component
  ))

  return(output)
}


#' @rdname as.data.frame.summary_heterogeneity.brma
#' @export
as.data.frame.summary_heterogeneity.brma_list <- function(
    x, row.names = NULL, optional = FALSE, format = c("long", "list"),
    stringsAsFactors = FALSE, ...) {

  format <- match.arg(format)
  if (identical(format, "list") && !is.null(row.names)) {
    stop("'row.names' is unsupported when format = 'list'.", call. = FALSE)
  }
  # each component's export keeps its note; the note is signalled once
  records <- stats::setNames(lapply(names(x), function(component) {
    attr(x[[component]][["estimates"]], "original_scale_unavailable", exact = TRUE)
  }), names(x))
  tables <- lapply(names(x), function(component) {
    value <- x[[component]]
    value[["component"]] <- component
    attr(value[["estimates"]], "original_scale_unavailable") <- NULL
    output <- as.data.frame(value, stringsAsFactors = stringsAsFactors)
    if (!is.null(records[[component]])) {
      attr(output, "original_scale_unavailable") <- stats::setNames(records[[component]][["note"]], component)
    }
    output
  })
  names(tables) <- names(x)
  if (identical(format, "list")) {
    if (length(Filter(Negate(is.null), records)) > 0L) {
      .warn_original_scale_unavailable(unname(Filter(Negate(is.null), records)))
    }
    return(tables)
  }

  output <- .output_bind_long_data_frames(
    tables    = unname(tables),
    row.names = row.names,
    optional  = optional
  )
  output <- .export_original_scale_note(output, records)

  return(output)
}
