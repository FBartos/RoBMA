# While the selection label stays fixed, propose the moderator gates with
# the coefficients and compensate through independent random intercepts.
# A correlated term left in the offset is held fixed in both directions.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Moderator gates under selection
#'
#' Declares the sampled intercepts that can absorb a change of fitted location.
#'
#' @section Model and estimand of the selection proposal:
#' At one fixed selection label with independent conditional rows the
#' mean is \eqn{o+Xb+Zz}. Here \eqn{X} is the fitted moderator design,
#' \eqn{b} contains at most five independently gated normal coefficients,
#' and \eqn{z} contains the independent sampled intercept innovations.
#'
#' @section Derivation:
#' 1. Obtain the location columns from `.average_location()`. Require a
#'    distinct switch per column. Both bias slopes are absent at these labels.
#' 2. Match each sampled membership to the retained rows, one loading per
#'    term and one innovation per group. Leave other terms in the fixed offset.
#' 3. Bind `selectedMean`, `prec`, cutoffs, direction and label-specific
#'    weights for the same observations. The graph scores the exact
#'    likelihood after compensating the change in \eqn{Xb} through \eqn{Zz}.
#'
#' @section What must not change:
#' Do not move correlated terms held in the offset. The predictor, weights and precision must refer to the same retained observations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
#' @noRd
.selection_gates <- function(spec, working) {
  if (!spec$has_mods || !.default_bias_set(spec)) return(NULL)
  g <- .average_location(spec)
  p <- length(g$ids)
  if (!p || p > 5L || !identical(g$group, seq_len(p))) return(NULL)
  sel <- spec$selection
  if (is.null(sel) || !identical(working$predictor, "selectedMean") ||
      !identical(working[["prec"]], "prec[]") ||
      any(lengths(sel$partition) != 1L)) return(NULL)
  # Screen only the location columns. A selection label holds both
  # bias slopes at zero during this update.
  X <- sweep(g$X, 2L, g$sd, "*")
  if (!.average_resolved(spec$y, X, diag(sel$known))) return(NULL)
  keep <- Filter(function(j) !is.null(sel$membership[[j]]), sel$retained)
  if (!length(keep)) return(NULL)
  groups <- unname(sel$membership[keep])
  load <- paste0("retScale", keep)
  ids <- spec$latent$indices[paste0("context", keep)]
  innovations <- paste0("auxiliary", unlist(ids, use.names = FALSE))
  sizes <- vapply(groups, max, 0)
  if (any(lengths(groups) != length(spec$y)) || sum(sizes) != length(innovations)) return(NULL)
  labels <- which(spec$bias$kind == "selection")
  list(location = g, innovations = innovations, sizes = as.integer(sizes),
       membership = as.integer(unlist(groups)), loadings = load,
       mean = paste0(working$predictor, "[]"), precision = "prec[]",
       y = spec$y, se = spec$se, cuts = spec$model$data$cutoff, sign = as.numeric(spec$bias$sign),
       branch = "branch", labels = labels, weights = paste0("w[", labels, ",]"))
}
