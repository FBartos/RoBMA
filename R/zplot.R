# The observed and extrapolated z curves use one selected observation model.
# Extrapolation suppresses the PET/PEESE offset and the numerator's selection
# weight. For independent product selection its integral is the inverse
# reporting weight. Only the EDR normalizes that extrapolation to unit mass.
#' @name as_zplot.brma
#' @title Replicability summaries on the z scale
#'
#' @description Average design-specific predictive distributions on the z scale.
#' Summarize the expected discovery rate, Soric false discovery rate and the
#' missing count convention where applicable.
#'
#' @details Each retained estimate contributes one design point with equal
#' initial weight, regardless of likelihood powers or cluster size.
#'
#' At marginal depth, the reference of every selection model describes all conducted studies, published or not. A published estimate
#' stands for one over its publication probability conducted ones. The reference interval of the weight function has
#' weight one, so that an estimate in it is always published if estimates are selected separately. The expected
#' discovery rate is the average power of the conducted studies without selection, and Missing N is the number of
#' estimates that were never published.
#' Estimates that are published together also go missing together. These are the estimates that share
#' integrated variation, such as all estimates of a study under
#' \code{selection_model(other_random_effects = "integrate")} or estimates with correlated sampling errors, and the
#' estimates of a publication under best-result selection. The publication probability of such a group is the expected
#' product of its weights, or the weight of its best result. Missing N then counts all estimates of the missing groups
#' and can be large. It can be infinite, or depend on extreme random effects, if estimates far below the cutoffs have a
#' weight of zero and the retained random effects vary almost as much as the integrated variation or more. This is an
#' error.
#' The reference removes the PET or PEESE shift. On the z scale the standard error is absorbed into the normal
#' mean and standard deviation. For random coefficients each observation uses
#' its marginal variance at the fitted design row. A Gaussian cluster model
#' uses the fitted cluster mean and a new within-cluster deviation at cluster
#' depth. At estimate depth it uses the conditional mean of each fitted latent
#' effect and integrates uncertainty from both its cluster and estimate
#' deviations. Likelihood weights enter only through the fitted parameters and cluster effects.
#' Replication adds the original sampling variance. Selection-adjusted predictions retain
#' the reporting event. For product weights, only outcomes connected by
#' integrated covariance enter a given marginal normalizer. For best-result
#' selection, all eligible siblings in the same publication compete to
#' determine the weight. Under product selection, an eligible outcome has zero
#' fitted density in a zero-weight interval of that weight function. Exempt
#' outcomes and other publication bias models can still contribute to the
#' displayed curve. Under the best rule, a sibling may win. Where the Gaussian
#' event has a supported single-factor or nested structure, the projection
#' reuses its normalizer across displayed outcomes and grid points during
#' Gauss-Hermite refinement. Remaining cases use direct Gaussian conditioning
#' and numerical integration. The extrapolated density integrates to the number of conducted estimates per
#' observed estimate, one plus Missing N divided by the number of observed estimates. The displayed curve averages the densities
#' over the draws. Draws with more missing estimates weigh more in it, so that its share beyond the threshold differs
#' from the mean EDR. At the conditioning depths \code{"cluster"} and \code{"estimate"} of selection models the
#' reference replicates the published studies. It is the normalized Gaussian predictive
#' law before selection, and no missing count is reported. The element
#' \code{target$reference} of the summary names the reference used. Missing N
#' depends on the assumed publication probability of one in the reference interval and does not
#' identify a literal number of missing studies. Plot limits do not truncate
#' these summary integrals.
#'
#' The observed z value is the effect divided by its sampling SE. A significant
#' estimate has an absolute z value strictly above `significance_level`. The
#' threshold defines discovery for the summary, whereas the vertical lines on the
#' histogram mark selection cutoffs. With `max_samples` below the number of
#' draws, the summary selects evenly spaced rows, or the middle row for a budget
#' of one.
#'
#' @param object A fitted Gaussian meta-analysis.
#'
#' @param ... Unused.
#'
#' @param significance_level Positive two-sided threshold in standard-normal
#' units.
#'
#' @param max_samples Maximum posterior draws for the summary. The default is 10000, or 1000 at marginal depth for
#' selection models with estimates that are published together. Models with retained sampling errors can
#' take several minutes. Many estimates per study, or random slopes with correlated sampling errors, can take more than an hour.
#' Fewer draws are then faster.
#'
#' @param conditioning_depth Use \code{"marginal"} for a new literature,
#' \code{"cluster"} to retain fitted clusters (models fitted with
#' \code{cluster}), or \code{"estimate"} to replicate the fitted latent effects
#' with their conditional uncertainty and new sampling error. For weight-function
#' selection models, the default displayed curve is the fitted selected
#' predictive density at the requested depth.
#'
#' @param integration_control Numerical projection settings from
#' \code{set_selection_likelihood_control()}. The stored controls apply to curves
#' unless overridden. Publication probabilities that are averaged over retained effects use four times the
#' relative tolerance and an eighth of the initial points. This is faster, and the average over the draws has a
#' smaller error than one draw.
#'
#' @return A `zplot_brma` record retaining the analysis. Its `zplot` field holds
#' discovery probabilities and applicable extrapolation weights in `estimates`,
#' observed z values, counts and controls in `data`, and reporting and reference
#' populations in `target`.
#'
#' @seealso [summary.zplot_brma()], [plot.zplot_brma()], [zplot()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- bPET(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   zfit <- as_zplot(fit)
#'   summary(zfit)
#'   plot(zfit)
#' }
#' }
#' @order 1
#' @rdname as_zplot.brma
as_zplot <- function(object, ...) UseMethod("as_zplot")

#' @name zplot.brma
#' @title Plot observed and predicted z values
#'
#' @description Convenience wrapper for creating and plotting zplot diagnostics
#' from a fitted \code{brma} object.
#'
#' @details Use [as_zplot()] to store estimates for a replicability summary.
#' Direct plotting evaluates the requested layers without computing discovery
#' or missing-count summaries. A failure confined to a summary integral need
#' not prevent plotting. Density integration must still succeed. For a stored
#' z-plot, the method calls [plot.zplot_brma()] without recomputing the
#' summaries. The fitted density retains the reporting event. See [as_zplot()]
#' for how the extrapolated reference depends on the selection model and
#' conditioning depth.
#'
#' @param object A fitted normal model or a zplot result.
#'
#' @param ... Named settings for [plot.zplot_brma()], including `as_data` and
#' `plot_type`.
#'
#' @param significance_level Positive two-sided threshold in standard-normal
#' units.
#'
#' @param summary_max_samples Validated summary budget for compatibility. Use
#' `max_samples` to control the density calculations.
#'
#' @param conditioning_depth Use \code{"marginal"} for a new literature,
#' \code{"cluster"} to retain fitted clusters (models fitted with
#' \code{cluster}), or \code{"estimate"} to replicate the fitted latent effects
#' with their conditional uncertainty and new sampling error. For weight-function
#' selection models, the default displayed curve is the fitted selected
#' predictive density at the requested depth.
#'
#' @param integration_control Numerical projection settings from
#' \code{set_selection_likelihood_control()}. The stored controls apply to curves
#' unless overridden.
#'
#' @return An invisible base graphics result or a ggplot. With `as_data = TRUE`,
#' a list of the computed plot data.
#'
#' @seealso [plot.zplot_brma()], [hist.zplot_brma()], [lines.zplot_brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- bPET(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   zplot(fit)
#' }
#' }
#' @order 1
#' @rdname zplot.brma
zplot <- function(object, ...) UseMethod("zplot")

.z_control <- function(control) {
  .plot_require(is.list(control) && !anyDuplicated(names(control)) &&
                setequal(names(control), names(formals(set_selection_likelihood_control))),
                "Use integration_control from set_selection_likelihood_control().")
  do.call(set_selection_likelihood_control, control)
}

# Model and estimand in `as_zplot.brma()`.
.z_selection_target <- function(a) {
  if (!is.null(a$selection)) return(.selection_z_target(a))
  if (!.selected(a) || is.null(a$mv)) return(NULL)
  source <- if (is.null(a$mv$between)) rep("integrate", length(a$mv$terms)) else
    ifelse(seq_along(a$mv$terms) == a$mv$between, "condition", "integrate")
  list(fitted = "product", publication_groups = NULL, row_index = seq_along(a$y),
       sampling_structure = "diagonal", source_roles = setNames(source, names(a$mv$terms)))
}

# Model and estimand in `as_zplot.brma()`.
.z_design <- function(object, threshold, depth, control) {
  a <- .analysis(object)
  .plot_require(identical(a$family, "normal"), "Zplot requires normal outcomes.")
  .plot_choice(depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
  if (depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster conditioning requires a model fitted with cluster.")
  }
  control <- .z_control(control)
  .chart_number(threshold, "significance threshold", 0)
  alpha <- 2 * stats::pnorm(-threshold)
  .plot_require(alpha > 0 && alpha < 1, "Use a threshold with a two-sided probability between zero and one.")
  observed <- a$y / a$se
  .plot_require(all(is.finite(observed)), "The observed z-statistics are not finite.")
  list(significance_level = threshold, conditioning_depth = depth, integration_control = control,
       z = observed, N_significant = sum(abs(observed) > threshold), N_observed = length(observed))
}

# Model and estimand in `.chart_hist()`.
.z_thresholds <- function(a) {
  if (!"selection" %in% a$bias$kind) return(numeric())
  sort(a$bias$sign * a$bias$z[is.finite(a$bias$z)])
}

# Cluster replication fixes the fitted cluster location and generates
# a new within-cluster deviation. For the fitted estimate, conditioning
# first on the shared deviation leaves independent scalar updates. The
# variance of their conditional means supplies the remaining uncertainty.
# Model and estimand in `.z_population()`.
.z_cluster_variance <- function(a, depth) {
  tau <- .tau_draws(a)
  within <- .within(a, a$draws, tau)^2
  if (depth == "cluster") return(within)
  sampling <- a$se^2
  total <- sweep(within, 2L, sampling, "+")
  if (any(!is.finite(total) | total <= 0)) .unsupported("Unresolved cluster predictive variance")
  fraction <- rep(sampling, each = nrow(total)) / total
  between <- tau^2 * .between_share(a, a$draws)
  information <- sweep(between / total, 2L, .case_power(a), "*")
  variance <- within * fraction
  for (group in split(seq_along(a$cluster), a$cluster)) {
    precision <- 1 + rowSums(information[, group, drop = FALSE])
    variance[, group] <- variance[, group, drop = FALSE] +
      between[, group, drop = FALSE] * fraction[, group, drop = FALSE]^2 / precision
  }
  variance
}

# Model and estimand in `.z_slices()`.
.z_bin <- function(grid, side, bias, branch = NULL) {
  cuts <- bias$z[is.finite(bias$z)]
  k <- length(cuts)
  sign <- bias$sign
  reflected <- if (!is.null(branch) && !is.null(bias$reflected_by_branch)) {
    bias$reflected_by_branch[branch, ]
  } else {
    bias$reflected_flags
  }
  if (is.null(reflected)) reflected <- numeric(k)
  raw <- 1L + vapply(seq_along(grid), function(j) {
    score <- sign * grid[j]
    eq <- score == cuts
    tie <- if (side[j] != 0L) (sign * side[j] < 0L) else (reflected != 0)
    sum(score < cuts | (eq & tie))
  }, 0L)
  if (sign > 0) (k + 2L) - raw else raw
}

# Build per-draw grid weight multipliers, preserving branch-specific reflected
# cutoff ownership when multiple selection branches share a boundary with
# different inclusion conventions.
# Model and estimand in `.z_slices()`.
.z_grid_weights <- function(grid, side, bias, draws_branch, weights_mat) {
  m <- nrow(weights_mat)
  k <- length(grid)
  rbb <- bias$reflected_by_branch
  if (is.null(rbb) || is.null(draws_branch) || !any(side == 0L) || nrow(rbb) <= 1L ||
      nrow(unique(rbb)) <= 1L) {
    bin <- .z_bin(grid, side, bias)
    return(weights_mat[, bin, drop = FALSE])
  }
  out <- matrix(1, m, k)
  for (br in unique(draws_branch)) {
    idx <- which(draws_branch == br)
    bin_br <- .z_bin(grid, side, bias, branch = br)
    out[idx, ] <- weights_mat[idx, bin_br, drop = FALSE]
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian prediction on the z scale
#'
#' Provides the row laws for fitted z curves and extrapolation.
#'
#' @section Model and estimand of replicated z statistics:
#' Given one posterior row let latent effect \eqn{T_i\sim N(m_i,v_i)}.
#' Replicate \eqn{Y_i=T_i+e_i} with fresh independent marginal error
#' \eqn{e_i\sim N(0,s_i^2)}. The target is \eqn{Z_i=Y_i/s_i} at the chosen depth.
#'
#' @section Derivation:
#' 1. Marginal prediction takes `.row_scale()` squared. For unselected
#'    clusters use `.blup_draws()` and the following variance calculation.
#'    Other fitted cases use `.conditional_effect_moments()`.
#' 2. Let \eqn{h_i} and \eqn{b_i^2} be within and between variances. At
#'    cluster depth fix the cluster BLUP and use
#'    \eqn{v_i=h_i}. At estimate depth the shared standard normal has the
#'    fitted precision \eqn{q=1+\sum_{j\in g}w_j b_j^2/(h_j+s_j^2)}.
#'    At fixed cluster effect the conditional variance is \eqn{h_i f_i}
#'    with `fraction` \eqn{f_i=s_i^2/(h_i+s_i^2)}, since each repetition
#'    has its own deviation. The conditional mean has
#'    cluster loading \eqn{b_i f_i} after shrinkage. Total variance gives
#'    \deqn{v_i=h_i f_i+b_i^2 f_i^2/q.}
#' 3. The change \eqn{y=s_i z} gives \eqn{f_Z(z)=s_i f_Y(s_i z)}, hence
#'    `mu` \eqn{=m_i/s_i} and `sd` \eqn{=\sqrt{1+v_i/s_i^2}}.
#'    Store reciprocal reporting mass in `inverse` where required.
#'
#' @section What must not change:
#' The sampling variance in the replication is unpowered. The cluster
#' reference fixes the fitted mean at cluster depth.
#'
#' @section Decisions:
#' 2026-12-31-weights-repeat-estimate-effects
#'
#' @section Checks:
#' * `tests/testthat/test-zplot-conditioning.R`
#' * `tests/testthat/test-zplot.R`
#'
#' @param a Prepared analysis.
#' @param rows Posterior indices.
#' @param reference Remove regression bias.
#' @param depth Retained effects.
#' @param pre_selection Omit inverse reporting weights.
#' @return Normal means, SDs and selection factors.
#' @noRd
.z_population <- function(a, rows, reference, depth, pre_selection) {
  if (depth == "marginal") {
    mu <- .location(a)
    if (!reference) mu <- .observed_location(a, mu)
    variance <- .row_scale(a)^2
  } else if (a$multilevel && !.selected(a)) {
    component <- if (depth == "cluster") "cluster" else "all"
    mu <- .blup_draws(a, bias_adjusted = reference, component = component)
    variance <- .z_cluster_variance(a, depth)
  } else {
    moments <- .conditional_effect_moments(a, bias_adjusted = reference, depth = depth)
    mu <- moments$mean
    variance <- moments$variance
  }
  mu <- sweep(mu[rows, , drop = FALSE], 2L, a$se, "/")
  sd <- sqrt(1 + sweep(variance[rows, , drop = FALSE], 2L, a$se^2, "/"))
  .plot_require(all(is.finite(mu)) && all(is.finite(sd) & sd >= 1), "The predictive z law is not finite.")
  selection <- if (!pre_selection) .chart_weights(a, rows, TRUE)
  inverse <- matrix(1, nrow(mu), ncol(mu))
  if (!is.null(selection)) {
    for (j in which(!a$bias$exempt)) {
      dist <- .chart_selection(mu[, j], sd[, j], 1, selection$cuts, selection$weights)
      inverse[, j] <- 1 / dist$norm
    }
  }
  list(mu = mu, sd = sd, inverse = inverse, selection = selection)
}

# For conditional product selection the cluster effect is outside the
# reporting normalizer. A new cluster must be integrated after weighting.
# This projection is univariate even when many estimates share a cluster:
# the other normalized conditional laws integrate to one for every context.
# Model and estimand in `.z_cluster()`.
.z_retained <- function(a) {
  is.null(a$selection) && .selected(a) && isTRUE(a$multilevel)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Integrating selected z densities
#'
#' Supplies independent product selection curves and marginal discovery integrals.
#'
#' @section Model and estimand of a conditional reporting context:
#' For \eqn{H\sim N(0,1)} let \eqn{f_h} be the normal z density with
#' mean \eqn{m+c h} and SD \eqn{s}. Define \eqn{A(h)=\int W(z)f_h(z)\,dz}.
#' For reporting weights \eqn{W} the fitted row density is
#' \deqn{\int\phi(h) W(z) f_h(z)/A(h)\,dh.}
#' Exempt rows take \eqn{W=1}. The ordinary marginal extrapolation drops
#' the numerator weight and removes regression bias.
#'
#' @section Derivation:
#' 1. For a new cluster evaluate `BayesTools::bt_contributions()` on
#'    the model and selected draws and multiply by the design transpose.
#'    Apply the requested offset. Divide location and between SD by
#'    the SE for `center` and `outer`. Set `inner` to the square root
#'    of one plus within variance divided by sampling variance.
#' 2. At cluster depth keep the fitted cluster draw. Normalize the fresh
#'    within-cluster observation via `.chart_selection()`. At estimate
#'    depth set \eqn{k=h/(h+d)} for within variance \eqn{h} and original
#'    sampling variance \eqn{d}. For fitted center \eqn{b}, use
#'    \deqn{m=[b+k(y-b)]/\mathrm{SE},\quad c=\sqrt{k d}/\mathrm{SE},\quad s=1.}
#' 3. `C_rm_z_cluster` integrates over the outer normal. For a threshold
#'    it integrates \eqn{1/A(H)} and the two-sided normal tail divided by
#'    \eqn{A(H)}. For a grid it uses `w_grid` where requested. Other
#'    normalized product rows integrate to one given the context.
#'
#' @section What must not change:
#' Keep the normalizer inside the integral. The retained posterior cluster
#' already incorporates its observed reporting event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-zplot-conditioning.R`
#' * `tests/testthat/test-milestone7-zplot.R`
#'
#' @param a Prepared analysis.
#' @param rows Draw indices.
#' @param reference Use extrapolation.
#' @param control Integration settings.
#' @param grid,side Z coordinates and one-sided limits.
#' @param threshold Discovery cutoff.
#' @return Per-draw density grid or mass and tail integral.
#' @noRd
.z_cluster <- function(a, rows, reference, control, grid = NULL, side = NULL, threshold = NULL) {
  selection <- .chart_weights(a, rows, TRUE)
  draws <- a$draws[rows, , drop = FALSE]
  mu <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  if (!reference) mu <- .bias_shift(a, draws, mu)
  tau <- .study_scales(a, draws)
  outer_sd <- tau * sqrt(.between_share(a, draws))
  inner_sd <- .within(a, draws, tau)
  br <- if ("bias_indicator" %in% colnames(draws)) as.integer(draws[, "bias_indicator"]) else NULL
  w_grid <- if (!reference) .z_grid_weights(grid, side, a$bias, br, selection$weights)
  center <- sweep(mu, 2L, a$se, "/")
  outer <- sweep(outer_sd, 2L, a$se, "/")
  inner <- sqrt(1 + sweep(inner_sd, 2L, a$se, "/")^2)
  storage.mode(center) <- "double"
  storage.mode(outer) <- "double"
  storage.mode(inner) <- "double"
  w_sel <- selection$weights
  storage.mode(w_sel) <- "double"
  if (!is.null(w_grid)) storage.mode(w_grid) <- "double"
  res <- .Call(
    C_rm_z_cluster, center, outer, inner, as.double(selection$cuts), w_sel,
    as.logical(a$bias$exempt), if (is.null(grid)) NULL else as.double(grid),
    w_grid, if (is.null(threshold)) 0 else as.double(threshold),
    as.double(control$relative_tolerance)
  )
  if (res$fail_code == 2L) .plot_require(FALSE, "Cannot normalize a selected prediction.")
  if (res$fail_code != 0L) {
    .plot_error(sprintf("The cluster selection integral did not converge for study %d, draw %d.",
                        res$fail_study, rows[res$fail_draw]), "RoBMA_zplot_integration_error")
  }
  res$values
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Studies conducted behind the published ones
#'
#' Extrapolation of `.z_slices()` and `as_zplot.brma()` for models with a general selection plan.
#'
#' @section Model and estimand of the conducted studies:
#' Before publication \eqn{Y=C+U} with retained variation \eqn{C\sim N(m,H)}, which includes the sampling errors if
#' selection conditions on them, and integrated variation \eqn{U\sim N(0,I)}. The estimates of a publication unit \eqn{g}
#' are published together with probability \eqn{A_g(c)=E[W_g(Y)|C=c]} relative to the reference weight one. A published
#' unit with context \eqn{c} represents \eqn{1/A_g(c)} conducted ones. The intensity of z scores of the conducted
#' estimates is
#' \deqn{r_i(z)=E_C\left[\frac{f_{Z_i|C}(z)}{A_{g(i)}(C)}\right].}
#' It gives the mean mass \eqn{w=k^{-1}\sum_i\int r_i} and the discovery rate \eqn{\sum_i\int_{|z|>t}r_i/\sum_i\int r_i}
#' of each posterior draw.
#'
#' @section Derivation:
#' 1. Under product selection, estimates that share integrated variation form a unit. Under the rule "best" the unit is the
#'    publication group. A unit follows from the model and not from the values of a draw, so that a heterogeneity of zero
#'    does not split a study. The published law is normalized given \eqn{C}, so that \eqn{C} keeps its
#'    distribution \eqn{N(m,H)} among the published units.
#' 2. Exempt estimates and branches without selection have \eqn{A=1} and a normal intensity with the total variance.
#' 3. A unit of one estimate depends on \eqn{C_i\sim N(m_i,H_{ii})} only. `C_rm_z_cluster` integrates over it as in
#'    `.z_cluster()`. Without integrated variation \eqn{A} is a step function. An SD of \eqn{10^{-5}} of the retained
#'    SD gives its limit.
#' 4. For larger units `.selection_eval_block()` gives \eqn{\log A_g} at \eqn{c=m+Lu} with \eqn{LL'=H} from
#'    `.pivoted_roots()`. `.z_unit()` averages over \eqn{u}.
#'
#' @section What must not change:
#' Do not count a unit more often than its estimates are published together. Do not average over a few random
#' contexts in each draw. The ratio of two such averages is biased, also if there are many draws.
#'
#' @section Decisions:
#' `2026-12-31-zplot-describes-conducted-studies`
#'
#' @section Checks:
#' * `tests/testthat/test-zplot-conducted.R`
#'
#' @param a Prepared analysis with a selection plan.
#' @param rows Draw indices.
#' @param control Integration settings.
#' @param threshold Discovery cutoff.
#' @param grid Z coordinates, instead of the threshold.
#' @return Per-draw mass and tail integral, or the intensity on the grid.
#' @noRd
.z_conducted <- function(a, rows, control, threshold = NULL, grid = NULL) {
  batches <- .selection_batches(a, length(rows))
  if (is.null(batches)) return(.z_conducted_batch(a, rows, control, threshold, grid))
  do.call(rbind, lapply(batches, function(i) .z_conducted_batch(a, rows[i], control, threshold, grid)))
}

# Sets of eligible estimates that are published together
# Model and estimand in `.z_conducted()`.
.publication_units <- function(a, best) {
  s <- a$selection
  open <- which(!a$bias$exempt)
  if (best) return(unname(split(open, s$publication_groups[open])))
  kernels <- if (!is.null(a$mv)) a$mv$kernel else
    c(list(diag(length(a$y))), if (!is.null(a$cluster)) list(outer(a$cluster, a$cluster, "==") * 1))
  links <- if (s$sampling) diag(length(a$y)) else abs(s$known)
  links <- Reduce("+", lapply(kernels[s$integrated], abs), init = links)
  lapply(.dependency_blocks(links[open, open, drop = FALSE]), function(unit) open[unit])
}

# Does any selection branch publish several estimates together?
# Model and estimand in `.z_conducted()`.
.published_together <- function(a) {
  if (is.null(a$selection)) return(FALSE)
  rules <- unique(a$selection$best[a$bias$kind == "selection"])
  any(vapply(rules, function(best) any(lengths(.publication_units(a, best)) > 1L), logical(1)))
}

# Default number of draws for the summary and the extrapolated curve
.z_max_samples <- function(a, conditioning_depth) {
  if (conditioning_depth == "marginal" && .published_together(a)) 1000 else 10000
}

# Variances and covariances of the rows of a selection source, one row per draw
# Model and estimand in `.z_conducted()`.
.source_covariance <- function(source, first, second) {
  total <- matrix(source$fixed[cbind(first, second)], nrow(source$weights), length(second), byrow = TRUE)
  for (l in seq_along(source$kernels)) {
    root <- source$roots[[source$index[l]]]
    total <- total + source$weights[, l] * root[, first, drop = FALSE] * root[, second, drop = FALSE] *
      rep(source$kernels[[l]][cbind(first, second)], each = nrow(total))
  }
  total
}

# Model and estimand in `.z_conducted()`.
.z_conducted_batch <- function(a, rows, control, threshold, grid) {
  s <- a$selection
  k <- length(a$y)
  n <- length(rows)
  draws <- a$draws[rows, , drop = FALSE]
  mu <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  frame <- .selection_frame(a, draws, mu, .study_scales(a, draws), skip_reconstruction = TRUE)
  integrated <- frame$cov
  retained <- frame$retained_cov
  if (s$sampling) retained$fixed <- s$known
  z <- function(x) sweep(x, 2L, a$se, "/")
  law <- list(center = z(mu), outer = z(sqrt(.source_covariance(retained, seq_len(k), seq_len(k)))),
              inner = z(sqrt(.source_covariance(integrated, seq_len(k), seq_len(k)))))
  law$total <- sqrt(law$outer^2 + law$inner^2)
  law$inner <- pmax(law$inner, 1e-5 * law$total)
  selected <- a$bias$kind[draws[, "bias_indicator"]] == "selection"
  best <- s$best[draws[, "bias_indicator"]]
  weights <- .chart_weights(a, rows, TRUE)
  # Mass, tail, error variance of the mass and its covariance with the error of the tail, or the curve
  result <- matrix(0, n, if (is.null(grid)) 4L else length(grid))
  columns <- if (is.null(grid)) 1:2 else seq_along(grid)
  gaussian <- matrix(TRUE, n, k)
  for (rule in c(FALSE, TRUE)) {
    at <- which(selected & best == rule)
    if (!length(at)) next
    gaussian[at, !a$bias$exempt] <- FALSE
    units <- .publication_units(a, rule)
    single <- unlist(units[lengths(units) == 1L])
    if (length(single)) {
      part <- function(x) x[at, single, drop = FALSE]
      value <- .Call(C_rm_z_cluster, part(law$center), part(law$outer), part(law$inner), as.double(weights$cuts),
                     weights$weights[at, , drop = FALSE], logical(length(single)), if (!is.null(grid)) as.double(grid), NULL,
                     if (is.null(threshold)) 0 else as.double(threshold), as.double(control$relative_tolerance))
      if (value$fail_code) .z_conducted_error(single[value$fail_study], rows[at[value$fail_draw]])
      result[at, columns] <- result[at, columns] + value$values * length(single)
    }
    for (unit in units[lengths(units) > 1L]) {
      result[at, ] <- result[at, ] + .z_unit(a, draws, at, unit, .bias_shift(a, draws, mu), integrated, retained, law,
                                             control, threshold, grid, rows)
    }
  }
  for (j in seq_len(k)) {
    at <- which(gaussian[, j])
    if (!length(at)) next
    result[at, columns] <- result[at, columns] + .z_gaussian(law$center[at, j], law$total[at, j], threshold, grid)
  }
  # The mean of tail / mass over their errors differs from the ratio of their means.
  if (is.null(grid)) result[, 2L] <- result[, 2L] * (1 - result[, 3L] / result[, 1L]^2) + result[, 4L] / result[, 1L]
  result[, columns, drop = FALSE] / k
}

# Mass and tail probability, or density, of a normal z score
# Model and estimand in `.z_conducted()`.
.z_gaussian <- function(center, sd, threshold, grid) {
  if (!is.null(grid)) return(stats::dnorm(outer(-center, grid, "+") / sd) / sd)
  cbind(1, stats::pnorm(-threshold, center, sd) + stats::pnorm(threshold, center, sd, lower.tail = FALSE), deparse.level = 0L)
}

.z_conducted_error <- function(study, draw) {
  .plot_error(sprintf(paste("The number of studies conducted for estimate %d is infinite or depends on extreme random effects at draw %d.",
                            "This happens if estimates with a weight of zero have retained random effects or sampling errors",
                            "that vary much. Use a positive weight, or zplot(fit) for the fitted curve."), study, draw),
              "RoBMA_zplot_integration_error")
}

# Points `index` of an additive sequence of standard normal vectors with `rank` dimensions. Every draw continues
# the sequence at another position, so that the errors of the draws are unrelated. They average out if the number of
# points does not depend on the values at these points.
# Model and estimand in `.z_unit()`.
.normal_points <- function(rank, index, start) {
  # The powers of the root of x^(rank + 1) = x + 1 fill the unit cube evenly.
  ratio <- stats::uniroot(function(x) x^(rank + 1L) - x - 1, c(1, 2), tol = 1e-14)$root
  points <- (.5 + outer(index + 2^14 * (start %% 2^20), ratio^-seq_len(rank))) %% 1
  stats::qnorm(pmin(pmax(points, 1e-15), 1 - 1e-15))
}

# Smallest retained variation u that moves all estimates of a unit into the interval with the smallest weight
# `center` and `slope` give the z scores center + slope u. Cyclic projections solve the quadratic program.
# Six of the SDs `inner` are the distance to the cutoff of an interval without another bound.
# Model and estimand in `.z_unit()`.
.least_published <- function(center, slope, cuts, weights, inner) {
  n <- nrow(center)
  bin <- last <- max.col(-weights, ties.method = "first")
  # Adjacent intervals with the same weight are one interval.
  for (step in seq_len(ncol(weights) - 1L)) {
    following <- pmin(last + 1L, ncol(weights))
    last <- ifelse(weights[cbind(seq_len(n), following)] == weights[cbind(seq_len(n), bin)], following, last)
  }
  bounds <- cbind(c(Inf, -cuts)[bin], c(cuts, Inf)[last])
  open <- !is.finite(rowSums(bounds))
  m <- ncol(center)
  u <- matrix(0, n, dim(slope)[3L])
  size <- apply(slope^2, c(1L, 2L), sum)
  multiplier <- array(0, c(n, m, 2L))
  for (step in seq_len(50L)) for (j in seq_len(m)) for (side in 1:2) {
    a <- c(-1, 1)[side] * matrix(slope[, j, ], n)
    excess <- (rowSums(a * u) + c(-1, 1)[side] * center[, j] - bounds[, side] + 6 * open * inner[, j]) / size[, j]
    excess[size[, j] == 0] <- 0
    change <- pmax(excess, -multiplier[, j, side])
    multiplier[, j, side] <- multiplier[, j, side] + change
    u <- u - change * a
  }
  u * pmin(1, 10 / pmax(sqrt(rowSums(u^2)), 1e-10))
}

# Growth of the inverse publication probability in the retained variation u, relative to exp(u^2 / 2). It is zero if
# all estimates far from the cutoffs can be published, and the number of conducted studies is infinite above one.
# Bounds of it are sufficient below `limit`.
# Model and estimand in `.z_unit()`.
.conducted_growth <- function(weights, best, root, covariance, limit) {
  n <- nrow(weights)
  m <- ncol(covariance)
  zero <- cbind(weights[, 1L] == 0, weights[, ncol(weights)] == 0)
  growth <- numeric(n)
  for (d in which(rowSums(zero) > 0)) {
    L <- matrix(root[d, , ], m)
    inner <- matrix(covariance[d, , ], m)
    # Integrated effects that are equal for all estimates give a singular covariance.
    # Without integrated variation the growth is infinite, here very large.
    diag(inner) <- diag(inner) + 1e-8 * max(diag(inner), 1e-4 * rowSums(L^2))
    if (best) {
      scaled <- L / sqrt(diag(inner))
      growth[d] <- min(rowSums(scaled^2))
      if (growth[d] >= limit && !all(zero[d, ])) {
        # Smallest squared length of an average of the rows, by the pairwise Frank-Wolfe algorithm
        products <- tcrossprod(scaled)
        share <- rep(1 / m, m)
        for (step in seq_len(1000L)) {
          slope <- drop(products %*% share)
          to <- which.min(slope)
          from <- which.max(ifelse(share > 0, slope, -Inf))
          if (sum(share * slope) - slope[to] < 1e-8) break
          size <- (slope[from] - slope[to]) / (products[to, to] + products[from, from] - 2 * products[to, from])
          size <- min(share[from], size)
          share[c(to, from)] <- c(share[to] + size, if (size == share[from]) 0 else share[from] - size)
        }
        growth[d] <- sum(share * products %*% share)
      }
    } else {
      largest <- function(rows) {
        half <- backsolve(chol(inner[rows, rows, drop = FALSE]), diag(length(rows)))
        e <- eigen(crossprod(crossprod(L[rows, , drop = FALSE], half)), symmetric = TRUE)
        list(value = e$values[1L], vector = half %*% e$vectors[, 1L])
      }
      growth[d] <- largest(seq_len(m))$value
      if (growth[d] >= limit && !all(zero[d, ]) && m <= 8L) {
        # The largest ratio of the variances of a sum with nonnegative coefficients is an eigenvalue of a subset.
        growth[d] <- 0
        for (subset in seq_len(2^m - 1)) {
          top <- largest(which(bitwAnd(subset, 2^(seq_len(m) - 1L)) > 0))
          if (all(top$vector > -1e-8) || all(top$vector < 1e-8)) growth[d] <- max(growth[d], top$value)
        }
      }
    }
  }
  growth
}

# Mass of standard normal intervals, accurate in both tails
# Model and estimand in `.z_unit()`.
.normal_mass <- function(lower, upper) {
  right <- lower > 0
  value <- stats::pnorm(ifelse(right, -lower, upper)) - stats::pnorm(ifelse(right, -upper, lower))
  pmax(value, 0)
}

# Standard normal values at the shares `p` of the mass of intervals
# Model and estimand in `.z_unit()`.
.normal_within <- function(p, lower, upper) {
  right <- lower > 0
  from <- stats::pnorm(ifelse(right, -upper, lower))
  to <- stats::pnorm(ifelse(right, -lower, upper))
  x <- stats::qnorm(from + ifelse(right, 1 - p, p) * (to - from)) * ifelse(right, -1, 1)
  pmin(pmax(x, lower), upper)
}

# Loadings of one common factor of covariance matrices, by a principal factor with iterated communalities
# The remaining covariance is positive semidefinite. `size` bounds the entries of the original covariances.
# Model and estimand in `.z_unit()`.
.common_factor <- function(covariance, size) {
  n <- dim(covariance)[1L]
  m <- dim(covariance)[2L]
  draws <- rep(seq_len(n), m)
  column <- function(j) matrix(covariance[cbind(draws, rep(seq_len(m), each = n), rep(j, m))], n)
  variance <- matrix(covariance[cbind(draws, rep(seq_len(m), each = n), rep(seq_len(m), each = n))], n)
  other <- covariance
  for (j in seq_len(m)) other[, j, j] <- 0
  # Start with the estimate that has the largest covariances
  first <- max.col(matrix(rowSums(matrix(aperm(other, c(1L, 3L, 2L)), n * m)^2), n), ties.method = "first")
  at <- cbind(seq_len(n), first)
  loading <- column(first)
  loading[at] <- 0
  loading[at] <- apply(abs(loading), 1L, max)
  for (step in seq_len(50L)) {
    product <- loading * loading^2
    for (j in seq_len(m)) product <- product + matrix(other[, , j], n) * loading[, j]
    squared <- rowSums(product * loading)
    loading <- product * ifelse(squared > 0, 1 / sqrt(abs(squared)), 0)
  }
  # Coordinates of the loadings in the root of the covariance, with a length below one
  root <- .pivoted_roots(variance, column, size)
  coordinate <- matrix(0, n, m)
  for (l in seq_len(m)) {
    pivot <- max.col(abs(matrix(root[, , l], n)), ties.method = "first")
    entry <- function(k) root[cbind(seq_len(n), pivot, k)]
    value <- loading[cbind(seq_len(n), pivot)]
    for (i in seq_len(l - 1L)) value <- value - entry(i) * coordinate[, i]
    coordinate[, l] <- ifelse(entry(l) == 0, 0, value / entry(l))
  }
  coordinate <- coordinate * pmin(1, (1 - 1e-9) / pmax(sqrt(rowSums(coordinate^2)), 1e-300))
  loading <- matrix(0, n, m)
  for (l in seq_len(m)) loading <- loading + matrix(root[, , l], n) * coordinate[, l]
  loading
}

# Parts of covariance matrices that are due to common factors
# A draw gets another factor while covariances above .05 remain, relative to the SDs of the two z scores. The
# result has one element for the draws with the same number of factors and remaining dimensions, with the loadings of the
# factors, the SDs that remain after each factor, and the root of the remaining covariance.
# Model and estimand in `.z_unit()`.
.common_factors <- function(covariance, inner) {
  n <- dim(covariance)[1L]
  m <- dim(covariance)[2L]
  diagonal <- function() {
    matrix(covariance[cbind(rep(seq_len(n), m), rep(seq_len(m), each = n), rep(seq_len(m), each = n))], n)
  }
  size <- apply(diagonal(), 1L, max)
  sd <- sqrt(diagonal() + inner^2)
  factors <- list()
  count <- integer(n)
  for (k in seq_len(min(m, 6L))) {
    other <- abs(covariance)
    for (j in seq_len(m)) {
      other[, , j] <- other[, , j] / (sd * sd[, j])
      other[, j, j] <- 0
    }
    open <- which(count == k - 1L & (k == 1L | apply(other, 1L, max) >= .05))
    if (!length(open)) break
    count[open] <- k
    loading <- matrix(0, n, m)
    loading[open, ] <- .common_factor(covariance[open, , , drop = FALSE], size[open])
    for (j in seq_len(m)) covariance[, , j] <- covariance[, , j] - loading * loading[, j]
    factors[[k]] <- list(loading = loading, sd = sqrt(pmax(diagonal(), 0)))
  }
  root <- .pivoted_roots(pmax(diagonal(), 0), function(j) {
    matrix(covariance[cbind(rep(seq_len(n), m), rep(seq_len(m), each = n), rep(j, m))], n)
  }, size)
  rank <- rowSums(apply(root != 0, c(1L, 3L), any))
  lapply(unname(split(seq_len(n), list(count, rank), drop = TRUE)), function(draws) {
    list(draws = draws, root = root[draws, , seq_len(rank[draws[1L]]), drop = FALSE],
         factors = lapply(factors[seq_len(count[draws[1L]])], function(x) lapply(x, function(value) value[draws, , drop = FALSE])))
  })
}

# Proposal of z scores for products of publication probabilities
# The normal density of each common factor and then of each remaining coordinate is multiplied by step functions that
# approximate the inverse publication probabilities of the single estimates. The result for the covariances of the draws
# `active` is a function of the centers, and its result returns point q of the sequence with its importance weights.
# Model and estimand in `.z_unit()`.
.product_proposal <- function(weights, cuts, inner) {
  n <- nrow(inner)
  m <- ncol(inner)
  offsets <- c(-8, -6, -4.5, -3.5, -3, -2.5, -2, -1.5, -1, -.5, 0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4.5, 6, 8)
  size <- length(offsets) * length(cuts)
  breaks <- array(0, c(n, m, size + 2L))
  height <- array(0, c(n, m, size + 1L))
  bounds <- c(-Inf, cuts, Inf)
  for (j in seq_len(m)) {
    b <- outer(inner[, j], offsets) %x% matrix(1, 1L, length(cuts)) + rep(rep(cuts, length(offsets)), each = n)
    b <- matrix(b[order(row(b), b)], n, byrow = TRUE)
    middle <- (cbind(b[, 1L] - inner[, j], b) + cbind(b, b[, size] + inner[, j])) / 2
    probability <- 0
    for (l in seq_len(ncol(weights))) {
      probability <- probability + weights[, l] * .normal_mass((bounds[l] - middle) / inner[, j], (bounds[l + 1L] - middle) / inner[, j])
    }
    breaks[, j, ] <- cbind(-Inf, b, Inf)
    height[, j, ] <- 1 / pmax(probability, 1e-300)
  }
  sampler <- function(common, active) {
    count <- length(active)
    rows <- seq_len(count)
    pick <- function(x, j) {
      cells <- dim(x)[3L]
      matrix(x[cbind(rep(active, cells), rep(j, cells), rep(seq_len(cells), each = count))], count)
    }
    nodes <- seq(-8, 8)
    from <- matrix(rep(c(-Inf, nodes[-c(1L, length(nodes))]), each = count), count)
    to <- matrix(rep(c(nodes[-c(1L, length(nodes))], Inf), each = count), count)
    # Logarithms of the average heights of an estimate for 33 centers of its z score, constant beyond them
    averages <- lapply(common$factors, function(factor) {
      lapply(which(colSums(abs(factor$loading)) > 0), function(j) {
        b <- pick(breaks, rep(j, count))
        h <- pick(height, rep(j, count))
        sd <- pmax(factor$sd[, j], 1e-10)
        range <- 8 * sqrt(factor$sd[, j]^2 + inner[active, j]^2)
        start <- min(cuts) - range
        step <- (max(cuts) - min(cuts) + 2 * range) / 32
        value <- vapply(0:32, function(l) {
          x <- (b - start - l * step) / sd
          log(rowSums(h * .normal_mass(x[, -ncol(x), drop = FALSE], x[, -1L, drop = FALSE])))
        }, numeric(count))
        list(j = j, start = start, step = step, value = matrix(value, count))
      })
    })
    # Cells of factor k given the z scores. The product of the average heights is log-linear between the nodes.
    cells_of <- function(z, k) {
      average <- matrix(0, count, length(nodes))
      for (x in averages[[k]]) {
        at <- (z[, x$j] - x$start + outer(common$factors[[k]]$loading[, x$j], nodes)) / x$step
        at <- pmin(pmax(at, 0), 32)
        cell <- pmin(floor(at), 31)
        index <- rows + count * cell
        average <- average + x$value[index] + (at - cell) * (x$value[index + count] - x$value[index])
      }
      slope <- average[, -1L, drop = FALSE] - average[, -length(nodes), drop = FALSE]
      level <- average[, -1L, drop = FALSE] - slope * rep(nodes[-1L], each = count)
      shift <- apply(level + slope^2 / 2, 1L, max)
      list(slope = slope, level = level, shift = shift,
           mass = exp(level + slope^2 / 2 - shift) * .normal_mass(from - slope, to - slope))
    }
    # Cell and share within the cell of a uniform variable
    choose <- function(p, mass) {
      total <- rowSums(mass)
      # Extreme units without a finite mass get no finite weight.
      total[!is.finite(total) | total <= 0] <- NaN
      target <- p * total
      cell <- rep(1L, count)
      before <- sum <- numeric(count)
      for (b in seq_len(ncol(mass) - 1L)) {
        sum <- sum + mass[, b]
        after <- which(sum < target)
        cell[after] <- b + 1L
        before[after] <- sum[after]
      }
      cell <- cbind(rows, cell)
      list(cell = cell, share = pmin(pmax((target - before) / mass[cell], 0), 1), total = total)
    }
    function(center) {
      first <- cells_of(center, 1L)
      function(points) {
        z <- center
        log_weight <- 0
        for (k in seq_along(common$factors)) {
          cells <- if (k == 1L) first else cells_of(z, k)
          chosen <- choose(points[, k], cells$mass)
          slope <- cells$slope[chosen$cell]
          u <- .normal_within(chosen$share, from[chosen$cell] - slope, to[chosen$cell] - slope) + slope
          log_weight <- log_weight + log(chosen$total) + cells$shift - cells$level[chosen$cell] - slope * u
          z <- z + common$factors[[k]]$loading * u
        }
        for (l in seq_len(dim(common$root)[3L])) {
          column <- matrix(common$root[, , l], count)
          j <- max.col(abs(column), ties.method = "first")
          sd <- column[cbind(rows, j)]
          used <- sd != 0
          x <- (pick(breaks, j) - z[cbind(rows, j)]) / ifelse(used, abs(sd), 1)
          left <- x[, -ncol(x), drop = FALSE]
          right <- x[, -1L, drop = FALSE]
          h <- pick(height, j)
          chosen <- choose(points[, length(common$factors) + l], h * .normal_mass(left, right))
          u <- .normal_within(chosen$share, left[chosen$cell], right[chosen$cell])
          log_weight <- log_weight + ifelse(used, log(chosen$total) - log(h[chosen$cell]), 0)
          z <- z + column * ifelse(used, u * sign(sd), 0)
        }
        list(center = z, w = exp(log_weight))
      }
    }
  }
  function(covariance, active, start) {
    groups <- .common_factors(covariance, inner[active, , drop = FALSE])
    samplers <- lapply(groups, function(x) sampler(x, active[x$draws]))
    function(center) {
      samplers <- Map(function(x, sampler) sampler(center[x$draws, , drop = FALSE]), groups, samplers)
      function(q) {
        value <- list(center = center, w = numeric(length(active)))
        for (i in seq_along(groups)) {
          x <- groups[[i]]
          point <- .normal_points(length(x$factors) + dim(x$root)[3L], q, start[active[x$draws]])
          part <- samplers[[i]](stats::pnorm(point))
          value$center[x$draws, ] <- part$center
          value$w[x$draws] <- part$w
        }
        value
      }
    }
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conducted estimates of one publication unit
#'
#' Integrates the inverse publication probability of `.z_conducted()` over the retained variation.
#'
#' @section Model and estimand of a publication unit:
#' For the unit \eqn{g} with \eqn{C=m+Lu} and \eqn{u\sim N(0,I_r)} the function returns
#' \eqn{\sum_{i\in g}E_u[h_i(C)/A_g(C)]}. Here \eqn{h_i} is one and the two-sided tail probability of \eqn{Z_i} given
#' \eqn{C}, or its density on a grid.
#'
#' @section Derivation:
#' 1. Without retained variation there is one point. With one dimension the trapezoidal rule converges geometrically.
#'    It halves the step until the mass and tail change by less than the relative tolerance, and until the
#'    step in \eqn{C_i} is at most 1.5 SDs of \eqn{Z_i} given \eqn{C}, so that the density is smooth, but at most seven
#'    times (three times in two dimensions). The range covers
#'    \eqn{\phi(u)/A}, because \eqn{A} is at least the product of the smallest weights.
#'    Two dimensions use the same rule on a square grid within a circle if all \eqn{Z_i} given \eqn{C} have an SD of at
#'    least .5. The radius covers all points at which \eqn{\phi(u)/A} exceeds \eqn{e^{-13}} of its maximum in eight directions.
#' 2. The other units use at least 128 (products) or 512 points of an additive sequence, and up to 4096 if necessary. \eqn{1/A} is large in rare
#'    contexts without significant estimates. The points therefore have another density with importance weights.
#'    Under product selection \eqn{A\approx\prod_i\tilde A_i(C_i)}, where \eqn{\tilde A_i} is a step function close to the
#'    publication probability of one estimate. `.common_factors()` writes \eqn{H=\sum_k\lambda_k\lambda_k'+R} with a
#'    triangular root of \eqn{R}. It adds up to six factors while \eqn{|R_{ij}|} exceeds .05 of the product of the SDs of
#'    \eqn{Z_i} and \eqn{Z_j}. The factors \eqn{v_k} are drawn first and in turn from densities
#'    proportional to \eqn{\phi(v_k)\prod_iE[1/\tilde A_i(C_i)|v_1,\dots,v_k]}, with the logarithm of the product interpolated
#'    between 17 values of \eqn{v_k}. Then the coordinates of \eqn{R} are drawn in turn from densities proportional to
#'    \eqn{\phi(u_l)/\tilde A_{i(l)}(C_{i(l)})}. The weight is the product of the inverse factors and normalizing constants.
#'    It varies little if the estimates are almost independent given the factors, and it corrects any other density.
#'    For the best result half of the points have the density \eqn{\phi(u-u^*)}. Here \eqn{u^*} is the largest value of
#'    \eqn{\phi(u)/A} on the line to the smallest \eqn{u} that moves all \eqn{C_i} into the interval with the smallest weight,
#'    and the weight is \eqn{2\phi(u)/\{\phi(u)+\phi(u-u^*)\}\le 2}.
#'    The variance of the mass and tail, and of the mass of step 3, at 64 unrelated points gives the number of points of a draw,
#'    for a relative error of random points of 20 times the tolerance. The EDR of a draw is a ratio \eqn{T/M}, so that
#'    errors of its terms bias also the average over the draws. For the best result
#'    \eqn{T(1-\mathrm{Var}(M)/M^2)+\mathrm{Cov}(T,M)/M} replaces the tail, the correction of second order, with the variance
#'    and covariance from two halves of the points. Both are reduced if the relative variance exceeds .25, so that the EDR stays
#'    between zero and one. Without other points, draws whose points agree by chance would stop
#'    early and bias the average over the draws. Every draw uses another part of the sequence, so that
#'    most of the errors average out over the draws.
#' 3. If selection conditions on the sampling errors, \eqn{Z_i} given \eqn{C} can have a small SD \eqn{s_i}. For the density,
#'    for the best result, and for the tail of products whose mass or tail varies too much over 64 pilot points, use
#'    \eqn{E_u[h_i(C)/A(C)]=f_{Z_i}(z)E[1/A(C)|Z_i=z]}. For products the proposal of step 2 is applied to
#'    the normal distribution of \eqn{C} given \eqn{Z_i=z}, with two or more points \eqn{z} in each interval of
#'    discoveries with a constant publication weight. For the best result a draw of \eqn{u} given \eqn{Z_i=z} is
#'    \eqn{u_0+L_i'(z-m_i-L_iu_0-s_ie_0)/(L_iL_i'+s_i^2)} with independent normal \eqn{u_0,e_0}. Half of the \eqn{u_0} are
#'    shifted by the part of \eqn{u^*} orthogonal to \eqn{L_i}. The mass is then the sum of
#'    \eqn{P(Z_i\in B)E[1/A(C)|Z_i\in B]} for \eqn{B} inside and outside of the discovery thresholds, and the tail is the
#'    second term. The EDR is therefore a proportion.
#' 4. A weight of zero for estimates far below the cutoffs gives \eqn{1/A} that grows as \eqn{\exp(\rho u^2/2)}. Here
#'    \eqn{\rho} is the largest squared distance to a publishable result over the directions \eqn{|d|=1} of \eqn{u}, relative to
#'    the integrated covariance \eqn{\Sigma}. For the best result it is
#'    \eqn{\max_d\min_i(L_id)^2/\Sigma_{ii}} with all \eqn{L_id<0}, or
#'    \eqn{\min_\lambda|\sum_i\lambda_iL_i/\Sigma_{ii}^{1/2}|^2} over averages of the rows. For products it is \eqn{\max_{\mu\ge0}\mu'LL'\mu/\mu'\Sigma\mu}. The integral is infinite
#'    above \eqn{\rho=1}, and extreme contexts determine it shortly before. The limits of the calculation are .9 in
#'    one dimension and .5, where \eqn{1/A} has a finite variance, in more. Products of more than eight estimates use the
#'    largest eigenvalue, which is an upper bound.
#'
#' @section What must not change:
#' The points of a draw depend on its index and not on the other draws of the batch.
#'
#' @section Decisions:
#' `2026-12-31-zplot-describes-conducted-studies`
#'
#' @section Checks:
#' * `tests/testthat/test-zplot-conducted.R`
#'
#' @param a Prepared analysis.
#' @param draws Posterior draws of the batch.
#' @param at Draws with this selection rule.
#' @param unit Estimates of the unit.
#' @param location Biased location of each draw.
#' @param integrated,retained Covariance sources.
#' @param law Centers and SDs of the z scores.
#' @param control Integration settings.
#' @param threshold,grid Discovery cutoff or z coordinates.
#' @param rows Draw indices for messages.
#' @return One row per element of `at`, summed over the unit.
#' @noRd
.z_unit <- function(a, draws, at, unit, location, integrated, retained, law, control, threshold, grid, rows) {
  n <- length(at)
  m <- length(unit)
  part <- function(x) x[at, unit, drop = FALSE]
  law <- lapply(law, part)
  source <- retained
  source$weights <- source$weights[at, , drop = FALSE]
  source$roots <- lapply(source$roots, function(x) x[at, , drop = FALSE])
  root <- .pivoted_roots(.source_covariance(source, unit, unit), function(pivot) {
    vapply(seq_len(m), function(j) {
      value <- numeric(n)
      for (i in unique(pivot)) value[pivot == i] <- .source_covariance(source, unit[i], unit[j])[pivot == i]
      value
    }, numeric(n))
  })
  # Draws without some of the retained variation have fewer dimensions. Two dimensions have another method for narrow z scores.
  ranks <- rowSums(apply(root != 0, c(1L, 3L), any))
  narrow <- rowSums(law$inner < .5) > 0
  result <- matrix(0, n, if (is.null(grid)) 4L else length(grid))
  for (draw in split(seq_len(n), list(ranks, narrow), drop = TRUE)) {
    rank <- ranks[draw[1L]]
    result[draw, ] <- .z_unit_rank(a, draws, at[draw], unit, location, integrated, root[draw, , seq_len(rank), drop = FALSE],
                                   lapply(law, function(x) x[draw, , drop = FALSE]), control, threshold, grid, rows)
  }
  result
}

# Draws of `.z_unit()` with the same number of retained dimensions
# Model and estimand in `.z_unit()`.
.z_unit_rank <- function(a, draws, at, unit, location, integrated, root, law, control, threshold, grid, rows) {
  n <- length(at)
  m <- length(unit)
  rank <- dim(root)[3L]
  se <- a$se[unit]
  start <- rows[at] + 7919 * unit[1L]
  cutoff <- if (is.null(threshold)) stats::qnorm(.975) else threshold
  if (rank) {
    # A less accurate probability is sufficient at one point of the rule.
    control$relative_tolerance <- 4 * control$relative_tolerance
    control$points_per_scramble <- max(1, ceiling(control$points_per_scramble / 8))
  }
  selection <- .chart_weights(a, rows[at], TRUE)
  weights <- selection$weights
  best <- a$selection$best[draws[at[1L], "bias_indicator"]]
  growth <- numeric(n)
  covariance <- vapply(seq_len(m), function(j) .source_covariance(integrated, unit, rep(unit[j], m))[at, , drop = FALSE], matrix(0, n, m))
  dim(covariance) <- c(n, m, m)
  if (rank) {
    limit <- if (rank == 1L) .9 else .5
    growth <- .conducted_growth(weights, best, root, covariance, limit)
    if (any(growth >= limit)) .z_conducted_error(unit[1L], rows[at[which(growth >= limit)[1L]]])
  }
  # Centers and roots of the z scores
  root <- root / rep(se, each = n)
  origin <- sweep(location[at, unit, drop = FALSE], 2L, se, "/")
  move <- function(u, active) {
    shift <- matrix(0, length(active), m)
    for (l in seq_len(rank)) shift <- shift + matrix(root[active, , l], length(active)) * u[, l]
    shift
  }
  # Inverse publication probabilities if the z scores are `shift` from their centers
  evaluate <- function(shift, active) {
    location[at[active], unit] <- location[at[active], unit, drop = FALSE] + sweep(shift, 2L, se, "*")
    exp(-.selection_eval_block(a, draws, unit, at[active], location, integrated, TRUE, control = control))
  }
  narrow <- rank > 0L & law$inner < .5
  method <- if (rank == 0L) "point" else if (rank == 1L || rank == 2L && !any(narrow)) "grid" else if (best) "shift" else "product"
  # A square grid is much more accurate than its change after halving the step, and the points of a sequence than random ones.
  tolerance <- control$relative_tolerance / 4 * if (method %in% c("shift", "product")) 20 else if (rank == 2L) 8 else 1
  if (method == "shift") {
    # The most important context on the way to contexts in which no estimate is published
    rare <- .least_published(origin, root, selection$cuts, weights, law$inner)
    size <- rowSums(rare^2) / 2
    value <- vapply(0:12 / 12, function(x) log(evaluate(move(x * rare, seq_len(n)), seq_len(n))) - x^2 * size, numeric(n))
    rare <- rare * (max.col(matrix(value, n), ties.method = "first") - 1) / 12
  }
  if (method == "product") {
    proposal <- .product_proposal(weights, selection$cuts, law$inner)
    variation <- array(0, c(n, m, m))
    for (j in seq_len(m)) for (l in seq_len(rank)) variation[, , j] <- variation[, , j] + matrix(root[, , l], n) * root[, j, l]
  }
  # Half of the points are shifted by `moved` and all have the importance weight `w`.
  mixture <- function(u, moved, q) {
    u <- u + if (q %% 2) 0 else moved
    list(u = u, w = 2 / (1 + exp(rowSums(u * moved) - rowSums(moved^2) / 2)))
  }
  # The average given the z score `z(p)` of estimate j, where p is an additional uniform variable
  given <- function(j, active, index, start) {
    slope <- matrix(root[active, j, ], length(active))
    total <- law$total[active, j]
    if (method == "product") {
      # Retained variation that remains given the z score
      loading <- matrix(variation[active, , j], length(active)) / total
      remaining <- variation[active, , , drop = FALSE]
      for (i in seq_len(m)) remaining[, , i] <- remaining[, , i] - loading * loading[, i]
      propose <- proposal(remaining, active, start)
      return(function(z) {
        center <- origin[active, , drop = FALSE] + loading * ((z(NULL) - origin[active, j]) / total)
        sampler <- propose(center)
        sum <- 0
        for (q in index) {
          p <- sampler(q)
          sum <- sum + p$w * evaluate(p$center - origin[active, , drop = FALSE], active)
        }
        sum / length(index)
      })
    }
    moved <- if (method == "shift") rare[active, , drop = FALSE] else matrix(0, length(active), rank)
    moved <- moved - slope * (rowSums(slope * moved) / pmax(rowSums(slope^2), 1e-300))
    function(z) {
      sum <- 0
      for (q in index) {
        point <- .normal_points(rank + 2L, q, start[active])
        mixed <- mixture(point[, seq_len(rank), drop = FALSE], moved, q)
        residual <- z(stats::pnorm(point[, rank + 2L])) - origin[active, j] - rowSums(slope * mixed$u) -
          law$inner[active, j] * point[, rank + 1L]
        sum <- sum + mixed$w * evaluate(move(mixed$u + slope * (residual / total^2), active), active)
      }
      sum / length(index)
    }
  }
  # The range of the grid is 10 in one dimension and 8 in two dimensions, relative to `stretch`.
  stretch <- rep(1, n)
  if (method == "grid" && rank == 1L) {
    floor <- m * log(pmax(apply(weights, 1L, min), 1e-300))
    stretch <- ifelse(growth > 0, 1 / sqrt(1 - growth), pmax(1, sqrt(2 * (23 - floor)) / 10))
  } else if (method == "grid") {
    # Distance beyond which the integrand is negligible in eight directions
    distance <- seq(0, 10, by = 2)
    value <- matrix(-Inf, n, length(distance))
    for (angle in seq_len(8) * pi / 4) for (l in seq_along(distance)) {
      u <- matrix(distance[l] * c(cos(angle), sin(angle)), n, 2L, byrow = TRUE)
      value[, l] <- pmax(value[, l], log(evaluate(move(u, seq_len(n)), seq_len(n))) - distance[l]^2 / 2)
    }
    relevant <- value > apply(value, 1L, max) - 13
    stretch <- pmax(5.2, distance[max.col(relevant * 1, ties.method = "last")] + 1.5) / 8
  }
  spread <- apply(law$outer / law$inner, 1L, max)
  first <- if (rank == 1L) 1 else 1.1
  # Densities of narrow z scores are computed given the z score. Tail probabilities of products need this only if they are small.
  conditional <- narrow & (!is.null(grid) || method == "shift")
  # Rare discoveries of products are also computed given the z score
  apart <- matrix(FALSE, n, m)
  base <- if (method == "product") 64 else 256
  # Mass and tail of the estimates with narrow z scores, each from its distribution within and beyond the thresholds
  split <- function(active, index, start) {
    value <- list(mass = numeric(length(active)), tail = numeric(length(active)))
    for (j in which(colSums(conditional[active, , drop = FALSE]) > 0L)) {
      at <- conditional[active, j]
      i <- active[at]
      center <- law$center[i, j]
      total <- law$total[i, j]
      lower <- stats::pnorm(-cutoff, center, total)
      upper <- stats::pnorm(cutoff, center, total, lower.tail = FALSE)
      # Quantiles of a z score beyond the thresholds
      outside <- function(p) {
        p <- p * (lower + upper)
        center + total * ifelse(p < lower, stats::qnorm(pmin(p, lower)), -stats::qnorm(pmax(lower + upper - p, 0)))
      }
      inside <- function(p) pmin(pmax(stats::qnorm(lower + p * (1 - lower - upper), center, total), -cutoff), cutoff)
      average <- given(j, i, index, start)
      tail <- (lower + upper) * average(outside)
      value$tail[at] <- value$tail[at] + tail
      value$mass[at] <- value$mass[at] + tail + (1 - lower - upper) * average(inside)
    }
    value
  }
  # Relative variance of the values of 64 points, the largest possible one if all of them are zero
  relative_variance <- function(x) {
    top <- apply(x, 1L, max)
    ifelse(top == 0, 63, 64 * rowSums((x / top)^2) / rowSums(x / top)^2 - 1)
  }
  level_of <- function(level, active, pilot = FALSE) {
    size <- length(active)
    # Any other index of an additive sequence shifts its points by a constant. The pilot has unrelated points.
    if (pilot) start <- (7919 * start) %% 2^20
    step <- first * 2^-max(0L, level - 1L)
    shifted <- function(u, w) list(center = origin[active, , drop = FALSE] + move(u, active), w = w)
    if (method == "point") {
      count <- 1L
      rule <- function(q) list(center = origin[active, , drop = FALSE], w = rep(1, size))
    } else if (method == "grid" && rank == 1L) {
      offset <- as.numeric(stats::pnorm(.normal_points(1L, 0, start[active])))
      nodes <- step * (seq(-ceiling(10 / step), ceiling(10 / step) - 1) + if (level) .5 else 0)
      count <- length(nodes)
      rule <- function(q) {
        u <- stretch[active] * (nodes[q] + offset)
        shifted(matrix(u), step * stretch[active] * stats::dnorm(u))
      }
    } else if (method == "grid") {
      offset <- first * stats::pnorm(.normal_points(2L, 0, start[active]))
      if (level) step <- step / 2
      axis <- seq(-ceiling(9 / step), ceiling(9 / step))
      nodes <- as.matrix(expand.grid(axis, axis))
      if (level) nodes <- nodes[rowSums(nodes %% 2) > 0, , drop = FALSE]
      nodes <- step * nodes[rowSums((step * nodes + first / 2)^2) < 8.5^2, , drop = FALSE]
      count <- nrow(nodes)
      rule <- function(q) {
        u <- stretch[active] * (offset + rep(nodes[q, ], each = size))
        shifted(u, (step * stretch[active])^2 * stats::dnorm(u[, 1L]) * stats::dnorm(u[, 2L]) * if (level) 4 / 3 else 1)
      }
    } else {
      count <- base * 2^max(0L, level - 1L)
      if (method == "product") sampler <- proposal(variation[active, , , drop = FALSE], active, start)(origin[active, , drop = FALSE])
      rule <- function(q) {
        index <- q + if (pilot) 2^13 else if (level) count else 0
        value <- if (method == "product") {
          sampler(index)
        } else {
          mixed <- mixture(.normal_points(rank, index, start[active]), rare[active, , drop = FALSE], q)
          shifted(mixed$u, mixed$w)
        }
        value$w <- value$w / count
        value
      }
    }
    inner <- law$inner[active, , drop = FALSE]
    wide <- !conditional[active, , drop = FALSE]
    counted <- wide & !apart[active, , drop = FALSE]
    if (pilot) {
      # Number of points for the largest relative variance of the mass and tail at 64 other points, relative to `base`
      mass <- tail <- narrow_mass <- matrix(0, size, 64L)
      for (q in seq_len(64L)) {
        if (any(wide)) {
          point <- rule(q)
          mass[, q] <- point$w * evaluate(point$center - origin[active, , drop = FALSE], active)
          tail[, q] <- mass[, q] * rowSums(matrix(.z_gaussian(point$center, inner, cutoff, NULL)[, -1L], size) * counted)
        }
        if (is.null(grid)) narrow_mass[, q] <- split(active, q + 2^13, start)$mass
      }
      variance <- pmax(ifelse(rowSums(wide) > 0, relative_variance(mass), 0), ifelse(rowSums(counted) > 0, relative_variance(tail), 0))
      if (is.null(grid)) variance <- pmax(variance, ifelse(rowSums(!wide) > 0, 2 * relative_variance(narrow_mass), 0))
      return(variance)
    }
    value <- list(mass = numeric(size), tail = numeric(size))
    centers <- inverses <- if (!is.null(grid)) vector("list", count)
    for (q in if (any(wide)) seq_len(count)) {
      point <- rule(q)
      inverse <- point$w * evaluate(point$center - origin[active, , drop = FALSE], active)
      value$mass <- value$mass + inverse * if (is.null(grid)) rowSums(wide) else m
      power <- matrix(.z_gaussian(point$center, inner, cutoff, NULL)[, -1L], size)
      value$tail <- value$tail + inverse * rowSums(power * counted)
      if (!is.null(grid)) {
        centers[[q]] <- point$center
        inverses[[q]] <- inverse
      }
    }
    if (is.null(grid) && !all(wide)) {
      half <- count / 2
      part <- split(active, seq_len(half) + if (level) half else 0, start)
      value$mass <- value$mass + part$mass
      value$tail <- value$tail + part$tail
    }
    if (!is.null(grid)) {
      # Averages of the native function are over columns.
      inverse <- if (any(wide)) matrix(unlist(inverses), size)
      value$curve <- matrix(0, size, length(grid))
      for (j in which(colSums(wide) > 0L)) {
        i <- wide[, j]
        center <- matrix(unlist(lapply(centers, function(x) x[i, j])), sum(i))
        value$curve[i, ] <- value$curve[i, , drop = FALSE] + count *
          .Call(C_rm_z_slices, as.double(grid), center, matrix(inner[i, j], sum(i), count), inverse[i, , drop = FALSE], NULL, NULL)
      }
    }
    value
  }
  total <- level_of(0L, seq_len(n))
  variance_mass <- covariance_mass <- numeric(n)
  active <- if (rank) seq_len(n) else integer()
  if (method %in% c("shift", "product")) {
    # Other points choose the number of points. Draws that stop when their own points agree by chance would bias the average.
    variance <- level_of(0L, active, pilot = TRUE)
    if (any(!is.finite(variance))) .z_conducted_error(unit[1L], rows[at[which(!is.finite(variance))[1L]]])
    scarce <- which(is.null(grid) & method == "product" & variance > pmin(2^6 * base * tolerance^2, 41) & rowSums(narrow) > 0)
    if (length(scarce)) {
      apart[scarce, ] <- narrow[scarce, ]
      again <- level_of(0L, scarce)
      for (name in names(total)) total[[name]][scarce] <- again[[name]]
      variance[scarce] <- level_of(0L, scarce, pilot = TRUE)
    }
    planned <- pmax(ceiling(log2(pmax(variance, 1e-10) / tolerance^2 / base)), 1)
  }
  # The share of the new points of a level
  share <- if (method == "grid" && rank == 2L) .75 else .5
  for (level in seq_len(switch(method, shift = 4L, product = 6L, if (rank == 1L) 7L else 3L))) {
    if (!length(active)) break
    new <- level_of(level, active)
    change <- 0
    if (method == "shift" && is.null(grid)) {
      # Errors of the mass and tail from the two halves. A relative variance of at most .25 keeps the EDR between zero and one.
      mass <- (new$mass - total$mass[active]) / 2
      tail <- (new$tail - total$tail[active]) / 2
      limit <- pmin(1, .25 * ((new$mass + total$mass[active]) / 2)^2 / pmax(mass^2, 1e-300))
      variance_mass[active] <- limit * mass^2
      covariance_mass[active] <- limit * mass * tail
    }
    for (name in names(total)) {
      old <- as.matrix(total[[name]])[active, , drop = FALSE]
      average <- old + share * (new[[name]] - old)
      if (is.matrix(total[[name]])) total[[name]][active, ] <- average else {
        total[[name]][active] <- average
        change <- pmax(change, ifelse(average > 0, abs(1 - old / average), 0))
      }
    }
    if (any(!is.finite(change))) .z_conducted_error(unit[1L], rows[at[active[!is.finite(change)][1L]]])
    coarse <- if (method == "grid") first * 2^-level * stretch[active] * spread[active] > 1.5 & rowSums(narrow[active, , drop = FALSE]) == 0 else FALSE
    active <- active[if (method %in% c("shift", "product")) planned[active] > level else change >= tolerance | coarse]
  }
  if (any(apart)) {
    # Intervals of discoveries with a constant publication weight, by their distance from zero
    outside <- sort(unique(c(-Inf, selection$cuts[abs(selection$cuts) > cutoff], -cutoff, cutoff, Inf)))
    near <- pmin(abs(outside[-1L]), abs(outside[-length(outside)]))
    far <- pmax(abs(outside[-1L]), abs(outside[-length(outside)]))
    pieces <- which(outside[-1L] <= -cutoff | outside[-1L] > cutoff)
    size <- max(2, ceiling(8 / length(pieces)))
  }
  for (j in which(colSums(apart) > 0L)) {
    i <- which(apart[, j])
    part <- as.numeric(stats::pnorm(.normal_points(1L, 0, start[i])))
    for (l in seq_along(pieces)) {
      piece <- pieces[l]
      side <- if (outside[piece] < 0) -1 else 1
      lower <- (near[piece] - side * law$center[i, j]) / law$total[i, j]
      upper <- (far[piece] - side * law$center[i, j]) / law$total[i, j]
      probability <- .normal_mass(lower, upper)
      for (q in seq_len(size)) {
        # Shares of smaller probabilities can round to zero.
        z <- ifelse(probability > 1e-300, .normal_within(1 - (q - 1 + part) / size, lower, upper), 0)
        average <- given(j, i, ((l - 1) * size + q - 1) * 64 + seq_len(64), start)
        total$tail[i] <- total$tail[i] + probability / size * average(function(x) law$center[i, j] + side * law$total[i, j] * z)
      }
    }
  }
  if (is.null(grid)) return(cbind(total$mass, total$tail, variance_mass, covariance_mass, deparse.level = 0L))
  # Densities are negligible only relative to the largest inverse publication probability.
  largest <- apply(weights, 1L, min)^-(if (best) 1 else m)
  for (j in which(colSums(narrow) > 0L)) {
    i <- which(narrow[, j])
    density <- .z_gaussian(law$center[i, j], law$total[i, j], NULL, grid)
    average <- given(j, i, seq_len(if (method == "product") 16 else 64), start)
    for (g in seq_along(grid)) {
      relevant <- density[, g] > 1e-8 / largest[i]
      if (any(relevant)) total$curve[i, g] <- total$curve[i, g] + relevant * density[, g] * average(function(p) grid[g])
    }
  }
  total$curve
}

# For conditional depth on an independent-product selection model, any retained
# cluster effect is already sampled from its selected posterior (no extra 1/A),
# while an integrated within-cluster or study effect has an exact Gaussian
# conditional posterior whose uncertainty is integrated through the fresh
# replicate's selection normalizer.
# Model and estimand in `.z_cluster()`.
.z_conditional_selected <- function(a, rows, depth, control, grid, side) {
  selection <- .chart_weights(a, rows, TRUE)
  draws <- a$draws[rows, , drop = FALSE]
  tau <- .study_scales(a, draws)
  mu_loc <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  observed <- .bias_shift(a, draws, mu_loc)
  center_cluster <- .cluster_location(a, draws, observed, tau)
  within <- .within(a, draws, tau)
  br <- if ("bias_indicator" %in% colnames(draws)) as.integer(draws[, "bias_indicator"]) else NULL
  w_grid <- .z_grid_weights(grid, side, a$bias, br, selection$weights)
  affected <- rowSums(selection$weights != 1) != 0
  m <- length(rows)
  k <- length(grid)
  if (depth == "cluster") {
    result <- matrix(0, m, k)
    for (j in seq_along(a$y)) {
      center <- center_cluster[, j] / a$se[j]
      sd <- sqrt(1 + (within[, j] / a$se[j])^2)
      plain <- matrix(stats::dnorm(rep(grid, each = m), center, sd), nrow = m, ncol = k)
      if (!a$bias$exempt[j] && any(affected)) {
        norm <- .chart_selection(center[affected], sd[affected], 1, selection$cuts,
                                 selection$weights[affected, , drop = FALSE])$norm
        plain[affected, ] <- plain[affected, , drop = FALSE] * w_grid[affected, , drop = FALSE] / norm
      }
      result <- result + plain
    }
    return(result / length(a$y))
  }
  sampling_obs <- a$se^2
  w2 <- within^2
  sampling_mat <- matrix(sampling_obs, nrow = m, ncol = length(a$y), byrow = TRUE)
  gain <- w2 / (w2 + sampling_mat)
  y_mat <- matrix(a$y, nrow = m, ncol = length(a$y), byrow = TRUE)
  mu_post <- center_cluster + gain * (y_mat - center_cluster)
  v_post <- gain * sampling_mat
  center <- sweep(mu_post, 2L, a$se, "/")
  outer <- sweep(sqrt(v_post), 2L, a$se, "/")
  inner <- matrix(1, nrow = m, ncol = length(a$y))
  storage.mode(center) <- "double"
  storage.mode(outer) <- "double"
  storage.mode(inner) <- "double"
  w_sel <- selection$weights
  storage.mode(w_sel) <- "double"
  storage.mode(w_grid) <- "double"
  res <- .Call(
    C_rm_z_cluster, center, outer, inner, as.double(selection$cuts), w_sel,
    as.logical(a$bias$exempt), as.double(grid), w_grid, 0,
    as.double(control$relative_tolerance)
  )
  if (res$fail_code == 2L) .plot_require(FALSE, "Cannot normalize a selected prediction.")
  if (res$fail_code != 0L) {
    .plot_error(sprintf("The conditional selection integral did not converge for study %d, draw %d.",
                        res$fail_study, rows[res$fail_draw]), "RoBMA_zplot_integration_error")
  }
  res$values
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Discovery probability in the reference literature
#'
#' Computes expected discovery rates for `summary.zplot_brma()`.
#'
#' @section Model and estimand of expected discovery:
#' With threshold \eqn{t>0}, observed discoveries have \eqn{|y_i/s_i|>t}.
#' For each posterior draw let \eqn{r_i} be the bias-removed reference
#' density or extrapolated intensity for estimate \eqn{i}. The estimand is
#' \deqn{D=\frac{\sum_i\int_{|z|>t}r_i(z)\,dz}{\sum_i\int r_i(z)\,dz}.}
#'
#' @section Derivation:
#' 1. With `.z_population()` compute the tail for each normal law,
#'    \eqn{\Phi((-t-m_i)/s_i^*)+\Phi((m_i-t)/s_i^*)} for z mean \eqn{m_i}
#'    and z SD \eqn{s_i^*}. Marginal product selection of single estimates divides
#'    the Gaussian density by its reporting probability. Conditional depths of selection models
#'    use the unit-mass preselection law.
#' 2. For a fresh retained cluster integrate the weighted tails and
#'    masses separately with `.z_cluster()`. Models with a general selection plan use `.z_conducted()`.
#' 3. Divide the mean tail integral by `weight`, the mean total mass.
#'    Store `edr` for each draw. Marginal depth retains the mass for the missing count.
#'
#' @section What must not change:
#' Give estimates equal initial weight. Normalize within each draw and
#' integrate over the full line, independently of plot limits.
#'
#' @section Decisions:
#' `2026-12-31-zplot-describes-conducted-studies`
#'
#' @section Checks:
#' * `tests/testthat/test-zplot.R`
#' * `tests/testthat/test-zplot-conditioning.R`
#'
#' @param object Fitted Gaussian analysis.
#' @param significance_level Two-sided z cutoff.
#' @param max_samples Draw limit.
#' @param conditioning_depth Retained effects.
#' @param integration_control Numerical controls.
#' @param ... Method options.
#' @return Z plot record with per-draw reference summaries.
#' @name as_zplot.brma
#' @noRd
NULL

#' @rdname as_zplot.brma
#' @method as_zplot brma
#' @order 2
as_zplot.brma <- function(object, significance_level = stats::qnorm(.975), max_samples = NULL,
                          conditioning_depth = "marginal",
                          integration_control = set_selection_likelihood_control(), ...) {
  .no_dots(...)
  a <- .analysis(object)
  data <- .z_design(object, significance_level, conditioning_depth, integration_control)
  projection <- .z_selection_target(a)
  # The joint publication probabilities are integrals in each draw.
  if (is.null(max_samples)) max_samples <- .z_max_samples(a, conditioning_depth)
  rows <- .chart_rows(nrow(a$draws), max_samples)
  conditional_selected <- conditioning_depth != "marginal" && .selected(a)
  if (conditioning_depth == "marginal" && (.z_retained(a) || !is.null(a$selection))) {
    terms <- if (is.null(a$selection)) {
      .z_cluster(a, rows, TRUE, data$integration_control, threshold = significance_level)
    } else {
      .z_conducted(a, rows, data$integration_control, threshold = significance_level)
    }
    weight <- terms[, 1L]
    edr <- terms[, 2L] / weight
  } else {
    pop <- .z_population(a, rows, TRUE, conditioning_depth, conditional_selected)
    discovery <- stats::pnorm(-significance_level, pop$mu, pop$sd) +
      stats::pnorm(significance_level, pop$mu, pop$sd, lower.tail = FALSE)
    weight <- rowMeans(pop$inverse)
    edr <- rowMeans(pop$inverse * discovery) / weight
  }
  .plot_require(all(is.finite(weight)) && all(is.finite(edr)), "Invalid extrapolation probabilities.")
  target <- list(fitted = NULL, reference = if (.selected(a)) "conducted_studies" else "univariate_extrapolation",
                 conditioning_depth = conditioning_depth, publication_groups = NULL,
                 source_roles = NULL, sampling_structure = NULL, row_index = NULL,
                 missing_count = if (.selected(a)) "full_reference_reporting" else "univariate_convention",
                 missing_count_reason = NULL)
  if (!is.null(projection)) target[names(projection)] <- projection
  if (conditional_selected) {
    if (is.null(projection)) target$fitted <- "product"
    target$reference <- "conditional_pre_selection_gaussian"
    target$missing_count <- "unavailable"
    target$missing_count_reason <- "Conditional selection targets do not identify an absolute missing-study count."
    weight <- NULL
  }
  z <- list(source = a$source, max_samples = max_samples,
            estimates = list(EDR = edr, weights = weight), data = data, target = target)
  result <- BayesTools::bt_record("zplot_brma", list(schema = object$schema, analysis = a, zplot = z))
  class(result) <- unique(c("zplot_brma", class(object)))
  result
}

.z_record <- function(object) {
  a <- .analysis(object)
  if (!inherits(object, "zplot_brma") || !identical(object$zplot$source, a$source)) {
    .plot_error("Recreate the zplot from the fitted analysis.", "RoBMA_refit_required")
  }
  object$zplot
}

.refresh_zplot <- function(object, fresh) {
  old <- .z_record(object)
  as_zplot(fresh, significance_level = old$data$significance_level,
           max_samples = old$max_samples, conditioning_depth = old$data$conditioning_depth,
           integration_control = old$data$integration_control)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Discovery and missing-count summaries
#'
#' Converts the reference statistics of `as_zplot.brma()` to posterior summaries.
#'
#' @section Model and estimand of the Soric diagnostic:
#' Let \eqn{D} be discovery probability, \eqn{\alpha=2\Phi(-t)} the null
#' discovery rate and \eqn{N} the observed count. The Soric bound assigns
#' all nondiscoveries to nulls. The missing count compares
#' the number of conducted estimates at unit reference-bin reporting with \eqn{N}.
#'
#' @section Derivation:
#' 1. A null fraction \eqn{\pi_0} contributes \eqn{\pi_0(1-\alpha)} to
#'    nondiscoveries, at most \eqn{1-D}. Multiplying its upper bound by
#'    \eqn{\alpha/D} gives `fdr` \eqn{=\alpha(1-D)/[(1-\alpha)D]}.
#' 2. For mean extrapolation mass \eqn{w} the excess is \eqn{Nw-N}.
#'    Pass these draw-wise columns with `edr` and `probs` to
#'    `BayesTools::bt_summary()` for means, SDs and quantiles.
#'
#' @section What must not change:
#' The missing count rests on the convention that the reference bin has weight one.
#' Omit it at conditional depths of selection models.
#'
#' @section Decisions:
#' `2026-12-31-zplot-describes-conducted-studies`
#'
#' @section Checks:
#' * `tests/testthat/test-zplot.R`
#' * `tests/testthat/test-zplot-conditioning.R`
#'
#' @param object Z plot record.
#' @param probs Summary probabilities.
#' @param ... Method options.
#' @return Summary and reference metadata.
#' @name summary.zplot_brma
#' @noRd
NULL

#' @title Summarize discovery and false discovery rates
#'
#' @description Creates summary tables for zplot estimates including EDR, Soric
#' FDR, and the number of missing estimates.
#'
#' @details At marginal depth, the expected discovery rate (EDR) is the average power of all conducted studies, published or not,
#' at the two-sided threshold. At the other conditioning depths of selection models it is the average power of
#' replications of the published studies. For two-sided null probability
#' `alpha`, the Soric false discovery rate `(1 - EDR) / EDR * alpha / (1 -
#' alpha)` is the upper bound that attributes all nondiscoveries to null
#' effects. Zero EDR prevents this calculation. Missing N is the number of conducted estimates that were
#' never published. A published estimate stands for one over its publication probability conducted ones, where
#' the reference interval of the weight function has weight one. It is
#' negative if relative weights above one make the published estimates more numerous than the conducted ones. Estimates
#' that are published together also go missing together (see [as_zplot()]). Missing N is zero without selection
#' and is not available at conditional depths of selection models. All three
#' statistics are calculated within draws before summarizing across draws.
#'
#' @param object,x A `zplot_brma` object.
#'
#' @param probs Distinct probabilities from zero to one. Printing uses the
#' summary defaults when omitted.
#'
#' @param ... Table display options for printing. Leave empty when computing the
#' summary.
#'
#' @param digits Number of decimal places for printed values.
#'
#' @return A `summary.zplot_brma` list with an `estimates` data frame and
#' `target` metadata. The table contains `Mean`, `SD` and the requested
#' quantiles. Its `observed` attribute gives the observed and significant
#' estimate counts. Printing a z-plot returns the summary invisibly.
#'
#' @seealso [as_zplot()], [as.data.frame.zplot_brma()]
#' @order 1
#' @rdname summary.zplot_brma
#' @method summary zplot_brma
summary.zplot_brma <- function(object, probs = c(.025, .5, .975), ...) {
  .no_dots(...)
  z <- .z_record(object)
  .plot_require(is.numeric(probs) && length(probs) > 0 && !anyDuplicated(probs) &&
                  all(is.finite(probs) & probs >= 0 & probs <= 1), "Invalid zplot summary probabilities.")
  edr <- z$estimates$EDR
  .plot_require(all(edr > 0), "Cannot estimate Soric FDR with zero discovery probability.")
  alpha <- 2 * stats::pnorm(-z$data$significance_level)
  fdr <- ((1 - edr) / edr) * alpha / (1 - alpha)
  parameters <- list(EDR = edr, "Soric FDR" = fdr)
  if (!is.null(z$estimates$weights)) {
    parameters[["Missing N"]] <- z$data$N_observed * (z$estimates$weights - 1)
  }
  estimates <- BayesTools::bt_summary(do.call(cbind, parameters), probs)[-1L]
  dimnames(estimates) <- list(names(parameters), c("Mean", "SD", probs))
  attr(estimates, "observed") <- c(observed = z$data$N_observed, significant = z$data$N_significant)
  structure(list(estimates = estimates, target = z$target), class = "summary.zplot_brma")
}

#' @title Print a z-plot summary
#'
#' @description Show counts of significant estimates, conditioning depth, summary
#' statistics and the reason for an unavailable missing count.
#'
#' @param x A z-plot summary.
#'
#' @param digits Number of decimal places for printed values.
#'
#' @param ... Table display options.
#'
#' @return The print method returns its input invisibly.
#' @method print summary.zplot_brma
print.summary.zplot_brma <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), summary_args = "probs", extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  observed <- attr(x$estimates, "observed")
  cat("Zplot estimates\n", observed[["significant"]], " of ", observed[["observed"]],
      " observed estimates are significant.\n", sep = "")
  if (!is.null(x$target$missing_count_reason)) cat(x$target$missing_count_reason, "\n", sep = "")
  cat("Predictive conditioning depth: ", x$target$conditioning_depth, ".\n", sep = "")
  .print_formatted_table(.format_plain_df(x$estimates, digits = digits, na = na_str),
                         default_row_names = TRUE, dots = dots)
  invisible(x)
}

#' @rdname summary.zplot_brma
#' @method print zplot_brma
#' @order 2
print.zplot_brma <- function(x, probs = NULL, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  sm <- if (is.null(probs)) summary(x) else summary(x, probs = probs)
  do.call(print, c(list(sm, digits = digits), dots))
}

#' @title Convert Z-Plot Summaries to a Data Frame
#'
#' @description Converts the table displayed for a \code{zplot_brma} or
#' \code{summary.zplot_brma} object to a component-aware long data frame. Printed
#' quantile labels are returned as syntactic \code{CI_} column names.
#'
#' @param x A z-plot or its summary.
#'
#' @param row.names Optional row names.
#'
#' @param optional Accepted for compatibility.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param ... Summary arguments for a z-plot. Leave empty for a computed summary.
#'
#' @return A plain \code{data.frame} with leading \code{component} and
#' \code{parameter} columns.
#' @order 1
#' @rdname as.data.frame.zplot_brma
#' @method as.data.frame zplot_brma
as.data.frame.zplot_brma <- function(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional,
                stringsAsFactors = stringsAsFactors)
}

#' @rdname as.data.frame.zplot_brma
#' @method as.data.frame summary.zplot_brma
#' @order 2
as.data.frame.summary.zplot_brma <- function(x, row.names = NULL, optional = FALSE,
                                            stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  out <- x$estimates
  idx <- seq_along(out) > 2L
  colnames(out)[idx] <- paste0("CI_", colnames(out)[idx])
  data.frame(component = "zplot", parameter = rownames(out), out, row.names = row.names,
             check.names = FALSE, stringsAsFactors = stringsAsFactors)
}

.z_axis <- function(from, to, by, length.out) {
  .chart_number(from, "from")
  .chart_number(to, "to")
  .plot_require(from < to, "Supply increasing z limits.")
  if (!is.null(length.out)) {
    .chart_number(length.out, "length.out", 2)
    .plot_require(length.out == floor(length.out), "Use integer length.out.")
    return(seq(from, to, length.out = length.out))
  }
  .chart_number(by, "by")
  .plot_require(by > 0, "Supply a positive step.")
  grid <- seq(from, to, by = by)
  unique(c(grid[grid < to], to))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Observed z histogram
#'
#' Prepares histogram bars for the z plot.
#'
#' @section Model and estimand of observed z density:
#' Each observed \eqn{z_i=y_i/s_i} has empirical mass \eqn{1/N}.
#' A bar represents its interval's share of all observations.
#'
#' @section Derivation:
#' 1. For each interior signed cutoff replace the nearest grid value,
#'    appending the cutoff instead if the index is first, last or already
#'    used. Sort the unique breaks and count displayed observations in
#'    right-closed bins, including the lowest endpoint.
#' 2. Divide `counts` by \eqn{N} and the actual bin widths. The sum of
#'    areas is \eqn{1-N_{\rm outside}/N}.
#'
#' @section What must not change:
#' Keep observations outside the displayed range in the denominator.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-zplot.R`
#'
#' @param object Fitted analysis.
#' @param from,to,by,length.out Histogram grid.
#' @param plot_thresholds,dots_thresholds,dots_hist,dots_all Layer options.
#' @return Bars, thresholds and counts.
#' @noRd
.chart_hist <- function(object, from = -6, to = 6, by = .5, length.out = NULL,
                        plot_thresholds = TRUE, dots_thresholds = NULL, dots_hist = NULL,
                        dots_all = NULL) {
  a <- .analysis(object)
  .plot_require(identical(a$family, "normal") && all(is.finite(a$y/a$se)),
                "Z histograms require normal outcomes with finite z-statistics.")
  .plot_flag(plot_thresholds, "plot_thresholds")
  grid <- .z_axis(from, to, by, length.out)
  threshold <- .z_thresholds(a)
  interior <- threshold[threshold > from & threshold < to]
  taken <- integer()
  for (v in interior) {
    i <- which.min(abs(grid - v))
    if (i %in% c(1L, length(grid), taken)) {
      grid <- c(grid, v)
    } else {
      grid[i] <- v
    }
    taken <- c(taken, i)
  }
  grid <- sort(unique(grid))
  z <- a$y / a$se
  ids <- findInterval(z[z >= from & z <= to], grid, left.open = TRUE, all.inside = TRUE)
  counts <- tabulate(ids, length(grid) - 1L)
  bars <- data.frame(x = grid[-1L] - diff(grid) / 2, density = counts / (length(z) * diff(grid)),
                     breaks = diff(grid))
  list(histogram = bars, thresholds = if (plot_thresholds) interior else numeric(),
       counts = counts, n_observed = length(z), n_outside = length(z) - sum(counts),
       style = list(histogram = dots_hist, thresholds = dots_thresholds, all = dots_all))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Fitted and extrapolated z curves
#'
#' Computes density draws and pointwise summaries for z plot lines.
#'
#' @section Model and estimand of z density ordinates:
#' At each grid value \eqn{z} and posterior draw the curve is the arithmetic
#' mean of the row densities or extrapolated intensities. For joint
#' selection at fixed retained context the selected row density is
#' \deqn{f_i(z)\frac{E[W(Y)\mid Z_i=z]}{E[W(Y)]}.}
#' Here \eqn{f_i} is the preselection density and \eqn{W} uses the entire
#' publication event. Average normalized densities over retained contexts.
#'
#' @section Derivation:
#' 1. Integrate the weighted joint law over the other outcomes.
#'    `.selection_z_density()` retains correlated siblings and any
#'    best-result competition. Conditional scalar selection uses
#'    `.z_conditional_selected()` and fresh retained clusters use `.z_cluster()`.
#'    At estimate depth both reconstruct integrated truth and replicate
#'    with the original sampling variance, whatever the likelihood weights.
#' 2. Otherwise `C_rm_z_slices` averages normal densities from
#'    `.z_population()` times `inverse` and, on eligible fitted rows,
#'    the bin weights. Compare signed z with each cut. At equality
#'    use the requested side or the branch's reflected boundary rule.
#' 3. Extrapolation removes numerator weights. Marginal depth of a general selection plan uses `.z_conducted()`.
#'    Conditional targets of `as_zplot.brma()` also omit inverse weights. `.chart_zlines()`
#'    takes column means and `.chart_hd()` limits over posterior rows.
#'
#' @section What must not change:
#' Preserve both one-sided limits. Conditional selection must normalize
#' before averaging over latent uncertainty. Marginal extrapolation can
#' integrate to more than one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-zplot.R`
#' * `tests/testthat/test-milestone7-zplot.R`
#' * `tests/testthat/test-zplot-conditioning.R`
#'
#' @param rows Posterior indices.
#' @param a Prepared analysis.
#' @param grid,side Points and boundary sides.
#' @param control Integration controls.
#' @param depth Conditioning depth.
#' @param extrapolate Use reference law.
#' @return A draw by grid matrix.
#' @noRd
.z_slices <- function(rows, a, grid, side, control, depth, extrapolate) {
  conditional_selected <- depth != "marginal" && .selected(a)
  if (!extrapolate && !is.null(a$selection)) {
    values <- .selection_z_density(a, rows, grid, side, control, depth = depth)
    .plot_require(is.matrix(values) && nrow(values) == length(rows) && ncol(values) == length(grid) &&
                  all(is.finite(values) & values >= 0), "Invalid joint-selection projection.")
    return(values)
  }
  if (!extrapolate && conditional_selected) {
    return(.z_conditional_selected(a, rows, depth, control, grid, side))
  }
  if (depth == "marginal" && !is.null(a$selection)) return(.z_conducted(a, rows, control, grid = grid))
  if (.z_retained(a) && depth == "marginal") return(.z_cluster(a, rows, extrapolate, control, grid, side))
  pop <- .z_population(a, rows, extrapolate, depth, conditional_selected && extrapolate)
  selected <- !extrapolate && !is.null(pop$selection)
  w_grid <- NULL
  studies <- NULL
  if (selected) {
    br <- if ("bias_indicator" %in% colnames(a$draws)) as.integer(a$draws[rows, "bias_indicator"]) else NULL
    w_grid <- .z_grid_weights(grid, side, a$bias, br, pop$selection$weights)
    storage.mode(w_grid) <- "double"
    studies <- as.integer(which(!a$bias$exempt))
  }
  mu_m <- pop$mu; storage.mode(mu_m) <- "double"
  sd_m <- pop$sd; storage.mode(sd_m) <- "double"
  inv_m <- pop$inverse; storage.mode(inv_m) <- "double"
  .Call(C_rm_z_slices, as.double(grid), mu_m, sd_m, inv_m, w_grid, studies)
}

# Model and estimand in `.z_slices()`.
.chart_zlines <- function(object, probs = c(.025, .975),
                          max_samples = NULL, plot_ci = TRUE,
                          extrapolate = FALSE, from = -6, to = 6, by = .05, length.out = NULL,
                          col = "black", integration_control = set_selection_likelihood_control(),
                          parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), conditioning_depth = "marginal") {
  a <- .analysis(object)
  .plot_flag(plot_ci, "plot_ci")
  .plot_flag(extrapolate, "extrapolate")
  .plot_flag(parallel, "parallel")
  .chart_number(cores, "cores", 1, RoBMA.get_option("max_cores"))
  .plot_require(cores == floor(cores), "Use a whole number of cores.")
  if (inherits(object, "zplot_brma")) {
    record <- .z_record(object)
    conditioning_depth <- record$data$conditioning_depth
    if (missing(integration_control)) integration_control <- record$data$integration_control
  }
  design <- .z_design(object, stats::qnorm(.975), conditioning_depth, integration_control)
  .plot_require(is.numeric(probs) && length(probs) == 2L && all(is.finite(probs)) &&
                  probs[1L] > 0 && probs[2L] < 1 && diff(probs) > 0, "Use two ordered interval probabilities.")
  if (is.null(max_samples)) {
    max_samples <- if (inherits(object, "brma.mv")) 1000 else if (extrapolate) .z_max_samples(a, conditioning_depth) else 10000
  }
  rows <- .chart_rows(nrow(a$draws), max_samples)
  grid <- .z_axis(from, to, by, length.out)
  if (!extrapolate) {
    edges <- .z_thresholds(a)
    edges <- edges[edges > from & edges < to]
    grid <- sort(c(setdiff(grid, edges), edges, edges))
  }
  # Keep both one-sided limits even if a cut lies exactly on a requested tick.
  side <- as.integer(duplicated(grid)) - as.integer(duplicated(grid, fromLast = TRUE))
  workers <- if (parallel) min(length(rows), cores) else 1L
  if (workers > 1L) {
    pool <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(pool), add = TRUE)
    parallel::clusterCall(pool, .libPaths, .libPaths())
    jobs <- lapply(parallel::splitIndices(length(rows), workers), function(i) rows[i])
    parts <- parallel::parLapply(pool, jobs, .z_slices, a, grid, side, design$integration_control,
                                 conditioning_depth, extrapolate)
    slices <- do.call(rbind, parts)
  } else {
    slices <- .z_slices(rows, a, grid, side, design$integration_control,
                        conditioning_depth, extrapolate)
  }
  bound <- .chart_hd(slices, probs)
  line <- data.frame(x = grid, y = colMeans(slices), y_lCI = bound[1L, ], y_uCI = bound[2L, ])
  list(curve = line, plot_ci = plot_ci, col = col, extrapolate = extrapolate,
       target = list(probs = probs, depth = conditioning_depth, draws = length(rows),
                     reference = if (!extrapolate) "fitted" else if (conditioning_depth != "marginal" && .selected(a))
                       "conditional_pre_selection_gaussian" else if (.selected(a)) "conducted_studies"
                       else "univariate_extrapolation"))
}

.chart_zplot <- function(object, probs = c(.025, .975),
                         max_samples = NULL,
                         plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                         plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                         length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                         dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                         dots_thresholds = NULL, integration_control = set_selection_likelihood_control(),
                         parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), significance_level = stats::qnorm(.975),
                         summary_max_samples = 10000, conditioning_depth = "marginal") {
  .plot_flag(plot_fit, "plot_fit")
  .plot_flag(plot_extrapolation, "plot_extrapolation")
  .plot_flag(plot_ci, "plot_ci")
  if (inherits(object, "zplot_brma")) {
    record <- .z_record(object)
    conditioning_depth <- record$data$conditioning_depth
    significance_level <- record$data$significance_level
    if (missing(integration_control)) integration_control <- record$data$integration_control
  }
  .z_design(object, significance_level, conditioning_depth, integration_control)
  .chart_rows(nrow(.analysis(object)$draws), summary_max_samples)
  panel <- .chart_hist(object, from, to, by.hist, length.out.hist, plot_thresholds, dots_thresholds, dots_hist)
  panel$plot_ci <- plot_ci
  panel$target <- list(significance_level = significance_level, depth = conditioning_depth)
  defaults <- list(probs = probs, max_samples = max_samples, plot_ci = plot_ci,
                   from = from, to = to, by = by.lines, length.out = length.out.lines,
                   integration_control = integration_control, parallel = parallel, cores = cores)
  # Resolve numerical layer overrides before rendering. Keep the two
  # estimands explicit even when their grid and draw budget coincide.
  for (key in c("fitted", "extrapolated")) {
    reference <- key == "extrapolated"
    if (if (reference) !plot_extrapolation else !plot_fit) next
    layer <- if (reference) dots_extrapolation else dots_fit
    if (length(layer)) {
      .plot_require(is.list(layer) && !is.null(names(layer)) && all(nzchar(names(layer))) &&
                    !anyDuplicated(names(layer)), "Name each z-curve setting once.")
    }
    names_for_values <- intersect(names(layer), names(defaults))
    args <- defaults
    args[names_for_values] <- layer[names_for_values]
    result <- do.call(.chart_zlines, c(list(object, extrapolate = reference,
      conditioning_depth = conditioning_depth), args), quote = TRUE)
    panel[[key]] <- result$curve
    panel$target[[key]] <- c(result$target, list(plot_ci = result$plot_ci))
    style <- layer[setdiff(names(layer), names_for_values)]
    panel$style[[if (reference) "extrapolation" else "fit"]] <- .layer_style(style)
  }
  panel
}


.validate_zchart <- function(kind, p) {
  finite <- function(tab, keys) {
    is.data.frame(tab) && nrow(tab) > 0L && identical(names(tab), keys) &&
      all(vapply(tab, function(x) is.numeric(x) && all(is.finite(x)), logical(1))) &&
      !is.unsorted(tab$x)
  }
  if (kind != "zplot_lines") {
    .plot_require(finite(p$histogram, c("x", "density", "breaks")) &&
                    all(p$histogram$breaks > 0 & p$histogram$density >= 0) &&
                    is.numeric(p$thresholds) && all(is.finite(p$thresholds)), "Invalid z histogram.")
    counts <- p$counts
    .plot_require(is.numeric(counts) && length(counts) == nrow(p$histogram) &&
                  all(is.finite(counts) & counts >= 0 & counts == floor(counts)) &&
                  .positive(p$n_observed) && p$n_observed == floor(p$n_observed) &&
                  is.numeric(p$n_outside) && length(p$n_outside) == 1L && p$n_outside >= 0 &&
                  sum(counts) + p$n_outside == p$n_observed &&
                  all(p$histogram$density == counts / (p$n_observed * p$histogram$breaks)),
                  "Invalid z histogram counts.")
  }
  if (kind == "zplot_lines") {
    .plot_require(!is.null(p$curve), "Missing z density.")
    .plot_flag(p$extrapolate, "extrapolate")
  }
  if (kind == "zplot") {
    for (key in c("fitted","extrapolated")) {
      if (is.null(p[[key]])) next
      layer <- p$target[[key]]
      .plot_require(is.list(layer) && .positive(layer$draws) && is.numeric(layer$probs) &&
                    length(layer$probs) == 2L && all(layer$probs > 0 & layer$probs < 1) &&
                    diff(layer$probs) > 0 && identical(layer$depth, p$target$depth),
                    "Invalid z-curve target.")
      .plot_flag(layer$plot_ci, "plot_ci")
    }
  }
  if (kind != "zplot_hist") .plot_flag(p$plot_ci, "plot_ci")
  for (curve in list(p$fitted, p$extrapolated, p$curve)) {
    if (is.null(curve)) next
    .plot_require(finite(curve, c("x","y","y_lCI","y_uCI")) &&
                    all(curve$y_lCI >= 0 & curve$y >= 0 & curve$y_uCI >= curve$y_lCI),
                  "Invalid z density coordinates.")
  }
  invisible(NULL)
}

#' @rdname zplot.brma
#' @method zplot brma
#' @order 2
zplot.brma <- function(object, significance_level = stats::qnorm(.975),
                       summary_max_samples = 10000, conditioning_depth = "marginal",
                       integration_control = set_selection_likelihood_control(), ...) {
  .z_design(object, significance_level, conditioning_depth, integration_control)
  .z_live(object, "zplot", list(significance_level = significance_level,
    summary_max_samples = summary_max_samples, conditioning_depth = conditioning_depth,
    integration_control = integration_control), list(...))
}

#' @rdname zplot.brma
#' @method zplot zplot_brma
#' @order 2
zplot.zplot_brma <- function(object, ...) plot.zplot_brma(object, ...)

.z_live <- function(object, kind, supplied, dots, plot_type = "base", add = FALSE) {
  .plot_flag(add, "add")
  if (length(dots)) {
    .plot_require(!is.null(names(dots)) && all(nzchar(names(dots))) && !anyDuplicated(names(dots)),
                  "Supply each zplot argument once by name.")
  }
  if ("plot_type" %in% names(dots)) plot_type <- dots$plot_type
  .plot_choice(plot_type, c("base", "ggplot"), "plot_type")
  dots$plot_type <- NULL
  data_only <- .chart_or(dots$as_data, FALSE)
  .plot_flag(data_only, "as_data")
  dots$as_data <- NULL
  style <- c("main","xlab","ylab","xlim","ylim","lty","lwd","col.fill","col","color","colour",
             "linewidth","linetype","fill","alpha","bty","las","cex.axis","cex.lab","cex.main","theme",
             .robma_base_plot_params)
  options <- dots[setdiff(names(dots), style)]
  args <- c(list(object, kind), supplied, options)
  panel <- do.call(prepare_plot, args, quote = TRUE)
  if (data_only) return(switch(kind, zplot_hist = panel$payload$histogram,
                               zplot_lines = panel$payload$curve, panel$payload))
  do.call(draw_plot, c(list(panel, plot_type, add = add), dots[intersect(names(dots), style)]),
          quote = TRUE)
}

#' @title Plot z densities and a histogram
#'
#' @description Plots a zplot visualization showing the histogram of observed
#' z-statistics overlaid with model-implied densities.
#'
#' @details The mean density and pointwise Harrell-Davis quantiles use the
#' selected posterior draws. See [as_zplot()] for the fitted and extrapolated
#' populations. Each interior selection cutoff appears twice in the fitted
#' curve, once for each one-sided limit. Local colour, line type and line width
#' override global aliases. The fitted and extrapolated curves can specify
#' their own integration controls, \code{probs}, \code{plot_ci},
#' \code{max_samples}, parallel settings and grid arguments \code{from},
#' \code{to}, \code{by} and \code{length.out}. The prepared panel records the
#' number of draws, predictive reference and interval probabilities separately
#' for each layer. Histogram counts include only the displayed range, with a
#' separate count of omitted observations. Use [prepare_plot()] and
#' [draw_plot()] to save and redraw a plot without the fit.
#'
#' @param x A result of [as_zplot()].
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @param probs Two increasing probabilities strictly between zero and one for
#' the pointwise bands.
#'
#' @param max_samples Maximum posterior draws for each density. The default is 10000, or 1000 for [brma.mv()] and
#' [bselmodel.mv()] and for extrapolated curves of selection models that publish several estimates together.
#'
#' @param plot_fit Show the fitted reporting distribution.
#'
#' @param plot_extrapolation Show the extrapolated reference.
#'
#' @param plot_ci Display pointwise credible bands.
#'
#' @param plot_thresholds Mark interior selection cutoffs.
#'
#' @param from Lower z limit.
#'
#' @param to Upper z limit.
#'
#' @param by.hist Histogram break spacing.
#'
#' @param length.out.hist Alternative histogram grid length.
#'
#' @param by.lines Density grid spacing.
#'
#' @param length.out.lines Alternative density grid length.
#'
#' @param dots_hist Histogram settings.
#'
#' @param dots_fit Fitted curve settings.
#'
#' @param dots_extrapolation Reference curve settings.
#'
#' @param dots_thresholds Selection cutoff settings.
#'
#' @param integration_control Numerical projection settings from
#' \code{set_selection_likelihood_control()}. The stored controls apply to curves
#' unless overridden.
#'
#' @param parallel Use a socket cluster to evaluate disjoint posterior row ranges
#' in their original order. Serial by default.
#'
#' @param cores Maximum workers when parallel evaluation is enabled.
#'
#' @param ... Named display arguments. Use `as_data = TRUE` for numerical values.
#'
#' @return An invisible base graphics result or a ggplot. With `as_data = TRUE`,
#' a list of the computed plot data.
#'
#' @seealso [hist.zplot_brma()], [lines.zplot_brma()]
#' @method plot zplot_brma
plot.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                            max_samples = NULL,
                            plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                            plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                            length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                            dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                            dots_thresholds = NULL, integration_control = x[["zplot"]][["data"]][["integration_control"]],
                            parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  options <- mget(setdiff(names(formals(plot.zplot_brma)), c("x","plot_type","...")), envir = environment(), inherits = FALSE)
  .z_live(x, "zplot", options, list(...), plot_type)
}

#' @title Histogram of observed z values
#'
#' @description Plots a histogram of observed z-values from the meta-analysis.
#'
#' @details Breaks align with selection thresholds. Bins count only the
#' displayed range. Density divides the count by the full number of
#' observations and bin width. A value on an interior break belongs to the bin
#' on its left. Both outer limits are included. Prepared data retain the number
#' outside the range.
#'
#' @param x A result of [as_zplot()].
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @param from Lower z limit.
#'
#' @param to Upper z limit.
#'
#' @param by Spacing of the grid.
#'
#' @param length.out Optional grid length of at least two, overriding spacing.
#'
#' @param add Add to an existing base plot.
#'
#' @param plot_thresholds Mark interior selection cutoffs.
#'
#' @param dots_thresholds Threshold settings.
#'
#' @param dots_hist Histogram settings. Local colour, line type and line width
#' override global aliases.
#'
#' @param dots_all Shared style settings.
#'
#' @param ... Named display arguments. Use `as_data = TRUE` for numerical values.
#'
#' @return \code{NULL} invisibly for base graphics, a ggplot2 object, or a data
#' frame with columns \code{x}, \code{density}, and \code{breaks} (bin widths)
#' when \code{as_data = TRUE}.
#'
#' @seealso [plot.zplot_brma()], [lines.zplot_brma()]
#' @method hist zplot_brma
hist.zplot_brma <- function(x, plot_type = "base", from = -6, to = 6, by = .5, length.out = NULL,
                            add = FALSE, plot_thresholds = TRUE, dots_thresholds = NULL,
                            dots_hist = NULL, dots_all = NULL, ...) {
  .z_record(x)
  .z_live(x, "zplot_hist", list(from = from, to = to, by = by, length.out = length.out,
    plot_thresholds = plot_thresholds, dots_thresholds = dots_thresholds,
    dots_hist = dots_hist, dots_all = dots_all), list(...), plot_type, add)
}

#' @title Add model-implied z densities
#'
#' @description Adds model-implied density lines to an existing zplot.
#'
#' @details The mean density and pointwise Harrell-Davis quantiles use the
#' selected posterior draws. See [as_zplot()] for the fitted and extrapolated
#' populations.
#'
#' @param x A result of [as_zplot()].
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @param probs Two increasing probabilities strictly between zero and one for
#' the pointwise bands.
#'
#' @param max_samples Maximum posterior draws for each density. The default is 10000, or 1000 for [brma.mv()] and
#' [bselmodel.mv()] and for extrapolated curves of selection models that publish several estimates together.
#'
#' @param plot_ci Display pointwise credible bands.
#'
#' @param extrapolate Display the reference curve defined in [as_zplot()]. The
#' extrapolation of selection models can have total mass other than one. At each
#' interior selection cutoff the fitted curve retains both one-sided limits.
#'
#' @param from Lower z limit.
#'
#' @param to Upper z limit.
#'
#' @param by Spacing of the grid.
#'
#' @param length.out Optional grid length of at least two, overriding spacing.
#'
#' @param col Line colour.
#'
#' @param as_data Return the numerical curve.
#'
#' @param integration_control Numerical projection settings from
#' \code{set_selection_likelihood_control()}. The stored controls apply to curves
#' unless overridden.
#'
#' @param parallel Use a socket cluster to evaluate disjoint posterior row ranges
#' in their original order. Serial by default.
#'
#' @param cores Maximum workers when parallel evaluation is enabled.
#'
#' @param ... Additional display options.
#'
#' @return \code{NULL} invisibly for base graphics, ggplot2 layers for ggplot, or
#' a data frame with columns \code{x}, \code{y}, \code{y_lCI}, \code{y_uCI} if
#' \code{as_data = TRUE}.
#'
#' @seealso [hist.zplot_brma()], [plot.zplot_brma()]
#' @method lines zplot_brma
lines.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                             max_samples = NULL,
                             plot_ci = TRUE, extrapolate = FALSE, from = -6, to = 6,
                             by = .05, length.out = NULL, col = "black", as_data = FALSE,
                             integration_control = x[["zplot"]][["data"]][["integration_control"]],
                             parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  panel <- prepare_plot(x, "zplot_lines", probs = probs, max_samples = max_samples,
                        plot_ci = plot_ci, extrapolate = extrapolate, from = from, to = to,
                        by = by, length.out = length.out, col = col,
                        integration_control = integration_control, parallel = parallel, cores = cores)
  .plot_flag(as_data, "as_data")
  if (as_data) return(panel$payload$curve)
  draw_plot(panel, plot_type, ..., add = TRUE)
}

.z_layers <- function(values, gg, interval, style, default) {
  .data <- NULL
  ink <- .chart_or(style[["col"]], default)
  fill <- if (is.null(style$col.fill)) {
    grDevices::adjustcolor(ink, alpha.f = .chart_or(style$alpha, .30))
  } else if (!is.null(style$alpha)) {
    grDevices::adjustcolor(style$col.fill, alpha.f = style$alpha)
  } else {
    style$col.fill
  }
  type <- .chart_or(style$lty, 1)
  width <- .chart_or(style$lwd, if (gg) .7 else 2)
  if (gg) {
    ribbon <- if (interval) ggplot2::geom_ribbon(data = values,
      mapping = ggplot2::aes(x = .data$x, ymin = .data$y_lCI, ymax = .data$y_uCI),
      fill = fill, inherit.aes = FALSE)
    line <- ggplot2::geom_line(data = values, mapping = ggplot2::aes(x = .data$x, y = .data$y),
                              colour = ink, linewidth = width, linetype = type, inherit.aes = FALSE)
    return(Filter(Negate(is.null), list(ribbon, line)))
  }
  if (interval) graphics::polygon(c(values$x, rev(values$x)), c(values$y_lCI, rev(values$y_uCI)),
                                  col = fill, border = NA)
  graphics::lines(values$x, values$y, lwd = width, lty = type, col = ink)
  invisible(NULL)
}

.draw_zchart <- function(kind, p, gg, main, xlab, ylab, col, xlim, ylim, dots) {
  add <- .chart_or(dots[["add"]], FALSE)
  .plot_flag(add, "add")
  if (add && gg && kind == "zplot_hist") .plot_error("Combine ggplot histogram and line layers with '+'.")
  las <- .chart_or(dots[["las"]], 1)
  bty <- .chart_or(dots[["bty"]], "n")
  cex_axis <- dots[["cex.axis"]]
  cex_lab <- dots[["cex.lab"]]
  cex_main <- dots[["cex.main"]]
  user_theme <- dots[["theme"]]
  base_extra <- if (!gg && length(dots)) dots[intersect(names(dots), .robma_base_plot_params)] else list()
  if (length(base_extra)) dots[names(base_extra)] <- NULL
  dots[c("add", "las", "bty", "cex.axis", "cex.lab", "cex.main", "theme")] <- NULL
  if (!is.null(col)) {
    if (any(c("col", "color", "colour") %in% names(dots))) {
      .plot_error("Conflicting graphical options supplied: col and color/colour.")
    }
    dots$col <- col
  }
  global <- .layer_style(dots, .layer_style(p$style$all))
  if (kind == "zplot_lines") {
    return(.z_layers(p$curve, gg, p$plot_ci, global, p$col))
  }
  bars <- p$histogram
  fitted_ci <- isTRUE(p$target$fitted$plot_ci)
  extrapolated_ci <- isTRUE(p$target$extrapolated$plot_ci)
  user_xlim <- !is.null(xlim)
  user_ylim <- !is.null(ylim)
  if (is.null(xlab)) xlab <- "Z-Statistic"
  if (is.null(ylab)) ylab <- "Density"
  hist <- .layer_style(p$style$histogram, global)
  boundary <- .chart_or(hist[["col"]], "gray60")
  fill <- .chart_or(hist$col.fill, NA)
  if (!is.null(hist$alpha) && any(!is.na(fill))) {
    ok <- !is.na(fill)
    fill[ok] <- grDevices::adjustcolor(fill[ok], alpha.f = hist$alpha)
  }
  style <- .layer_style(p$style$thresholds, global)
  limits <- .chart_or(style[["col"]], "red")
  type <- .chart_or(style$lty, 3)
  width <- .chart_or(style$lwd, if (gg) .5 else 1)
  x_raw <- if (user_xlim) xlim else range(bars$x - bars$breaks/2, bars$x + bars$breaks/2)
  x_ax <- BayesTools::bt_pretty_axes(range(x_raw), support = c(-Inf, Inf), enclose = !user_xlim)
  if (!user_xlim) xlim <- x_ax$limits
  y_raw_max <- max(c(bars$density, p$fitted$y, p$extrapolated$y,
                     if (fitted_ci) p$fitted$y_uCI, if (extrapolated_ci) p$extrapolated$y_uCI), na.rm = TRUE)
  y_ax <- BayesTools::bt_pretty_axes(if (user_ylim) range(ylim) else c(0, y_raw_max),
                                     support = c(0, Inf), include_zero = !user_ylim, enclose = !user_ylim)
  if (!user_ylim) ylim <- y_ax$limits
  if (gg) {
    .data <- NULL
    use_theme <- if (!is.null(user_theme)) user_theme else theme_robma(legend_position = "none")
    chart <- ggplot2::ggplot() +
      ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = .data$x - .data$breaks/2,
        xmax = .data$x + .data$breaks/2, ymax = .data$density), ymin = 0,
        colour = boundary, fill = fill, linewidth = .chart_or(hist$lwd, .5),
        linetype = .chart_or(hist$lty, 1)) +
      ggplot2::scale_x_continuous(
        breaks = if (user_xlim) ggplot2::waiver() else x_ax$ticks,
        labels = if (user_xlim) ggplot2::waiver() else x_ax$labels,
        expand = ggplot2::expansion(mult = 0.04)
      ) +
      ggplot2::scale_y_continuous(
        breaks = if (user_ylim) ggplot2::waiver() else y_ax$ticks,
        labels = if (user_ylim) ggplot2::waiver() else y_ax$labels,
        expand = ggplot2::expansion(mult = 0.04)
      ) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = TRUE) +
      ggplot2::guides(
        x = ggplot2::guide_axis(cap = if (user_xlim) "none" else "both"),
        y = ggplot2::guide_axis(cap = if (user_ylim) "none" else "both")
      ) +
      ggplot2::labs(x = xlab, y = ylab, title = main) + use_theme
    extra_th <- list()
    if (!is.null(cex_axis)) extra_th$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex_axis))
    if (!is.null(cex_lab)) extra_th$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex_lab))
    if (!is.null(cex_main)) extra_th$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex_main))
    if (length(extra_th)) chart <- chart + do.call(ggplot2::theme, extra_th)
    if (length(p$thresholds)) chart <- chart +
      ggplot2::geom_vline(xintercept = p$thresholds, colour = limits, linetype = type, linewidth = width)
    attr(chart, "sec_axis") <- FALSE
  } else {
    if (!add) {
      use_cex_axis <- .chart_or(cex_axis, graphics::par("cex.axis"))
      use_cex_lab  <- .chart_or(cex_lab,  graphics::par("cex.lab"))
      use_cex_main <- .chart_or(cex_main, graphics::par("cex.main"))
      axis_extra <- base_extra[intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))]
      plot_args <- list(
        x = NA_real_, y = NA_real_, xlim = xlim, ylim = ylim, type = "n",
        xlab = xlab, ylab = ylab, main = main,
        xaxt = .chart_or(base_extra[["xaxt"]], "n"), yaxt = .chart_or(base_extra[["yaxt"]], "n"),
        xaxs = .chart_or(base_extra[["xaxs"]], "r"), yaxs = .chart_or(base_extra[["yaxs"]], "r"),
        bty = "n", las = las, cex.lab = use_cex_lab, cex.main = use_cex_main
      )
      extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
      if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
      do.call(graphics::plot, plot_args, quote = TRUE)
      if (!isFALSE(base_extra[["axes"]])) {
        if (is.null(base_extra[["xaxt"]])) {
          .draw_robma_base_axis(1L, x_ax$ticks, x_ax$labels, xlim, user_xlim, las, use_cex_axis, axis_extra)
        }
        if (is.null(base_extra[["yaxt"]])) {
          .draw_robma_base_axis(2L, y_ax$ticks, y_ax$labels, ylim, user_ylim, las, use_cex_axis, axis_extra)
        }
        if (!identical(bty, "n")) graphics::box(bty = bty)
      }
    }
    graphics::rect(bars$x - bars$breaks/2, 0, bars$x + bars$breaks/2, bars$density,
                   border = boundary, col = fill, lty = .chart_or(hist$lty, 1), lwd = .chart_or(hist$lwd, 1))
    if (length(p$thresholds)) graphics::abline(v = p$thresholds, col = limits, lty = type, lwd = width)
  }
  if (!is.null(p$fitted)) {
    layers <- .z_layers(p$fitted, gg, fitted_ci, .layer_style(p$style$fit, global), "black")
    if (gg) chart <- chart + layers
  }
  if (!is.null(p$extrapolated)) {
    layers <- .z_layers(p$extrapolated, gg, extrapolated_ci, .layer_style(p$style$extrapolation, global), "blue")
    if (gg) chart <- chart + layers
  }
  if (gg) return(chart)
  invisible(NULL)
}
