#' @name add_marglik.brma
#' @title Add Marginal Likelihood to brma Objects
#'
#' @description Compute the joint marginal likelihood of the observed data under
#' the fitted model and its priors. Save the returned fit for subsequent evidence
#' comparisons.
#'
#' @details Bridge sampling uses \code{BayesTools::bt_bridge()} on the continuous
#' coordinates of the fitted model. Posterior draws are split within chains.
#' Point priors remain at their declared values and deterministic reported
#' coordinates are reconstructed. Cumulative selection weights use independent
#' ratios of successive Dirichlet tail sums. Independent weights use the prior's
#' declared scale, including log weights when specified. For count models the
#' bridge includes all declared auxiliary effects and their densities. Gaussian
#' cluster effects are integrated analytically, including differing study scales
#' and likelihood powers. Selection models retain their conditioning effects.
#' Correlated Gaussian observations contribute their full joint likelihood. Fully
#' fixed models have an exact likelihood and no bridge object. For models with
#' inclusion indicators, mixtures or multiple publication mechanisms, the bridge
#' uses the model states and their prior masses. Eligible Gaussian states can use
#' deterministic integration. Proposal simulation uses the seed recorded at
#' fitting, restoring the caller's random-number state after a seeded call. With
#' a null fit seed it uses the current random stream. A finite estimate at the
#' iteration limit can remain available with a
#' \code{BayesTools_marglik_iteration_limit} warning. A non-finite result raises
#' \code{RoBMA_marglik_repetition_failure} and a rank-deficient proposal raises
#' \code{RoBMA_marglik_rank_deficiency}.
#'
#' For independent normal observations, deterministic quadrature supports
#' independent untruncated Gaussian or constant location coefficients and a
#' single heterogeneity scale. The direct quadrature method requires a model
#' without a publication mechanism, scale regression, observation weights,
#' `cluster` or `V` (even diagonal). Numeric prior multipliers rescale the
#' design columns. Use a bridge for stochastic multipliers. The coefficient
#' integral is Gaussian. The scale integral uses the normalized prior over its
#' entire nonnegative support, including exact zero under a point prior. The
#' integration mesh spans the prior quantiles and data scales, with additional
#' intervals around concentrated priors and across wide ranges. Each interval
#' uses relative tolerance \eqn{10^{-8}}. An aggregate estimated relative error
#' above \eqn{10^{-6}} causes a refusal. In eligible model averages, all
#' combinations of up to eight gates contribute according to their prior
#' probabilities. Each gate contributes once for its entire coefficient group.
#'
#' Deterministic quadrature requires `parallel = FALSE` and one repetition.
#' Updating the analysis recomputes stored results under their recorded settings
#' or drops them according to `recompute`.
#'
#' @param object A fitted analysis.
#'
#' @param ... Unused.
#'
#' @param parallel Run bridge evaluations in parallel. The default inherits the
#' fitted setting.
#'
#' @param cores Positive worker count for parallel evaluation. The default
#' inherits the fitted setting, subject to the package core limit.
#'
#' @param repetitions Number of independent sets of bridge proposals.
#'
#' @param method Use \code{"normal"} for a Gaussian bridge proposal or
#' \code{"warp3"} for the warp transformation. Explicit \code{"quadrature"}
#' selects deterministic Gaussian integration.
#'
#' @param maxiter Maximum iterations per bridge.
#'
#' @param silent Suppress bridge progress output.
#'
#' @return The analysis with log evidence, computation settings and any bridge
#' result attached.
#'
#' @seealso [logml.brma()], [bridge_sampler.brma()], [bf.brma()], [post_prob.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit <- add_marglik(fit)
#'
#'   bridge <- bridge_sampler(fit)
#'   print(bridge)
#'
#'   logml(fit)
#' }
#'
#' fit <- brma(yi = c(.1, -.2, .3), sei = rep(.2, 3),
#'             measure = "SMD", seed = 12L)
#' set.seed(12L)
#' scored <- add_marglik(add_waic(add_loo(fit)))
#' logml(scored)
#' BayesTools::bt_bridge_error_measures(bridge_sampler(scored))
#' loo(scored)
#' waic(scored)
#' }
#' @order 1
#' @rdname add_marglik.brma
add_marglik <- function(object, ...) UseMethod("add_marglik")

#' @name add_loo.brma
#' @title Add LOO-PSIS to brma Objects
#'
#' @description Compute approximate leave-one-out cross-validation (LOO-CV) using
#' Pareto smoothed importance sampling (PSIS) for brma model objects and store
#' the result in the object.
#'
#' @details Scores use the deletion targets of [log_lik()]. Updating the analysis
#' recomputes the stored results or drops them according to `recompute`.
#'
#' Estimate deletion leaves the other observations in the dependency block in
#' place. In a Gaussian fit without selection this integrates the local
#' Gaussian effects conditional on the retained observations. With observation
#' powers, deletion removes the full powered row contribution. The unit is one
#' retained row, even when several rows share a study label. Cluster deletion
#' requires a fit with the explicit `cluster` argument and uses one joint
#' contribution for its members. A selection model preserves the fitted
#' reporting event, including retained competitors in a best-result group.
#'
#' Each finite constant column receives uniform weights and Pareto k equal to
#' zero without fitting a tail. For varying columns the calculation subtracts a
#' column constant before estimating relative efficiencies and restores the
#' offset in the scores. Use [check_loo()] to inspect problematic tails. See
#' \insertCite{vehtari2017practical,vehtari2024pareto}{RoBMA} for predictive
#' assessment and PSIS.
#'
#' @param object A fitted analysis.
#'
#' @param ... Unused.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @param r_eff One positive relative efficiency or one value per deletion unit.
#' The default uses the likelihood draws within the fitted chains. A constant
#' likelihood has exact uniform importance weights.
#'
#' @param parallel Logical. Enable parallel evaluation.
#'
#' @references \insertAllCited{}
#'
#' @return The analysis with PSIS-LOO scores and settings attached. Retrieve
#' the result with `loo(object, unit = ...)` on the returned fit. Estimate and
#' cluster results are stored separately. Supplying fresh controls to `loo()`
#' recomputes a score without updating the fit.
#'
#' @seealso [loo.brma()], [loo_compare.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- bPET(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit <- add_loo(fit)
#'   loo_fit <- loo(fit)
#'   print(loo_fit)
#'   plot(loo_fit)
#' }
#' }
#' @order 1
#' @rdname add_loo.brma
add_loo <- function(object, ...) UseMethod("add_loo")

.evidence_error <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_evidence_error", "RoBMA_error"), call = NULL))
}

# Write beta = m + S z with independent standard normals z. A point
# coefficient shifts the mean but contributes no column to the Gaussian
# integral. The factorization below has dimension equal to the number of
# uncertain coefficients, irrespective of the number of studies.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian evidence conditional on heterogeneity
#'
#' Integrate the location coefficients of one model state.
#'
#' @section Model and estimand of the coefficient integral:
#' Given \eqn{\tau}, let \eqn{y\mid\beta\sim N(X\beta,D^2)} with
#' \eqn{D_{ii}=\sqrt{\mathrm{se}_i^2+\tau^2}}. Independent normal and point
#' priors give \eqn{\beta=m+Sz}, with `means` \eqn{m}, one scaled unit
#' column in \eqn{S} per uncertain coefficient and \eqn{z\sim N_k(0,I)}.
#' The returned function evaluates \eqn{\log p(y\mid\tau)}.
#'
#' @section Derivation:
#' 1. `residual` is \eqn{y-Xm}, `loading` is \eqn{XS}. Set
#'    \eqn{b=D^{-1}(y-Xm)}, \eqn{U=D^{-1}XS} (`u`).
#'    Standardizing the observations contributes \eqn{-\sum_i\log D_{ii}}.
#' 2. With \eqn{A=I+U^\top U} and `center` \eqn{c=A^{-1}U^\top b}, expand
#' \deqn{\|b-Uz\|^2+\|z\|^2=(z-c)^\top A(z-c)+\|b-Uc\|^2+\|c\|^2.}
#' 3. Integrating the first term in the exponent supplies
#'    \eqn{(2\pi)^{k/2}|A|^{-1/2}}. The prior constant cancels the power
#'    of \eqn{2\pi}. With `factor` \eqn{R^\top R=A} and `rss` the last
#'    two squared norms, the log density is
#' \deqn{-\tfrac12(n\log(2\pi)+\mathrm{rss})-\sum_i\log D_{ii}-\sum_j\log R_{jj}.}
#'
#' @section What must not change:
#' Points shift the mean without contributing integration axes. With no
#' free coefficients the normalized independent log densities suffice.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-evidence.R`
#' @noRd
.gaussian_evidence <- function(y, se, design, coefficients) {
  normal <- vapply(coefficients, function(law) {
    if (law$distribution == "point") return(FALSE)
    if (law$distribution != "normal" || is.finite(law$lower) || is.finite(law$upper)) {
      .unsupported("Marginal likelihood with a truncated or non-Gaussian coefficient")
    }
    TRUE
  }, logical(1))
  means <- vapply(coefficients, function(law) {
    if (law$distribution == "point") law$parameters$location else law$parameters$mean
  }, numeric(1))
  residual <- y - as.numeric(design %*% means)
  scales <- vapply(coefficients[normal], function(law) law$parameters$sd, numeric(1))
  k <- length(scales)
  if (k) loading <- sweep(design[, normal, drop = FALSE], 2L, scales, "*")

  function(tau) {
    # Stable hypot(se, tau), including exactly tau = 0.
    largest <- pmax(se, tau)
    sd <- largest * sqrt((se / largest)^2 + (tau / largest)^2)
    if (!k) return(sum(stats::dnorm(residual, 0, sd, log = TRUE)))
    u <- loading / sd
    b <- residual / sd
    factor <- tryCatch(chol(diag(k) + crossprod(u)), error = function(e) {
      .evidence_error("The Gaussian prior integral is ill-conditioned. Rescale the response or predictors.")
    })
    center <- backsolve(factor, forwardsolve(t(factor), crossprod(u, b)))
    # Evaluate the residual sum of squares without subtracting nearly
    # equal quadratic forms. The determinant lemma gives the normalizer.
    rss <- sum((b - u %*% center)^2) + sum(center^2)
    -.5 * (length(y) * log(2 * pi) + rss) - sum(log(sd)) - sum(log(diag(factor)))
  }
}

.heterogeneity_grid <- function(lo, hi, interior, quantiles) {
  # A wide finite interval beyond the last prior quantile can contain
  # most of the posterior. All initial integration nodes may miss the
  # peak and report exactly zero error. Keep adjacent positive pilot
  # scales within a factor of four, including the final finite endpoint.
  # A narrow prior away from zero needs local cuts around its median as
  # well. Continue from each outer quantile up to one prior-median unit.
  for (edge in quantiles[c(1L, 3L)]) {
    step <- edge - 1
    while (step != 0 && abs(step) < .25) {
      step <- 4 * step
      next_cut <- 1 + step
      if (next_cut > lo && next_cut < hi) interior <- c(interior, next_cut)
    }
  }
  cuts <- sort(unique(c(lo, interior, hi)))
  positive <- log(cuts[is.finite(cuts) & cuts > 0])
  for (j in which(diff(positive) > log(4))) {
    gap <- positive[c(j, j + 1L)]
    n <- max(2L, ceiling(diff(gap) / log(4)))
    cuts <- c(cuts, exp(seq(gap[1L], gap[2L], length.out = n + 1L)[2:n]))
  }
  sort(unique(cuts))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence averaged over the heterogeneity SD
#'
#' `.heterogeneity_grid()` partitions the prior support for quadrature.
#'
#' @section Model and estimand of the scale integral:
#' Given the log coefficient integral \eqn{\ell(t)} from `.gaussian_evidence()`
#' and proper SD law \eqn{P}, return \eqn{\log\int e^{\ell(t)}\,dP(t)}.
#' For a point at \eqn{t_0}, including zero, this is \eqn{\ell(t_0)}.
#'
#' @section Derivation:
#' 1. For a density \eqn{p}, ask `BayesTools::bt_quantile()` for probabilities
#'    0.001, 0.5 and 0.999 of `law`. Substitute \eqn{t=ux} with median
#'    `unit` \eqn{u}. `BayesTools::bt_log_density()` takes `law` and `tau`.
#'    The log integrand including the Jacobian is
#' \deqn{k(x)=\ell(ux)+\log p(ux)+\log u.}
#' 2. Split at prior and data scales. Expand distances from the median by
#'    factors of four and subdivide finite positive gaps on a log scale.
#'    Search near the highest finite pilot value for an additional cut.
#' 3. For `shift` \eqn{a} near the peak, sum `integrate` results
#'    \eqn{I_j=\int_{x_j}^{x_{j+1}}\exp(k(x)-a)\,dx}. Return
#'    \eqn{a+\log\sum_j I_j}. Require positive finite `total` and summed
#'    estimated absolute error at most \eqn{10^{-6}} times `total`.
#'
#' @section What must not change:
#' Include both tails. Pilot quantiles choose intervals, never prior limits.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R`
#' @noRd
.integrate_heterogeneity <- function(likelihood, law, y, se) {
  if (law$lower < 0) .unsupported("Marginal likelihood with negative heterogeneity support")
  if (law$distribution == "point") return(likelihood(law$parameters$location))
  if (.improper_law(law)) .unsupported("Deterministic quadrature with an improper prior of the heterogeneity", "Use the bridge of add_marglik().")

  # Partition at prior and observation scales. The full support, including
  # an infinite upper tail, enters the integral. The pilot maximum is only
  # a common scaling constant for the numerical integration.
  quantiles <- BayesTools::bt_quantile(law, c(.001, .5, .999))
  # Integrate in prior-median units. Otherwise the first evaluation of
  # an infinite tail can miss it entirely after changing response units.
  unit <- quantiles[2L]
  if (!.positive(unit)) .evidence_error("The heterogeneity median cannot be represented.")
  lo <- law$lower / unit
  hi <- law$upper / unit
  pilot <- c(quantiles, min(se), stats::median(se), max(abs(y))) / unit
  interior <- pilot[pilot > lo & pilot < hi]
  if (!length(interior) || any(!is.finite(pilot)) || (is.finite(law$upper) && !is.finite(hi))) {
    .evidence_error("The heterogeneity interval cannot be resolved.")
  }
  kernel <- function(x) {
    tau <- x * unit
    if (any(!is.finite(tau))) .evidence_error("Rescale the heterogeneity prior and study effects.")
    BayesTools::bt_log_density(law, tau) + vapply(tau, likelihood, numeric(1)) + log(unit)
  }
  cuts <- .heterogeneity_grid(lo, hi, interior, quantiles / unit)
  finite <- cuts[is.finite(cuts)]
  heights <- kernel(finite)
  heights[!is.finite(heights)] <- -Inf
  if (!any(is.finite(heights))) .evidence_error("The marginal likelihood cannot be scaled.")
  peak <- which.max(heights)
  bounds <- finite[c(max(1L, peak - 1L), min(length(finite), peak + 1L))]
  mode <- stats::optimize(kernel, bounds, maximum = TRUE)
  shift <- max(heights, mode$objective)
  cuts <- sort(unique(c(cuts, mode$maximum)))
  integrand <- function(x) exp(kernel(x) - shift)
  total <- error <- 0
  for (i in seq_len(length(cuts) - 1L)) {
    part <- tryCatch(stats::integrate(integrand, cuts[i], cuts[i + 1L],
                                     rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L),
      error = function(e) .evidence_error(paste("Heterogeneity integration failed.", conditionMessage(e))))
    total <- total + part$value
    error <- error + part$abs.error
  }
  if (!is.finite(total) || total <= 0 || !is.finite(error) || error > total * 1e-6) {
    .evidence_error("The heterogeneity integral did not achieve the required precision.")
  }
  shift + log(total)
}

.can_gaussian_evidence <- function(analysis, allow_none_bias = FALSE) {
  if ((!is.null(analysis$family) && analysis$family != "normal") ||
      !is.null(analysis$scale) || !is.null(analysis$V) || !is.null(analysis$weights) ||
      isTRUE(analysis$multilevel) || !is.null(analysis$cluster) || !is.null(analysis$budget)) {
    return(FALSE)
  }
  if (!is.null(analysis$bias) && (!allow_none_bias || !any(analysis$bias$kind == "none"))) {
    return(FALSE)
  }
  model <- analysis$fit$model
  ids <- analysis$design$ids
  identical(names(model$priors), c(ids, "tau"))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence at specified gates and mixture choices
#'
#' Resolve the laws conditional on a model state.
#'
#' @section Model and estimand of the Gaussian state evidence:
#' For gate assignments \eqn{g} and any specified mixture labels, let
#' \eqn{p_c} be the conditional probabilities of the remaining components.
#' The target is \eqn{\log\sum_c p_c\,p(y\mid g,c)}.
#'
#' @section Derivation:
#' 1. Substitute `nulls` for every ID in an inactive group and select any
#'    specified `mix_choice`. The probabilities of fixed labels belong outside.
#' 2. A constant multiplier \eqn{d_j} gives \eqn{x_j(d_j\beta_j)=(d_j x_j)\beta_j}.
#'    Scale `design`, keeping the prior coordinate and its original measure.
#' 3. `BayesTools::bt_components()` takes the resolved `laws`. For each
#'    returned branch add its log probability to `.integrate_heterogeneity()`
#'    applied to `.gaussian_evidence()`. Sum exponentials relative to their maximum.
#'
#' @section What must not change:
#' The direct calculation requires constant multipliers and eligible coefficient
#' priors. A stochastic multiplier remains part of the joint bridge.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R` and `tests/testthat/test-milestone6-product-bridge.R`
#' @noRd
.gaussian_state_log_evidence <- function(analysis, gate_on, mix_choice = NULL) {
  model <- analysis$fit$model
  ids <- analysis$design$ids
  gates <- names(model$gates)
  laws <- model$priors
  if (length(gates)) {
    on <- unname(as.logical(gate_on[gates]))
    inactive <- names(model$groups)[model$groups %in% gates[!on]]
    if (length(inactive)) laws[inactive] <- model$nulls[inactive]
  }
  if (length(mix_choice)) {
    for (id in names(mix_choice)) {
      ch <- mix_choice[[id]]
      if (!is.na(ch) && ch > 0L && inherits(laws[[id]], "bt_mixture")) {
        laws[[id]] <- laws[[id]]$laws[[ch]]
      }
    }
  }
  design <- analysis$design$matrix
  for (id in names(model$modifiers)) {
    multiplier <- model$modifiers[[id]]
    if (is.character(multiplier)) {
      source <- laws[[multiplier]]
      if (source$distribution != "point") {
        .unsupported("Deterministic quadrature with stochastic coefficient multipliers", "Use add_marglik().")
      }
      multiplier <- source$lower
    }
    design[, id] <- multiplier * design[, id]
  }
  component <- vapply(BayesTools::bt_components(laws), function(branch) {
    likelihood <- .gaussian_evidence(analysis$y, analysis$se, design, branch$laws[ids])
    log(branch$probability) + .integrate_heterogeneity(likelihood, branch$laws[["tau"]], analysis$y, analysis$se)
  }, 0)
  max(component) + log(sum(exp(component - max(component))))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence across Gaussian inclusion states
#'
#' Average with the declared prior gate probabilities.
#'
#' @section Model and estimand of the model-averaged normalizing constant:
#' For independent binary gates \eqn{g_j} with prior probabilities
#' \eqn{\pi_j} and state evidence \eqn{Z_g=p(y\mid g)}, the evidence is
#' \deqn{Z=\sum_g Z_g p_g,\qquad p_g=\prod_j\pi_j^{g_j}(1-\pi_j)^{1-g_j}.}
#'
#' @section Derivation:
#' 1. Enumerate bit patterns for up to eight gates. For each pattern
#'    add the selected log probabilities to `.gaussian_state_log_evidence()`.
#' 2. With `terms` \eqn{t_g=\log Z_g+\log p_g} and `peak` \eqn{a=\max_g t_g},
#'    return \eqn{\log Z=a+\log\sum_g\exp(t_g-a)}.
#' 3. The same masses imply \eqn{P(g_j=1\mid y)=\sum_{g:g_j=1}e^{t_g}/Z}.
#'    Dividing its odds by \eqn{\pi_j/(1-\pi_j)} defines inclusion evidence
#'    for a nondegenerate gate. This function returns only log evidence.
#'    Posterior tables estimate inclusion from the fitted events in `.new_analysis()`.
#'
#' @section What must not change:
#' Count each shared gate once, including states absent from the sample.
#' Posterior frequencies are not prior model weights.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-milestone6-product-bridge.R`
#' @noRd
.log_evidence <- function(analysis) {
  if ((!is.null(analysis$family) && analysis$family != "normal") || !is.null(analysis$bias) ||
      !is.null(analysis$scale) || !is.null(analysis$V) || !is.null(analysis$weights) ||
      isTRUE(analysis$multilevel) || !is.null(analysis$cluster)) {
    .unsupported("Gaussian quadrature for this model", "Use add_marglik() where a joint bridge is available.")
  }
  model <- analysis$fit$model
  ids <- analysis$design$ids
  if (!identical(names(model$priors), c(ids, "tau"))) {
    .unsupported("Marginal likelihood for this parameter layout")
  }
  # Each shared gate contributes its prior probability once. Integrate the
  # conditional likelihood even for branches absent from the stored draws.
  gates <- names(model$gates)
  if (length(gates) > 8L) .unsupported("Marginal likelihood with more than eight inclusion gates")
  probabilities <- model$inclusion[gates]
  terms <- vapply(seq_len(2^length(gates)) - 1L, function(index) {
    on <- as.logical(intToBits(index)[seq_along(gates)])
    names(on) <- gates
    value <- .gaussian_state_log_evidence(analysis, on)
    value + sum(log(probabilities[on])) + sum(log1p(-probabilities[!on]))
  }, numeric(1))
  if (any(!is.finite(terms))) .evidence_error("A model's log marginal likelihood is not finite.")
  peak <- max(terms)
  peak + log(sum(exp(terms - peak)))
}

# BayesTools binds the model and auxiliary priors. Publication models add
# coordinates on the original prior scale. By Dirichlet neutrality the
# successive ratios of tail masses are independent Betas, even when two
# observed intervals share the same local publication weight or when a
# coarse/fine pair uses the nested weight parameterization.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior coordinates for a publication branch
#'
#' `.bias_bridge_spec()` collects these laws and the branch probabilities.
#'
#' @section Model and estimand of the publication prior in the bridge:
#' Conditional on branch `j`, retain the active mechanism's laws, including
#' point slopes. Only free coordinates enter the proposal. Inactive slopes
#' are zero. Without selection the weights are one.
#'
#' @section Derivation:
#' 1. Keep the active PET or PEESE law. For selection, `map` identifies
#'    each global bin's local index. Fixed weights contribute no coordinates.
#'    Independent weights retain their specified raw or log prior scale
#'    with the reference weight fixed to one.
#' 2. For cumulative weights let \eqn{D\sim\mathrm{Dirichlet}(\alpha_1,\ldots,\alpha_K)}
#'    and \eqn{\omega_k=\sum_{j=k}^K D_j}. Set
#'    \eqn{r_k=\omega_{k+1}/\omega_k}, so \eqn{\omega_1=1} and
#'    \eqn{D_k=(1-r_k)\prod_{l<k}r_l} for \eqn{k<K}.
#' 3. The derivative of the first \eqn{K-1} masses with respect to the ratios
#'    is lower triangular with diagonal \eqn{-\omega_k}. Multiplying the
#'    Dirichlet density by \eqn{\prod_{k<K}\omega_k} yields
#' \deqn{\prod_{k<K}\frac{r_k^{A_{k+1}-1}(1-r_k)^{\alpha_k-1}}{B(A_{k+1},\alpha_k)},\qquad A_j=\sum_{l=j}^K\alpha_l.}
#'    The beta constants telescope to the Dirichlet constant. Pass each
#'    shape pair in this order to `BayesTools::prior()`.
#'
#' @section What must not change:
#' Use the marginal law of the chosen mechanism even when fitting coupled
#' nested partitions. Do not assign multiple priors to repeated bins.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/sampling-graph.wl`, `tests/testthat/test-evidence.R` and
#' `tests/testthat/test-milestone6-product-bridge.R`
#' @noRd
.bias_branch_spec <- function(a, j) {
  b <- a$bias
  mechanism <- b$branches[[j]]
  slope_terms <- intersect(c("PET", "PEESE"), b$kind)
  n_bins <- length(b$cuts) - 1L
  omega_names <- if (n_bins > 1L) sprintf("omega[%d]", seq_len(n_bins)) else character()

  zero_slopes <- function(active = character()) {
    inactive <- setdiff(slope_terms, active)
    if (length(inactive)) stats::setNames(rep(0, length(inactive)), inactive) else numeric(0)
  }

  if (mechanism$kind == "none") {
    return(list(type = "none", branch = j, laws = list(), omega = omega_names,
                fixed = if (length(omega_names)) rep(1, length(omega_names)) else NULL,
                map = if (length(omega_names)) seq_along(omega_names) else NULL,
                constants = c(bias_indicator = as.numeric(j), zero_slopes())))
  }
  if (mechanism$kind %in% c("PET", "PEESE")) {
    return(list(type = "coefficient", branch = j,
                laws = stats::setNames(list(mechanism$law), mechanism$kind),
                omega = omega_names,
                fixed = if (length(omega_names)) rep(1, length(omega_names)) else NULL,
                map = if (length(omega_names)) seq_along(omega_names) else NULL,
                constants = c(bias_indicator = as.numeric(j), zero_slopes(mechanism$kind))))
  }
  if (mechanism$kind != "selection") .unsupported("This publication mechanism in a joint bridge")
  bins <- b$map[[j]]
  local <- seq_len(length(mechanism$steps) + 1L)
  omega <- sprintf("omega[%d]", seq_along(bins))
  if (anyNA(match(local, bins)) || !all(omega %in% colnames(a$draws))) {
    .evidence_error("Selection coordinates do not cover the declared weight intervals.")
  }
  weights <- mechanism$weights
  plan <- list(type = weights$type, branch = j, map = bins, omega = omega,
               local = omega[match(local, bins)],
               constants = c(bias_indicator = as.numeric(j), zero_slopes()))
  if (weights$type == "fixed") {
    plan$fixed <- weights$omega
    plan$laws <- list()
  } else if (weights$type == "cumulative") {
    alpha <- weights$alpha
    plan$laws <- lapply(local[-length(local)], function(k) {
      BayesTools::prior("beta", list(sum(alpha[-seq_len(k)]), alpha[k]))
    })
    names(plan$laws) <- paste0("weight_ratio", local[-1L])
    branch_odds <- if (length(b$odds_by_branch) >= j) b$odds_by_branch[[j]] else NULL
    if (is.null(branch_odds) && length(b$branches) == 1L) branch_odds <- b$odds
    if (min(alpha) < 0.5 && is.null(branch_odds)) {
      .evidence_error("Sparse cumulative selection weights require monitored raw logit coordinates.")
    }
    plan$odds <- branch_odds
  } else if (weights$type == "independent") {
    law <- weights$prior
    plan$log_scale <- identical(weights$scale, "log_omega")
    if (!plan$log_scale && law$lower < 0) .evidence_error("A weight prior requires nonnegative support.")
    if (law$distribution == "point") {
      value <- if (plan$log_scale) exp(law$parameters$location) else law$parameters$location
      if (!is.finite(value) || (plan$log_scale && value == 0)) .evidence_error("Invalid fixed selection weight.")
      plan$fixed <- c(1, rep(value, length(local) - 1L))
      plan$laws <- list()
    } else {
      plan$laws <- stats::setNames(rep(list(law), length(local) - 1L), paste0("weight_coordinate", local[-1L]))
    }
  } else .unsupported("This selection prior in a joint bridge")
  plan
}

.bias_bridge_spec <- function(a) {
  b <- a$bias
  if (is.null(b)) return(NULL)
  plans <- lapply(seq_along(b$branches), function(j) .bias_branch_spec(a, j))
  names(plans) <- as.character(seq_along(b$branches))
  if (length(plans) == 1L) {
    return(c(plans[[1L]], list(branches = plans, prior = b$prior, multi = FALSE)))
  }
  list(branches = plans, prior = b$prior, multi = TRUE)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Recover prior-scale publication draws
#'
#' Select posterior coordinates for one active publication mechanism.
#'
#' @section Model and estimand of the bridge input coordinates:
#' Under `.bias_branch_spec()` the target sample consists of the active slope,
#' independent weight coordinates, or independent beta ratios, in chain order.
#'
#' @section Derivation:
#' 1. For cumulative weights use monitored ratio logits from `chains_raw`
#'    whenever available. They are required if \eqn{\min_k\alpha_k<0.5}.
#'    Otherwise recover ratios from consecutive positive local weights,
#'    selecting one representative per bin via `plan$local`.
#' 2. For independent weights omit the unit reference and take
#'    \eqn{\log\omega_j} only for log-weight priors.
#' 3. A monitored logit \eqn{z} of a ratio \eqn{r} has
#'    \eqn{dr/dz=r(1-r)}. `BayesTools::bt_bridge()` receives that designation
#'    and the beta law. A prior specified on log weight is already in its
#'    integration coordinate.
#'
#' @section What must not change:
#' Avoid recovering extreme logits from rounded probabilities. Keep constants
#' outside the proposal covariance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-milestone6-product-bridge.R`
#' @noRd
.bias_bridge_coordinates <- function(draws, plan, chains_raw = NULL, rows = NULL) {
  if (!length(plan$laws)) {
    return(list(laws = list(), values = matrix(numeric(0), nrow(draws), 0L),
                constants = plan$constants))
  }
  if (!nrow(draws)) {
    empty <- matrix(numeric(0), 0L, length(plan$laws), dimnames = list(NULL, names(plan$laws)))
    return(list(values = empty, laws = plan$laws,
                logits = if (length(plan$odds)) names(plan$laws) else character(),
                constants = plan$constants))
  }
  if (length(plan$odds)) {
    z <- chains_raw[rows, plan$odds, drop = FALSE]
    colnames(z) <- names(plan$laws)
    return(list(values = z, laws = plan$laws, logits = names(plan$laws), constants = plan$constants))
  }
  if (plan$type == "coefficient") {
    block <- draws[, names(plan$laws), drop = FALSE]
  } else if (plan$type == "cumulative") {
    active <- draws[, plan$local, drop = FALSE]
    if (any(!is.finite(active) | active <= 0)) {
      .evidence_error("Cumulative weights must be positive to identify the bridge ratios.")
    }
    block <- active[, -1L, drop = FALSE] / active[, -ncol(active), drop = FALSE]
  } else {
    block <- draws[, plan$local[-1L], drop = FALSE]
    if (plan$log_scale) {
      if (any(block <= 0)) .evidence_error("A log weight cannot be recovered from zero.")
      block <- log(block)
    }
  }
  colnames(block) <- names(plan$laws)
  list(values = block, laws = plan$laws, constants = plan$constants)
}

.integrated_cluster <- function(a) {
  isTRUE(a$multilevel) && a$family == "normal" && !.selected(a) && is.null(a$V)
}

# Every proposal, including the scalar path for fixed models, passes
# through the same map from bridge coordinates to the fitted target.
.bridge_callback <- function(batch) {
  force(batch)
  scalar <- function(theta) {
    draws <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
    batch(draws)[[1L]]
  }
  structure(scalar, bt_batch = batch)
}

# Resolve the caller policy once for a bridge. A separately serialized
# callback can also land in a fresh process outside bt_bridge's own pool.
.selection_threads <- function(a) {
  policy <- a$bridge_execution
  if (!is.null(policy)) {
    if (!identical(policy$controller, Sys.getpid())) return(1L)
    return(policy$threads)
  }
  threads <- RoBMA.get_option("native_threads")
  if (!is.na(threads)) return(threads)
  if (isTRUE(a$parallel)) RoBMA.get_option("max_cores") else 1L
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint factor at a bridge proposal
#'
#' Return a batch callback and its one-row equivalent via `.bridge_callback()`.
#'
#' @section Model and estimand of the domain part of the bridge target:
#' At a proposed state and physical coordinates evaluate the fitted joint
#' log likelihood, integrating the ordinary Gaussian cluster effect when
#' applicable. For the Jeffreys SD law \eqn{h/\tau} include \eqn{\log h}
#' because the bridge prior supplies only \eqn{1/\tau}.
#'
#' @section Derivation:
#' 1. Reconstruct local cumulative weights as \eqn{\omega_k=\prod_{l<k}r_l}
#'    or exponentiate proposed independent log weights. Expand through `map`.
#'    This evaluates a likelihood and adds no change-of-variable factor.
#' 2. If `.integrated_cluster()` holds, sum `.cluster_terms()` over whole
#'    clusters. Otherwise `.joint_log_lik()` uses the proposal's count
#'    auxiliaries, retained selection coordinates or joint Gaussian covariance.
#' 3. Add `.jeffreys_factor()` once where required. The callback uses `spec`
#'    and proposal rows, without borrowing latent values from stored draws.
#'
#' @section What must not change:
#' No sum of estimate-deletion scores can replace a dependent joint factor.
#'
#' @section Decisions:
#' `2026-10-26-weighted-cluster-loo`
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R` and `tests/testthat/test-jeffreys.R`
#' @noRd
.bridge_likelihood <- function(a, spec, workers = 1L) {
  force(spec)
  threads <- if (workers > 1L) 1L else .selection_threads(a)
  # Only the declaration and supplied proposal rows define this evaluation.
  # Keep the chains, previous estimates and sampler state off the socket.
  a <- a$spec
  a$bridge_execution <- list(controller = Sys.getpid(), threads = threads)
  .bridge_callback(function(draws) {
    if (!is.null(spec)) {
      if (!"bias_indicator" %in% colnames(draws)) {
        draws <- cbind(draws, bias_indicator = 1)
      }
      branch_id <- unique(as.integer(draws[, "bias_indicator"]))
      if (length(branch_id) != 1L) .evidence_error("Bridge likelihood batch must share one bias branch.")
      plan <- spec$branches[[as.character(branch_id)]]
      if (length(plan$omega)) {
        if (is.null(plan$fixed)) {
          free <- draws[, names(plan$laws), drop = FALSE]
          if (isTRUE(plan$log_scale)) {
            free <- exp(free)
            if (any(!is.finite(free) | free == 0)) .evidence_error("A proposed log weight cannot be represented.")
          }
          if (plan$type == "cumulative") {
            for (j in seq_len(ncol(free))[-1L]) free[, j] <- free[, j - 1L] * free[, j]
          }
          weights <- cbind(1, free)
        } else {
          weights <- matrix(plan$fixed, nrow(draws), length(plan$fixed), byrow = TRUE)
        }
        omega <- weights[, plan$map, drop = FALSE]
        colnames(omega) <- plan$omega
        draws <- cbind(draws, omega)
      }
    }
    # The bridge knows only the part 1 / tau of a Jeffreys prior.
    prior <- if (.jeffreys_tau(a)) .jeffreys_factor(a, draws) else 0
    if (.integrated_cluster(a)) return(rowSums(.cluster_terms(a, "cluster", TRUE, draws)) + prior)
    .joint_log_lik(a, draws) + prior
  })
}

.bridge_count <- function(x, name) {
  if (!.positive(x) || !is.null(dim(x)) || x != floor(x) || x > .Machine$integer.max) {
    .invalid(paste("Supply a positive integer for", name))
  }
  as.integer(x)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Bind the fitted model to joint evidence estimation
#'
#' Pass the domain likelihood, auxiliary status and publication states to BayesTools.
#'
#' @section Model and estimand of the bridge evidence:
#' For discrete state \eqn{j}, free coordinates \eqn{t} and their conditional
#' prior \eqn{P_j}, average the joint factor with the prior state masses
#' \deqn{Z=\sum_j p_j\int L_j(y\mid t)\,dP_j(t).}
#' Case powers define the fitted factor. An improper prior leaves an arbitrary
#' multiplicative constant, which must cancel in an admissible comparison.
#'
#' @section Derivation:
#' 1. Use `.bias_bridge_coordinates()` as `extra` for a single mechanism
#'    or per state under `discrete` with branch labels and log prior masses.
#'    The fitted model already declares its gates and mixtures.
#' 2. List analytically integrated cluster auxiliaries in `integrated_auxiliary`.
#'    Keep the count effects and midpoint priors. For eligible Gaussian states
#'    without bias offer `.gaussian_state_log_evidence()` conditional on the
#'    proposed gates and components.
#' 3. Pass `fit`, `.bridge_likelihood()`, those declarations, seed and bridge
#'    controls to `BayesTools::bt_bridge()`. Retain the log result, bridge
#'    and diagnostics. Attach flat coefficient design columns for unit checks.
#'
#' @section What must not change:
#' A fully fixed state needs just its normalized likelihood. A state-specific
#' integral excludes the prior probability of the state itself.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-milestone6-product-bridge.R` and `tests/testthat/test-evidence.R`
#' @noRd
.bridge_estimate <- function(a, parallel, cores, repetitions, method, maxiter, silent) {
  spec <- .bias_bridge_spec(a)
  is_product <- length(a$fit$model$gates) > 0L || length(a$fit$model$mixtures) > 0L ||
    (!is.null(spec) && isTRUE(spec$multi))
  chains_raw <- if (!is.null(spec) && any(vapply(spec$branches, function(bp) length(bp$odds) > 0L, logical(1)))) {
    do.call(rbind, lapply(a$fit$execution$chains, as.matrix))
  } else NULL

  extra <- NULL
  discrete <- NULL
  if (is_product && !is.null(spec)) {
    discrete <- list(
      state = as.character(as.integer(a$draws[, "bias_indicator"])),
      log_prior = stats::setNames(log(spec$prior), names(spec$branches)),
      extra = function(state_key, rows, physical) {
        bp <- spec$branches[[state_key]]
        .bias_bridge_coordinates(physical[rows, , drop = FALSE], bp, chains_raw = chains_raw, rows = rows)
      }
    )
  } else if (!is.null(spec)) {
    bp <- spec$branches[[1L]]
    if (length(bp$laws)) {
      extra <- function(draws) {
        res <- .bias_bridge_coordinates(draws, bp, chains_raw = chains_raw, rows = seq_len(nrow(draws)))
        res$constants <- NULL
        res
      }
    }
  }
  integrated <- if (.integrated_cluster(a)) .auxiliary_names(a, "gamma") else character()
  state_log_evidence <- if (.can_gaussian_evidence(a, allow_none_bias = TRUE)) {
    function(desc) {
      if (!is.null(a$bias)) {
        b_idx <- suppressWarnings(as.integer(desc$domain_key))
        if (is.na(b_idx) || b_idx < 1L || b_idx > length(a$bias$kind) ||
            !identical(a$bias$kind[b_idx], "none")) {
          return(NA_real_)
        }
      }
      tryCatch(.gaussian_state_log_evidence(a, desc$gate_on, desc$mix_choice),
               error = function(e) NA_real_)
    }
  } else NULL
  workers <- if (parallel) cores else 1L
  result <- tryCatch(
    BayesTools::bt_bridge(a$fit, .bridge_likelihood(a, spec, workers), extra = extra,
      integrated_auxiliary = integrated, discrete = discrete,
      state_log_evidence = state_log_evidence, seed = a$controls$seed,
      method = method, repetitions = repetitions, maxiter = maxiter,
      cores = workers, silent = silent),
    bt_bridge_repetition_failure = function(e) {
      stop(errorCondition(conditionMessage(e),
        class = c("RoBMA_marglik_repetition_failure", "RoBMA_marglik_error"), parent = e, call = NULL))
    },
    BayesTools_marglik_rank_deficiency = function(e) {
      stop(errorCondition(conditionMessage(e),
        class = c("RoBMA_marglik_rank_deficiency", "RoBMA_marglik_error"), parent = e, call = NULL,
        reason = e$reason, rank = e$rank, n_coordinates = e$n_coordinates, n_draws = e$n_draws,
        dependent_coordinates = e$dependent_coordinates))
    },
    bt_bridge_error = function(e) .evidence_error(conditionMessage(e))
  )
  # The constant of a flat prior depends on the units and the coding of its
  # columns, so that comparisons need the same ones.
  flat <- sort(intersect(names(Filter(.improper_law, a$model$priors)), a$design$ids))
  if (length(flat)) attr(result$bridge$improper_priors, "units") <- unname(a$design$matrix[, flat, drop = FALSE])
  list(value = result$logml, bridge = result$bridge,
       diagnostics = result[setdiff(names(result), c("bridge", "logml"))])
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reported log evidence
#'
#' Retrieve the summary on the natural log scale.
#'
#' @section Model and estimand of the reported log marginal likelihood:
#' For the joint evidence \eqn{Z} of `.bridge_estimate()` return an estimate
#' of \eqn{\log Z}. Repeated bridges report the median of the log estimates.
#'
#' @section Derivation:
#' Pass the stored bridge to `BayesTools::logml()`, otherwise use the stored
#' value or compute `.log_evidence()` if the model permits it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R`
#' @name logml.brma
#' @noRd
NULL

#' @title Log Marginal Likelihood for brma Objects
#'
#' @description Obtain the natural logarithm of the marginal likelihood.
#'
#' @details If evidence has not been stored, the method tries deterministic
#' integration. Use [add_marglik()] to store evidence for comparisons or request
#' bridge sampling.
#' With an improper prior the marginal likelihood is defined only up to a
#' constant. Comparisons need the same improper priors on the same parameters.
#' Moderators with flat priors need the same units and coding.
#'
#' For independent normal observations, deterministic quadrature supports
#' independent untruncated Gaussian or constant location coefficients and a
#' single heterogeneity scale. The direct quadrature method requires a model
#' without a publication mechanism, scale regression, observation weights,
#' `cluster` or `V` (even diagonal). Numeric prior multipliers rescale the
#' design columns. Use a bridge for stochastic multipliers. The coefficient
#' integral is Gaussian. The scale integral uses the normalized prior over its
#' entire nonnegative support, including exact zero under a point prior. The
#' integration mesh spans the prior quantiles and data scales, with additional
#' intervals around concentrated priors and across wide ranges. Each interval
#' uses relative tolerance \eqn{10^{-8}}. An aggregate estimated relative error
#' above \eqn{10^{-6}} causes a refusal. In eligible model averages, all
#' combinations of up to eight gates contribute according to their prior
#' probabilities. Each gate contributes once for its entire coefficient group.
#'
#' @param x A fitted analysis.
#'
#' @param ... Unused.
#'
#' @return A number, using the median of the log estimates for repeated bridges.
#'
#' @seealso [bridge_sampler.brma()], [bf.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit <- add_marglik(fit)
#'
#'   logml(fit)
#' }
#' }
#' @method logml brma
logml.brma <- function(x, ...) {
  analysis <- .analysis(x)
  .no_dots(...)
  bridge <- analysis$results[["bridge"]]
  if (!is.null(bridge)) return(BayesTools::logml(bridge))
  cached <- analysis$results[["logml"]]
  if (!is.null(cached)) return(cached)
  .log_evidence(analysis)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Store fitted-model evidence
#'
#' Keep the target and calculation settings together.
#'
#' @section Model and estimand of the attached evidence:
#' For the fitted likelihood and prior, store \eqn{\log\int L(y\mid t)\,dP(t)}
#' including discrete model states and likelihood powers.
#'
#' @section Derivation:
#' Use `.log_evidence()` for deterministic quadrature or `.bridge_estimate()`
#' for the normal and warp3 methods. Store controls for `.refresh_evidence()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R`
#' @name add_marglik.brma
#' @noRd
NULL

#' @rdname add_marglik.brma
#' @method add_marglik brma
#' @order 2
add_marglik.brma <- function(object, parallel = NULL, cores = NULL, repetitions = 1L,
                             method = c("normal", "warp3"), maxiter = 10000L,
                             silent = TRUE, ...) {
  a <- .analysis(object)
  .no_dots(...)
  method <- if (missing(method)) "normal" else match.arg(method, c("normal", "warp3", "quadrature"))
  if (is.null(parallel)) parallel <- isTRUE(a$parallel)
  if (is.null(cores)) cores <- a$cores
  .flag(parallel, "parallel")
  .flag(silent, "silent")
  cores <- .cores(cores, RoBMA.get_option("max_cores"))
  repetitions <- .bridge_count(repetitions, "repetitions")
  maxiter <- .bridge_count(maxiter, "maxiter")
  settings <- list(parallel = parallel, cores = cores, repetitions = repetitions,
                   method = method, maxiter = maxiter, silent = silent)
  result <- if (method == "quadrature") {
    if (parallel || repetitions != 1L) .unsupported("Parallel or repeated deterministic quadrature")
    list(value = .log_evidence(a), bridge = NULL)
  } else do.call(.bridge_estimate, c(list(a = a), settings))
  updated <- .with_result(object, "logml", result$value)
  updated <- .with_result(updated, "bridge", result$bridge)
  updated <- .with_result(updated, "marglik_diagnostics", result$diagnostics)
  .with_result(updated, "evidence_control", settings)
}

#' @title Bridge Sampling for brma Objects
#'
#' @description Retrieve the result of bridge sampling from an analysis returned
#' by [add_marglik()].
#'
#' @details Use `BayesTools::bt_bridge_error_measures(bridge_sampler(fit))` to
#' inspect uncertainty. The normal method reports a coefficient of variation. The
#' warp3 method reports Monte Carlo error on the log scale and leaves the
#' coefficient of variation missing. Fully fixed models and deterministic
#' integration have no bridge object. Use [logml()] for their evidence.
#'
#' @param samples A fitted analysis.
#'
#' @param ... Unused.
#'
#' @return A BayesTools bridge record with `logml` and `niter` per repetition and
#' a `diagnostics` data frame of convergence and Monte Carlo summaries.
#'
#' @seealso [add_marglik()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit <- add_marglik(fit)
#'
#'   bridge <- bridge_sampler(fit)
#'   print(bridge)
#' }
#' }
#' @method bridge_sampler brma
bridge_sampler.brma <- function(samples, ...) {
  a <- .analysis(samples)
  .no_dots(...)
  result <- a$results[["bridge"]]
  if (is.null(result)) {
    if (is.null(a$results[["logml"]])) .evidence_error("Call add_marglik() to compute a bridge first.")
    .evidence_error("No bridge object exists for deterministic integration or a fully fixed model.")
  }
  result
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Recompute saved results after chain extension
#'
#' Preserve the original choice of unit, controls and reporting mechanism.
#'
#' @section Model and estimand of the refreshed diagnostics:
#' For the same model and observations use the new posterior population.
#' For deleted unit \eqn{D}, raw importance ratios on retained coordinates
#' are \eqn{r_s=\exp(-\ell_{sD})} from `log_lik.brma()`. Joint evidence
#' retains all observations.
#'
#' @section Derivation:
#' 1. Bayes' formula cancels the common prior and retained factors. Normalize
#'    smoothed ratios for LOO. A constant column has weights \eqn{1/S}
#'    for \eqn{S} draws. Call `add_loo()` or `add_waic()` with each stored
#'    unit and its own controls. Only LOO uses the importance ratios.
#' 2. Call `add_marglik()` with the recorded evidence controls when needed.
#'    `.refresh_sensitivity()` separately re-evaluates the effect of normalizing
#'    after integrating retained Gaussian sources. For pre-selection contexts
#'    \eqn{u}, reporting mass \eqn{W(u)} then tilts their law by \eqn{W(u)/E W}.
#'
#' @section What must not change:
#' Reconstruct integrated effects conditional on retained outcomes before
#' using them with deletion weights. Extending chains does not delete data.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R`
#' @noRd
.refresh_evidence <- function(fresh, results) {
  for (key in intersect(c("loo", "waic", "loo_cluster", "waic_cluster"), names(results))) {
    method <- if (startsWith(key, "loo")) add_loo else add_waic
    unit <- if (endsWith(key, "_cluster")) "cluster" else "estimate"
    controls <- attr(results[[key]], "RoBMA_controls", exact = TRUE)
    fresh <- do.call(method, c(list(object = fresh, unit = unit), controls))
  }
  if (!is.null(results[["logml"]])) {
    fresh <- do.call(add_marglik, c(list(object = fresh), results[["evidence_control"]]))
  }
  stored <- results[["selection_sensitivity"]]
  if (!is.null(stored)) fresh <- .refresh_sensitivity(fresh, stored)
  fresh
}
