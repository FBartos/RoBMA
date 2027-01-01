# Retained powers affect cluster uncertainty. The held-out power does
# not divide the variance of a fresh observation.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Location on the fitted scale
#'
#' Compute the fixed part before any publication or cluster effect.
#'
#' @section Model and estimand of the fixed location:
#' For design row \eqn{x_i} and physical coefficients \eqn{\beta_s} at draw
#' \eqn{s}, the target is \eqn{\mu_{si}=x_i^\top\beta_s}.
#'
#' @section Derivation:
#' Each draw already contains the coefficients selected by the gates.
#' `BayesTools::bt_contributions()` applies the model's multipliers to these
#' columns. Multiply the resulting rows by the transposed design.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-prediction-parity.R`
#' @noRd
.location <- function(a, matrix = a$design$matrix) {
  BayesTools::bt_contributions(a$model, a$draws) %*% t(matrix)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Location with the PET or PEESE term
#'
#' Adds the regression adjustment for publication bias to the location of each row.
#'
#' @section Model and estimand of the PET and PEESE location:
#' For one posterior draw, row \eqn{i} with standard error \eqn{\mathrm{se}_i} has the location
#' \deqn{m_i = \mu_i + s\, \beta_{\mathrm{PET}}\, \mathrm{se}_i \quad \mathrm{or} \quad m_i = \mu_i + s\, \beta_{\mathrm{PEESE}}\, \mathrm{se}_i^2,}
#' where \eqn{\mu_i} is the location before this shift and \eqn{s \in \{-1, 1\}} is the expected
#' direction of the effect. Rows declared exempt from bias keep \eqn{m_i = \mu_i}.
#'
#' @section Derivation:
#' Add the signed slope times the row's `offset`, setting the offset to zero for exempt rows.
#'
#' @section What must not change:
#' * PET multiplies the standard error, and PEESE its square.
#' * \eqn{\mu_i} is the bias-adjusted location and is reported without the shift. Residuals for the shrinkage of effects, also of bias-adjusted ones, subtract the shifted location of the observed estimates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-selection.R` and `tests/testthat/test-maths-selection-graph.R`
#' @noRd
.bias_shift <- function(a, draws, location) {
  b <- a$bias
  if (is.null(b)) return(location)
  for (term in intersect(c("PET", "PEESE"), b$kind)) {
    offset <- if (term == "PET") a$se else a$se^2
    location <- location + b$sign * outer(draws[, term], offset * (!b$exempt))
  }
  location
}

.observed_location <- function(a, mu) .bias_shift(a, a$draws, mu)

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional heterogeneity and cluster location
#'
#' `.cluster_location()` supplies the matching center.
#'
#' @section Model and estimand of the two-level predictor:
#' Given the standard normal cluster effect \eqn{\gamma_g}, a true contrast
#' has mean \eqn{\mu_i+b_i\gamma_g} and residual SD \eqn{u_i}.
#' Let \eqn{B,W} be the between and within shares of \eqn{\tau_i^2} after
#' switching. Disabled variance is not redistributed.
#'
#' @section Derivation:
#' Each innovation has unit variance. Their independent contributions have
#' variances \eqn{\tau_i^2 B} and \eqn{\tau_i^2 W}. Thus `.within()` returns
#' \eqn{u_i=\tau_i\sqrt W} and
#' `.cluster_location()` adds \eqn{b_i\gamma_g=\tau_i\sqrt B\,\gamma_g}
#' using the membership index. Without clusters \eqn{(B,W)=(0,1)}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-sampling-graph.R`
#' @noRd
.within <- function(a, draws, tau) {
  if (a$multilevel) sqrt(.within_share(a, draws)) * tau else tau
}

.cluster_location <- function(a, draws, location, tau) {
  if (!a$multilevel) return(location)
  location + tau * sqrt(.between_share(a, draws)) * draws[, .auxiliary_names(a,"gamma")[a$cluster], drop = FALSE]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Publication correction and conditional CDF
#'
#' Evaluate one step-weighted Gaussian at a time.
#'
#' @section Model and estimand of the reporting adjustment:
#' Let \eqn{Y\sim N(\mu,\sigma^2)} before selection. In signed coordinates
#' \eqn{X=sY}, \eqn{s=\pm1}, interval \eqn{I_j} has weight \eqn{\omega_j}
#' from `draws` or `conditional_weights` given the other reports.
#' The selected law multiplies the density by \eqn{\omega(X)/Z},
#' \eqn{Z=E[\omega(X)]}. Return its log multiplier, \eqn{\log Z}, or
#' the resulting probability of \eqn{Y\le y} for `values`.
#'
#' @section Derivation:
#' 1. Multiply the descending cutoffs by the original SE to get `lo` and `hi`.
#'    The reflection has unit absolute Jacobian. For clipped intervals compute
#' \deqn{A(l,h)=\sum_j\omega_j\{\Phi((h_j-s\mu)/\sigma)-\Phi((l_j-s\mu)/\sigma)\}.}
#' 2. `norm` is \eqn{A} on full bins. Subtract survival probabilities in the
#'    right tail. `log_interval` uses \eqn{\log(e^a-e^b)=a+\log(1-e^{b-a})}
#'    and sums positive weighted masses relative to the largest log term.
#' 3. For an observation subtract \eqn{\log Z} from the log weight of `region`.
#'    For a CDF intersect each bin with \eqn{X\le y} for positive direction
#'    or \eqn{X\ge -y} for negative direction and divide the clipped sum by `norm`.
#'
#' @section What must not change:
#' An exempt row has unit multiplier and the ordinary CDF. Recompute the bin
#' for a new density argument with `.selection_regions()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-selection-predictions.R`
#' @noRd
.selection_parts <- function(a, draws, mu, sigma, values = NULL, normalizer = FALSE, conditional_weights = NULL) {
  b <- a$bias
  weights <- draws[, sprintf("omega[%d]", seq_len(length(b$cuts)-1L)), drop = FALSE]
  result <- matrix(if (is.null(values)) 0 else NA_real_, nrow(draws), length(a$y))
  for (i in seq_along(a$y)) {
    if (b$exempt[i]) {
      if (!is.null(values)) result[,i] <- stats::pnorm(values[i], mu[,i], sigma[,i])
      next
    }
    if (!is.null(conditional_weights)) weights <- conditional_weights[[i]]
    limits <- b$z * a$se[i]
    interval <- function(hi, lo) {
      lower <- outer(b$sign * mu[,i], lo, function(m,c) c-m) / sigma[,i]
      upper <- outer(b$sign * mu[,i], hi, function(m,c) c-m) / sigma[,i]
      prob <- stats::pnorm(upper) - stats::pnorm(lower)
      right <- lower > 0
      prob[right] <- stats::pnorm(-lower[right]) - stats::pnorm(-upper[right])
      rowSums(weights * prob)
    }
    log_interval <- function(hi, lo, idx) {
      lower <- outer(b$sign * mu[idx, i], lo, function(m, c) c - m) / sigma[idx, i]
      upper <- outer(b$sign * mu[idx, i], hi, function(m, c) c - m) / sigma[idx, i]
      log_p <- matrix(-Inf, length(idx), length(hi))
      right <- lower > 0
      if (any(right)) {
        lp_lo <- stats::pnorm(-lower[right], log.p = TRUE)
        lp_hi <- stats::pnorm(-upper[right], log.p = TRUE)
        diff <- lp_hi - lp_lo
        ok <- diff < 0
        out <- rep(-Inf, length(diff))
        out[ok] <- lp_lo[ok] + log(-expm1(diff[ok]))
        log_p[right] <- out
      }
      if (any(!right)) {
        lp_hi <- stats::pnorm(upper[!right], log.p = TRUE)
        lp_lo <- stats::pnorm(lower[!right], log.p = TRUE)
        diff <- lp_lo - lp_hi
        ok <- diff < 0
        out <- rep(-Inf, length(diff))
        out[ok] <- lp_hi[ok] + log(-expm1(diff[ok]))
        log_p[!right] <- out
      }
      w_sub <- weights[idx, , drop = FALSE]
      lt <- matrix(-Inf, length(idx), ncol(w_sub))
      pos <- w_sub > 0
      lt[pos] <- log(w_sub[pos]) + log_p[pos]
      m_lt <- apply(lt, 1L, max)
      ifelse(is.finite(m_lt), m_lt + log(rowSums(exp(lt - m_lt))), -Inf)
    }
    hi <- limits[-length(limits)]
    lo <- limits[-1L]
    norm <- interval(hi, lo)
    if (is.null(values)) {
      log_norm <- ifelse(norm > 1e-300, log(norm), NA_real_)
      under <- which(!(norm > 1e-300))
      if (length(under)) log_norm[under] <- log_interval(hi, lo, under)
      if (any(!is.finite(log_norm))) .numeric_error("A selection normalizer is outside numeric range.")
      result[,i] <- if (normalizer) log_norm else log(weights[,b$region[i]]) - log_norm
    } else {
      if (any(norm <= 0)) .numeric_error("A selection normalizer is outside numeric range.")
      target <- b$sign * values[i]
      if (b$sign == 1) result[,i] <- interval(pmax(lo, pmin(hi, target)), lo) / norm
      else result[,i] <- interval(hi, pmin(hi, pmax(lo, target))) / norm
    }
  }
  result
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian likelihood given retained effects
#'
#' `.normal_conditional()` evaluates the normalized row factor.
#'
#' @section Model and estimand of the conditional normal likelihood:
#' At one draw let \eqn{m_i} include `.cluster_location()` and `.bias_shift()`.
#' Independent within and sampling deviations have variances \eqn{u_i^2,s_i^2}.
#' With observation power \eqn{w_i} the target is the log of the powered
#' observation density given that draw, including any row publication rule.
#'
#' @section Derivation:
#' 1. Convolution gives \eqn{v_i=u_i^2+s_i^2}, using `within` and `se`.
#' 2. With \eqn{A_i} the log multiplier of `.selection_parts()` (zero without
#'    selection), `rm_normal_selection_loglik()` evaluates
#' \deqn{\ell_i=w_i\left[-\tfrac12\{\log(2\pi v_i)+(y_i-m_i)^2/v_i\}+A_i\right].}
#'
#' @section What must not change:
#' Power the entire normalized factor. Vector reporting events use `.selection_joint()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-model-resolution.R`
#' @noRd
.normal_log_rows <- function(a, draws, mu, tau) {
  location <- .bias_shift(a, draws, .cluster_location(a, draws, mu, tau))
  .normal_conditional(a, draws, location, .within(a, draws, tau))
}

.normal_conditional <- function(a, draws, location, within) {
  has_sel <- length(a$bias$cuts) > 2L
  if (has_sel) {
    b <- a$bias
    omega <- draws[, sprintf("omega[%d]", seq_len(length(b$cuts) - 1L)), drop = FALSE]
    storage.mode(omega) <- "double"
    res <- .Call(
      C_rm_normal_selection_loglik,
      as.double(a$y), as.double(a$se), location, within,
      as.double(b$z), as.double(b$sign), as.logical(b$exempt),
      as.integer(b$region), omega,
      if (is.null(a$weights)) NULL else as.double(a$weights)
    )
    if (is.list(res) && identical(res$error, "selection_normalizer")) {
      .numeric_error("A selection normalizer is outside numeric range.")
    }
    return(res)
  }
  .Call(
    C_rm_normal_selection_loglik,
    as.double(a$y), as.double(a$se), location, within,
    NULL, NULL, NULL, NULL, NULL,
    if (is.null(a$weights)) NULL else as.double(a$weights)
  )
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Paired likelihood at sampled local effects
#'
#' Compute the joint factor used for evidence before integrating any auxiliaries.
#'
#' @section Model and estimand of the paired count likelihood:
#' Given the cluster location \eqn{c_i}, residual SD \eqn{u_i} and
#' \eqn{\theta_i\sim N(0,1)}, the log odds ratio or log incidence rate ratio is
#' \eqn{d_i=c_i+u_i\theta_i}. Arms are conditionally independent given this
#' contrast and a single midpoint \eqn{m_i}. A weight \eqn{w_i} counts the pair
#' as \eqn{w_i} repetitions with their own \eqn{(m_i,\theta_i)}. The sampled
#' coordinates belong to one of them. The target is its joint log mass plus
#' that of the others with their coordinates integrated out.
#'
#' @section Derivation:
#' 1. Set `half` to \eqn{d_i/2}. Use \eqn{\eta_1=m_i+d_i/2,\eta_2=m_i-d_i/2}.
#'    For OR, `midpoint` is \eqn{\mathrm{logit}(\pi_i)} and \eqn{p_j=\mathrm{logit}^{-1}(\eta_j)}.
#'    For IRR it is \eqn{\phi_i} and \eqn{\lambda_j=n_j e^{\eta_j}}, with exposure \eqn{n_j}.
#' 2. For raw events \eqn{x_j} the two `arm` functions use respectively
#' \deqn{f_j={n_j\choose x_j}p_j^{x_j}(1-p_j)^{n_j-x_j},\qquad f_j=e^{-\lambda_j}\lambda_j^{x_j}/x_j!.}
#' 3. Return \eqn{\log f_1+\log f_2+(w_i-1)\log E[f_1f_2]}, with the last term
#'    from `pair_profile_integral()`, as in the graph. The link evaluates a likelihood
#'    at fixed coordinates and changes no integration measure.
#'
#' @section What must not change:
#' This is the density of the graph in `.count_graph()`. For deletion
#' `.pair_marginal()` instead integrates all repetitions.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-count-weights.R`
#' @noRd
.pair_log_rows <- function(a, draws, mu, tau) {
  half <- (.cluster_location(a, draws, mu, tau) + .within(a,draws,tau) *
           draws[, .auxiliary_names(a, "theta"), drop = FALSE]) / 2
  bin <- a$family == "binomial"
  midpoint <- draws[, .auxiliary_names(a, if (bin) "pi" else "phi"), drop = FALSE]
  if (bin) midpoint <- stats::qlogis(midpoint)
  arm <- function(x, n, value) {
    y <- rep(x, each = nrow(draws))
    total <- rep(n, each = nrow(draws))
    if (bin) stats::dbinom(y, total, stats::plogis(value), log = TRUE)
    else stats::dpois(y, total * exp(value), log = TRUE)
  }
  c <- a$counts
  ll <- matrix(arm(c$x1, c$n1, midpoint + half) + arm(c$x2, c$n2, midpoint - half), nrow(draws))
  weighted <- which(a$weights != 1)
  if (!length(weighted)) return(ll)
  profiles <- if (is.null(a$profiles)) lapply(weighted, function(i) .pair_profile(a, i)) else a$profiles
  marginal <- .Call(C_rm_pair_profile_scores, .cluster_location(a, draws, mu, tau)[, weighted, drop = FALSE],
                    .within(a, draws, tau)[, weighted, drop = FALSE], profiles)
  ll[, weighted] <- ll[, weighted] + sweep(marginal, 2L, a$weights[weighted] - 1, "*")
  ll
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint density and conditional moments with known sampling covariance
#'
#' Evaluate the Gaussian law separately on independent dependency blocks.
#'
#' @section Model and estimand of the multivariate normal score:
#' Given global parameters, integrate all Gaussian random effects. Each block
#' has \eqn{Y\sim N_k(m,M)}, with the bias shift in \eqn{m} and
#' \eqn{M=V+ZGZ^\top} from `.mv_covariance()`. Return the full log density
#' or each mean and variance given all other coordinates.
#'
#' @section Derivation:
#' 1. Pass `partition`, `kernel`, `weights`, `tau` and any scale `owner` to
#'    `rm_mv_terms()`. Write \eqn{r=y-m}, \eqn{M=LL^\top}.
#'    Whiten by solving \eqn{Lz=r}. The inverse Jacobian contributes
#'    \eqn{-\sum_j\log L_{jj}} to each block's log density
#' \deqn{-\tfrac12(k\log(2\pi)+z^\top z)-\sum_j\log L_{jj}.}
#' 2. Sum blocks for `joint`. Otherwise expand the quadratic with
#'    \eqn{Q=L^{-\top}L^{-1}}. Changing \eqn{y_i} by \eqn{h} adds
#'    \eqn{2h(Qr)_i+h^2 Q_{ii}}. Completing the square gives
#' \deqn{\mathrm{mean}_i=y_i-(Qr)_i/Q_{ii},\qquad \mathrm{variance}_i=1/Q_{ii}.}
#' 3. `.rank_one_terms()` computes the same targets for a diagonal plus one factor.
#'
#' @section What must not change:
#' Kernel weights are covariance coefficients. Keep retained neighbors in
#' the conditioning set even if fitting sampled their effects explicitly.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-scale.R`
#' @noRd
.mv_terms <- function(a, draws, location, tau, target) {
  location <- .bias_shift(a,draws,location)
  if (!is.null(a$component_scale)) tau <- .component_scales(a, draws)
  if (!is.null(a$mv$rank_one)) return(.rank_one_terms(a, location, tau, target))
  weights <- .mv_weights(a,draws)
  storage.mode(location) <- "double"
  storage.mode(weights) <- "double"
  owner <- if (is.list(tau)) as.integer(.block_owner(a)) else NULL
  part <- lapply(a$mv$partition, as.integer)
  res <- .Call(
    C_rm_mv_terms,
    as.double(a$y), location, a$V, a$mv$kernel, weights, tau, owner, part,
    identical(target, "joint")
  )
  if (is.list(res) && !is.null(res$error)) {
    .invalid("The marginal covariance is singular.")
  }
  if (identical(target, "joint")) unname(res) else res
}

# Joint log density of each deleted set given the other estimates. With Y_D deleted from its dependency block B this is
# log N(Y_B) - log N(Y_{B without D}), whose covariance drops the rows and columns of D. See `.mv_terms()`.
.mv_group_scores <- function(a, deleted) {
  location <- .bias_shift(a, a$draws, .location(a))
  tau <- if (is.null(a$component_scale)) .tau_draws(a) else .component_scales(a, a$draws)
  weights <- .mv_weights(a, a$draws)
  storage.mode(weights) <- "double"
  owner <- if (is.list(tau)) as.integer(.block_owner(a))
  density <- function(rows) {
    if (!length(rows)) return(0)
    take <- function(x) x[, rows, drop = FALSE] + 0
    value <- .Call(C_rm_mv_terms, as.double(a$y[rows]), take(location), a$V[rows, rows, drop = FALSE],
                   lapply(a$mv$kernel, function(k) k[rows, rows, drop = FALSE]), weights,
                   if (is.list(tau)) lapply(tau, take) else take(tau), owner, list(seq_along(rows)), TRUE)
    if (is.list(value)) .invalid("The marginal covariance is singular.")
    unname(value)
  }
  out <- matrix(0, nrow(a$draws), max(deleted))
  for (block in a$mv$partition) {
    whole <- density(block)
    for (d in unique(deleted[block])) out[, d] <- out[, d] + whole - density(block[deleted[block] != d])
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint likelihood in the fitted coordinates
#'
#' `.joint_log_lik()` constructs the location and scales for a draw matrix.
#'
#' @section Model and estimand of the fitted joint factor:
#' For global parameters and retained latent coordinates \eqn{t}, evaluate
#' \eqn{\log L(y\mid t)} including data constants and any case powers.
#' Coordinates integrated in the fitted observation law stay integrated here.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_contributions()` maps `model` and `draws` to coefficients.
#'    Multiply by the transposed design and pair with `.study_scales()`.
#' 2. For independent factors given \eqn{t}, sum `.pair_log_rows()` or
#'    `.normal_log_rows()`. For correlated Gaussian data use `.mv_terms()`
#'    on the joint scale. For a reporting plan use `.selection_joint()`,
#'    restricting to `blocks` only for a requested partial evaluation.
#'
#' @section What must not change:
#' Deletion conditionals do not multiply to the joint likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-evidence.R`
#' @noRd
.target_log_lik <- function(a, draws, location, tau, blocks = NULL) {
  if (!is.null(a$selection)) return(.selection_joint(a, draws, location, tau, blocks = blocks))
  if (a$family != "normal") return(rowSums(.pair_log_rows(a, draws, location, tau)))
  if (!is.null(a$V) && !.selected(a)) return(.mv_terms(a, draws, location, tau, "joint"))
  rowSums(.normal_log_rows(a, draws, location, tau))
}

.selected <- function(a) length(a$bias$cuts) > 2L

.joint_log_lik <- function(a, draws) {
  if (!is.matrix(draws) || !all(c(a$design$ids, if (is.null(a$component_scale)) "tau") %in% colnames(draws))) .invalid("Missing likelihood coordinates.")
  location <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  .target_log_lik(a, draws, location, .study_scales(a, draws))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Proposal-dependent part of the conditional target
#'
#' Use the proposed predictors alongside the corresponding posterior rows.
#'
#' @section Model and estimand of the likelihood in a conditional update:
#' With remaining coordinates fixed, recover the change in log likelihood
#' and any change in the Jeffreys factor \eqn{h} of the prior \eqn{h/\tau}.
#' The reference draw for each proposal is indexed by `rows`.
#'
#' @section Derivation:
#' Evaluate `.target_log_lik()` at the proposal. For a full finite evaluation
#' with this prior add \eqn{\log h_{\rm new}-\log h_{\rm old}} via
#' `.jeffreys_change()`. Subtracting the reference likelihood then gives the
#' required difference. Supplying non-`NULL` `blocks` suppresses the adjustment.
#' Only a selection plan restricts the likelihood to those blocks.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`
#' @noRd
.conditional_loglik <- function(a, rows, location, tau, draws = NULL, blocks = NULL) {
  if (!identical(dim(location),dim(tau)) || ncol(location) != length(a$y) || nrow(location) != length(rows)) {
    .invalid("Unaligned conditional likelihood inputs.")
  }
  if (is.null(draws)) draws <- a$draws[rows,,drop=FALSE]
  if (!is.matrix(draws) || nrow(draws)!=length(rows)) .invalid("Invalid conditional proposal block.")
  value <- .target_log_lik(a, draws, location, tau, blocks = blocks)
  # The factor of the prior is at most one, and undefined for an infinite tau.
  use <- is.finite(value)
  if (is.null(blocks) && .jeffreys_tau(a) && any(use)) {
    value[use] <- value[use] + .jeffreys_change(a, rows[use], draws[use, , drop = FALSE], tau[use, , drop = FALSE])
  }
  value
}

# For one shared Gaussian intercept, use the retained rows' conjugate
# posterior to integrate the held-out factor. Never subtract large log scores.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deletion scores of a clustered Gaussian model
#'
#' Scores and predictive moments with the cluster effect integrated out, for normal
#' outcomes with `cluster`, without `V` and without a publication tilt. Used by
#' `log_lik()`, LOO, WAIC, `rstudent()` and the marginal likelihood.
#'
#' @section Model and estimand of clustered normal scores:
#' For one posterior draw \eqn{\theta}, estimate \eqn{i} in cluster \eqn{g} has
#' \deqn{y_i \mid \gamma_g, \theta \sim \mathrm{N}(m_i + b_i \gamma_g,\; v_i), \qquad \gamma_g \sim \mathrm{N}(0, 1),}
#' \deqn{b_i = \tau_i \sqrt{\rho}, \qquad v_i = (1 - \rho)\,\tau_i^2 + \mathrm{se}_i^2.}
#' The location \eqn{m_i} includes the moderators and the PET or PEESE term, and \eqn{\tau_i} is
#' the total SD of the row. For mapped blocks substitute the fitted shares
#' from `.between_share()` and `.within_share()` for \eqn{\rho} and \eqn{1-\rho}. Write
#' \eqn{f_i(\gamma)} for the density of \eqn{y_i} given \eqn{\gamma_g = \gamma} and \eqn{\varphi} for the
#' standard normal density. The likelihood weight \eqn{w_i > 0} raises the
#' complete factor \eqn{f_i} to a power. The cluster score is
#' \deqn{\ell_g = \log \int \varphi(\gamma) \prod_{i \in g} f_i(\gamma)^{w_i} \, d\gamma.}
#' The estimate score conditions on the other estimates of its cluster.
#' \deqn{\ell_{i \mid g \setminus i} = \log \mathrm{E}\left[ f_i(\gamma)^{w_i} \mid y_{g \setminus i}, \theta \right], \qquad p(\gamma \mid y_{g \setminus i}, \theta) \propto \varphi(\gamma) \prod_{k \in g \setminus i} f_k(\gamma)^{w_k}.}
#' The predictive moments are the mean and variance of a new outcome \eqn{\tilde y_i} given
#' \eqn{y_{g \setminus i}} and \eqn{\theta}.
#'
#' @section Derivation:
#' `.bias_shift()` supplies \eqn{m_i} and `.study_scales()` supplies \eqn{\tau_i}.
#'
#' 1. A power of a normal density is a scaled normal density. With \eqn{r_i = y_i - m_i}
#'    (`r`) and \eqn{p_i = w_i / v_i} (`precision`),
#' \deqn{f_i(\gamma)^{w_i} = c_i\, \mathrm{N}(r_i;\; b_i \gamma,\; 1/p_i), \qquad \log c_i = \tfrac{1}{2}\left[(1 - w_i) \log(2 \pi v_i) - \log w_i\right],}
#'    where \eqn{\log c_i} is `offsets`.
#' 2. Completing the square gives the posterior of \eqn{\gamma} given a set \eqn{A} of rows,
#' \deqn{\gamma \mid y_A, \theta \sim \mathrm{N}(\hat\gamma_A,\; 1/q_A), \qquad q_A = 1 + \sum_{k \in A} p_k b_k^2, \qquad \hat\gamma_A = \frac{1}{q_A} \sum_{k \in A} p_k b_k r_k,}
#'    with \eqn{p_k b_k^2} in `diag_part`, \eqn{p_k b_k r_k} in `rhs` and \eqn{q_A} in `q`.
#' 3. For `joint`, take \eqn{A=g}. Integrating the centered quadratic
#'    gives \eqn{\sqrt{2\pi/q_g}}, canceling the standard normal constant
#'    and leaving the following cluster score.
#' \deqn{\ell_g = -\tfrac{1}{2} \left[ \log q_g + \hat\gamma_g^2 + \sum_{i \in g} \left( p_i (r_i - b_i \hat\gamma_g)^2 + w_i \log(2 \pi v_i) \right) \right].}
#' 4. For \eqn{A=g\setminus i}, convolution adds \eqn{b_i^2/q_A}
#'    to the variance of the powered kernel in step 1.
#' \deqn{\ell_{i \mid g \setminus i} = \log c_i + \log \mathrm{N}\left( r_i - b_i \hat\gamma_{g \setminus i};\; 0,\; \frac{v_i}{w_i} + \frac{b_i^2}{q_{g \setminus i}} \right).}
#' 5. For a fresh observation the same convolution starts from \eqn{v_i}.
#' \deqn{\mathrm{E}[\tilde y_i] = m_i + b_i \hat\gamma_{g \setminus i}, \qquad \mathrm{Var}[\tilde y_i] = v_i + \frac{b_i^2}{q_{g \setminus i}}.}
#'
#' @section What must not change:
#' * Integrate after raising the row density to its power.
#' * \eqn{\log c_i} stays in the score. Without it, models with different \eqn{v_i} are not comparable.
#' * Deletion sets \eqn{w_i} to zero, even for an integer power above one.
#' * The predictive variance always contains the original \eqn{v_i}.
#' * The code sums over the other rows. \eqn{\ell_g - \ell_{g \setminus i}} is the same number,
#'   but subtracts two large ones.
#'
#' @section Decisions:
#' `2026-10-26-weighted-cluster-loo`
#'
#' @section Checks:
#' * `maths/checks/sampling-graph.wl`
#' * `tests/testthat/test-maths-sampling-graph.R`
#'
#' @param a The prepared analysis.
#' @param unit `"cluster"` or `"estimate"`.
#' @param score For estimates, `TRUE` returns log scores and `FALSE` returns
#'   predictive moments. Clusters always return log scores.
#' @param draws Posterior draws, one row per \eqn{\theta}.
#' @return A matrix of scores with one row per draw, or a list with `mean` and `variance`.
#' @noRd
.cluster_terms <- function(a, unit, score, draws = a$draws) {
  tau <- .study_scales(a, draws)
  location <- .bias_shift(a, draws, BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix))
  v <- sweep(.within(a,draws,tau)^2, 2L, a$se^2, "+")
  b <- tau * sqrt(.between_share(a, draws))
  powers <- if (is.null(a$weights)) rep(1,ncol(v)) else a$weights
  precision <- sweep(1/v, 2L, powers, "*")
  r <- rep(a$y, each=nrow(v)) - location
  residual <- r
  var <- if (score) 1/precision else v
  offsets <- .5 * (sweep(log(2*pi*v), 2L, 1-powers, "*") - rep(log(powers), each=nrow(v)))
  sets <- split(seq_along(a$cluster),a$cluster)
  joint <- matrix(0, nrow(v), length(sets))
  for (g in seq_along(sets)) {
    j <- sets[[g]]
    cross <- precision[,j,drop=FALSE] * b[,j,drop=FALSE]
    diag_part <- cross * b[,j,drop=FALSE]
    rhs <- cross * r[,j,drop=FALSE]
    if (unit == "cluster") {
      q <- 1 + rowSums(diag_part)
      gamma <- rowSums(rhs)/q
      adjusted <- r[,j,drop=FALSE] - b[,j,drop=FALSE] * gamma
      joint[,g] <- -.5 * (log(q) + gamma^2 + rowSums(precision[,j,drop=FALSE] * adjusted^2 +
                         sweep(log(2*pi*v[,j,drop=FALSE]),2L,powers[j],"*")))
    } else {
      for (t in seq_along(j)) {
        i <- j[t]
        q <- 1 + rowSums(diag_part[,-t,drop=FALSE])
        residual[,i] <- r[,i] - b[,i] * rowSums(rhs[,-t,drop=FALSE]) / q
        var[,i] <- var[,i] + b[,i]^2 / q
      }
    }
  }
  if (unit == "cluster") return(joint)
  if (!score) return(list(mean = rep(a$y,each=nrow(v)) - residual, variance = var))
  stats::dnorm(residual, sd = sqrt(var), log = TRUE) + offsets
}

# The effect has no closed-form average in count models and in selection models that weight each estimate alone.
.averages_effects <- function(a) !is.null(.averaged_group(a))

# Groups of the one random intercept over which the scores of a model are averaged by quadrature, or NULL
# Given this effect, publication depends on each estimate alone. See `.effect_scores()`.
.averaged_group <- function(a) {
  s <- a$selection
  if (is.null(s)) return(if (a$multilevel && (a$family != "normal" || .selected(a))) a$cluster)
  retained <- which(s$source_roles == "condition")
  if (length(retained) != 1L || s$sampling || any(s$best) || any(lengths(s$partition) > 1L) || length(.selection_repeated(a))) return(NULL)
  s$membership[[retained]]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Observation law for deletion diagnostics
#'
#' `.gaussian_cdf()` and `.gaussian_density()` evaluate this law at `y`.
#'
#' @section Model and estimand of the held-out Gaussian observation:
#' At a draw, retain the other observations and the declared context.
#' For a fresh response at row \eqn{i}, compute its density and CDF on the
#' observation scale. Without selection the law is \eqn{N(m_i^*,v_i^*)}.
#'
#' @section Derivation:
#' 1. Use `.mv_terms()` for known covariance or `.cluster_terms()` for a
#'    shared intercept. `.effect_moments()` averages over the cluster effect if
#'    each estimate has its own publication weight, or for counts. Otherwise use
#'    the location and \eqn{v_i^*=s_i^2+u_i^2}.
#' 2. Without selection evaluate \eqn{\varphi(z)/\sqrt{v_i^*}} and \eqn{\Phi(z)}
#'    at \eqn{z=(y_i-m_i^*)/\sqrt{v_i^*}}.
#' 3. For step selection, `.selection_deletion()` supplies base Gaussian
#'    parameters and conditional weights, or the row uses fitted weights.
#'    Apply `.selection_parts()` to the density or CDF. Selected moments
#'    require `.selected_moments()`. With sampling conditioned, `.sampling_deletion()`
#'    retains the other errors and returns the log density and CDF at the query.
#'
#' @section What must not change:
#' Keep the fitted conditioning data fixed when changing the query.
#' Likelihood powers never rescale the fresh sampling error.
#'
#' @section Decisions:
#' `2026-10-26-weighted-cluster-loo`
#'
#' @section Checks:
#' `tests/testthat/test-selection-predictions.R`
#' @noRd
.loo_predictive_normal <- function(a) {
  if (a$family != "normal") .unsupported("Gaussian predictions for counts")
  if (.averages_effects(a)) return(.effect_moments(a))
  if (!is.null(a$selection)) return(.selection_deletion(a))
  loc <- .location(a)
  tau <- .tau_draws(a)
  if (!is.null(a$V) && !.selected(a)) return(.mv_terms(a,a$draws,loc,tau,"estimate"))
  if (a$multilevel) return(.cluster_terms(a,"estimate",FALSE))
  center <- .observed_location(a, .cluster_location(a,a$draws,loc,tau))
  list(mean = center, variance = sweep(.within(a,a$draws,tau)^2, 2L, a$se^2, "+"))
}

.gaussian_cdf <- function(a,y) {
  y <- rep_len(y,length(a$y))
  frame <- .loo_predictive_normal(a)
  if (.averages_effects(a)) return(.effect_moments(a, y)$cdf)
  if (isTRUE(frame$integrated)) return(if (identical(y,a$y)) frame$cdf else .selection_deletion(a,y)$cdf)
  if (.selected(a)) return(.selection_parts(a,a$draws,frame$mean,sqrt(frame$variance),y,
                                            conditional_weights = frame$conditional_weights))
  matrix(stats::pnorm(rep(y,each=nrow(a$draws)),frame$mean,sqrt(frame$variance)),nrow(a$draws))
}

.gaussian_density <- function(a,y) {
  y <- rep_len(y,length(a$y))
  if (.averages_effects(a)) .unsupported("The density of a deleted estimate averaged over cluster effects")
  frame <- .loo_predictive_normal(a)
  if (isTRUE(frame$integrated)) {
    if (!identical(y,a$y)) frame <- .selection_deletion(a,y)
    return(exp(frame$log_score))
  }
  sd <- sqrt(frame$variance)
  answer <- matrix(stats::dnorm(rep(y,each=nrow(a$draws)),frame$mean,sd),nrow(a$draws))
  if (.selected(a)) {
    plan <- a$bias
    plan$region <- .selection_regions(plan,y,a$se)
    answer <- answer * exp(.selection_parts(list(bias=plan,se=a$se,y=y),a$draws,frame$mean,sd,conditional_weights = frame$conditional_weights))
  }
  answer
}


.cluster_labels <- function(a) {
  labels <- if (is.null(a$cluster_label)) a$cluster else a$cluster_label
  as.character(labels[!duplicated(a$cluster)])
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deletion factors for estimates and clusters
#'
#' Each column supplies a draw-wise log score for one deletion.
#'
#' @section Model and estimand of the deletion matrix:
#' Let \eqn{D} be one retained estimate (both arms for counts) or an explicit
#' cluster. Given global and retained latent context \eqn{t}, score the log
#' factor lost on deleting \eqn{D}. For a normalized law this is
#' \eqn{\log p(y_D\mid y_{-D},t)}. For powered rows remove the entire
#' powered factor. The corresponding raw importance ratio is proportional
#' to \eqn{\exp(-\ell_D)} by cancellation in Bayes' formula.
#'
#' @section Derivation:
#' 1. For independent Gaussian rows use `.normal_log_rows()`. A shared intercept
#'    uses `.cluster_terms()`. Known covariance uses the conditional normal
#'    density from `.loo_predictive_normal()` for each estimate.
#' 2. For counts let \eqn{A_i(g)} be the weighted pair, integrated over its own
#'    midpoint and deviation at cluster effect \eqn{g}. Without clusters
#'    `.count_scores()` gives \eqn{\log A_i}. With clusters `.effect_scores()` gives
#' \deqn{\log\int\varphi(g)\prod_{i\in D}A_i(g)\,dg}
#'    for a deleted cluster, and the difference of two such integrals, with and without
#'    the estimate, for a deleted estimate. It also serves selection models in which
#'    the weight of an estimate depends on this estimate alone.
#' 3. For other selection rules retain the random effects declared as conditioned.
#'    With sampling conditioned, `.sampling_deletion()` integrates the deleted
#'    error given the other errors. Condition the Gaussian errors and integrated
#'    effects separately even when the selection tilt cancels.
#' 4. With sampling integrated, `.selection_deletion()` gives the conditional
#'    Gaussian and remaining step weights. For best selection cap the candidate
#'    rank at the best eligible retained rank in its publication. Apply any
#'    permitted power to the normalized factor. For a retained estimate-level effect this is one
#'    repetition, and `.selection_repetitions()` adds the others with the effect integrated out. For clusters,
#'    `.selection_cluster_score()` preserves outside competitors.
#'
#' @section What must not change:
#' The `retained_context` and deletion partition matter for comparisons.
#' Do not reuse full-data draws of integrated effects as deleted-data draws.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`, `2026-10-26-weighted-cluster-loo`
#'
#' @section Checks:
#' `tests/testthat/test-loo-effects.R`, `tests/testthat/test-cluster.R`, `tests/testthat/test-parity-review.R`
#' and `tests/testthat/test-maths-sampling-graph.R`
#' @noRd
log_lik.brma <- function(object, unit = "estimate", ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "log_lik()", character())
  deleted <- .deletion_unit(a, unit)
  unit <- if (is.null(deleted$group)) "estimate" else "cluster"
  averaged <- .averages_effects(a)
  if (averaged) {
    ll <- .effect_scores(a, deleted$group)
  } else if (unit == "cluster" && !is.null(a$mv)) {
    if (!is.null(a$selection)) .unsupported(paste0("Leaving out the levels of '", deleted$name, "' in this selection model"))
    ll <- .mv_group_scores(a, deleted$group)
  } else if (!is.null(a$selection) && unit == "cluster") {
    ll <- .selection_cluster_score(a)
  } else if (!is.null(a$selection)) {
    frame <- .selection_deletion(a, score_only = TRUE)
    if (isTRUE(frame$integrated)) ll <- frame$log_score else {
      sd <- sqrt(frame$variance)
      ll <- matrix(stats::dnorm(rep(a$y, each=nrow(a$draws)), frame$mean, sd, log=TRUE),nrow(a$draws))
      ll <- ll + .selection_parts(a,a$draws,frame$mean,sd,conditional_weights = frame$conditional_weights)
      if (!is.null(a$weights)) ll <- sweep(ll, 2L, .selection_power(a), "*")
      if (length(.selection_repeated(a))) {
        tau <- .tau_draws(a)
        ll <- ll + .selection_repetitions(a, a$draws, .selection_frame(a, a$draws, .location(a), tau), tau)
      }
    }
  } else if (a$family != "normal") {
    ll <- .count_scores(a)
  } else if (a$multilevel) {
    ll <- .cluster_terms(a, unit, TRUE)
  } else if (!is.null(a$V) && !.selected(a)) {
    frame <- .loo_predictive_normal(a)
    ll <- matrix(stats::dnorm(rep(a$y,each=nrow(a$draws)), frame$mean, sqrt(frame$variance), log=TRUE),nrow(a$draws))
  } else {
    ll <- .normal_log_rows(a, a$draws, .location(a), .tau_draws(a))
  }
  colnames(ll) <- if (unit == "cluster") {
    paste0("log_lik_", deleted$name, "[", deleted$labels, "]")
  } else sprintf("log_lik[%d]", seq_len(ncol(ll)))
  if (averaged || a$multilevel || !is.null(a$V)) attr(ll,"retained_context") <-
    if (unit == "cluster") "new_cluster" else "other_estimates"
  if (!averaged && !is.null(a$selection) && unit == "cluster" && !a$selection$sampling && a$selection$roles[["other"]] == "condition") {
    attr(ll, "retained_context") <- "fitted_cluster"
  }
  if (!averaged && !is.null(a$selection) && unit == "estimate") {
    attr(ll, "retained_context") <- if (a$selection$sampling) "sampling_conditioned" else
      if (length(a$selection$retained)) "retained_random" else "other_estimates"
  }
  attr(ll, "RoBMA_target") <- .score_target(a, ll, deleted)
  ll
}
