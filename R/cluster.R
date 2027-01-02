# Random effects on which publication is conditioned, and the cluster effects of counts, are averaged
# out of the scores of deleted estimates. Each deleted set has its own integral.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Averaging scores over the random effects of deleted estimates
#'
#' `log_lik.brma()` uses these integrals for selection models without conditioned sampling errors and for counts with clusters.
#' `.cluster_terms()` and `.mv_terms()` have closed forms without selection.
#'
#' @section Model and estimand of scores averaged over random effects:
#' Given global parameters \eqn{\theta}, let \eqn{x\sim N(0,R)} be the sum of the retained random effects of each estimate. A source
#' \eqn{s} with SDs \eqn{r_{si}} and group kernels \eqn{K_{sl}} with weights \eqn{u_{sl}} contributes
#' \deqn{R_{ij}=\sum_s r_{si}r_{sj}\sum_l u_{sl}K_{sl,ij}.}
#' All other random effects are part of the row covariance \eqn{G}. Publication events \eqn{e} are independent given \eqn{x} and
#' have the likelihood
#' \deqn{L_e(x)=N(y_e;m_e+x_e,G_e)\,h_e(y_e)/E[h_e(Y_e)\mid x].}
#' An event of one estimate has its weight \eqn{w_i} as a power. For counts \eqn{L_i} is `.pair_marginal()`. Deleting the set \eqn{D}
#' has the score
#' \deqn{\log p(y_D\mid y_{-D},\theta,c)=\log\int\varphi(z)\prod_e L_e\,dz-\log\int\varphi(z)\prod_e L_{e,-D}\,dz,}
#' where \eqn{L_{e,-D}=L_e/p_e(y_{D\cap e}\mid y_{e\setminus D},x)} is the likelihood of the other estimates of the event. The
#' integral is over the effects \eqn{x_D} of the deleted estimates. The context \eqn{c} is the part of the other effects that is
#' independent of \eqn{x_D}. It keeps its sampled value. It is empty if the effects of the deleted estimates determine
#' all other effects that enter the score, as with one random intercept whose levels do not share a publication event. With a random
#' intercept and slope the effects of two estimates with different values of the predictor do not determine each other.
#'
#' @section Derivation:
#' 1. Write \eqn{x=Au} with independent standard normal innovations \eqn{u}, which have sampled values. Row \eqn{j} of source \eqn{s} has the design \eqn{H_{sj}} (group
#'    and coefficient), the SD \eqn{r_{sj}} and the root \eqn{B_s} of the covariance of the coefficients, so that \eqn{A_{sj}=r_{sj}H_{sj}B_s} (`.source_parts()`).
#'    An orthonormal basis \eqn{Q} of the rows \eqn{A_D} gives \eqn{z=Q^\top u} and \eqn{x_D=M_Dz} with \eqn{M=AQ}. For every row \eqn{j}, \eqn{x_j=M_jz+c_j},
#'    and \eqn{c=x-Mz} is independent of \eqn{z}. `.effect_directions()` evaluates \eqn{z} at the sampled \eqn{u}, which needs no division by a small difference of effects.
#'    The covariance \eqn{R_{DD}=A_DA_D^\top} and the rows \eqn{A_D} lose a small contrast between two deleted rows by rounding. Therefore `C_rm_effect_basis` finds the
#'    independent rows from the design \eqn{H_D} times the ratios of the SDs of the sources. Predictors such as .1 or standardized ones have rounding errors, which
#'    `BayesTools::bt_design_rounding()` bounds. It eliminates with the largest remaining entry as the pivot and these bounds of each entry, and only an entry within its bound is zero (`bt::echelon_rows()` in BayesTools).
#'    A contrast of deleted rows that is below the rounding error of the stored predictors is therefore zero, for example the cubic trend over half an hour if time is standardized over ten years. LOO has the same value with
#'    and without such a direction (step 2), and WAIC does not.
#'    The remaining rows are far from dependent, and their products with \eqn{B_s} are made orthonormal at each draw.
#'    A single estimate needs one direction, \eqn{M_j=R_{ji}/\sqrt{R_{ii}}}.
#' 2. The sampled \eqn{c} has its posterior distribution given all data. For every such context Bayes' formula gives
#'    \deqn{E\left[\frac{1}{p(y_D\mid y_{-D},\theta,c)}\;\Big|\;y\right]=\frac{p(y_{-D})}{p(y)},}
#'    so that LOO does not depend on the choice of \eqn{c}. WAIC does. No effect of the deleted estimates enters \eqn{c}.
#' 3. Only events with a row whose effect depends on \eqn{z} enter both integrals. The second integrand
#'    is the first divided by the conditional density of the deleted rows, from `.event_part()`. It is the normal regression of
#'    \eqn{y_D} on the rest of the event, with the publication weights given the rest. For a best-result event the observed
#'    ranks of the rest cap the candidate ranks (`.cluster_event_args()`).
#' 4. Publication given an estimate-level effect alone makes \eqn{L_i} a function of this effect, and an estimate with weight
#'    \eqn{w_i} is \eqn{w_i} estimates with separate effects. This effect is integrated within the row and the power applies to
#'    the result, \eqn{w_i\log E[L_i(X)]} (`C_rm_selected_repetitions`, \eqn{w_i=1} within \eqn{L_i}).
#' 5. Effects \eqn{a} that are equal for all deleted rows up to their SDs, and effects \eqn{b} whose groups lie within \eqn{D}, give a
#'    nested integral over at most one dimension each,
#'    \deqn{\int\varphi(a)\prod_{k}\int\varphi(b_k)\prod_{e\subset D_k}L_e\,db_k\,da,}
#'    with independent subsets \eqn{D_k}. Its context \eqn{c} is the part of the effects of other estimates that is independent of \eqn{a_D}, and
#'    \eqn{b} has its distribution in the population. This differs from the context of step 1 if other groups share a part of \eqn{a}. Other sets,
#'    also of crossed effects, use a joint integral over all dimensions of \eqn{x_D}, `.joint_score()`. This choice depends only on the sources with a
#'    positive variance at a draw, `.active_sources()`, and never on the other draws.
#' 6. `BayesTools::bt_averaged_loglik()` places the nodes of each draw with a normal law. The normal part of the rows has the event covariance
#'    \eqn{G_e=CC^\top}, which gives independent rows \eqn{C^{-1}(y_e-m_e-M_ez)}. With the deleted rows last in \eqn{C}, the first rows are the law of the
#'    others. One dimension uses this law. For given weights the density of a whole event is an exponential family in its location, so that its logarithm is concave and has one peak. The density of the remaining
#'    estimates of an event with \eqn{m} deleted ones is a concave function plus at most \eqn{m\log(\omega_{\max}/\omega_{\min})} (`.partial_gain()`), or twice as much with correlated errors in the event. The nodes stop where the
#'    integrand is below \eqn{e^{-20}} of its maximum, so that a separate peak farther outside is negligible unless the sum \eqn{\Gamma} of these gains is large. Draws with \eqn{\Gamma>10} search for separate peaks, and
#'    those with several dimensions if \eqn{\Gamma>0}. Several dimensions add the publication weights by `BayesTools::bt_effect_law()` in
#'    `.effect_sites()`: moving the location of row \eqn{i} of an event by \eqn{\delta} changes the normal part by \eqn{g_i\delta-h_i\delta^2/2} with
#'    \eqn{g=C^{-\top}C^{-1}(y_e-m_e-x_e)} and \eqn{h_i=(C^{-\top}C^{-1})_{ii}}, and the rest of the change is the weights. Both integrals then have their own nodes, and one integral over one dimension has common nodes.
#'    If only the best result of an event counts for its publication, \eqn{1/E[h_e(Y_e)\mid x]} can be large only where all its estimates are nonsignificant. This region
#'    can be rare and still hold a relevant part of the integral. For a set \eqn{S} of events with several deleted estimates, `.unpublished_ratios()` replaces
#'    their rows by \eqn{\rho\log p_i(x)}, where \eqn{p_i(x)} is the probability that estimate \eqn{i} falls in the interval of \eqn{z} statistics with the smallest weight and
#'    \eqn{\rho=(\omega_{\max}/\omega_{\min}-1)/10}, with a ratio of at most \eqn{10^8}. This is near zero in the region and decreases smoothly outside of it. Each set gives one more normal law: all sets of up to four events,
#'    and of more events the single ones, the pairs and all together. These laws only place nodes, and the error is estimated in the same way.
#' 7. The effect given the other rows has a density proportional to \eqn{\varphi(z)\prod_e L_{e,-D}}. `.effect_moments()` averages the
#'    predictive law of one new estimate over it: the logarithms of both tails, of \eqn{\sqrt{1+m^2}\pm m} for the mean \eqn{m}, whose
#'    difference is \eqn{2m}, and of the second moment.
#' 8. At draws with equal publication weights the events have normal laws given \eqn{z}, and `.normal_scores()` needs no nodes.
#'    With the residual \eqn{g_i-d_iz} and the variance \eqn{V_i} of row \eqn{i} given its event, and its power \eqn{w_i}, \eqn{z} has
#'    precision \eqn{P=1+\sum_jw_jM_jd_j/V_j} and linear term \eqn{b=\sum_jw_jM_jg_j/V_j} given all rows. Without row \eqn{i} these are
#'    \eqn{P_i=P-w_id_i^2/V_i} and \eqn{b_i=b-w_id_ig_i/V_i}, and a new estimate has the law \eqn{N(y_i-g_i+d_ib_i/P_i,\,V_i+d_i^2/P_i)}.
#'    The score is the logarithm of the mean of the density of \eqn{y_i} to the power \eqn{w_i} over this law of \eqn{z}.
#'
#' @section What must not change:
#' A single node applies to all rows of a deleted set. The rest \eqn{c} must stay independent of \eqn{z}: averaging an effect and
#' keeping a correlated one at its sampled value is not a score of a deletion. The number of effects must not decide which of them are averaged. The normalizer of an event refers to all of its
#' estimates, including the deleted ones. The weight is a power of the normalized likelihood. The predictive law of a new estimate
#' has no power.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`, `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' * `tests/testthat/test-cluster.R`
#' * `tests/testthat/test-loo-effects.R`
#' * `tests/testthat/test-loo-units.R`
#' * `tests/testthat/test-loo-random-effects.R`
#' * `tests/testthat/test-selection-weights.R`
#'
#' @param a Prepared analysis.
#' @param deleted Number of the deleted set of each estimate. `NULL` deletes single estimates.
#' @return Log scores by draw and deleted set.
#' @noRd
.effect_scores <- function(a, deleted = NULL) {
  law <- .effect_law(a)
  if (is.null(deleted)) .estimate_scores(law)$score else .set_scores(law, deleted)
}

# Joint scores of the sets with the numbers `deleted`
# See `.effect_scores()` for the model and derivation.
.set_scores <- function(law, deleted) {
  score <- matrix(0, law$n, max(deleted))
  active <- .active_sources(law$sources, law$n)
  for (d in seq_len(ncol(score))) {
    set <- which(deleted == d)
    own <- .without_errors(law, set)
    for (draws in split(seq_len(law$n), active$pattern)) {
      score[draws, d] <- .set_score(own, set, law$sources[active$use[draws[1L], ]], draws)
    }
  }
  .check_averages(law)
  score
}

# Predictive moments and tails of each estimate given the others.
# See `.effect_scores()` for the model and derivation.
.effect_moments <- function(a, values = a$y) .estimate_scores(.effect_law(a), values)$moments

# Row likelihoods as functions of the location, and the retained effects.
# See `.effect_scores()` for the model and derivation.
.effect_law <- function(a) {
  s <- a$selection
  tau <- .tau_draws(a)
  n <- nrow(tau)
  k <- ncol(tau)
  own <- matrix(0, n, k)
  location <- .observed_location(a, .location(a))
  if (is.null(s)) {
    events <- as.list(seq_len(k))
    within <- .within(a, a$draws, tau)
    sources <- list()
    if (a$multilevel) sources$cluster <- list(kernels = list(outer(a$cluster, a$cluster, "==") * 1), weights = matrix(1, n, 1L), index = a$cluster,
                                              root = tau * sqrt(.between_share(a, a$draws)), effect = matrix(0, n, k),
                                              innovation = matrix(0, n, max(a$cluster)))
  } else {
    events <- s$partition
    frame <- .selection_frame(a, a$draws, .location(a), tau)
    location <- frame$location
    cov <- frame$cov
    within <- matrix(0, n, k)
    for (l in seq_along(cov$kernels)) within <- within + cov$weights[, l] * cov$roots[[cov$index[l]]]^2 * rep(diag(cov$kernels[[l]]), each = n)
    within <- sqrt(within)
    sources <- .retained_sources(s, frame)
    # The effect of a single estimate that is selected alone belongs to its own law.
    alone <- replace(logical(k), unlist(events[lengths(events) == 1L]), TRUE) & colSums(within) == 0
    for (j in seq_along(sources)) {
      x <- sources[[j]]
      if (length(x$kernels) > 1L || any(x$kernels[[1L]][row(x$kernels[[1L]]) != col(x$kernels[[1L]])] != 0)) next
      # A weight repeats the estimate with the estimate-level effect only.
      use <- alone & diag(x$kernels[[1L]]) > 0 & (.case_power(a) == 1 | s$roles[["estimate"]] == "condition" & .estimate_level(a, names(sources)[j]))
      if (!any(use)) next
      own[, use] <- own[, use] + (x$weights[, 1L] * x$root^2 * rep(diag(x$kernels[[1L]]), each = n))[, use]
      location[, use] <- location[, use] - x$effect[, use]
      x$effect[, use] <- 0
      x$kernels[[1L]][cbind(which(use), which(use))] <- 0
      x$absent <- which(use)
      sources[[j]] <- x
    }
    own <- sqrt(own)
  }
  # An effect without variance has nothing to average or to condition on.
  sources <- sources[colSums(.active_sources(sources, n)$use) > 0]
  storage.mode(within) <- storage.mode(location) <- storage.mode(own) <- "double"
  b <- a$bias
  selected <- .selected(a)
  omega <- if (selected) a$draws[, sprintf("omega[%d]", seq_len(length(b$cuts) - 1L)), drop = FALSE] + 0
  list(a = a, n = n, k = k, y = a$y, power = .case_power(a), location = location, within = within, own = own, error = a$se, sources = sources,
       variance = sweep(within^2, 2L, a$se^2, "+") + own^2, omega = omega, selected = selected,
       events = events, event_of = rep(seq_along(events), lengths(events))[order(unlist(events))], covariance = if (!is.null(s)) frame$cov,
       profiles = if (a$family != "normal") lapply(seq_len(k), function(i) .pair_profile(a, i)), cache = new.env(parent = emptyenv()))
}

# The random effects on which publication is conditioned, by grouping factor
.retained_sources <- function(s, frame) {
  cov <- frame$retained_cov
  owner <- s$owner[s$owner %in% s$retained]
  lapply(stats::setNames(s$retained, s$keys[s$retained]), function(j) {
    columns <- which(owner == j)
    list(kernels = cov$kernels[columns], weights = cov$weights[, columns, drop = FALSE], root = cov$roots[[cov$index[columns[1L]]]],
         effect = frame$retained_blocks[[j]], innovation = frame$innovations[[j]], index = s$membership[[j]], coefficients = s$coef_factor[[j]], groups = s$group_factor[[j]])
  })
}

# Which sources have a positive variance at each draw, and the number of this pattern
.active_sources <- function(sources, n) {
  use <- vapply(sources, function(x) {
    kernel <- vapply(x$kernels, function(K) any(K != 0), TRUE)
    rowSums(x$root > 0) > 0 & rowSums(x$weights[, kernel, drop = FALSE] > 0) > 0
  }, logical(n))
  use <- matrix(as.logical(use), n, length(sources))
  list(use = use, pattern = if (length(sources)) do.call(paste0, as.data.frame(use + 0L)) else rep("", n))
}

.estimate_level <- function(a, key) if (is.null(a$mv)) key == "estimate" else !anyDuplicated(a$mv$terms[[key]])

# Log likelihoods of estimates that are selected alone, at locations by draw
.alone_scores <- function(law, rows, draw, location) {
  a <- law$a
  if (!length(rows)) return(matrix(0, length(draw), 0L))
  if (a$family != "normal") {
    return(sweep(.Call(C_rm_pair_profile_scores, location, law$within[draw, rows, drop = FALSE], law$profiles[rows]), 2L, law$power[rows], "*"))
  }
  b <- a$bias
  out <- matrix(0, length(draw), length(rows))
  # With conditioned sampling errors the law of a deleted estimate also has an `own` effect, its error.
  absorbed <- !is.null(law$conditioned) | colSums(law$own[, rows, drop = FALSE]) > 0
  if (any(absorbed)) {
    i <- rows[absorbed]
    bins <- ncol(law$omega)
    value <- .Call(C_rm_selected_repetitions, as.double(b$sign * a$y[i]), b$sign * location[, absorbed, drop = FALSE], law$own[draw, i, drop = FALSE],
                   sweep(law$within[draw, i, drop = FALSE]^2, 2L, law$error[i]^2, "+"), as.double(a$se[i]), as.double(b$z[2:bins]), law$omega[draw, , drop = FALSE], as.integer(ifelse(b$exempt, 0L, b$region))[i])
    if (anyNA(value)) .numeric_error("A selection normalizer is outside numeric range.")
    out[, absorbed] <- sweep(value, 2L, law$power[i], "*")
  }
  if (!all(absorbed)) {
    i <- rows[!absorbed]
    part <- list(y = a$y[i], se = a$se[i], weights = if (!is.null(a$weights)) a$weights[i], bias = b)
    part$bias$exempt <- b$exempt[i]
    part$bias$region <- b$region[i]
    out[, !absorbed] <- .normal_conditional(part, if (law$selected) law$omega[draw, , drop = FALSE], location[, !absorbed, drop = FALSE], law$within[draw, i, drop = FALSE])
  }
  out
}

# Joint log likelihood of estimates that are selected together
.event_score <- function(law, e, draw, location) {
  rows <- law$events[[e]]
  .selection_eval_block(law$a, law$a$draws, rows, draw, location, law$covariance, FALSE, aligned = TRUE)
}

# Regression of each estimate of an event on the others: its conditional variance, and the coefficients q of
# y_i - E[y_i | others] = sum_j q_ij (y_j - location_j)
.event_regression <- function(law, e) {
  key <- paste0("regression", e)
  if (!is.null(law$cache[[key]])) return(law$cache[[key]])
  rows <- law$events[[e]]
  m <- length(rows)
  cov <- law$covariance
  take <- function(x) x[, rows, drop = FALSE] + 0
  coefficient <- array(0, c(law$n, m, m))
  for (j in seq_len(m)) {
    part <- .Call(C_rm_mv_terms, numeric(m), matrix(-as.numeric(seq_len(m) == j), law$n, m, byrow = TRUE), cov$fixed[rows, rows, drop = FALSE] + 0,
                  lapply(cov$kernels, function(K) K[rows, rows, drop = FALSE] + 0), cov$weights + 0, lapply(cov$roots, take),
                  as.integer(cov$index), list(seq_len(m)), 2L)
    if (!is.null(part$error)) .precision_unavailable(part$draw, part$value)
    coefficient[, , j] <- -part$mean
  }
  law$cache[[key]] <- list(variance = part$variance, coefficient = coefficient)
}

# Normal law and publication weights of estimate i given the others of its event
.event_row <- function(law, i, draw, location) {
  e <- law$event_of[i]
  rows <- law$events[[e]]
  at <- match(i, rows)
  part <- .event_regression(law, e)
  residual <- 0
  for (j in seq_along(rows)) residual <- residual + part$coefficient[draw, at, j] * (law$y[rows[j]] - location[, j])
  key <- paste0("weights", i)
  if (is.null(law$cache[[key]])) law$cache[[key]] <- .conditional_weights(law$a, law$a$draws, i) + 0
  list(mean = law$y[i] - residual, sd = sqrt(part$variance[draw, at]), omega = law$cache[[key]][draw, , drop = FALSE])
}

# Log likelihood of the deleted estimates of an event given its other estimates
.event_part <- function(law, e, deleted, draw, location) {
  a <- law$a
  b <- a$bias
  rows <- law$events[[e]]
  if (length(deleted) == length(rows)) return(.event_score(law, e, draw, location))
  if (length(deleted) == 1L) {
    part <- .event_row(law, deleted, draw, location)
    score <- stats::dnorm(law$y[deleted], part$mean, part$sd, log = TRUE)
    if (b$exempt[deleted]) return(score)
    return(score + log(part$omega[, b$region[deleted]]) -
             .selection_step(b$sign * part$mean, part$sd, a$se[deleted] * b$z, part$omega, mass_only = TRUE))
  }
  inside <- match(deleted, rows)
  key <- paste0("part", e, ":", paste(deleted, collapse = ","))
  outside <- rows[-inside]
  if (is.null(law$cache[[key]])) {
    slope <- array(0, c(law$n, length(inside), length(outside)))
    # Only the mean changes with the location.
    args <- lapply(seq_len(law$n), function(i) {
      M <- .covariance_slice(law$covariance, i, rows)
      own <- t(solve(M[-inside, -inside, drop = FALSE], M[-inside, inside, drop = FALSE]))
      V <- M[inside, inside, drop = FALSE] - own %*% M[-inside, inside, drop = FALSE]
      slope[i, , ] <<- own
      .cluster_event_args(a, i, deleted, outside, numeric(length(deleted)), (V + t(V)) / 2)
    })
    law$cache[[key]] <- list(slope = slope, args = args)
  }
  part <- law$cache[[key]]
  mean <- location[, inside, drop = FALSE]
  for (j in seq_along(outside)) mean <- mean + matrix(part$slope[draw, , j], length(draw)) * (law$y[outside[j]] - location[, -inside, drop = FALSE][, j])
  .selection_rows(a, law$y[deleted], seq_along(draw), function(i) {
    args <- part$args[[draw[i]]]
    args[[1L]] <- mean[i, ]
    args
  }, FALSE)
}

# Covariance of the effects of rows with those of row i
.effect_covariance <- function(law, sources, i, rows, draws = seq_len(law$n)) {
  total <- matrix(0, length(draws), length(rows))
  for (x in sources) {
    part <- 0
    for (l in seq_along(x$kernels)) part <- part + outer(x$weights[draws, l], x$kernels[[l]][rows, i])
    total <- total + part * x$root[draws, rows, drop = FALSE] * x$root[draws, i]
  }
  total
}

# The effects of a source as sums over the latent levels of its groups that the deleted estimates have: root x sum_k design_k coefficient_k. The
# coefficients of a level are `change` times independent standard normal innovations, which have the sampled values `innovation`.
# See `.effect_scores()` for the model and derivation.
.source_parts <- function(x, deleted, rows, draws) {
  n <- length(draws)
  own <- x$coefficients
  index <- if (!is.null(x$index)) x$index else if (!is.null(own)) own$index else x$groups$index
  root <- x$root[draws, rows, drop = FALSE]
  if (is.null(index)) {
    # A source without groups has an innovation for each row of a dependent block.
    size  <- ncol(x$innovation)
    level <- diag(size)[rows, , drop = FALSE]
    change <- array(0, c(n, size, size))
    unit <- matrix(0, n, size)
    for (h in seq_len(size)) {
      unit[, h] <- 1
      change[, , h] <- .Call(C_rm_reconstruct_retained, size, lapply(x$kernels, `+`, 0), x$weights[draws, , drop = FALSE] + 0, matrix(1, n, size), unit)
      unit[, h] <- 0
    }
    # Each row is a coefficient here, with one latent level.
    return(list(design = lapply(seq_len(size), function(k) level[, k, drop = FALSE]), change = change, root = root, innovation = x$innovation[draws, , drop = FALSE]))
  }
  level <- if (!is.null(own) && own$diag_K) diag(if (own$unit_diag) 1 else own$g_sqrt, own$G) else if (!is.null(own)) own$L else
    if (!is.null(x$groups)) x$groups$L else diag(max(index))
  level <- level[index[rows], , drop = FALSE]
  level[rows %in% x$absent, ] <- 0
  kept  <- which(colSums(level[match(deleted, rows), , drop = FALSE] != 0) > 0)
  level <- level[, kept, drop = FALSE]
  # A bound of the rounding error of the design. Dummy variables and the roots of independent levels have none.
  exact <- all(level == 0 | level == 1)
  lost  <- if (exact) 0 * level else 16 * .Machine$double.eps * abs(level)
  p <- if (is.null(own)) 1L else own$p
  change <- array(0, c(n, p, p))
  for (h in seq_len(p)) {
    change[, , h] <- if (p == 1L) sqrt(pmax(x$weights[draws, 1L], 0)) else {
      .Call(C_rm_reconstruct_retained, as.integer(p), own$C_basis, x$weights[draws, , drop = FALSE] + 0, matrix(1, n, p), matrix(as.numeric(seq_len(p) == h), n, p, byrow = TRUE))
    }
  }
  list(design = lapply(seq_len(p), function(k) if (is.null(own)) level else level * own$Z[rows, k]),
       rounding = lapply(seq_len(p), function(k) if (is.null(own)) lost else abs(level) * own$rounding[rows, k] + lost * abs(own$Z[rows, k])), change = change, root = root,
       innovation = x$innovation[draws, c(outer((kept - 1L) * p, seq_len(p), `+`)), drop = FALSE])
}

# Loadings of these effects on the innovations: draws x rows x innovations, by coefficient and then level
.source_loadings <- function(part) {
  n <- nrow(part$root)
  levels <- ncol(part$design[[1L]])
  p <- length(part$design)
  out <- array(0, c(n, ncol(part$root), levels * p))
  for (h in seq_len(p)) for (l in seq_len(levels)) {
    total <- 0
    for (k in seq_len(p)) total <- total + outer(part$change[, k, h], part$design[[k]][, l])
    out[, , (h - 1L) * levels + l] <- total * part$root
  }
  out
}

# Write the effects of `rows` at `draws` as loadings on independent standard normal effects of the deleted estimates plus a rest
# that is independent of them. `base` is the location at the sampled rest.
# See `.effect_scores()` for the model and derivation.
.effect_directions <- function(law, sources, deleted, rows, draws = seq_len(law$n)) {
  if (length(deleted) == 1L) return(.with_errors(law, .effect_direction(law, sources, deleted, rows, draws), deleted, rows, draws))
  n <- length(draws)
  base  <- law$location[draws, rows, drop = FALSE]
  parts <- lapply(unname(sources), .source_parts, deleted, rows, draws)
  parts <- parts[vapply(parts, function(x) ncol(x$design[[1L]]), 0L) > 0L]
  if (!length(parts)) return(.with_errors(law, list(base = base, loadings = array(0, c(n, length(rows), 0L))), deleted, rows, draws))
  at <- match(deleted, rows)
  basis <- .Call(C_rm_effect_basis, lapply(parts, function(x) do.call(cbind, x$design)[at, , drop = FALSE] + 0), lapply(parts, function(x) x$root[, at, drop = FALSE] + 0),
                 lapply(parts, `[[`, "change"),
                 lapply(parts, function(x) if (!is.null(x$rounding)) do.call(cbind, x$rounding)[at, , drop = FALSE] + 0 else array(0, c(length(at), sum(vapply(x$design, ncol, 0L))))))
  loadings <- lapply(parts, .source_loadings)
  loadings <- array(unlist(loadings), c(n, length(rows), dim(basis)[2L]))
  innovation <- do.call(cbind, lapply(parts, `[[`, "innovation"))
  out <- list()
  for (k in seq_len(dim(basis)[3L])) {
    direction <- matrix(basis[, , k], n)
    if (!any(direction != 0)) next
    value <- rowSums(innovation * direction)
    loading <- 0
    for (q in seq_len(ncol(direction))) loading <- loading + loadings[, , q] * direction[, q]
    loading <- matrix(loading, n)
    base <- base - loading * value
    out[[length(out) + 1L]] <- loading
  }
  .with_errors(law, list(base = base, loadings = array(as.numeric(unlist(out)), c(n, length(rows), length(out)))), deleted, rows, draws)
}

# Add the sampling errors of the deleted estimates as further effects, for models that condition on them
# See `.sampling_scores()` for the model and derivation.
.with_errors <- function(law, directions, deleted, rows, draws) {
  deleted <- intersect(deleted, law$joint$rows)
  if (!length(deleted)) return(directions)
  # Deleted estimates with errors that are correlated given the others are together in `deleted`.
  own <- match(deleted, law$joint$rows)
  root <- law$joint$root[draws, own, own, drop = FALSE]
  size <- c(dim(directions$loadings), length(deleted))
  loadings <- array(c(directions$loadings, numeric(prod(size[-3L]))), c(size[1:2], sum(size[3:4])))
  loadings[, match(deleted, rows), size[3L] + seq_along(deleted)] <- root
  list(base = directions$base, loadings = loadings)
}

# The same for one deleted estimate, from the covariances with its effect
.effect_direction <- function(law, sources, deleted, rows, draws) {
  column <- .effect_covariance(law, sources, deleted, rows, draws)
  variance <- column[, match(deleted, rows)]
  base <- law$location[draws, rows, drop = FALSE]
  if (!any(variance > 0)) return(list(base = base, loadings = array(0, c(length(draws), length(rows), 0L))))
  size <- ifelse(variance > 0, sqrt(variance), Inf)
  loading <- column / size
  effect <- Reduce("+", lapply(sources, function(x) x$effect[draws, deleted]))
  list(base = base - loading * (effect / size), loadings = array(loading, c(length(draws), length(rows), 1L)))
}

.at_draws <- function(directions, at) list(base = directions$base[at, , drop = FALSE], loadings = directions$loadings[at, , , drop = FALSE])

# Independent rows with unit variance from rows of one event. `x` has draws by rows, and several columns in a third dimension.
.forward_rows <- function(root, x) {
  for (i in seq_len(dim(x)[2L])) {
    for (j in seq_len(i - 1L)) x[, i, ] <- x[, i, ] - root[, i, j] * x[, j, ]
    x[, i, ] <- x[, i, ] / root[, i, i]
  }
  x
}

# Residuals and loadings of independent rows with unit variance. The rows outside `present` come last in their event.
.standardized_rows <- function(law, directions, rows, present, draws) {
  residual <- rep(law$y[rows], each = length(draws)) - directions$base
  loadings <- directions$loadings
  for (at in split(seq_along(rows), law$event_of[rows])) {
    at <- at[order(!rows[at] %in% present)]
    root <- .event_root(law, rows[at])[draws, , , drop = FALSE]
    residual[, at] <- .forward_rows(root, array(residual[, at], c(length(draws), length(at), 1L)))
    loadings[, at, ] <- .forward_rows(root, loadings[, at, , drop = FALSE])
  }
  list(residual = residual, loadings = loadings)
}

# The most by which the log density of the remaining estimates exceeds a concave function of the effects, by draw, if `deleted` estimates are left out
# See `.effect_scores()` for the model and derivation.
.partial_gain <- function(law, deleted, draws) {
  event <- law$event_of[deleted]
  count <- sum(tabulate(event, length(law$events))[event] < lengths(law$events)[event])
  if (!law$selected || !count) return(numeric(length(draws)))
  omega <- as.data.frame(law$omega[draws, , drop = FALSE])
  count * (log(do.call(pmax, omega)) - log(do.call(pmin, omega)))
}

# Average of `evaluate(draw, location)` over one effect at `draws`. `rest` has the rows that enter its second column if it has one, and `gain` is
# the result of `.partial_gain()`.
.average_line <- function(law, directions, rows, evaluate, rest = NULL, draws = seq_len(law$n), gain = 0) {
  if (dim(directions$loadings)[3L] == 0L) return(as.matrix(evaluate(draws, directions$base)))
  standard <- .standardized_rows(law, directions, rows, if (is.null(rest)) rows else rest, draws)
  weights <- law$power[rows]
  if (!is.null(rest)) weights <- cbind(weights, weights * (rows %in% rest))
  loading <- matrix(directions$loadings, length(draws))
  out <- BayesTools::bt_averaged_loglik(function(z, draw) {
    evaluate(draws[draw], directions$base[draw, , drop = FALSE] + loading[draw, , drop = FALSE] * z[, 1L])
  }, standard$residual, standard$loadings, weights, gain > 10)
  law$cache$unresolved <- max(law$cache$unresolved, mean(rowSums(out$error > .1) > 0))
  out$values
}

# Average of the likelihood of the estimates `present` over several effects at `draws`
# See `.effect_scores()` for the model and derivation.
.average_effects <- function(law, directions, rows, present, draws) {
  sites <- .effect_sites(law, directions, rows, present, draws)
  used <- apply(directions$loadings != 0, 2:3, any)
  out <- BayesTools::bt_averaged_loglik(function(z, draw) {
    location <- .Call(C_rm_effect_locations, directions$base, directions$loadings, used, draw, z)
    rowSums(.unit_scores(law, rows, present, draws[draw], location))
  }, sites$residual, sites$loadings, sites$weights, sites$search | .partial_gain(law, setdiff(rows, present), draws) > 0)
  law$cache$unresolved <- max(law$cache$unresolved, mean(out$error > .1))
  out$values[, 1L]
}

# Log likelihoods by publication event of the estimates `present` among `rows`
.unit_scores <- function(law, rows, present, draw, location, units = unique(law$event_of[rows[rows %in% present]])) {
  out <- matrix(0, length(draw), length(units))
  alone <- lengths(law$events)[units] == 1L
  i <- unlist(law$events[units[alone]])
  if (length(i)) out[, alone] <- .alone_scores(law, i, draw, location[, match(i, rows), drop = FALSE])
  for (u in which(!alone)) {
    at <- law$events[[units[u]]]
    inside <- location[, match(at, rows), drop = FALSE]
    out[, u] <- .event_score(law, units[u], draw, inside)
    missing <- setdiff(at, present)
    if (length(missing)) out[, u] <- out[, u] - .event_part(law, units[u], missing, draw, inside)
  }
  out
}

# Normal law of several effects given the selected estimates `present`, as residuals and loadings of independent rows.
# See `.effect_scores()` for the model and derivation.
.effect_sites <- function(law, directions, rows, present, draws) {
  n <- length(draws)
  standard <- .standardized_rows(law, directions, rows, present, draws)
  units <- unique(law$event_of[rows[rows %in% present]])
  at <- which(law$event_of[rows] %in% units)
  event <- law$event_of[rows[at]]
  position <- stats::ave(seq_along(at), event, FUN = seq_along)
  base <- directions$base
  outcome <- matrix(rep(law$y[rows[at]], each = n), n)
  # The normal part of an event changes with the location of one row by slope * step - curvature * step^2 / 2.
  parts <- lapply(split(seq_along(at), event), function(own) {
    m <- length(own)
    own <- own[order(!rows[at[own]] %in% present)]
    unit <- array(rep(diag(m), each = n), c(n, m, m))
    weight <- rep(law$power[rows[at[own]]] * (rows[at[own]] %in% present), each = n)
    list(own = own, weight = weight, inverse = .forward_rows(.event_root(law, rows[at[own]])[draws, , , drop = FALSE], unit))
  })
  curvature <- slope <- matrix(0, n, length(at))
  column <- function(x, j) matrix(x$inverse[, , j], n)
  for (x in parts) for (j in seq_along(x$own)) curvature[, x$own[j]] <- rowSums(column(x, j)^2 * x$weight)
  last <- NULL
  ratio <- function(mean, step) {
    if (!identical(mean, last)) {
      residual <- outcome - base[, at, drop = FALSE] - mean
      for (x in parts) {
        standardized <- 0
        for (j in seq_along(x$own)) standardized <- standardized + column(x, j) * residual[, x$own[j]]
        for (j in seq_along(x$own)) slope[, x$own[j]] <<- rowSums(column(x, j) * standardized * x$weight)
      }
      last <<- mean
    }
    value <- matrix(0, n, length(at))
    for (p in unique(position)) {
      use <- position == p
      location <- base
      location[, at] <- location[, at] + mean
      location[, at[use]] <- location[, at[use]] + step[, use]
      value[, use] <- .unit_scores(law, rows, present, draws, location, event[use])
    }
    value - slope * step + .5 * curvature * step^2
  }
  BayesTools::bt_effect_law(c(list(ratio), .unpublished_ratios(law, rows, at, base, present, draws, ratio)), directions$loadings[, at, , drop = FALSE], standard$residual[, at, drop = FALSE], standard$loadings[, at, , drop = FALSE],
                            law$power[rows[at]] * (rows[at] %in% present))
}

# Laws of the effects in the regions where events with several deleted estimates are hardly published, each and together. Publication of the best result
# changes only if all estimates of an event are there. `ratio` gives the other rows.
# See `.effect_scores()` for the model and derivation.
.unpublished_ratios <- function(law, rows, at, base, present, draws, ratio) {
  own <- rows[at]
  event <- law$event_of[own]
  several <- names(which(table(event[!own %in% present & lengths(law$events)[event] > 1L]) > 1L))
  if (!law$selected || !length(several)) return(list())
  # the z statistics with the smallest weight
  omega  <- law$omega[draws, , drop = FALSE]
  lowest <- omega == do.call(pmin, as.data.frame(omega))
  z      <- law$a$bias$sign * cbind(law$a$bias$z[max.col(lowest, "first")], law$a$bias$z[max.col(lowest, "last") + 1L])
  # Intervals are in decreasing order.
  if (law$a$bias$sign > 0) z <- z[, 2:1, drop = FALSE]
  # The inverse of the publication probability is large if the probability that the best result is elsewhere is at most of the order of this share,
  # and decreases slowly outside. A power of the probability that a result is in the interval has such a region.
  share <- do.call(pmin, as.data.frame(omega)) / do.call(pmax, as.data.frame(omega))
  power <- .1 * (1 / pmax(share, 1e-8) - 1)
  sd    <- vapply(own, function(i) {
    root <- .event_root(law, i)
    abs(root[draws, 1L, 1L])
  }, numeric(length(draws)))
  sd    <- matrix(sd, length(draws))
  inside <- function(location) {
    edge <- lapply(1:2, function(side) (outer(z[, side], law$a$se[own]) - location) / sd)
    # Differences of the smaller tails
    flip  <- edge[[1L]] > -edge[[2L]]
    upper <- stats::pnorm(ifelse(flip, -edge[[1L]], edge[[2L]]), log.p = TRUE)
    lower <- stats::pnorm(ifelse(flip, -edge[[2L]], edge[[1L]]), log.p = TRUE)
    power * (upper + log1p(-exp(pmin(lower - upper, 0))))
  }
  # All sets of events, or those with up to two events and all of them if there are many
  count <- length(several)
  sets <- unlist(lapply(if (count <= 4L) seq_len(count) else c(1L, 2L, count), function(size) utils::combn(several, size, simplify = FALSE)), FALSE)
  lapply(sets, function(set) {
    here <- event %in% set
    function(mean, step) {
      value <- if (all(here)) matrix(0, length(draws), length(at)) else ratio(mean, step)
      value[, here] <- inside(base[, at, drop = FALSE] + mean + step)[, here]
      value
    }
  })
}

# Errors of single draws average out. Warn if they are frequent for a deleted set.
.check_averages <- function(law) {
  if (!is.null(law$cache$unresolved) && law$cache$unresolved > .05) {
    warning(warningCondition(paste0("Some scores average over random effects with a numerical error above .1 in ",
      round(100 * law$cache$unresolved), "% of the draws."), class = "RoBMA_numerical_warning"))
  }
}

# Cholesky factors by draw of the covariance of rows from one event, without its publication weights
.event_root <- function(law, rows) {
  m <- length(rows)
  key <- paste(c("root", rows), collapse = ",")
  if (m == 1L) return(array(sqrt(law$variance[, rows]), c(law$n, 1L, 1L)))
  if (!is.null(law$cache[[key]])) return(law$cache[[key]])
  cov <- law$covariance
  L <- array(0, c(law$n, m, m))
  for (j in seq_len(m)) for (i in j:m) {
    v <- rep(cov$fixed[rows[i], rows[j]], law$n)
    for (l in seq_along(cov$kernels)) {
      root <- cov$roots[[cov$index[l]]]
      v <- v + cov$weights[, l] * cov$kernels[[l]][rows[i], rows[j]] * root[, rows[i]] * root[, rows[j]]
    }
    for (k in seq_len(j - 1L)) v <- v - L[, i, k] * L[, j, k]
    L[, i, j] <- if (i == j) sqrt(v) else v / L[, j, j]
  }
  if (!all(is.finite(L))) .invalid("The covariance of a publication event is singular.")
  law$cache[[key]] <- L
  L
}

# Rows whose likelihood depends on the effects of row i, with all estimates of their events
.effect_rows <- function(law, sources, i) {
  linked <- rep(FALSE, law$k)
  for (x in sources) for (K in x$kernels) linked <- linked | colSums(K[i, , drop = FALSE] != 0) > 0
  linked[i] <- TRUE
  which(law$event_of %in% law$event_of[linked])
}

# Log likelihoods of all events of `rows`, and of their `deleted` estimates given the others
.row_scores <- function(law, rows, deleted, draw, location) {
  e <- law$event_of[rows]
  alone <- lengths(law$events)[e] == 1L
  score <- .alone_scores(law, rows[alone], draw, location[, alone, drop = FALSE])
  full <- rowSums(score)
  part <- lapply(deleted, function(set) rowSums(score[, rows[alone] %in% set, drop = FALSE]))
  for (j in unique(e[!alone])) {
    inside <- location[, match(law$events[[j]], rows), drop = FALSE]
    full <- full + .event_score(law, j, draw, inside)
    for (d in seq_along(deleted)) {
      set <- intersect(law$events[[j]], deleted[[d]])
      if (length(set)) part[[d]] <- part[[d]] + .event_part(law, j, set, draw, inside)
    }
  }
  list(full = full, part = part)
}

# Draws at which the publication weights are equal, so that the estimates have a normal law given the effects
.normal_draws <- function(law) {
  # Powers of joint events are not powers of their conditional laws.
  joint <- unlist(law$events[lengths(law$events) > 1L])
  if (law$a$family != "normal" || any(law$power[joint] != 1)) return(logical(law$n))
  if (!law$selected) return(rep(TRUE, law$n))
  law$omega[, 1L] > 0 & rowSums(law$omega != law$omega[, 1L]) == 0
}

# Scores and predictive laws of the estimates `use` at draws with equal publication weights. They have the same direction.
# See `.effect_scores()` for the derivation.
.normal_scores <- function(law, directions, rows, use, draws) {
  size <- c(length(draws), length(rows))
  residual <- rep(law$y[rows], each = size[1L]) - directions$base
  loading <- if (dim(directions$loadings)[3L]) matrix(directions$loadings[, , 1L], size[1L]) else matrix(0, size[1L], size[2L])
  variance <- law$variance[draws, rows, drop = FALSE]
  # The residual of each estimate given its event is g - d z.
  g <- residual
  d <- loading
  for (e in unique(law$event_of[rows])) {
    at <- match(law$events[[e]], rows)
    if (length(at) == 1L) next
    part <- .event_regression(law, e)
    variance[, at] <- part$variance[draws, ]
    for (i in seq_along(at)) {
      q <- matrix(part$coefficient[draws, i, ], size[1L])
      g[, at[i]] <- rowSums(q * residual[, at, drop = FALSE])
      d[, at[i]] <- rowSums(q * loading[, at, drop = FALSE])
    }
  }
  power <- matrix(rep(law$power[rows], each = size[1L]), size[1L])
  at <- match(use, rows)
  # Precision and linear term of z without the estimate. Sums before and after its event avoid differences of large numbers.
  event <- match(law$event_of[rows], unique(law$event_of[rows]))
  without <- function(x, own) {
    by_event <- lapply(seq_len(max(event)), function(e) rowSums(x[, event == e, drop = FALSE]))
    before <- Reduce(`+`, by_event, accumulate = TRUE, numeric(size[1L]))
    after <- Reduce(`+`, by_event, accumulate = TRUE, numeric(size[1L]), right = TRUE)
    vapply(at, function(j) {
      e <- event[j]
      before[[e]] + after[[e + 1L]] + if (sum(event == e) > 1L) by_event[[e]] - own[, j] else 0
    }, numeric(size[1L]))
  }
  weight <- power / variance
  precision <- pmax(1 + matrix(without(weight * loading * d, weight * d^2), size[1L]), 1)
  linear <- matrix(without(weight * loading * g, weight * d * g), size[1L])
  take <- function(x) x[, at, drop = FALSE]
  location <- take(d) * linear / precision
  spread <- take(d)^2 / precision
  power <- take(power)
  variance <- take(variance)
  # The mean of the density to this power over N(location, spread)
  list(score = -.5 * (power * log(2 * pi * variance) + log1p(power * spread / variance) + power * (take(g) - location)^2 / (variance + power * spread)),
       mean = rep(law$y[use], each = size[1L]) - take(g) + location, variance = variance + spread)
}

# Scores of single estimates, and the predictive law at `values`
# See `.effect_scores()` for the model and derivation.
.estimate_scores <- function(law, values = NULL) {
  sources <- law$sources
  score <- matrix(0, law$n, law$k)
  moments <- if (!is.null(values)) array(0, c(law$n, law$k, 5L))
  normal <- which(.normal_draws(law))
  other <- setdiff(seq_len(law$n), normal)
  exact <- if (!is.null(values)) lapply(1:4, function(j) matrix(0, length(normal), law$k))
  # Estimates with the same effects share their integral.
  same <- length(sources) < 2L || is.null(law$a$component_scale)
  key <- if (same && length(sources)) do.call(paste, lapply(unlist(lapply(sources, "[[", "kernels"), FALSE), function(K) {
    apply(K, 1L, function(x) paste(x, collapse = " "))
  })) else seq_len(law$k)
  key <- match(key, key)
  joint <- law$conditioned$rows
  for (i in joint) {
    view <- .without_errors(law, i)
    draws <- seq_len(law$n)
    score[, i] <- .joint_score(view, sources, i, draws)
    if (is.null(values)) next
    rows <- .effect_rows(view, sources, i)
    directions <- .effect_directions(view, sources, i, rows)
    at <- match(i, rows)
    center <- directions$base[, at]
    unit <- sqrt(law$variance[, i] + rowSums(matrix(directions$loadings[, at, ], law$n)^2))
    out <- .average_rest(view, directions, rows, i, function(draw, location) {
      rest <- rowSums(.unit_scores(view, rows, setdiff(rows, i), draw, location))
      cbind(rest, rest + .predictive_parts(view, i, values[i], draw, location[, match(law$events[[law$event_of[i]]], rows), drop = FALSE], center[draw], unit[draw]))
    }, draws)
    moments[, i, ] <- out[, -1L] - out[, 1L]
    first <- (exp(moments[, i, 3L]) - exp(moments[, i, 4L])) / 2
    moments[, i, 5L] <- unit^2 * (exp(moments[, i, 5L]) - first^2)
    moments[, i, 3L] <- center + unit * first
  }
  for (set in split(setdiff(seq_len(law$k), joint), key[setdiff(seq_len(law$k), joint)])) for (use in split(set, ceiling(seq_along(set) / 20))) {
    rows <- .effect_rows(law, sources, use)
    directions <- .effect_directions(law, sources, use[1L], rows)
    if (length(normal)) {
      part <- .normal_scores(law, .at_draws(directions, normal), rows, use, normal)
      score[normal, use] <- part$score
      if (!is.null(values)) {
        z <- sweep(-part$mean, 2L, values[use], "+") / sqrt(part$variance)
        new <- list(part$mean, part$variance, stats::pnorm(z, log.p = TRUE), stats::pnorm(-z, log.p = TRUE))
        for (j in 1:4) exact[[j]][, use] <- new[[j]]
      }
    }
    if (!length(other)) next
    center <- law$location[, use, drop = FALSE]
    unit <- sqrt(law$variance[, use, drop = FALSE])
    for (j in seq_along(use)) unit[, j] <- sqrt(unit[, j]^2 + .effect_covariance(law, sources, use[j], use[j])[, 1L])
    out <- .average_line(law, .at_draws(directions, other), rows, function(draw, location) {
      value <- .row_scores(law, rows, as.list(use), draw, location)
      rest <- value$full - matrix(unlist(value$part), length(draw))
      if (is.null(values)) return(cbind(value$full, rest))
      parts <- lapply(seq_along(use), function(j) {
        rest[, j] + .predictive_parts(law, use[j], values[use[j]], draw, location[, match(law$events[[law$event_of[use[j]]]], rows), drop = FALSE],
                                      center[draw, j], unit[draw, j])
      })
      do.call(cbind, c(list(value$full, rest), parts))
    }, draws = other, gain = do.call(pmax, lapply(use, function(i) .partial_gain(law, i, other))))
    m <- length(use)
    rest <- out[, 1L + seq_len(m), drop = FALSE]
    score[other, use] <- out[, 1L] - rest
    if (is.null(values)) next
    for (j in seq_len(m)) moments[other, use[j], ] <- out[, 1L + m + (j - 1L) * 5L + 1:5, drop = FALSE] - rest[, j]
    first <- (exp(moments[other, use, 3L]) - exp(moments[other, use, 4L])) / 2
    moments[other, use, 5L] <- unit[other, ]^2 * (exp(moments[other, use, 5L]) - first^2)
    moments[other, use, 3L] <- center[other, ] + unit[other, ] * first
  }
  .check_averages(law)
  if (is.null(values)) return(list(score = score))
  slice <- function(j) matrix(moments[, , j], law$n)
  lower <- slice(1L)
  upper <- slice(2L)
  # Both tails come from the same nodes. They add to one.
  total <- .log_pair_sum(lower, upper)
  lower <- lower - total
  upper <- upper - total
  mean <- slice(3L)
  variance <- slice(5L)
  mean[normal, ] <- exact[[1L]]
  variance[normal, ] <- exact[[2L]]
  lower[normal, ] <- exact[[3L]]
  upper[normal, ] <- exact[[4L]]
  list(score = score, moments = list(mean = mean, variance = variance, integrated = TRUE,
    cdf = ifelse(lower <= upper, exp(lower), -expm1(upper)), log_lower = lower, log_upper = upper))
}

# Logarithms of both tails of a new estimate i at `value`, of sqrt(1 + m^2) + m and sqrt(1 + m^2) - m, and of the square of its mean m, which is
# relative to `center` in units of `unit`, with the variance added to the square
.predictive_parts <- function(law, i, value, draw, location, center, unit) {
  a <- law$a
  b <- a$bias
  parts <- function(mean, sd, omega, center, unit) {
    if (!law$selected || b$exempt[i]) {
      z <- (value - mean) / sd
      tails <- cbind(stats::pnorm(z, log.p = TRUE), stats::pnorm(-z, log.p = TRUE))
      variance <- sd^2
    } else {
      step <- .selection_step(b$sign * mean, sd, a$se[i] * b$z, omega, b$sign * value)
      tails <- cbind(step$lower, step$upper)[, if (b$sign == 1) 1:2 else 2:1, drop = FALSE] - step$log_mass
      mean <- b$sign * step$mean
      variance <- step$variance
    }
    mean <- (mean - center) / unit
    root <- sqrt(1 + mean^2)
    larger <- log(root + abs(mean))
    cbind(tails, ifelse(mean > 0, larger, -larger), ifelse(mean > 0, -larger, larger), log(mean^2 + variance / unit^2))
  }
  if (ncol(location) > 1L) {
    part <- .event_row(law, i, draw, location)
    return(parts(part$mean, part$sd, part$omega, center, unit))
  }
  omega <- law$omega[draw, , drop = FALSE]
  sd <- sqrt(law$within[draw, i]^2 + law$error[i]^2)
  own <- law$own[draw, i]
  if (all(own == 0)) return(parts(location[, 1L], sd, omega, center, unit))
  # Average over the effect of the estimate
  zero <- matrix(0, length(draw), 1L)
  BayesTools::bt_averaged_loglik(function(z, at) parts(location[at, 1L] + own[at] * z[, 1L], sd[at], omega[at, , drop = FALSE], center[at], unit[at]),
                                 zero, matrix(own / sd), 0, FALSE)$values
}

# How the retained effects of a deleted set enter its score: `outer` effects are common to the set, `inner` effects
# belong only to it, which are averaged too.
.set_sources <- function(sources, deleted) {
  type <- vapply(sources, function(x) {
    inside <- lapply(x$kernels, function(K) K[deleted, deleted, drop = FALSE])
    if (all(vapply(inside, function(K) all(K == 0), TRUE))) return("none")
    if (all(vapply(inside, function(K) all(K == K[1L]), TRUE))) return("outer")
    if (all(vapply(x$kernels, function(K) all(K[deleted, -deleted] == 0), TRUE))) "inner" else "sampled"
  }, "")
  split(names(sources), factor(type, c("outer", "inner", "sampled")))
}

# Joint log scores of a deleted set at `draws`, in which all `sources` have a positive variance.
# See `.effect_scores()` for the model and derivation.
.set_score <- function(law, deleted, sources, draws) {
  type <- .set_sources(sources, deleted)
  outer <- sources[type$outer]
  inner <- sources[type$inner]
  if (length(inner) && !length(type$sampled) && all(unlist(law$events[unique(law$event_of[deleted])]) %in% deleted)) {
    # Sets of estimates that are independent given the outer effects
    linked <- outer(law$event_of[deleted], law$event_of[deleted], "==") * 1
    for (x in inner) for (K in x$kernels) linked <- linked + abs(K[deleted, deleted, drop = FALSE])
    if (!is.null(law$joint)) {
      at <- match(law$joint$rows, deleted)
      linked[at, at] <- linked[at, at] + abs(law$joint$variance)
    }
    parts <- lapply(.dependency_blocks(linked), function(at) deleted[sort(at)])
    if (!length(outer)) return(Reduce("+", lapply(parts, function(set) .joint_score(law, inner, set, draws))))
    directions <- lapply(parts, function(set) .effect_directions(law, inner, set, set, draws))
    rows <- .effect_rows(law, outer, deleted)
    direction <- .effect_directions(law, outer, deleted, rows, draws)
    if (all(vapply(c(directions, list(direction)), function(x) dim(x$loadings)[3L] <= 1L, TRUE))) {
      rest <- setdiff(rows, deleted)
      # The nodes ignore that the inner effects widen the law of the rows. They are then dense enough whatever the signs of these effects.
      value <- .average_line(law, direction, rows, function(draw, location) {
        base <- if (length(rest)) .row_scores(law, rest, list(), draw, location[, match(rest, rows), drop = FALSE])$full else numeric(length(draw))
        full <- base
        for (j in seq_along(parts)) {
          set <- parts[[j]]
          # The location given the outer effects, without the sampled inner effects
          at <- .at_draws(directions[[j]], match(draw, draws))
          at$base <- at$base + location[, match(set, rows), drop = FALSE] - law$location[draw, set, drop = FALSE]
          full <- full + .average_line(law, at, set, function(draw, location) .row_scores(law, set, list(), draw, location)$full, draws = draw)[, 1L]
        }
        cbind(full, if (length(rest)) base)
      }, if (length(rest)) rest, draws)
      return(if (length(rest)) value[, 1L] - value[, 2L] else value[, 1L])
    }
  }
  .joint_score(law, sources[unlist(type, use.names = FALSE)], deleted, draws)
}

# The score of a deleted set from one integral over all its effects.
# See `.effect_scores()` for the model and derivation.
.joint_score <- function(law, sources, deleted, draws) {
  rows <- .effect_rows(law, sources, deleted)
  rest <- setdiff(rows, deleted)
  # Parts of the draws limit the memory for the loadings.
  size <- max(1, floor(2e7 / (length(rows) * length(deleted))))
  score <- lapply(split(draws, (seq_along(draws) - 1L) %/% size), function(draws) {
    directions <- .effect_directions(law, sources, deleted, rows, draws)
    if (dim(directions$loadings)[3L] > 1L) {
      full <- .average_effects(law, directions, rows, rows, draws)
      return(if (length(rest)) full - .average_effects(law, directions, rows, rest, draws) else full)
    }
    value <- .average_line(law, directions, rows, function(draw, location) {
      value <- .row_scores(law, rows, if (length(rest)) list(deleted) else list(), draw, location)
      cbind(value$full, if (length(rest)) value$full - value$part[[1L]])
    }, if (length(rest)) rest, draws, .partial_gain(law, deleted, draws))
    if (length(rest)) value[, 1L] - value[, 2L] else value[, 1L]
  })
  unlist(score, use.names = FALSE)
}
