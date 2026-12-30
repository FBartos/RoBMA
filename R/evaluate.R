# All paths below start on the physical coefficient scale. Likelihood
# weights apply to the observed factor, never to the predictive variance.
.location <- function(a, matrix = a$design$matrix) {
  BayesTools::bt_contributions(a$model, a$draws) %*% t(matrix)
}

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

.within <- function(a, draws, tau) {
  if (a$multilevel) sqrt(.within_share(a, draws)) * tau else tau
}

.cluster_location <- function(a, draws, location, tau) {
  if (!a$multilevel) return(location)
  location + tau * sqrt(.between_share(a, draws)) * draws[, .auxiliary_names(a,"gamma")[a$cluster], drop = FALSE]
}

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
  if (is.null(a$weights)) ll else sweep(ll, 2L, a$weights, "*")
}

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

.loo_predictive_normal <- function(a) {
  if (!is.null(a$selection)) return(.selection_deletion(a))
  if (a$family != "normal") .unsupported("Gaussian predictions for counts")
  loc <- .location(a)
  tau <- .tau_draws(a)
  if (!is.null(a$V) && !.selected(a)) return(.mv_terms(a,a$draws,loc,tau,"estimate"))
  if (a$multilevel && !.selected(a)) return(.cluster_terms(a,"estimate",FALSE))
  center <- .observed_location(a, .cluster_location(a,a$draws,loc,tau))
  list(mean = center, variance = sweep(.within(a,a$draws,tau)^2, 2L, a$se^2, "+"))
}

.gaussian_cdf <- function(a,y) {
  y <- rep_len(y,length(a$y))
  frame <- .loo_predictive_normal(a)
  if (isTRUE(frame$integrated)) return(if (identical(y,a$y)) frame$cdf else .selection_deletion(a,y)$cdf)
  if (.selected(a)) return(.selection_parts(a,a$draws,frame$mean,sqrt(frame$variance),y,
                                            conditional_weights = frame$conditional_weights))
  matrix(stats::pnorm(rep(y,each=nrow(a$draws)),frame$mean,sqrt(frame$variance)),nrow(a$draws))
}

.gaussian_density <- function(a,y) {
  y <- rep_len(y,length(a$y))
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

log_lik.brma <- function(object, unit = "estimate", ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "log_lik()", character())
  unit <- .postfit_choice(unit, c("estimate", "cluster"), "unit")
  if (unit == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .unsupported("Cluster deletion without an explicit cluster argument")
  }
  if (.selected(a) && unit == "cluster") {
    ll <- .selection_cluster_score(a)
  } else if (!is.null(a$selection)) {
    frame <- .selection_deletion(a, score_only = TRUE)
    if (isTRUE(frame$integrated)) ll <- frame$log_score else {
      sd <- sqrt(frame$variance)
      ll <- matrix(stats::dnorm(rep(a$y, each=nrow(a$draws)), frame$mean, sd, log=TRUE),nrow(a$draws))
      ll <- ll + .selection_parts(a,a$draws,frame$mean,sd,conditional_weights = frame$conditional_weights)
      if (!is.null(a$weights)) ll <- sweep(ll, 2L, a$weights, "*")
    }
  } else if (unit == "cluster" && (a$family != "normal" || .selected(a))) {
    ll <- .new_cluster_scores(a)
  } else if (a$family != "normal") {
    ll <- .count_scores(a)
  } else if (a$multilevel && !.selected(a)) {
    ll <- .cluster_terms(a, unit, TRUE)
  } else if (!is.null(a$V) && !.selected(a)) {
    frame <- .loo_predictive_normal(a)
    ll <- matrix(stats::dnorm(rep(a$y,each=nrow(a$draws)), frame$mean, sqrt(frame$variance), log=TRUE),nrow(a$draws))
  } else {
    ll <- .normal_log_rows(a, a$draws, .location(a), .tau_draws(a))
  }
  colnames(ll) <- if (unit == "cluster") {
    paste0("log_lik_cluster[", .cluster_labels(a), "]")
  } else sprintf("log_lik[%d]", seq_len(ncol(ll)))
  if (a$multilevel || !is.null(a$V)) attr(ll,"retained_context") <-
    if (unit == "cluster") "new_cluster" else if (a$family != "normal" || .selected(a)) "fitted_cluster" else "other_estimates"
  if (.selected(a) && unit == "cluster" && (is.null(a$selection) ||
      (!a$selection$sampling && a$selection$roles[["other"]] == "condition"))) {
    attr(ll, "retained_context") <- "fitted_cluster"
  }
  if (!is.null(a$selection) && unit == "estimate") {
    attr(ll, "retained_context") <- if (a$selection$sampling) "sampling_conditioned" else
      if (length(a$selection$retained)) "retained_random" else "other_estimates"
  }
  attr(ll, "RoBMA_target") <- .score_target(a, ll, unit)
  ll
}
