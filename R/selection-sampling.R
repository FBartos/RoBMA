# Deletion scores of selection models that condition on the sampling errors, averaged over the random effects of the deleted estimates

# The likelihood of the estimates given the retained random effects and sampling errors, in the form of `.effect_law()`: their outcome has
# the covariance of the integrated random effects alone. `known` is the covariance of the errors.
# See `.sampling_deletion()` for the model and derivation.
.sampling_law <- function(a, frame) {
  s <- a$selection
  n <- nrow(a$draws)
  k <- length(a$y)
  sources <- .retained_sources(s, frame)
  sources <- sources[colSums(.active_sources(sources, n)$use) > 0]
  # Effects of single estimates add to their errors.
  alone <- vapply(sources, function(x) all(vapply(x$kernels, function(K) all(K[row(K) != col(K)] == 0), TRUE)), TRUE)
  extra <- effect <- matrix(0, n, k)
  for (x in sources[alone]) {
    extra <- extra + tcrossprod(x$weights, vapply(x$kernels, diag, numeric(k))) * x$root^2
    effect <- effect + x$effect
  }
  G <- frame$G
  within <- matrix(0, n, k)
  for (l in seq_along(G$kernels)) within <- within + G$weights[, l] * G$roots[[G$index[l]]]^2 * rep(diag(G$kernels[[l]]), each = n)
  links <- Reduce("+", lapply(G$kernels, abs), init = diag(k))
  law <- list(a = a, n = n, k = k, y = a$y, power = rep(1, k), location = frame$location, within = sqrt(within), own = matrix(0, n, k), error = numeric(k),
              variance = within, omega = a$draws[, sprintf("omega[%d]", seq_len(length(a$bias$cuts) - 1L)), drop = FALSE] + 0, selected = TRUE,
              sources = sources[!alone], covariance = G, conditioned = TRUE, known = s$known, sampled_error = frame$sampled_error, extra = extra, effect = effect)
  selection <- a$bias$kind[a$draws[, "bias_indicator"]] == "selection"
  law$tilted <- selection & !(rowSums(law$omega != law$omega[, 1L]) == 0) & rowSums(within[, !a$bias$exempt, drop = FALSE]) > 0
  # Draws without a publication weight that depends on the outcome have no publication events.
  law$normal <- .with_events(law, .dependency_blocks(links))
  if (any(s$best)) links <- links + outer(s$publication_groups, s$publication_groups, "==")
  .with_events(law, .dependency_blocks(links))
}

.with_events <- function(law, events) {
  law$events <- events
  law$event_of <- rep(seq_along(events), lengths(events))[order(unlist(events))]
  law$cache <- new.env(parent = emptyenv())
  law
}

# The law for a deleted set, whose errors have their distribution given the errors of the other estimates
# See `.sampling_deletion()` for the model and derivation.
.deleted_law <- function(law, deleted) {
  V <- law$known
  shift <- spread <- matrix(0, law$n, length(deleted))
  if (length(deleted) == 1L) {
    part <- .regression_one(V, deleted)
    shift[, 1L] <- law$sampled_error[, -deleted, drop = FALSE] %*% part$coefficient
    spread[, 1L] <- part$variance
  } else {
    if (any(V[deleted, ][outer(deleted, seq_len(law$k), "!=")] != 0)) .unsupported("Leaving out several estimates with correlated sampling errors")
    spread <- spread + rep(diag(V)[deleted], each = law$n)
  }
  law$location[, deleted] <- law$location[, deleted] - law$sampled_error[, deleted] - law$effect[, deleted] + shift
  sd <- sqrt(spread + law$extra[, deleted])
  joint <- lengths(law$events)[law$event_of[deleted]] > 1L
  law$own[, deleted[!joint]] <- sd[, !joint]
  law$variance[, deleted[!joint]] <- law$variance[, deleted[!joint]] + sd[, !joint]^2
  if (any(joint)) {
    law$joint <- matrix(0, law$n, law$k)
    law$joint[, deleted[joint]] <- sd[, joint]
  }
  law
}

# Scores and predictive laws of single estimates averaged over their random effects
# See `.sampling_deletion()` for the model and derivation.
.averaged_sampling_deletion <- function(law, values, score_only = FALSE) {
  score <- mean <- variance <- lower <- upper <- matrix(0, law$n, law$k)
  for (i in seq_len(law$k)) for (tilted in c(FALSE, TRUE)) {
    use <- which(law$tilted == tilted)
    if (!length(use)) next
    view <- .deleted_law(if (tilted) law else law$normal, i)
    all <- .effect_rows(view, law$sources, i)
    # The other data determine the location of an estimate without integrated effects.
    fixed <- law$within[use, all, drop = FALSE] == 0
    for (draws in split(use, do.call(paste0, as.data.frame(fixed + 0L)))) {
      fixed <- all[law$within[draws[1L], all] == 0]
      if (any(lengths(view$events)[view$event_of[fixed]] > 1L)) .unsupported("Averaging over random effects of a publication with an estimate without integrated random effects")
      rows <- union(i, setdiff(all, fixed))
      rows <- all[all %in% rows]
      directions <- .effect_directions(view, law$sources, i, rows, draws, setdiff(fixed, i))
      if (!tilted) {
        part <- .normal_scores(view, directions, rows, i, draws)
        if (any(part$variance <= 0)) .unsupported("A deterministic held-out outcome")
        z <- (values[i] - part$mean) / sqrt(part$variance)
        score[draws, i] <- stats::dnorm(z, log = TRUE) - log(part$variance) / 2
        mean[draws, i] <- part$mean
        variance[draws, i] <- part$variance
        lower[draws, i] <- stats::pnorm(z, log.p = TRUE)
        upper[draws, i] <- stats::pnorm(-z, log.p = TRUE)
        next
      }
      part <- .tilted_sampling_scores(view, directions, rows, i, draws, values[i], score_only)
      score[draws, i] <- part[, 1L]
      mean[draws, i] <- part[, 2L]
      variance[draws, i] <- part[, 3L]
      lower[draws, i] <- part[, 4L]
      upper[draws, i] <- part[, 5L]
    }
    if (!is.null(view$cache$unresolved)) law$cache$unresolved <- max(law$cache$unresolved, view$cache$unresolved)
  }
  .check_averages(law)
  list(mean = mean, variance = variance, integrated = TRUE, log_score = score,
       cdf = ifelse(lower <= upper, exp(lower), -expm1(upper)), log_lower = lower, log_upper = upper)
}
