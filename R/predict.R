# New latent outcomes and fitted latent effects have different laws. Explicit
# same-row data never promote a marginal prediction to a conditional one.
.gaussian_sample <- function(cov) {
  if (all(cov == 0)) return(numeric(nrow(cov)))
  decomposition <- eigen(cov, symmetric = TRUE)
  if (min(decomposition$values) < -max(1,max(abs(cov))) * 1e-10) .invalid("Indefinite prediction covariance.")
  positive <- decomposition$values > 0
  drop(decomposition$vectors[,positive,drop=FALSE] %*%
       (sqrt(decomposition$values[positive]) * stats::rnorm(sum(positive))))
}

.true_draws <- function(a, bias_adjusted = TRUE) {
  tau <- .tau_draws(a)
  mu <- .location(a)
  observed <- .observed_location(a, mu)
  if (a$family != "normal") {
    return(.cluster_location(a,a$draws,mu,tau) + .within(a,a$draws,tau) *
             a$draws[, .auxiliary_names(a,"theta"), drop = FALSE])
  }
  baseline <- if (bias_adjusted) mu else observed
  if (!is.null(a$V) && !.selected(a)) {
    values <- baseline
    for (i in seq_len(nrow(mu))) {
      G <- .latent_cov(a,i)
      K <- G %*% solve(G + a$V)
      # Conditional simulation by a joint draw and residual correction avoids
      # subtracting nearly equal posterior variances.
      u <- .gaussian_sample(G)
      values[i,] <- baseline[i,] + u + K %*% (a$y - observed[i,] - u - .gaussian_sample(a$V))
    }
    return(values)
  }
  base <- .cluster_location(a,a$draws,baseline,tau)
  within <- .within(a,a$draws,tau)^2
  se2 <- a$se^2
  if (!is.null(a$weights)) se2 <- se2 / a$weights
  gain <- within / sweep(within, 2L, se2, "+")
  residual <- rep(a$y, each=nrow(mu)) - .cluster_location(a,a$draws,observed,tau)
  base + gain * residual + sqrt(sweep(gain,2L,se2,"*")) * stats::rnorm(length(mu))
}

.prediction <- function(values, chains, probs) {
  if (is.null(colnames(values))) colnames(values) <- sprintf("mu[%d]", seq_len(ncol(values)))
  rownames(values) <- NULL
  .new_brma_samples(values, chains, probs, component = "prediction")
}

.marginal_effects <- function(a, mu, tau, newdata, depth) {
  S <- nrow(mu)
  K <- ncol(mu)
  if (!.selected(a) && !is.null(a$mv) && length(a$mv$blocks)) {
    if (!is.null(newdata) && !identical(newdata, a$raw_data)) .unsupported("New random-effect designs")
    for (i in seq_len(S)) mu[i,] <- mu[i,] + .gaussian_sample(.latent_cov(a,i))
    return(mu)
  }
  if (a$multilevel) {
    if (!is.null(newdata)) .unsupported("New clustered rows without cluster identity")
    z <- if (depth == "cluster") a$draws[, .auxiliary_names(a,"gamma"), drop = FALSE] else
      matrix(stats::rnorm(S*max(a$cluster)),S)
    mu <- mu + sqrt(.between_share(a, a$draws)) * tau * z[,a$cluster,drop=FALSE]
    tau <- .within(a,a$draws,tau)
  }
  mu + tau * stats::rnorm(S*K)
}

predict.brma <- function(object, newdata = NULL, type = "terms", as_measure = TRUE,
                         output_measure = NULL, transform = NULL, probs = c(.025, .975),
                         bias_adjusted = TRUE, quiet = FALSE, conditional = FALSE, V_new = NULL,
                         conditioning_depth = "marginal", ...) {
  a <- .analysis(object)
  .no_dots(...)
  .flag(as_measure,"as_measure")
  if (!is.character(type) || length(type)!=1L || is.na(type)) .invalid("Supply a prediction type.")
  if (type %in% c("blup","cluster","true")) {
    depth <- if (type=="cluster") "cluster" else "estimate"
    if (!missing(conditioning_depth) && conditioning_depth != depth) .invalid("Conflicting prediction depth.")
    conditioning_depth <- depth
  }
  type <- switch(type, marginal="terms", effect="estimate", outcome="response",
                 terms.scale="scale", blup="location", cluster="location", true="estimate", type)
  if (type %in% c("terms","scale") && conditioning_depth != "marginal") {
    .invalid("Terms are marginal predictors. Select a location or estimate for fitted effects.")
  }
  if (!is.null(newdata) && is.list(newdata) && !is.data.frame(newdata)) newdata <- as.data.frame(newdata)
  if (!is.null(newdata) && !isTRUE(newdata) && !is.data.frame(newdata)) .invalid("Supply data or TRUE for newdata.")
  if (type=="scale" && (!is.null(output_measure) || !is.null(transform))) .invalid("Scale predictions are standard deviations.")
  if (conditional && !a$averaged) .invalid("Conditioning requires an averaged model.")
  if (!as_measure && (a$family=="normal" || type!="response" || !is.null(output_measure) || !is.null(transform))) {
    .invalid("Raw counts require an untransformed count response.")
  }
  if (!conditioning_depth %in% c("marginal","cluster","estimate")) .invalid("Unknown conditioning depth.")
  if (conditioning_depth == "cluster" && !a$multilevel) .invalid("Cluster depth needs a cluster model.")
  if (conditioning_depth != "marginal" && !is.null(newdata)) .unsupported("Conditional predictions without fitted row identities")
  if (!is.null(V_new) && (is.null(newdata) || type != "response" || a$family != "normal")) .invalid("V_new needs new Gaussian response rows.")
  .flag(bias_adjusted,"bias_adjusted")
  if (!bias_adjusted && !is.null(newdata) && !is.null(a$bias)) .unsupported("Sampling bias on new rows")
  mu <- if (isTRUE(newdata)) {
    matrix(rowMeans(.location(a)), ncol = 1L)
  } else BayesTools::bt_formula_at(a$fit, newdata)
  colnames(mu) <- NULL
  if (!bias_adjusted) mu <- .observed_location(a,mu)
  if (type == "scale" && isTRUE(newdata) && length(a$mv$blocks)) {
    return(pooled_heterogeneity(object, probs = probs, conditional = conditional))
  }
  tau <- .tau_draws(a,newdata)
  if (type == "terms") value <- mu
  else if (type == "scale") {
    value <- if (is.null(newdata)) .row_scale(a) else if (isTRUE(newdata)) .pooled_scale(a) else
      .new_random_scale(a, newdata, tau)
  }
  else if (type == "location") {
    value <- if (conditioning_depth=="marginal") mu else
      .blup_draws(a, bias_adjusted, if (conditioning_depth=="cluster") "cluster" else "all")
  } else if (type %in% c("estimate","response")) {
    value <- if (conditioning_depth == "estimate") .true_draws(a,bias_adjusted) else
      .marginal_effects(a,mu,tau,newdata,conditioning_depth)
    if (a$family != "normal" && type=="response") {
      value <- .count_response(a, value, conditioning_depth, as_measure, newdata)
    } else if (.selected(a) && !bias_adjusted) {
      if (conditioning_depth=="estimate") {
        if (type=="response") value <- .selected_prediction(a,value,0*tau,TRUE)
      } else {
        base <- if (!a$multilevel) mu else if (conditioning_depth=="cluster") {
          .cluster_location(a,a$draws,mu,tau)
        } else {
          new <- matrix(stats::rnorm(nrow(mu)*max(a$cluster)),nrow(mu))
          mu + sqrt(.between_share(a, a$draws))*tau*new[,a$cluster,drop=FALSE]
        }
        value <- .selected_prediction(a, base, .within(a,a$draws,tau), type=="response")
      }
    } else if (type=="response") {
      M <- if (is.null(newdata)) .sampling_cov(a) else V_new
      if (is.null(M) && is.data.frame(newdata)) {
        variance <- if (!is.null(newdata[["vi"]])) newdata[["vi"]] else newdata[["sei"]]^2
        if (length(variance) == ncol(mu)) M <- diag(variance, ncol(mu))
      }
      if (!is.matrix(M) || !identical(dim(M),rep(ncol(mu),2L)) || !isSymmetric(M) ||
          any(!is.finite(M))) .invalid("Provide the aligned sampling covariance for response predictions.")
      if (!is.numeric(M)) .invalid("Sampling covariance must be numeric.")
      root <- tryCatch(chol(M), error = function(e) NULL)
      if (is.null(root)) {
        eig <- eigen(M, symmetric = TRUE)
        if (min(eig$values) < -max(abs(eig$values)) * ncol(M) * 10 * .Machine$double.eps) {
          .invalid("Sampling covariance must be positive semidefinite.")
        }
        active <- eig$values > 0
        root <- sqrt(eig$values[active]) * t(eig$vectors[, active, drop = FALSE])
      }
      value <- value + matrix(stats::rnorm(nrow(value) * nrow(root)), nrow(value)) %*% root
    }
  } else .unsupported(paste("Prediction type",type))
  key <- if (type == "scale") "tau" else "intercept"
  keep <- .estimate_rows(a, conditional, key)
  if (!any(keep)) .invalid("No sampled model satisfies this condition.")
  if (as_measure) {
    value <- .effect_transform(value,a$measure,output_measure,transform)
    colnames(value) <- sprintf(if (type == "scale") "tau[%d]" else "mu[%d]", seq_len(ncol(value)))
  }
  .prediction(value[keep,,drop=FALSE], if (conditional) rep(1L,sum(keep)) else a$chain, probs)
}

# Ordered increments are derived. Export each fitted total and the
# declared shares, including draws in which an inclusion gate was closed.
.ordered_layout <- function(design, units, term) {
  slices <- Filter(function(unit) unit$term == term, units)
  prefix <- paste0(design$prefix, "_", gsub(":", "__xXx__", term, fixed = TRUE), "_ordered_")
  entry <- function(name, key) list(name = name, key = key, gate = FALSE)
  totals <- allocations <- list()
  for (j in seq_along(slices)) {
    unit <- slices[[j]]
    index <- if (length(slices) > 1L) paste0("[", j, "]") else ""
    totals[[j]] <- entry(paste0(prefix, "total", index), unit$total)
    if (!is.null(unit$shares)) {
      if (!is.null(unit$law$id)) {
        if (j > 1L) next
        index <- ""
      }
      levels <- design$levels[[unit$axis]]
      levels <- levels[length(levels) - length(unit$shares) + seq_along(unit$shares)]
      names <- paste0(prefix, "allocation", index, "[", levels, "]")
      allocations <- c(allocations, Map(entry, names, unit$shares))
    }
  }
  c(totals, allocations)
}

.draw_layout <- function(spec, model) {
  layout <- list()
  keys <- unname(model$groups)
  ids <- names(model$groups)
  units <- Filter(function(unit) unit$law$distribution == "ordered", model$structured$units)
  ordered <- unique(vapply(units, function(unit) unit$term, ""))
  for (j in seq_along(ids)) {
    label <- ids[j]
    if (label == "mu_intercept" && !spec$has_mods && !length(spec$mv$blocks)) label <- "mu"
    if (label == "tau" && !is.null(spec$scale)) label <- "log_tau_intercept"
    if (label == "tau" && length(spec$mv$switches)) label <- "tau_slab"
    if (label %in% spec$mv$switches) {
      key <- names(spec$mv$switches)[match(label, spec$mv$switches)]
      layout[[length(layout) + 1L]] <- list(name = paste0("tau(", key, ")_indicator"),
                                            key = keys[j], gate = TRUE)
      next
    }
    if (keys[j] %in% names(model$gates) && !duplicated(keys)[j]) {
      name <- paste0(sub("\\[[0-9]+\\]$", "", label), "_indicator")
      layout[[length(layout) + 1L]] <- list(name = name, key = keys[j], gate = TRUE)
    }
    increment <- keys[j] %in% ordered
    if (increment && !duplicated(keys)[j]) {
      layout <- c(layout, .ordered_layout(model$design, units, keys[j]))
    }
    primitive <- ids[j] %in% setdiff(names(spec$mv$structure$laws), spec$mv$structure$cor_id)
    layout[[length(layout) + 1L]] <- list(name = label, key = ids[j], gate = FALSE,
                                          auxiliary = increment || primitive)
  }
  for (id in setdiff(names(model$bindings), ids)) {
    layout[[length(layout) + 1L]] <- list(name = id, key = id, gate = FALSE,
                                          auxiliary = id %in% names(model$structured$monitor))
  }
  labels <- vapply(layout, function(row) row$name, "")
  if (anyDuplicated(labels)) {
    label <- labels[anyDuplicated(labels)]
    if (length(ordered)) stop(errorCondition(paste0("Ordered sampled parameter '", label,
      "' conflicts with existing fitted draws. Rename the conflicting predictor."),
      class = c("RoBMA_ordered_draws_conflict", "RoBMA_ordered_draws_unavailable", "RoBMA_input_error")))
    .invalid(paste("Rename the moderator that collides with", label))
  }
  # Public parameter order follows the declared terms, independent of how
  # the compiler groups stochastic and derived monitors.
  layout <- setNames(layout, labels)
  if ("log_tau_intercept" %in% labels) {
    at <- which(startsWith(labels, "log_tau_"))
    layout[at] <- layout[c("log_tau_intercept", setdiff(labels[at], "log_tau_intercept"))]
    names(layout)[at] <- c("log_tau_intercept", setdiff(labels[at], "log_tau_intercept"))
  }
  bias <- c(grep("^omega\\[", labels, value = TRUE), intersect(c("PET","PEESE"), labels))
  at <- which(labels %in% bias)
  layout[at] <- layout[bias]
  names(layout)[at] <- bias
  layout
}

.public_draws <- function(a, include_auxiliary = FALSE) {
  layout <- a$layout
  if (!include_auxiliary) {
    hidden <- vapply(layout, function(row) isTRUE(row$auxiliary), logical(1))
    layout <- layout[!hidden & !names(layout) %in% names(a$latent$laws)]
  }
  draws <- do.call(cbind, lapply(layout, function(row) {
    if (row$gate) {
      if (row$key %in% a$mv$switches) return(as.numeric(a$events[, row$key]))
      return(1 + a$events[, row$key])
    }
    x <- a$draws[, row$key]
    defined <- .correlation_defined(a, row$key)
    if (!is.null(defined)) x[!defined] <- NA_real_
    if (row$name == "log_tau_intercept") {
      x[x == 0] <- NA_real_
      return(log(x))
    }
    x
  }))
  if (!is.null(a$mv$structure) || length(a$mv$blocks) > 1L) {
    measures <- .random_quantities(a)
    columns <- setdiff(colnames(measures), colnames(draws))
    draws <- cbind(draws, measures[, columns, drop = FALSE])
  }
  draws
}

.count_response <- function(a, effect, depth, as_measure, newdata) {
  bin <- a$family == "binomial"
  S <- nrow(effect)
  K <- ncol(effect)
  if (is.null(newdata)) {
    n1 <- a$counts$n1
    n2 <- a$counts$n2
  } else {
    if (isTRUE(newdata)) .invalid("Supply arm sizes or exposures for a new count response.")
    n1 <- newdata[[if (bin) "n1i" else "t1i"]]
    n2 <- newdata[[if (bin) "n2i" else "t2i"]]
    .numeric_rows(n1,K,"first arm",positive=TRUE,counts=bin)
    .numeric_rows(n2,K,"second arm",positive=TRUE,counts=bin)
  }
  n1 <- matrix(n1,S,K,byrow=TRUE)
  n2 <- matrix(n2,S,K,byrow=TRUE)
  center <- if (depth == "estimate") {
    a$draws[,.auxiliary_names(a,if (bin) "pi" else "phi"),drop=FALSE]
  } else matrix(BayesTools::bt_rng(a$midpoint,S*K),S,K)
  if (bin) {
    eta <- stats::qlogis(center)
    x1 <- matrix(stats::rbinom(S*K, n1, stats::plogis(eta+effect/2)),S,K)
    x2 <- matrix(stats::rbinom(S*K, n2, stats::plogis(eta-effect/2)),S,K)
    if (as_measure) {
      adjust <- .5 * (x1==0 | x1==n1 | x2==0 | x2==n2)
      return(log((x1+adjust)/(n1-x1+adjust)) - log((x2+adjust)/(n2-x2+adjust)))
    }
  } else {
    x1 <- matrix(stats::rpois(S*K, n1 * exp(center+effect/2)),S,K)
    x2 <- matrix(stats::rpois(S*K, n2 * exp(center-effect/2)),S,K)
    if (as_measure) {
      adjust <- .5 * (x1==0 | x2==0)
      return(log((x1+adjust)/n1) - log((x2+adjust)/n2))
    }
  }
  pair <- cbind(x1,x2)[,as.vector(rbind(seq_len(K),K+seq_len(K))),drop=FALSE]
  colnames(pair) <- paste0(rep(if (bin) c("ai","ci") else c("x1i","x2i"), K),
                           "[",rep(seq_len(K),each=2L),"]")
  pair
}

# Simulate a published observation by first selecting an interval, then
# sampling inside it. The latent truth conditional on this observed value
# follows the ordinary Gaussian conditional law.
.selected_prediction <- function(a, center, tau, response) {
  b <- a$bias
  S <- nrow(center)
  weights <- a$draws[,sprintf("omega[%d]", seq_len(length(b$cuts)-1L)),drop=FALSE]
  output <- center
  for (i in seq_along(a$se)) {
    mu <- b$sign * center[,i]
    sd <- sqrt(tau[,i]^2 + a$se[i]^2)
    if (b$exempt[i]) {
      y <- stats::rnorm(S,mu,sd)
    } else {
      limits <- outer(mu,b$z*a$se[i],function(m,z) z-m)/sd
      hi <- limits[,-ncol(limits),drop=FALSE]
      lo <- limits[,-1L,drop=FALSE]
      right <- lo>0
      F <- stats::pnorm(lo)
      F[right] <- stats::pnorm(-hi[right])
      upper <- stats::pnorm(hi)
      upper[right] <- stats::pnorm(-lo[right])
      prob <- (upper-F)*weights
      if (any(rowSums(prob)<=0)) .unsupported("A selection normalizer outside numeric range")
      cdf <- prob/rowSums(prob)
      for (j in 2:ncol(cdf)) cdf[,j] <- cdf[,j]+cdf[,j-1L]
      selected <- cbind(seq_len(S),1L+rowSums(cdf < stats::runif(S)))
      if (any(selected[,2L]>ncol(cdf))) .invalid("Could not select an occupied interval.")
      q <- F[selected]+stats::runif(S)*(upper[selected]-F[selected])
      y <- mu+sd*ifelse(right[selected],-1,1)*stats::qnorm(q)
    }
    if (!response) {
      gain <- (tau[,i]/sd)^2
      y <- stats::rnorm(S, mu+gain*(y-mu), sqrt(gain)*a$se[i])
    }
    output[,i] <- b$sign*y
  }
  output
}
