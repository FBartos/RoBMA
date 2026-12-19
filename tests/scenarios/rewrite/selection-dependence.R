# Normalize dependent selected Gaussian outcomes independently of the
# fitted kernel. The first pair uses Assink's within-study covariance and
# the first publication cut of the historical scenario. The CS case uses
# three outcomes so that the common factor enters every pair.
library(RoBMA)
data("dat.assink2016", package = "metadat")
assink <- dat.assink2016
V <- metafor::vcalc(vi, cluster = study, type = deltype, obs = esid,
                    rho = c(.7, .5), data = assink)
pair <- 2:3
observed <- assink$yi[pair]
sampling <- V[pair, pair]
cut <- .025
low <- .37
point <- function(x) prior("point", list(x))
publication <- function(model) prior_weightfunction("one-sided", cut, wf_fixed(c(1, low)), model = model)

# Y_j = mu + loading_j * Z + residual_j, with independent residuals.
# Conditioning on Z leaves independent threshold events. Their product,
# or the probability of at least one success, is a scalar integral.
reference <- function(y, V, loading, sign = 1, best = FALSE, exempt = rep(FALSE, length(y)),
                      extra = 0) {
  k <- length(y)
  threshold <- sqrt(diag(V)) * qnorm(1 - cut)
  M <- V + extra
  sd <- sqrt(diag(M) - loading^2)
  stopifnot(all(sd > 0), max(abs(diag(sd^2) + tcrossprod(loading) - M)) < 1e-8)
  positive <- sign * y >= threshold
  observed <- if (best) {
    if (any(positive & !exempt)) 1 else low
  } else low^sum(!positive & !exempt)
  precision <- solve(M)
  logdet <- as.numeric(determinant(M)$modulus)
  normalizer <- function(mu) {
    integrate(function(z) {
      distance <- sweep(-sign*(mu + outer(z, loading)), 2, threshold, "+")
      absence <- pnorm(sweep(distance, 2, sd, "/"))
      absence <- absence[, !exempt, drop = FALSE]
      mass <- if (best) 1 - (1-low)*apply(absence, 1, prod) else
        apply(1 - (1-low)*absence, 1, prod)
      dnorm(z)*mass
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }
  gaussian <- function(mu) {
    r <- y - mu
    -.5 * (k*log(2*pi) + logdet + sum(r * (precision %*% r)))
  }
  joint <- function(mu) gaussian(mu) + log(observed) - log(normalizer(mu))
  deletion <- function(mu) {
    vapply(seq_len(k), function(j) {
      rest <- setdiff(seq_len(k), j)
      gain <- solve(M[rest, rest, drop = FALSE], M[rest, j])
      center <- mu + sum(gain * (y[rest]-mu))
      scale <- sqrt(M[j, j] - sum(gain * M[rest, j]))
      score <- dnorm(y[j], center, scale, log = TRUE)
      if (exempt[j] || (best && any(positive[rest] & !exempt[rest]))) return(score)
      mass <- 1 - (1-low)*pnorm(threshold[j], sign*center, scale)
      score + log(if (positive[j]) 1 else low) - log(mass)
    }, 0)
  }
  list(joint = joint, gaussian = gaussian, observed = observed,
       deletion = deletion, normalizer = normalizer)
}

pair_loading <- function(V) {
  rho <- cov2cor(V)[1, 2]
  sqrt(diag(V)*abs(rho)) * c(1, sign(rho))
}
check_fixed <- function(label, y = observed, V = sampling, sign = 1, best = FALSE,
                        exempt = rep(FALSE, length(y)), cs = FALSE) {
  mu <- .08
  n <- length(y)
  d <- data.frame(y = y, exempt = exempt, study = 1L, outcome = seq_len(n))
  model <- if (best) selection_model(other_random_effects = "integrate", weight_rule = "best", group = "study") else
    selection_model(other_random_effects = "integrate")
  random <- list()
  extra <- 0
  if (cs) {
    tau <- .18
    rho <- .55
    extra <- tau^2 * (diag(1-rho,n) + rho)
    loading <- rep(tau*sqrt(rho), n)
    random <- list(random = ~ cs(outcome | study),
      prior_heterogeneity = prior_random(sd = point(tau),
        covariance = random_covariance(cor = point(rho), cor_scale = "cor")))
  } else loading <- pair_loading(V)
  oracle <- reference(y, V, loading, sign, best, exempt, extra)
  # All parameters are fixed here. Eight identical rows exercise public
  # accessors without introducing sampling error in the normalization check.
  fit <- do.call(bselmodel.mv, c(list(yi = y, V = V, bias_exempt = exempt, data = d,
    measure = "SMD", effect_direction = if (sign > 0) "positive" else "negative",
    prior_effect = point(mu), prior_bias = publication(model), seed = 1L,
    chains = 1L, sample = 8L, burnin = 0L, adapt = 0L, convergence_checks = NULL, silent = TRUE), random))
  fit <- add_marglik(add_waic(add_loo(fit)))
  joint <- logml(fit)
  norm <- exp(oracle$gaussian(mu) + log(oracle$observed) - joint)
  truth <- oracle$deletion(mu)
  stopifnot(abs(joint - oracle$joint(mu)) < 1e-5,
            abs(norm - oracle$normalizer(mu)) < 1e-5,
            max(abs(sweep(log_lik(fit), 2L, truth, "-"))) < 1e-5,
            abs(loo(fit)$estimates["elpd_loo","Estimate"] - sum(truth)) < 1e-5,
            abs(waic(fit)$estimates["elpd_waic","Estimate"] - sum(truth)) < 1e-5)
  data.frame(case = label, normalizer = norm, reference = oracle$normalizer(mu),
             logml = joint, log_score = sum(truth))
}
fixed_cases <- rbind(
  check_fixed("Product"),
  check_fixed("Best", best = TRUE),
  check_fixed("Negative direction", -observed, sign = -1),
  check_fixed("Negative sampling correlation", V = sampling * matrix(c(1,-1,-1,1),2)),
  check_fixed("Exempt nonsignificant outcome", exempt = c(FALSE, TRUE)),
  check_fixed("Compound symmetry", assink$yi[1:3], diag(assink$vi[1:3]), cs = TRUE))
print(fixed_cases, row.names = FALSE)

# The sampled fits retain the historical independent-chain settings
# (three chains, 500 adaptation, 2,000 burn-in, 5,000 retained, seed 1).
# The first fit has a single unknown location. Direct integration on its
# original scale gives the absolute normalizing constant and two moments.
prior_sd <- .4
oracle <- reference(observed, sampling, pair_loading(sampling))
integral <- function(k) {
  integrate(function(x) vapply(x, function(mu) {
    mu^k * dnorm(mu, sd = prior_sd) * exp(oracle$joint(mu))
  }, 0), -Inf, Inf, rel.tol = 1e-8, abs.tol = 1e-11)$value
}
mass <- integral(0)
posterior_mean <- integral(1) / mass
posterior_sd <- sqrt(integral(2)/mass - posterior_mean^2)
location_fit <- bselmodel.mv(yi = observed, V = sampling, measure = "SMD", effect_direction = "positive",
  prior_effect = prior("normal", list(0, prior_sd)), prior_bias = publication(selection_model()),
  chains = 3L, adapt = 500L, burnin = 2000L, sample = 5000L, seed = 1L, silent = TRUE)
location_fit <- add_marglik(location_fit)
draws <- as.numeric(pooled_effect(location_fit))
scores <- log_lik(location_fit)
for (i in seq(1L, length(draws), length.out = 12L)) {
  j <- round(i)
  stopifnot(max(abs(scores[j, ] - oracle$deletion(draws[j]))) < 1e-5)
}
parameter_check <- data.frame(quantity = c("log evidence", "location mean", "location SD"),
  direct = c(log(mass), posterior_mean, posterior_sd),
  estimated = c(logml(location_fit), mean(draws), sd(draws)))
print(parameter_check, row.names = FALSE)
stopifnot(length(draws) == 15000L, abs(logml(location_fit) - log(mass)) < .04,
          abs(mean(draws) - posterior_mean) < .02, abs(sd(draws) - posterior_sd) < .02)

# With retained sampling errors and integrated estimate effects, condition
# on the unselected error given y. The reciprocal normalizer is inside
# the expectation. Independent estimates yield the joint log evidence by
# summing these marginal log densities.
mu <- .05
tau <- .18
se <- sqrt(diag(sampling))
sampling_law <- selection_model(known_sampling_variance = "condition")
conditional <- bselmodel.mv(yi = observed, V = diag(se^2), random = ~1 | outcome,
  data = data.frame(outcome = seq_along(observed)), measure = "SMD", effect_direction = "positive",
  prior_effect = point(mu), prior_heterogeneity = point(tau), prior_bias = publication(sampling_law),
  chains = 3L, adapt = 500L, burnin = 2000L, sample = 5000L, seed = 1L, silent = TRUE)
conditional <- add_marglik(conditional)
conditional_reference <- function(i) {
  threshold <- qnorm(1 - cut) * se[i]
  variance <- se[i]^2 + tau^2
  center <- se[i]^2 / variance * (observed[i] - mu)
  spread <- tau * se[i] / sqrt(variance)
  ratio <- integrate(function(e) {
    probability <- low + (1 - low) * pnorm(threshold, mu + e, tau, lower.tail = FALSE)
    dnorm(e, center, spread) / probability
  }, -Inf, Inf, rel.tol = 1e-10)
  log(if (observed[i] >= threshold) 1 else low) + log(ratio$value) +
    dnorm(observed[i], mu, sqrt(variance), log = TRUE)
}
truth <- vapply(seq_along(observed), conditional_reference, 0)
conditional_scores <- log_lik(conditional)
print(data.frame(case = "Conditioned sampling", direct = sum(truth),
                 logml = logml(conditional), log_score = sum(conditional_scores[1, ])), row.names = FALSE)
stopifnot(max(abs(sweep(conditional_scores, 2L, truth, "-"))) < 1e-5,
          abs(logml(conditional) - sum(truth)) < .05)
