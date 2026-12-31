.jeffreys_data <- function() {
  list(y = c(.32, .10, .55, -.08, .41, .22, .60, .05), se = c(.12, .20, .25, .15, .30, .18, .22, .16),
       x = c(1, -1, .5, -.3, 2, 0, -1.2, .4), g = c(1, 1, 1, 2, 2, 3, 3, 4))
}

.jeffreys_fit <- function(f, ..., prior_heterogeneity = prior_jeffreys("scale"), sample = 6000) {
  d <- .jeffreys_data()
  f(yi = d$y, ..., measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity = prior_heterogeneity,
    sample = sample, burnin = 1000, adapt = 1000, chains = 2, seed = 1, convergence_checks = NULL, silent = TRUE)
}

# The density of tau from the definition of the Fisher information
.jeffreys_reference <- function(V, S, tau) {
  Q <- solve(V + tau^2 * S, 2 * tau * S)
  sqrt(sum(Q * t(Q)) / 2) / sqrt(2 * qr(S)$rank)
}

# The posterior of tau and one other parameter on a grid, with mu ~ N(0, 1)
.jeffreys_grid <- function(V, S, other, log_prior = function(o) 0) {
  y <- .jeffreys_data()$y
  u <- seq(log(1e-4), log(300), length.out = 200)
  grid <- expand.grid(u = u, other = other)
  value <- vapply(seq_len(nrow(grid)), function(i) {
    tau <- exp(grid$u[i])
    K <- S(grid$other[i])
    R <- chol(V + tau^2 * K + 1)
    -length(y) / 2 * log(2 * pi) - sum(log(diag(R))) - sum(backsolve(R, y, transpose = TRUE)^2) / 2 +
      log(.jeffreys_reference(V, K, tau)) + grid$u[i] + log_prior(grid$other[i])
  }, 0)
  step <- function(z) if (length(z) == 1L) 1 else c(diff(z), 0) / 2 + c(0, diff(z)) / 2
  p <- exp(value - max(value)) * as.vector(outer(step(u), step(other)))
  list(logml = max(value) + log(sum(p)), log_tau = sum(p * grid$u) / sum(p), other = sum(p * grid$other) / sum(p),
       density = rowsum(p, grid$other)[, 1L] / sum(p) / step(other))
}

.expect_mean <- function(x, reference) {
  error <- stats::sd(x) / sqrt(posterior::ess_mean(matrix(x, ncol = 2)))
  expect_lt(abs(mean(x) - reference), 4 * error + .005)
}

test_that("the prior of the heterogeneity follows from its Fisher information", {
  d <- .jeffreys_data()
  N <- length(d$y)
  Z <- outer(d$g, d$g, "==") * 1
  tau <- c(.003, .1, 1, 20)
  a <- exp(.4 * d$x)
  # The matrices are almost equal, so the difference is formed before the logarithm
  divergence <- function(A, B) {
    e <- Re(eigen(solve(B, A - B), only.values = TRUE)$values)
    sum(e - log1p(e)) / 2
  }
  check <- function(value, V, S) {
    M <- function(t) V + t^2 * S
    information <- vapply(tau, function(t) (divergence(M(t), M(t * 1.001)) + divergence(M(t), M(t * .999))) / (t * .001)^2, 0)
    expect_lt(max(abs(value - .5 * log(information / (2 * qr(S)$rank)) - log(tau))), 1e-4)
  }
  factor <- function(a, share, group = d$g) .Call(C_rm_jeffreys, outer(tau, a), d$se^2, rep(share, 4), group)
  V <- diag(d$se^2)
  check(factor(rep(1, N), 0, rep(1, N)), V, diag(N))
  check(factor(a, .3), V, outer(a, a) * (.7 * diag(N) + .3 * Z))
  check(factor(rep(1, N), 1), V, Z)
  V <- V + .01 * Z
  dense <- .Call(C_rm_jeffreys_cov, V, list(diag(N), Z), matrix(c(.6, .4), 4, 2, byrow = TRUE), outer(tau, a),
                 split(seq_len(N), d$g), rep(as.numeric(N), 4))
  check(dense, V, outer(a, a) * (.6 * diag(N) + .4 * Z))
})

test_that("posteriors and marginal likelihoods agree with numerical integration", {
  d <- .jeffreys_data()
  N <- length(d$y)
  Z <- outer(d$g, d$g, "==") * 1
  normal <- prior("normal", list(0, 1))
  share <- seq(.0005, .9995, length.out = 40)
  mixture <- function(rho) (1 - rho) * diag(N) + rho * Z
  V <- diag(d$se^2)
  check <- function(fit, reference, tau = "tau", other = NULL) {
    draws <- .analysis(fit)$draws
    .expect_mean(log(draws[, tau]), reference$log_tau)
    if (!is.null(other)) .expect_mean(draws[, other], reference$other)
    expect_lt(abs(as.numeric(logml(add_marglik(fit))) - reference$logml), .03)
  }
  check(.jeffreys_fit(brma, sei = d$se, prior_effect = normal), .jeffreys_grid(V, function(o) diag(N), 0))
  check(.jeffreys_fit(brma, sei = d$se, cluster = d$g, prior_effect = normal), .jeffreys_grid(V, mixture, share), other = "rho")
  W <- V + .01 * Z
  data <- data.frame(study = d$g, estimate = seq_len(N))
  check(.jeffreys_fit(brma.mv, V = W, random = ~ 1 | study/estimate, data = data, prior_effect = normal),
        .jeffreys_grid(W, mixture, share), other = "rho")
  slope <- seq(-3, 3, length.out = 41)
  fit <- .jeffreys_fit(brma, sei = d$se, scale = ~ x, data = data.frame(x = d$x), prior_effect = normal,
                       prior_scale = prior("normal", list(0, .5)), standardize_continuous_predictors = FALSE)
  reference <- .jeffreys_grid(V, function(o) diag(exp(2 * o * d$x)), slope, function(o) stats::dnorm(o, 0, .5, log = TRUE))
  expect_lt(abs(as.numeric(logml(add_marglik(fit))) - reference$logml), .03)
})

test_that("a model with independent publication weights agrees with numerical integration", {
  d <- .jeffreys_data()
  y <- 2.2 * d$se
  fit <- bselmodel(yi = y, sei = d$se, measure = "GEN", prior_unit_information_sd = 1, effect_direction = "positive",
                   prior_effect = prior_jeffreys("location"), prior_heterogeneity = prior_jeffreys("scale"),
                   prior_bias = prior_weightfunction("one-sided", .05, wf_independent(prior("beta", list(1, 1)))),
                   sample = 12000, burnin = 2000, adapt = 1000, chains = 2, seed = 1, convergence_checks = NULL, silent = TRUE)
  # Every estimate is significant and the other interval has the weight w. The
  # posterior of w concentrates next to zero.
  grid <- expand.grid(mu = seq(-14, 4, length.out = 181), u = seq(log(1e-3), log(30), length.out = 80))
  tau <- exp(grid$u)
  s <- vapply(d$se, function(se) sqrt(se^2 + tau^2), tau)
  selected <- vapply(seq_along(y), function(i) stats::pnorm(stats::qnorm(.95) * d$se[i], grid$mu, s[, i], lower.tail = FALSE), tau)
  value <- rowSums(vapply(seq_along(y), function(i) stats::dnorm(y[i], grid$mu, s[, i], log = TRUE), tau)) +
    .5 * log(rowMeans((tau / s)^4))
  ends <- exp(seq(log(1e-8), 0, length.out = 61))
  w <- sqrt(ends[-1L] * ends[-61L])
  p <- vapply(w, function(w) exp(value - rowSums(log(selected + w * (1 - selected)))), tau) %*% diag(diff(ends))
  draws <- .analysis(fit)$draws
  .expect_mean(log(draws[, "tau"]), sum(p * grid$u) / sum(p))
  weight <- grep("omega", colnames(draws), value = TRUE)
  .expect_mean(draws[, weight[length(weight)]], sum(p %*% w) / sum(p))
  cell <- 18 / 180 * log(30 / 1e-3) / 79
  expect_lt(abs(as.numeric(logml(add_marglik(fit))) - log(sum(p) * cell)), .05)
})

test_that("improper priors without an exact form or a proper posterior are refused", {
  d <- .jeffreys_data()
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  refused <- function(f, ...) {
    arguments <- utils::modifyList(list(yi = d$y, sei = d$se, measure = "GEN", prior_unit_information_sd = 1, silent = TRUE), list(...))
    expect_error(do.call(f, arguments), class = "RoBMA_improper_prior")
  }
  refused(BMA, prior_heterogeneity = scale)
  refused(BMA, prior_effect = flat)
  refused(brma, prior_heterogeneity = flat)
  refused(brma, prior_effect = scale)
  refused(brma, prior_heterogeneity = scale, weights = rep(1:2, 4))
  refused(brma, scale = ~ x, data = data.frame(x = d$x), prior_scale = flat)
  refused(brma, yi = .2, sei = .1, prior_effect = flat, prior_heterogeneity = scale)
  expect_error(brma.glmm(ai = 1:3, bi = 5:7, ci = c(2, 2, 4), di = 4:6, measure = "OR", prior_effect = flat, silent = TRUE),
               class = "RoBMA_improper_prior")
})

test_that("models with an improper posterior are refused, and a warning reports uncertain ones", {
  d <- .jeffreys_data()
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  cauchy <- prior("cauchy", list(0, 1))
  half <- function(distribution) {
    if (distribution == "t3") prior("t", list(0, 1, 3), list(0, Inf)) else prior(distribution, list(0, 1), list(0, Inf))
  }
  one <- prior("point", list(1))
  data <- data.frame(x = d$x, f = gl(2, 4), first = c(1, rep(0, 7)), m = rep(0:1, 4), two = c(1, 1, rep(0, 6)))
  declare <- function(f, ..., yi = d$y, sei = d$se, frame = data, prior_effect = flat) {
    f(yi = yi, sei = sei, measure = "GEN", prior_unit_information_sd = 1, data = frame, prior_effect = prior_effect, only_priors = TRUE,
      silent = TRUE, ...)
  }
  proper <- function(...) expect_no_warning(expect_s3_class(declare(...), "only_priors.brma"))
  uncertain <- function(...) expect_warning(expect_s3_class(declare(...), "only_priors.brma"), "can be improper", class = "RoBMA_improper_warning")
  improper <- function(...) expect_error(declare(...), "improper", class = "RoBMA_improper_prior")
  # without a null prior of the improper parameters
  average <- function(..., prior_mods_null = list(m = NULL)) {
    BMA(..., prior_effect_null = NULL, prior_mods_null = prior_mods_null, prior_heterogeneity_null = NULL)
  }
  proper(average, mods = ~ f, prior_mods = flat, prior_mods_null = list(f = NULL), prior_heterogeneity = scale)

  # flat effects that fit the clusters
  means <- list(cluster = rep(1:2, 4), mods = ~ m, prior_mods = flat, prior_heterogeneity = scale)
  do.call(proper, c(list(brma), means))
  do.call(improper, c(list(average), means, list(prior_heterogeneity_allocation_null = one)))
  means$prior_heterogeneity_allocation <- one
  do.call(improper, c(list(brma), means))
  do.call(proper, c(list(brma), means, list(scale = ~ x)))
  do.call(improper, c(list(average), means, list(scale = ~ x)))

  # slopes of the scale with heavy tails
  slope <- function(cond, ..., prior_scale = cauchy) cond(brma, scale = ~ first, prior_heterogeneity = scale, ..., prior_scale = prior_scale)
  slope(proper)
  slope(improper, mods = ~ first, prior_mods = flat)
  slope(proper, mods = ~ first, prior_mods = flat, prior_scale = prior("t", list(0, 1, 3)))
  slope(uncertain, mods = ~ first, prior_mods = flat, prior_scale = prior_regularized("horseshoe", scale = 1))
  slope(proper, mods = ~ m, prior_mods = flat)
  slope(proper, mods = ~ first, prior_mods = prior("cauchy", list(0, 1)))
  proper(brma, mods = ~ first, scale = ~ first + f, prior_mods = flat, prior_heterogeneity = scale)
  proper(brma, mods = ~ first, scale = ~ first, prior_mods = flat, prior_heterogeneity = half("normal"), prior_scale = cauchy)
  slope(proper, mods = ~ first, prior_mods = flat, prior_scale = prior_regularized("ridge", scale = 1))
  slope(proper, mods = ~ first, prior_mods = flat, prior_scale = prior("point", list(1)))
  proper(average, mods = ~ m, scale = ~ x, prior_mods = flat, prior_heterogeneity = scale)
  proper(average, mods = ~ m, scale = ~ x, prior_mods = flat, prior_heterogeneity = scale, prior_scale = one)
  # the slope can be zero, where the flat effects fit the clusters
  between <- list(cluster = rep(1:2, 4), mods = ~ m, scale = ~ x, prior_mods = flat, prior_heterogeneity = scale, prior_heterogeneity_allocation = one)
  do.call(proper, c(list(brma), between))
  do.call(improper, c(list(brma), between, list(prior_scale = BayesTools::prior_mixture(list(prior("point", list(0)), prior("normal", list(0, 1)))))))

  # a dose of zero has no heterogeneity
  doses <- data.frame(study = c(1, 1, 1, 2, 2, 2, 3, 3), dose = c(0:2, 0:2, 0, 2))
  doses$treated <- doses$dose > 0
  for (predictor in c("dose", "treated")) {
    proper(brma.mv, sei = NULL, V = diag(d$se^2), frame = doses, random = ~ 0 + dose | study, scale = stats::reformulate(predictor),
           prior_heterogeneity = scale, prior_scale = cauchy, standardize_continuous_predictors = FALSE)
  }

  # publication weights
  weights <- function(cond, w, side = "one-sided", ..., yi = 5 * d$se, prior_heterogeneity = scale) {
    cond(bselmodel, yi = yi, prior_bias = prior_weightfunction(side, .05, w), prior_heterogeneity = prior_heterogeneity, ...)
  }
  none <- d$se * rep(c(-.5, .5), 4)
  bounded <- wf_independent(prior("beta", list(1, 1)))
  for (y in list(5 * d$se, none, d$y)) for (side in c("one-sided", "two-sided")) {
    for (w in list(wf_cumulative(), wf_fixed(c(1, .5)), bounded, wf_independent(half("normal")),
                   wf_independent(prior("normal", list(0, 1)), "log_omega"), wf_independent(half("t3")))) weights(proper, w, side, yi = y)
  }
  weights(improper, wf_fixed(c(1, 0)))
  weights(proper, wf_fixed(c(1, 0)), prior_heterogeneity = half("normal"))
  weights(improper, wf_fixed(c(1, 0)), prior_heterogeneity = half("cauchy"))
  weights(proper, wf_fixed(c(1, 0)), prior_effect = prior("normal", list(0, 1)))
  weights(proper, wf_fixed(c(1, 0)), "two-sided")
  weights(improper, wf_independent(cauchy, "log_omega"))
  weights(improper, wf_independent(half("cauchy")), "two-sided", yi = none)
  weights(improper, wf_independent(cauchy, "log_omega"), "two-sided", yi = none)
  weights(uncertain, wf_independent(half("cauchy")), "two-sided", yi = none, cluster = d$g)
  # selection given the true effects, and of whole studies
  given <- function(cond, w, side = "one-sided", ..., steps = .05, model = selection_model(estimate_random_effects = "condition")) {
    cond(bselmodel, prior_bias = prior_weightfunction(side, steps, w, model = model), prior_heterogeneity = scale, ...)
  }
  given(proper, wf_fixed(c(1, 0)), yi = 5 * d$se)
  given(proper, wf_independent(half("cauchy")), "two-sided", yi = none)
  given(proper, wf_fixed(c(1, 0)), yi = 5 * d$se, cluster = d$g)
  given(uncertain, wf_fixed(c(1, 0)), yi = 5 * d$se, cluster = d$g,
        model = selection_model(estimate_random_effects = "condition", other_random_effects = "integrate"))
  # an estimate at the cutoff
  given(uncertain, wf_fixed(c(1, 0)), yi = c(0, 5 * d$se[-1L]), steps = .5)
  given(uncertain, wf_fixed(c(1, 0)), yi = c(0, 0, 5 * d$se[-(1:2)]), steps = .5, prior_effect = prior("normal", list(0, 1)))
  given(proper, wf_fixed(c(1, 0)), yi = 5 * d$se, steps = .5)
  given(proper, wf_independent(half("cauchy")), "two-sided", yi = c(stats::qnorm(.975) * d$se[1L], 0 * d$se[-1L]))
  cutoff <- function(cond, at, ...) {
    cond(bselmodel, yi = ifelse(at, 0, 5 * d$se), prior_bias = prior_weightfunction("one-sided", .5, wf_fixed(c(1, 0))), ...)
  }
  first <- seq_len(8L) <= 4L
  grouped <- data.frame(m = as.numeric(first))
  normal <- prior("normal", list(0, 1))
  cutoff(proper, first, prior_effect = normal, prior_heterogeneity = scale)
  cutoff(uncertain, first, prior_effect = normal, prior_heterogeneity = scale, cluster = rep(1:2, each = 4))
  # flat effects without other estimates, for any heterogeneity
  for (heterogeneity in list(half("normal"), prior("point", list(0)))) {
    cutoff(uncertain, first, mods = ~ m, frame = grouped, prior_mods = flat, prior_heterogeneity = heterogeneity)
    cutoff(proper, first & 1:8 != 2L, mods = ~ m, frame = grouped, prior_mods = flat, prior_heterogeneity = heterogeneity)
    cutoff(uncertain, rep(TRUE, 8), prior_heterogeneity = heterogeneity)
  }
  # correlated effects of single estimates
  known <- function(cond, r) {
    R <- diag(8)
    R[1:2, 1:2] <- c(4, r, r, 1)
    dimnames(R) <- list(1:8, 1:8)
    cond(bselmodel.mv, yi = 5 * d$se, sei = NULL, V = diag(d$se^2), frame = data.frame(id = 1:8), random = ~ 1 | id, R = R, Rscale = "none",
         prior_heterogeneity = scale, prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 0))))
  }
  known(improper, 0)
  known(uncertain, 1.5)
  correlated <- function(cond, random, V = diag(d$se^2)) {
    cond(bselmodel.mv, yi = 5 * d$se, sei = NULL, V = V, frame = data.frame(study = d$g, id = 1:8, dose = rep(0:1, 4), type = gl(2, 1, 8)), random = random, standardize_continuous_predictors = FALSE, prior_heterogeneity = scale,
         prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 0))))
  }
  correlated(proper, ~ 1 | study)
  correlated(uncertain, ~ 1 | study, diag(d$se^2) + .005 * outer(d$g, d$g, "=="))
  correlated(improper, ~ 1 | id)
  correlated(improper, ~ 1 | study / id)
  correlated(improper, ~ hcs(type | id))
  correlated(uncertain, list(~ 1 | study, ~ 0 + dose | id))
  given(uncertain, wf_fixed(c(1, 0)), yi = 5 * d$se, cluster = d$g, model = selection_model(weight_rule = "best"))
  weights(uncertain, wf_fixed(c(1, 0)), cluster = d$g, prior_heterogeneity_allocation = one)
  # two flat effects and a heavy tail of the logarithm of the weight
  weights(uncertain, wf_independent(cauchy, "log_omega"), "two-sided", yi = none, mods = ~ m, prior_mods = flat, prior_heterogeneity = half("t3"))
  slopes <- function(cond, slope) {
    cond(bselmodel.mv, yi = 5 * d$se, sei = NULL, V = diag(d$se^2), random = list(~ 1 | g, ~ 1 | id), scale = list(g = ~ first, id = ~ 1), mods = ~ first,
         frame = data.frame(g = d$g, id = 1:8, first = data$first), prior_mods = flat, prior_heterogeneity = half("normal"),
         prior_scale = list(g = list(first = slope), id = list()), prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 0))))
  }
  slopes(proper, prior("normal", list(0, 1)))
  slopes(uncertain, cauchy)
  # one registered estimate determines the effect
  weights(proper, wf_fixed(c(1, 0)), bias_exempt = c(TRUE, rep(FALSE, 7)))
  proper(RoBMA, prior_effect_null = NULL, prior_heterogeneity = scale, prior_heterogeneity_null = NULL)

  # likelihood weights
  proper(brma, prior_heterogeneity = half("normal"), weights = rep(.1, 8))
  improper(brma, mods = ~ m, prior_mods = flat, prior_heterogeneity = half("cauchy"), weights = rep(.125, 8))
  uncertain(brma, mods = ~ m, prior_mods = flat, prior_heterogeneity = half("cauchy"), weights = rep(.125, 8), cluster = d$g)
  uncertain(brma, scale = ~ first, prior_heterogeneity = half("normal"), prior_scale = cauchy, weights = c(.5, rep(1, 7)))
  # which are powers of the likelihood given the effects of the estimates
  selected <- function(cond, estimate, other = "condition", f = bselmodel, ...) {
    cond(f, mods = ~ m, prior_mods = flat, prior_heterogeneity = half("cauchy"), weights = rep(.125, 8),
         prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .5)), model = selection_model(estimate_random_effects = estimate, other_random_effects = other)), ...)
  }
  averaged <- list(f = RoBMA, prior_effect_null = NULL, prior_mods_null = list(m = NULL), prior_heterogeneity_null = NULL, prior_bias_null = prior_none())
  selected(proper, "condition")
  selected(improper, "integrate")
  do.call(selected, c(list(proper, "condition"), averaged))
  do.call(selected, c(list(improper, "integrate"), averaged))
  # which include the effects of clusters unless these are integrated
  selected(proper, "condition", cluster = 1:8)
  selected(uncertain, "condition", "integrate", cluster = 1:8)
})

test_that("hypotheses at the limits of allocations and correlations are refused", {
  d <- .jeffreys_data()
  data <- data.frame(study = gl(3, 3, 8), arm = gl(3, 1, 8), lab = c(1, 1, 2, 1, 1, 2, 1, 1), es = 1:8)
  fit <- function(random) {
    .jeffreys_fit(brma.mv, V = diag(d$se^2), data = data, random = random, prior_effect = prior_jeffreys("location"), sample = 500)
  }
  test <- function(cond, fit, hypothesis) cond(suppressWarnings(hypothesis(fit, hypothesis, density_method = "KDE")))
  refused <- function(x) expect_error(x, "this limit", class = "RoBMA_improper_prior")
  nested <- fit(~ 1 | study / es)
  for (null in c("rho = 1", "tau2_prop(study) = 1", "tau2_prop(study:es) = 0")) test(refused, nested, null)
  for (null in c("rho = 0", "rho = .5", "tau2_prop(study) = 0")) test(expect_no_error, nested, null)
  test(refused, fit(~ 1 | study / lab / es), "tau2_prop(study:lab:es) = 0")
  correlated <- fit(~ cs(arm | study))
  test(refused, correlated, "rho = 1")
  test(expect_no_error, correlated, "rho = 0")
  data$x <- rep(2001:2004, 2)
  data$f <- gl(2, 2, 8)
  slopes <- fit(~ us(1 + x | study))
  for (null in c("rho = 0", "rho = -.5", "tau_mult(x) = 1", "tau2_mult(x) = 1.5", "tau2_prop(x) = .5")) test(expect_no_error, slopes, null)
  for (null in c("tau2_prop(x) = 0", "tau2_prop(intercept) = 1", "tau2_mult(x) = 0")) test(refused, slopes, null)
  test(refused, fit(~ us(1 + f | study)), "rho = 1")
  # the name of the group does not matter
  data$correlation_id <- data$study
  data$rho <- data$study
  named <- fit(list(~ re(1 + x | study, covariance = "diag", name = "rho(pre,post)"), ~ 1 | es))
  test(refused, named, "rho(pre,post): tau2_prop(x) = 0")
  for (group in c("correlation_id", "rho")) {
    blocks <- fit(list(stats::reformulate(sprintf("diag(1 + x | %s)", group)), ~ 1 | es))
    for (null in c("tau2_prop(x) = 0", "tau2_mult(x) = 0")) test(refused, blocks, paste0(group, ": ", null))
  }
  # The slope of the scale cancels the slope of the random effects at -1.
  doses <- data.frame(g = gl(2, 4), dose = rep(1:4, 2))
  doses$log_dose <- log(doses$dose)
  dose <- .jeffreys_fit(brma.mv, V = diag(d$se^2), data = doses, random = ~ 0 + dose | g, mods = ~ g, scale = ~ log_dose,
                        prior_effect = prior_jeffreys("location"), prior_mods = prior_jeffreys("location"),
                        standardize_continuous_predictors = FALSE, sample = 500)
  expect_error(suppressWarnings(hypothesis(dose, "log_tau_log_dose = -1", density_method = "KDE")), "null hypothesis", class = "RoBMA_improper_prior")
  test(expect_no_error, dose, "log_tau_log_dose = 0")
  clusters <- .jeffreys_fit(brma, sei = d$se, cluster = d$g, prior_effect = prior("normal", list(0, 1)), sample = 1000)
  for (method in c("KDE", "qCMDE")) refused(hypothesis(clusters, "rho = 1", density_method = method))
  expect_no_error(suppressWarnings(hypothesis(clusters, "rho = 0", density_method = "KDE")))
  # a prior with two separate intervals
  apart <- BayesTools::prior_mixture(list(prior("uniform", list(0, .3)), prior("uniform", list(.7, 1))))
  apart <- .jeffreys_fit(brma, sei = d$se, cluster = d$g, prior_effect = prior("normal", list(0, 1)), prior_heterogeneity_allocation = apart, sample = 500)
  expect_no_error(suppressWarnings(hypothesis(apart, "rho = .8", conditional = FALSE)))
})

test_that("the inclusion of an allocation accounts for its effect on the prior of the heterogeneity", {
  d <- .jeffreys_data()
  Z <- outer(d$g, d$g, "==") * 1
  V <- diag(d$se^2)
  fit <- .jeffreys_fit(BMA, sei = d$se, cluster = d$g, prior_effect = prior("normal", list(0, 1)), prior_effect_null = NULL,
                       prior_heterogeneity_null = NULL, prior_heterogeneity_allocation = prior("beta", list(1, 1)),
                       prior_heterogeneity_allocation_null = prior("point", list(1)), sample = 10000)
  mixed <- .jeffreys_grid(V, function(rho) (1 - rho) * diag(8) + rho * Z, seq(.0005, .9995, length.out = 40))
  between <- .jeffreys_grid(V, function(o) Z, 0)
  .expect_mean(as.numeric(.analysis(fit)$draws[, "rho"] < 1), stats::plogis(mixed$logml - between$logml))
})

test_that("conditional densities use the prior of the heterogeneity", {
  d <- .jeffreys_data()
  slope <- seq(-3, 3, length.out = 61)
  fit <- .jeffreys_fit(brma, sei = d$se, scale = ~ x, data = data.frame(x = d$x), prior_effect = prior("normal", list(0, 1)),
                       prior_scale = prior("normal", list(0, .8)), standardize_continuous_predictors = FALSE)
  reference <- .jeffreys_grid(diag(d$se^2), function(o) diag(exp(2 * o * d$x)), slope, function(o) stats::dnorm(o, 0, .8, log = TRUE))
  for (at in c(-1, 0, 1)) {
    bf <- suppressWarnings(hypothesis(fit, paste("log_tau_x =", at), density_method = "qCMDE"))
    expected <- stats::dnorm(at, 0, .8) / reference$density[[which.min(abs(slope - at))]]
    expect_lt(abs(log(as.data.frame(bf)$BF10 / expected)), .15)
  }
  fit <- .jeffreys_fit(brma, sei = d$se, cluster = d$g, prior_effect = prior("normal", list(0, 1)))
  for (parameter in c("tau", "tau2", "tau(between)")) {
    expect_no_error(suppressWarnings(prepare_plot(fit, "posterior", parameter = parameter, density_method = "qCMDE")))
  }
  quantities <- hypothesis_quantities(fit)
  expect_false(any(quantities$point_test[grepl("^tau", quantities$alias)]))
})

test_that("densities of the heterogeneity do not depend on the origin of the scale", {
  d <- .jeffreys_data()
  curve <- function(year) {
    fit <- .jeffreys_fit(brma, sei = d$se, scale = ~ year, data = data.frame(year = year), prior_effect = prior("normal", list(0, 1)),
                         prior_scale = prior("point", list(.01)), standardize_continuous_predictors = FALSE)
    prepare_plot(fit, "posterior", parameter = "tau", density_method = "qCMDE")$payload$curves
  }
  shifted <- curve(1:8)
  calendar <- curve(2001:2008)
  at <- seq(.05, .5, by = .05)
  height <- function(curve, x) stats::approx(curve$x, curve$y, x)$y
  size <- exp(-20)
  reference <- height(shifted, at)
  expect_lt(max(abs(height(calendar, at * size) * size - reference)), .1 * max(reference))
})

test_that("tests of ordered levels of the scale use the prior of the heterogeneity", {
  d <- .jeffreys_data()
  fit <- .jeffreys_fit(brma, sei = d$se, scale = ~ f, data = data.frame(f = factor(c(1, 2, 3, 1, 2, 3, 1, 2), ordered = TRUE)),
                       prior_effect = prior("normal", list(0, 1)), prior_scale = prior_ordered(prior("normal", list(0, 1)), allocation = list(alpha = c(2, 2))))
  bf <- function(method) as.data.frame(suppressWarnings(hypothesis(fit, "log_tau_f[2] - log_tau_f[1] = 0", density_method = method,
                                                                       density_control = if (method == "qCMDE") list(samples = 20))))$BF10
  expect_lt(abs(log(bf("qCMDE") / bf("KDE"))), .4)
})

test_that("parameters with improper priors cannot be tested", {
  d <- .jeffreys_data()
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  data <- data.frame(x = d$x, f = gl(2, 4))
  model <- function(...) .jeffreys_fit(..., sei = d$se, data = data, sample = 1000)
  fit <- model(brma, mods = ~ f + x, prior_effect = flat, prior_heterogeneity = scale,
               prior_mods = list(f = flat, x = prior("normal", list(0, 1))))
  for (test in c("mu = 0", "mu > 0", "mu > 0 vs mu < 0", "tau = 0", "tau > .1", "tau2 = 0", "mu_f[2] = 0")) {
    expect_error(hypothesis(fit, test), "improper", class = "BayesTools_prior_improper")
  }
  expect_error(hypothesis(marginal_means(fit), "mu_f[1] = 0"), class = "BayesTools_prior_improper")
  expect_no_error(suppressWarnings(hypothesis(fit, "mu_x = 0")))
  # a null prior would give an inclusion Bayes factor
  for (f in list(BMA, RoBMA)) {
    expect_error(model(f, prior_effect = flat), "null prior", class = "RoBMA_improper_prior")
    expect_error(model(f, prior_effect = prior("normal", list(0, 1)), prior_heterogeneity = scale), "null prior", class = "RoBMA_improper_prior")
    expect_error(model(f, mods = ~ x, prior_effect = prior("normal", list(0, 1)), prior_mods = flat), "null prior", class = "RoBMA_improper_prior")
  }
})

test_that("models with different improper priors cannot be compared", {
  d <- .jeffreys_data()
  model <- function(effect, heterogeneity, ...) {
    add_marglik(.jeffreys_fit(brma, sei = d$se, prior_effect = effect, prior_heterogeneity = heterogeneity, data = data.frame(x = d$x), sample = 1000, ...))
  }
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  zero <- prior("point", list(0))
  normal <- prior("normal", list(0, 1))
  fit <- model(flat, scale)
  others <- list(model(zero, scale), model(normal, scale), model(flat, zero), model(flat, prior("normal", list(0, .5), list(0, Inf))))
  for (other in others) {
    expect_error(bf(fit, other), "different improper priors", class = "BayesTools_improper_prior_mismatch")
    expect_error(bayes_factor(fit, other), class = "BayesTools_improper_prior_mismatch")
    expect_error(post_prob(fit, other), class = "BayesTools_improper_prior_mismatch")
    expect_error(BayesTools::bf(bridge_sampler(fit), bridge_sampler(other)), class = "BayesTools_improper_prior_mismatch")
  }
  # the constant cancels
  slope <- model(flat, scale, mods = ~ x, prior_mods = normal)
  expect_no_error(bf(fit, slope))
  expect_equal(sum(post_prob(fit, slope)), 1)
})

test_that("Bayes factors need flat moderators in the same units", {
  d <- .jeffreys_data()
  flat <- prior_jeffreys("location")
  fit <- function(x) add_marglik(.jeffreys_fit(brma, sei = d$se, mods = ~ x, data = data.frame(x = x), prior_effect = flat, prior_mods = flat,
                                               standardize_continuous_predictors = FALSE, sample = 1000))
  one <- fit(d$x)
  expect_error(bf(one, fit(10 * d$x)), class = "BayesTools_improper_prior_mismatch")
  expect_no_error(bf(one, fit(d$x)))
  two <- function(mods) add_marglik(.jeffreys_fit(brma, sei = d$se, mods = mods, data = data.frame(x = d$x, z = rep(0:1, 4)),
                                                  prior_effect = flat, prior_mods = flat, sample = 1000))
  expect_no_error(bf(two(~ x + z), two(~ z + x)))
})

test_that("the rank of correlated random effects does not depend on the units of their design", {
  data <- data.frame(year = rep(2001:2003, 3), id = gl(3, 3))
  request <- brma.mv(yi = c(.1, .3, .2, .4, .1, .5, .2, .3, .6), V = diag(.04, 9), data = data, random = ~ us(1 + year | id), measure = "GEN",
                     prior_unit_information_sd = 1, prior_heterogeneity = prior_jeffreys("scale"), sample = 100, burnin = 100, adapt = 100,
                     chains = 1, seed = 1, convergence_checks = NULL, silent = TRUE)
  expect_equal(.analysis(request)$mv$jeffreys_rank[2L], 6)
})
