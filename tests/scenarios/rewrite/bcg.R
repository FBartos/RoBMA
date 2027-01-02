library(RoBMA)
set.seed(1)
data(dat.bcg, package = "metadat")
dat <- metafor::escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
simple <- brma(yi = yi, vi = vi, data = dat, measure = "RR", seed = 1)
simple <- add_marglik(add_loo(simple))
selected <- bselmodel(yi, vi, data = dat, measure = "RR", effect_direction = "negative",
                      steps = .025, seed = 1)
exempt <- bselmodel(yi, vi, data = dat, measure = "RR", effect_direction = "negative",
                    steps = .025, bias_exempt = year >= 1975, seed = 1)
stopifnot(is.finite(logml(simple)), inherits(loo(simple), "loo"))
for (fit in list(simple, selected, exempt)) {
  ll <- log_lik(fit)
  stopifnot(identical(dim(ll), c(15000L, 13L)), all(is.finite(ll)))
  print(as.data.frame(summary(fit)))
}
draws <- as.matrix(as_draws_matrix(exempt))
for (i in which(dat$year >= 1975)) {
  expected <- dnorm(dat$yi[i], draws[, "mu"], sqrt(draws[, "tau"]^2 + dat$vi[i]), log = TRUE)
  stopifnot(max(abs(log_lik(exempt)[, i] - expected)) < 1e-5)
}
for (fit in list(selected, exempt)) {
  data <- prepare_plot(fit, "weightfunction")
  stopifnot(inherits(draw_plot(data, "ggplot"), "ggplot"))
}

# Reconstruct the step-selection likelihood on both sides of the reporting
# cutoff. All trials stay in the fit, including the hypothetical exemptions.
selection_ml <- metafor::rma(yi, vi, data = dat, method = "ML")
eligible_ml <- metafor::selmodel(selection_ml, type = "stepfun", steps = .025,
                                alternative = "less", decreasing = TRUE)
exempt_ml <- metafor::selmodel(selection_ml, type = "stepfun", steps = .025,
                              alternative = "less", decreasing = TRUE, subset = year < 1975)
selection_result <- function(fit, reference, eligible) {
  x <- as.matrix(as_draws_matrix(fit))
  theta <- x[, "mu"]
  omega <- x[, "omega[2]"]
  expected <- matrix(0, nrow(x), nrow(dat))
  for (i in seq_len(nrow(dat))) {
    sd <- sqrt(x[, "tau"]^2 + dat$vi[i])
    expected[, i] <- dnorm(dat$yi[i], theta, sd, log = TRUE)
    if (eligible[i]) {
      threshold <- qnorm(.025) * sqrt(dat$vi[i])
      mass <- pnorm(threshold, theta, sd)
      observed <- if (dat$yi[i] <= threshold) 1 else omega
      expected[, i] <- expected[, i] + log(observed) - log(mass + omega * (1 - mass))
    }
  }
  stopifnot(max(abs(log_lik(fit) - expected)) < 1e-5)
  data.frame(engine = c("RoBMA", "metafor"), mu = c(mean(theta), reference$b[1L]),
             lower = c(quantile(theta, .025), reference$ci.lb[1L]),
             upper = c(quantile(theta, .975), reference$ci.ub[1L]),
             tau = c(mean(x[, "tau"]), sqrt(reference$tau2)),
             omega = c(mean(omega), reference$delta[2L]), row.names = NULL)
}
print(selection_result(selected, eligible_ml, rep(TRUE, nrow(dat))))
print(selection_result(exempt, exempt_ml, dat$year < 1975))

# Compare the negative PET offset with the same signed ML covariate.
# Exempt studies retain their sampling variance but receive no PET shift.
print_prior(simple)
print(summary_heterogeneity(simple))
print(interpret(simple))
baseline <- metafor::rma(yi, vi, data = dat, method = "REML")
pet <- bPET(yi, vi, data = dat, measure = "RR", effect_direction = "negative", seed = 1)
pet_exempt <- bPET(yi, vi, data = dat, measure = "RR", effect_direction = "negative",
                   bias_exempt = year >= 1975, seed = 1)
pet_results <- lapply(c("all", "exempt"), function(policy) {
  eligible <- if (policy == "all") rep(TRUE, nrow(dat)) else dat$year < 1975
  offset <- -sqrt(dat$vi) * eligible
  reference <- metafor::rma(yi, vi, mods = ~offset, data = dat, method = "ML")
  fit <- if (policy == "all") pet else pet_exempt
  samples <- as.matrix(as_draws_matrix(fit))
  eta <- as.numeric(samples[, "mu"]) + outer(as.numeric(samples[, "PET"]), offset)
  sd <- sqrt(outer(as.numeric(samples[, "tau"])^2, dat$vi, "+"))
  expected <- matrix(dnorm(rep(dat$yi, each = nrow(samples)), eta, sd, log = TRUE), nrow(samples))
  stopifnot(max(abs(log_lik(fit) - expected)) < 1e-5)
  data.frame(policy, parameter = c("mu", "PET", "tau"),
             RoBMA = colMeans(samples[, c("mu", "PET", "tau")]),
             metafor = c(coef(reference), sqrt(reference$tau2)), row.names = NULL)
})
print(do.call(rbind, pet_results))

# Integer powers replicate each trial's likelihood contribution exactly.
# The separate custom weights in metafor have different semantics.
powers <- rep(1L, nrow(dat))
powers[c(4, 8, 12)] <- c(3L, 10L, 4L)
copies <- dat[rep(seq_len(nrow(dat)), powers), ]
weighted <- brma(yi = yi, vi = vi, weights = powers, data = dat, measure = "RR", seed = 3)
weighted <- add_loo(weighted)
duplicated_fit <- brma(yi = yi, vi = vi, data = copies, measure = "RR", seed = 4)
weighted_ml <- metafor::rma(yi, vi, weights = powers, data = dat, method = "REML")
duplicated_ml <- metafor::rma(yi, vi, data = copies, method = "REML")
estimate <- function(fit) {
  if (inherits(fit, "brma")) return(colMeans(as.matrix(as_draws_matrix(fit))[, c("mu", "tau")]))
  c(mu = unname(coef(fit)), tau = sqrt(fit$tau2))
}
print(rbind(simple = estimate(simple), weighted = estimate(weighted), duplicated = estimate(duplicated_fit),
            metafor = estimate(baseline), metafor_weighted = estimate(weighted_ml),
            metafor_duplicated = estimate(duplicated_ml)))
samples <- as.matrix(as_draws_matrix(weighted))
expected <- matrix(dnorm(rep(dat$yi, each = nrow(samples)), as.numeric(samples[, "mu"]),
                         sqrt(outer(as.numeric(samples[, "tau"])^2, dat$vi, "+")), log = TRUE),
                   nrow(samples))
stopifnot(max(abs(log_lik(weighted) - sweep(expected, 2L, powers, "*"))) < 1e-5,
          max(abs(estimate(weighted) - estimate(duplicated_fit))) < .025)
diagnostics <- function(fit, reference) {
  bayes <- stats::influence(fit)$inf
  frequentist <- metafor::influence.rma.uni(reference)$inf
  metrics <- c("rstudent", "dffits", "cook.d", "cov.r", "hat")
  stopifnot(all(metrics %in% names(bayes)), length(bayes$hat) == nrow(dat))
  out <- data.frame(study = dat$trial, residual = residuals(fit), rstandard = rstandard(fit)$z)
  for (metric in metrics) {
    out[[metric]] <- bayes[[metric]]
    out[[paste0("ML_", metric)]] <- frequentist[[metric]]
  }
  out
}
diagnostic_data <- list(simple = diagnostics(simple, baseline),
                        weighted = diagnostics(weighted, weighted_ml))
print(diagnostic_data)

# Fit both point-null and directional comparisons. The same null model
# serves both methods of estimating a Bayes factor at zero.
point <- function(value) prior("point", list(value))
refit <- function(...) add_marglik(add_loo(brma(yi = yi, vi = vi, data = dat, measure = "RR", ...)))
set.seed(1)
mu0 <- c(-1, -.5, 0, .5)
mu_null <- lapply(mu0, function(x) refit(prior_effect = point(x)))
set.seed(1)
tau0 <- c(0, .25, .5)
tau_null <- lapply(tau0, function(x) refit(prior_heterogeneity = point(x)))
compare_ordinates <- function(fit, statements, bridge, standardized = FALSE) {
  results <- data.frame(hypothesis = statements, bridge = as.numeric(bridge))
  for (method in c("qCMDE", "IWMDE", "normal")) {
    h <- hypothesis(fit, statements, density_method = method, standardized_coefficients = standardized)
    results[[method]] <- log(h$BF10)
  }
  print(results)
  invisible(results)
}
compare_ordinates(simple, paste("mu =", mu0), logml(simple) - vapply(mu_null, logml, 0))
compare_ordinates(simple, paste("tau =", tau0), logml(simple) - vapply(tau_null, logml, 0))
directions <- function(fit, key, threshold, minus, plus, null, standardized = FALSE) {
  left <- paste(key, "<", threshold)
  right <- paste(key, ">", threshold)
  zero <- paste(key, "= 0")
  statements <- c(paste(left, "vs", zero), paste(right, "vs", zero), paste(left, "vs", right))
  evidence <- c(bf(minus, null, log = TRUE)$bf, bf(plus, null, log = TRUE)$bf,
                bf(minus, plus, log = TRUE)$bf)
  compare_ordinates(fit, statements, evidence, standardized)
}
set.seed(1)
negative <- refit(prior_effect = prior("normal", list(0, 1), list(-Inf, -.5)))
positive <- refit(prior_effect = prior("normal", list(0, 1), list(-.5, Inf)))
effect_null <- refit(prior_effect = point(0))
directions(simple, "mu", -.5, negative, positive, effect_null)

# The fully fixed model has no integration error, and the remaining
# fixed-effect fit has an analytic Gaussian marginal likelihood.
fixed <- refit(prior_heterogeneity = point(0), seed = 1)
fixed_null <- refit(prior_effect = point(0), prior_heterogeneity = point(0), seed = 1)
precision <- 1 + sum(1 / dat$vi)
analytic <- .5 * (sum(dat$yi / dat$vi)^2 / precision - log(precision))
stopifnot(abs(logml(fixed_null) - sum(dnorm(dat$yi, 0, sqrt(dat$vi), log = TRUE))) < 1e-5,
          abs(bf(fixed, fixed_null, log = TRUE)$bf - analytic) < .02)
print(c(bridge = logml(fixed) - logml(fixed_null), analytic = analytic))
for (model in list(fixed, fixed_null)) print(as.data.frame(summary(model)))

# The symmetric nonlocal moment prior has modes at -0.5 and +0.5.
moment <- refit(seed = 1, prior_effect = prior("moment", list(-.5)))
print_prior(moment)
print(as.data.frame(summary(moment)))
# Integrate the Gaussian coefficient analytically, reweighting its
# conditional second moment by the variance of the Gaussian kernel.
moment_integrand <- function(tau) {
  variance <- .5^2 / 2
  v <- tau^2 + dat$vi
  precision <- 1 / variance + sum(1 / v)
  mean <- sum(dat$yi / v) / precision
  normal_logml <- sum(dnorm(dat$yi, 0, sqrt(v), log = TRUE)) -
    .5 * log(variance * precision) + .5 * precision * mean^2
  exp(normal_logml) * (1 / precision + mean^2) / variance * 2 * dnorm(tau, 0, .5)
}
integral <- integrate(function(tau) vapply(tau, moment_integrand, 0), 0, Inf,
                      rel.tol = 1e-8, abs.tol = 1e-18)
print(c(logml_moment = logml(moment), quadrature = log(integral$value)))
stopifnot(abs(logml(moment) - log(integral$value)) < .05)
for (key in c("mu", "tau")) {
  for (method in c("KDE", "IWMDE", "qCMDE")) {
    panel <- prepare_plot(moment, "posterior", key, prior = TRUE, density_method = method)
    stopifnot(inherits(draw_plot(panel, "ggplot"), "ggplot"))
  }
}

# How much does allocation method modify the latitude association?
# Compare direct predictions and deletion diagnostics with REML.
set.seed(1)
categorical <- refit(mods = ~alloc, seed = 2)
category_ml <- metafor::rma(yi, vi, mods = ~alloc, data = dat, method = "REML")
print_prior(categorical)
print(interpret(categorical))
print(summary_heterogeneity(categorical))
margins <- marginal_means(categorical)
print(summary(margins))
print(summary(marginal_means(categorical, bf = TRUE)))
print(diagnostics(categorical, category_ml))
set.seed(1)
category_null <- refit(mods = ~alloc, prior_mods = point(0))
without_category <- refit()
log_ratio <- bf(category_null, without_category, log = TRUE)$bf
stopifnot(abs(log_ratio) < .05)
print(c(log_BF_identical_nulls = log_ratio))
for (method in c("qCMDE", "IWMDE")) {
  comparisons <- c("alloc[random] < 0 vs alloc[random] = 0", "alloc[random] < 0 vs alloc[random] > 0",
                   "alloc[random] < alloc[systematic] vs alloc[random] = alloc[systematic]",
                   "alloc[random] - alloc[systematic] < 0 vs alloc[random] - alloc[systematic] = 0")
  tests <- hypothesis(categorical, comparisons, density_method = method)
  print(tests)
  stopifnot(abs(log(tests$BF10[3] / tests$BF10[4])) < 1e-5)
}

set.seed(1)
latitude <- refit(mods = ~ablat, seed = 2)
latitude_ml <- metafor::rma(yi, vi, mods = ~ablat, data = dat, method = "REML")
original <- summary(latitude)$estimates_mods
standardized <- summary(latitude, standardized_coefficients = TRUE)$estimates_mods
stopifnot(abs(original["ablat", "Mean"] * sd(dat$ablat) - standardized["ablat", "Mean"]) < 1e-5)
print(cbind(RoBMA = original[, "Mean"], metafor = coef(latitude_ml)))
set.seed(1)
below <- refit(mods = ~ablat, prior_mods = prior("normal", list(0, .5), list(-Inf, -.25)))
above <- refit(mods = ~ablat, prior_mods = prior("normal", list(0, .5), list(-.25, Inf)))
slope_null <- refit(mods = ~ablat, prior_mods = point(0))
directions(latitude, "ablat", -.25, below, above, slope_null, standardized = TRUE)
directions(latitude, "ablat", -.01730933, below, above, slope_null)

interaction_fit <- refit(mods = ~alloc * ablat, seed = 2)
interaction_ml <- metafor::rma(yi, vi, mods = ~alloc * ablat, data = dat, method = "REML")
print(summary(interaction_fit))
print(summary(marginal_means(interaction_fit)))
for (method in c("qCMDE", "IWMDE")) {
  contrasts <- c("alloc:ablat[random] < 0", "alloc:ablat[random] = 0",
                 "alloc:ablat[random] < alloc:ablat[systematic]")
  print(hypothesis(interaction_fit, contrasts, density_method = method))
}
newdata <- expand.grid(alloc = levels(factor(dat$alloc)), ablat = c(15,35,55), KEEP.OUT.ATTRS = FALSE)
newmods <- model.matrix(~alloc * ablat, newdata)[, -1L, drop = FALSE]
predictions <- as.matrix(predict(interaction_fit, newdata = newdata, type = "terms"))
print(data.frame(newdata, RoBMA = colMeans(predictions),
                 metafor = predict(interaction_ml, newmods = newmods)$pred))
# The fitted interaction is on standardized latitude. Verify the joint
# projection directly from the public draw matrix.
grid <- newdata
grid$ablat <- (grid$ablat - mean(dat$ablat)) / sd(dat$ablat)
X <- model.matrix(~alloc * ablat, grid)
coordinates <- c("mu_intercept", "mu_alloc[random]", "mu_alloc[systematic]", "mu_ablat",
                 "mu_alloc[random]:ablat", "mu_alloc[systematic]:ablat")
slopes <- as.matrix(as_draws_matrix(interaction_fit, standardized_coefficients = TRUE))[, coordinates]
stopifnot(max(abs(predictions - slopes %*% t(X))) < 1e-5)
scaled_data <- dat
scaled_data$ablat <- as.numeric(scale(dat$ablat))
scaled_ml <- metafor::rma(yi, vi, mods = ~alloc * ablat, data = scaled_data, method = "REML")
ml_vif <- metafor::vif(scaled_ml, btt = list(alloc = 2:3, ablat = 4, interaction = 5:6))$vif
bayes_vif <- vif(interaction_fit, posterior_correlation = FALSE)$vif
print(data.frame(term = bayes_vif$term, RoBMA = bayes_vif[["GVIF^(1/(2*df))"]],
                 metafor = unname(vapply(ml_vif, function(x) x$sif, 0))))
interaction_diagnostics <- diagnostics(interaction_fit, interaction_ml)
print(interaction_diagnostics)
print(dfbetas(interaction_fit))

set.seed(1)
dat$alloc_ord <- ordered(dat$alloc, levels = c("systematic", "alternate", "random"))
ordered_fit <- refit(mods = ~alloc_ord, prior_mods = list(alloc_ord = prior_ordered(prior("normal", list(0,.5)))))
print(summary(ordered_fit))
print(bf(ordered_fit, categorical))
ordered_draws <- as.matrix(as_draws_matrix(ordered_fit, coefficient_coding = "raw"))
ordered_grid <- data.frame(alloc_ord = levels(dat$alloc_ord))
level_draws <- as.matrix(predict(ordered_fit, ordered_grid, type = "terms"))
total <- as.numeric(ordered_draws[, "mu_alloc_ord{total}"])
share <- as.numeric(ordered_draws[, "mu_alloc_ord[share: alternate]"])
stopifnot(max(abs(level_draws[,3L] - level_draws[,1L] - total)) < 1e-5,
          max(abs(level_draws[,2L] - level_draws[,1L] - total * share)) < 1e-5)

# Keep the numerical plot requests for interactive use and serialized replay.
bcg_panels <- list(
  prior = prepare_plot(simple, "prior", "mu"),
  posterior = prepare_plot(simple, "posterior", "tau", prior = TRUE),
  trace = prepare_plot(simple, "diagnostic", "mu", type = "trace"),
  autocorrelation = prepare_plot(simple, "diagnostic", "tau", type = "autocorrelation"),
  radial = prepare_plot(simple, "radial"),
  funnel = prepare_plot(simple, "funnel"),
  quantiles = prepare_plot(simple, "qqnorm"),
  forest = prepare_plot(simple, "forest"),
  pet = prepare_plot(pet_exempt, "pet_peese"),
  latitude = prepare_plot(latitude, "regplot", mod = "ablat"),
  allocation = prepare_plot(margins, "marginal_means", "alloc")
)
for (panel in bcg_panels) stopifnot(inherits(draw_plot(panel, "ggplot"), "ggplot"))

# The BCG GLMM fixtures fit the actual arm counts, on the log odds ratio
# scale. Keep their standard-profile settings and the long, thinned
# inclusion run, separate from the log risk ratio models above.
fit_binomial <- function(model) {
  switch(model,
    simple = brma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg,
      measure = "OR", chains = 3, sample = 1500, burnin = 500, adapt = 500, seed = 1, silent = TRUE),
    regression = brma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg,
      measure = "OR", mods = ~alloc, chains = 3, sample = 1500, burnin = 500, adapt = 500,
      seed = 1, silent = TRUE),
    scale = brma.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg,
      measure = "OR", cluster = alloc, scale = ~year, chains = 2, sample = 1000, burnin = 500,
      adapt = 500, seed = 1, silent = TRUE),
    averaged = BMA.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg,
      measure = "OR", chains = 3, sample = 1000, burnin = 50, adapt = 50, thin = 160,
      seed = 1, silent = TRUE),
    custom = BMA.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR",
      prior_effect = prior("normal", list(0, 1)), prior_effect_null = prior("point", list(0)),
      prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), prior_heterogeneity_null = NULL,
      chains = 2, sample = 1000, burnin = 500, adapt = 500, seed = 1, silent = TRUE),
    both = BMA.glmm(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, measure = "OR",
      mods = ~year, scale = ~year, cluster = alloc,
      prior_effect = prior("normal", list(0, 1)), prior_effect_null = prior("point", list(0)),
      prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), prior_heterogeneity_null = NULL,
      chains = 2, sample = 1000, burnin = 500, adapt = 500, seed = 1, silent = TRUE)
  )
}

count_models <- c("simple", "regression", "scale", "custom", "both", "averaged")
binomial <- list()
for (model in count_models) {
  fit <- fit_binomial(model)
  single <- model %in% c("simple", "regression", "scale")
  if (single) {
    fit <- add_marglik(fit)
    stopifnot(is.finite(logml(fit)))
  }
  fit <- add_loo(fit)
  stopifnot(nrow(loo(fit)$pointwise) == nrow(dat.bcg))
  # A year-zero intercept is a long extrapolation. Report the scale at
  # average study year and per SD, and keep the original diagnostics.
  cat("\nBinomial", model, "\n")
  print(as.data.frame(summary(fit, standardized_coefficients = TRUE)))
  print(loo(fit)$estimates)
  if (!single) print(as.data.frame(summary_models(fit, type = "individual")))
  binomial[[model]] <- fit
}

# Treatment coding produces the same observed log odds ratios in both
# engines. Residuals differ only through the fitted group locations.
ml_binomial <- metafor::rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos,
                                 di = cneg, data = dat.bcg, model = "UM.FS")
ml_regression <- metafor::rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos,
                                   di = cneg, data = dat.bcg, mods = ~alloc, model = "UM.FS")
observed <- with(dat.bcg, log(tpos * cneg / (tneg * cpos)))
X <- model.matrix(~alloc, dat.bcg)
group_draws <- as.matrix(as_draws_matrix(binomial$regression))[, c("mu_intercept", "mu_alloc[random]", "mu_alloc[systematic]")]
predicted <- as.vector(X %*% colMeans(group_draws))
stopifnot(max(abs(residuals(binomial$regression) - (observed - predicted))) < 1e-5,
          max(abs(as.numeric(ml_regression$yi) - observed)) < 1e-5)
print(data.frame(trial = dat.bcg$trial, observed, RoBMA = predicted,
                 metafor = as.vector(X %*% coef(ml_regression))))
print(data.frame(RoBMA = estimate(binomial$simple), metafor = estimate(ml_binomial)))
print(c(log_BF_allocation = bf(binomial$regression, binomial$simple, log = TRUE)$bf))

# Reconstruct the fitted log-SD predictor for both clustered scale models.
for (fit in list(binomial$scale, binomial$both)) {
  x <- as.matrix(as_draws_matrix(fit, standardized_coefficients = TRUE))
  year <- as.numeric(scale(dat.bcg$year))
  scales <- exp(as.numeric(x[, "log_tau_intercept"]) + outer(as.numeric(x[, "log_tau_year"]), year))
  reported <- as.matrix(predict(fit, type = "terms.scale"))
  stopifnot(max(abs(reported - scales)) < 1e-5, all(is.finite(scales)), all(scales > 0))
  print(data.frame(year = dat.bcg$year, mean_SD = colMeans(scales)))
}
print_prior(binomial$custom)
stopifnot(!"tau_indicator" %in% colnames(as_draws_matrix(binomial$custom)))
indicator <- as_draws_array(binomial$averaged)[,, "mu_indicator", drop = FALSE]
visits <- apply(indicator == 1, 2L, sum)
print(data.frame(chain = seq_along(visits), null_draws = visits))
stopifnot(all(visits > 0L))
averaged_summary <- as.data.frame(summary(binomial$averaged))
mu_rhat <- averaged_summary$R_hat[averaged_summary$component == "common" & averaged_summary$parameter == "mu"]
stopifnot(length(mu_rhat) == 1L, is.finite(mu_rhat), mu_rhat < 1.05)
