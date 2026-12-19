# Model checks for the new independent packages. The historical script and its
# reviewed output remain available for release comparisons.
library(RoBMA)
data(Bem2011, package = "RoBMA")
set.seed(1)
d <- Bem2011
if (!requireNamespace("metafor", quietly = TRUE)) stop("Install metafor for the Bem comparisons.")
# Loading its namespace registers the external plot generics. Keep explicit
# package names wherever the two namespaces use the same terminology.
ml <- metafor::rma(yi = d, sei = se, data = Bem2011, method = "ML")
ml_selection <- metafor::selmodel(ml, type = "step", steps = .025)
ml_pet <- metafor::rma(yi = d, sei = se, data = Bem2011, mods = ~se, method = "ML")
ml_peese <- metafor::rma(yi = d, sei = se, data = Bem2011, mods = ~I(se^2), method = "ML")
print(lapply(list(Gaussian = ml, Selection = ml_selection, PET = ml_pet, PEESE = ml_peese), coef))
reversed <- d
reversed$d <- -d$d
fit_one <- function(constructor, data = d, ..., loo = FALSE, ml = FALSE) {
  fit <- constructor(yi = d, sei = se, data = data, measure = "SMD", seed = 1, ...)
  if (loo) fit <- add_loo(fit)
  if (ml) fit <- add_marglik(fit)
  fit
}
single <- list(
  Gaussian = fit_one(brma, loo = TRUE, ml = TRUE),
  Selection = fit_one(bselmodel, sample = 20000, loo = TRUE, ml = TRUE),
  PET = fit_one(bPET, sample = 20000, adapt = 5000, burnin = 5000, loo = TRUE, ml = TRUE),
  PEESE = fit_one(bPEESE, sample = 20000, adapt = 5000, burnin = 5000, loo = TRUE, ml = TRUE)
)
nulls <- c(-.25, 0, .25)
null_fits <- lapply(list(Selection = bselmodel, PET = bPET), function(constructor) {
  lapply(nulls, function(mu) fit_one(constructor, prior_effect = prior("spike", list(mu)), ml = TRUE))
})
set.seed(1)
ensemble <- list(
  BMA = fit_one(BMA, loo = TRUE),
  RoBMA = fit_one(RoBMA, adapt = 5000, burnin = 5000, sample = 20000, loo = TRUE),
  # The rewrite expresses an absent null branch with NULL.
  BMA_included = fit_one(BMA, prior_effect_null = NULL, loo = TRUE),
  RoBMA_included = fit_one(RoBMA, prior_effect_null = NULL, adapt = 5000,
                           burnin = 5000, sample = 20000, loo = TRUE)
)
reverse <- fit_one(RoBMA, data = reversed, effect_direction = "negative",
                   adapt = 5000, burnin = 5000, sample = 20000)

# Compare the point-null models against the unrestricted means.
set.seed(1)
point_test <- function(fit, mu, method, samples = NULL) {
  control <- if (!is.null(samples)) list(samples = samples)
  answer <- hypothesis(fit, paste0("mu = ", mu), density_method = method, density_control = control)
  c(BF10 = as.numeric(attr(answer, "raw_BF")), error_percent = answer$BF_error)
}
compare <- function(kind) {
  fit <- single[[kind]]
  cv <- function(x) 100 * BayesTools::bt_bridge_error_measures(bridge_sampler(x))[["cv"]]
  full_cv <- cv(fit)
  do.call(rbind, lapply(seq_along(nulls), function(i) {
    mu <- nulls[i]
    fixed <- null_fits[[kind]][[i]]
    message("Checking ", kind, " at ", mu)
    bridge <- bf(fit, fixed)$bf
    iwmde <- point_test(fit, mu, "IWMDE", Inf)
    qcmde <- point_test(fit, mu, "qCMDE", if (kind == "Selection") Inf)
    normal <- point_test(fit, mu, "normal")
    data.frame(mu = mu, bridge = bridge, full_cv = full_cv, null_cv = cv(fixed),
               IWMDE = iwmde[1], IWMDE_error = iwmde[2],
               qCMDE = qcmde[1], qCMDE_error = qcmde[2],
               normal = normal[1], normal_error = normal[2], row.names = NULL)
  }))
}
selection_bf <- compare("Selection")
pet_bf <- compare("PET")

# Integrate the Gaussian intercept first. A 256-point product quadrature
# on the two prior probability scales then averages over slope and tau.
if (!requireNamespace("statmod", quietly = TRUE)) stop("Install statmod for the PET reference.")
rule <- statmod::gauss.quad.prob(256L, dist = "uniform")
slope <- stats::qcauchy(.5 + rule$nodes / 2)
tau <- stats::qnorm(.5 + rule$nodes / 2, sd = sqrt(1/8))
evidence <- function(null, variance) {
  residual <- matrix(d$d - null, nrow(d), length(slope)) - outer(d$se, slope)
  likelihood <- vapply(tau, function(sd) {
    upper <- chol(diag(d$se^2 + sd^2) + variance)
    w <- forwardsolve(t(upper), residual)
    loglik <- -sum(log(diag(upper))) - .5 * (nrow(d) * log(2*pi) + colSums(w^2))
    sum(rule$weights * exp(loglik))
  }, numeric(1))
  sum(rule$weights * likelihood)
}
pet_bf$quadrature <- evidence(0, .5) / vapply(nulls, evidence, numeric(1), variance = 0)
stopifnot(all(is.finite(pet_bf$quadrature)), all(pet_bf$bridge > 0),
          all(is.finite(selection_bf$bridge)), all(selection_bf$bridge > 0))
# Independent selection evidence under the historical single-model defaults.
# Assume a positive-direction one-sided .025 cut, weight 1 above the cut,
# a Uniform(0,1) weight below it, a half-Normal SD sqrt(1/8) for tau
# and a Normal(0, sqrt(.5)) location prior except at the three fixed nulls.
# At fixed tau the unselected model is conjugate. Integrate the selection
# correction over its Gaussian conditional for mu using Gauss-Hermite.
# Gauss-Legendre integrates tau on its prior probability scale and omega
# as u^6, with the Jacobian 6*u^5 resolving the near-zero tail.
selection_reference <- function(order) {
  uniform <- statmod::gauss.quad.prob(order, dist = "uniform")
  normal <- statmod::gauss.quad.prob(order, dist = "normal")
  spread <- qnorm(.5 + uniform$nodes/2, sd = sqrt(1/8))
  omega <- uniform$nodes^6
  threshold <- qnorm(.975) * d$se
  count <- sum(d$d < threshold)
  log_weights <- log(uniform$weights) + log(6) + 5*log(uniform$nodes) + count*log(omega)
  log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
  integrate_location <- function(t) {
    sigma <- sqrt(d$se^2 + t^2)
    sd <- 1/sqrt(2 + sum(sigma^-2))
    center <- sd^2 * sum(d$d/sigma^2)
    marginal <- sum(dnorm(d$d, center, sigma, log = TRUE)) +
      dnorm(center, 0, sqrt(.5), log = TRUE) + log(sqrt(2*pi)*sd)
    mu <- c(nulls, center + sd * normal$nodes)
    terms <- matrix(log_weights, length(mu), length(omega), byrow = TRUE)
    for (j in seq_len(nrow(d))) {
      p <- pnorm(threshold[j], mu, sigma[j], lower.tail = FALSE)
      terms <- terms - log(p + outer(1-p, omega))
    }
    correction <- apply(terms, 1, log_sum)
    fixed <- seq_along(nulls)
    c(marginal + log_sum(correction[-fixed] + log(normal$weights)),
      correction[fixed] + vapply(nulls, function(m) sum(dnorm(d$d, m, sigma, log = TRUE)), 0))
  }
  values <- t(vapply(spread, integrate_location, numeric(length(nulls)+1L)))
  apply(values + log(uniform$weights), 2L, log_sum)
}
# Require absolute log evidences to agree between rules within 1e-5.
# Each bridge must agree with the finer rule within five estimated
# Monte Carlo standard errors on the log scale plus .001 numerical slack.
selection_logml <- selection_reference(144L)
selection_delta <- abs(selection_logml - selection_reference(96L))
selection_estimate <- c(logml(single$Selection), vapply(null_fits$Selection, logml, 0))
selection_error <- abs(selection_estimate - selection_logml)
selection_limit <- .001 + 5 * c(selection_bf$full_cv[1L], selection_bf$null_cv) / 100
selection_bf$quadrature <- exp(selection_logml[1L] - selection_logml[-1L])
stopifnot(all(selection_delta < 1e-5), all(selection_error < selection_limit))
print(selection_bf)
print(pet_bf)
# Allow five combined Monte Carlo standard errors on the log scale
# plus 0.001 for numerical integration. CVs are percentages.
pet_mcse <- sqrt(pet_bf$full_cv^2 + pet_bf$null_cv^2) / 100
stopifnot(all(abs(log(pet_bf$bridge / pet_bf$quadrature)) < 5 * pet_mcse + .001))
message("PET IWMDE error estimates are nominal. Importance weights can have infinite variance at small tau.")

# Model-averaged inference and the reversal check.
for (fit in c(single, ensemble)) print(as.data.frame(summary(fit)))
for (fit in ensemble[c("BMA","RoBMA")]) {
  print(as.data.frame(summary(fit, conditional = TRUE)))
  print(as.data.frame(summary_models(fit)))
  print(as.data.frame(summary_models(fit, type = "individual")))
}
print(post_prob(single$Gaussian, single$Selection, single$PET, single$PEESE))
print(loo_model_weights(single$Gaussian, single$Selection, single$PET, single$PEESE))
print(loo_model_weights(ensemble$BMA, ensemble$BMA_included, ensemble$RoBMA, ensemble$RoBMA_included))
standard <- ensemble$RoBMA
corrected <- coef(reverse)
corrected["mu"] <- -corrected["mu"]
print(data.frame(standard = coef(standard), reversed = corrected))
print(data.frame(standard = fitted(standard), reversed = -fitted(reverse)))
joint <- function(x) summary_models(x, type = "individual", include_mcmc_diagnostics = FALSE)$individual$post_prob
p <- joint(standard)
q <- joint(reverse)
stopifnot(length(p) == length(q), abs(sum(p) - 1) < 1e-10, abs(sum(q) - 1) < 1e-10)
print(data.frame(standard = p, reversed = q))
for (fit in ensemble[c("RoBMA","RoBMA_included")]) {
  print(hypothesis(fit, "mu = 0", density_method = "qCMDE", density_control = list(samples = 2000)))
}
for (fit in ensemble[c("BMA","BMA_included")]) {
  print(hypothesis(fit, "mu > 0.2 vs mu < 0.2"))
}
print(hypothesis(ensemble$BMA, "mu > 0.2 vs mu < 0.2", conditional = FALSE))

# Prepare the historical scatter, posterior and z panels before opening the device.
# All of these payloads can be saved and rendered in a separate process.
set.seed(1)
panels <- list()
for (kind in c("Gaussian", "Selection", "PET")) {
  message("Preparing ", kind, " posterior predictive displays")
  fit <- single[[kind]]
  panels[[paste(kind, "funnel")]] <- prepare_plot(fit, "funnel")
  panels[[paste(kind, "bfunnel")]] <- prepare_plot(fit, "bfunnel")
  panels[[paste(kind, "qqnorm")]] <- prepare_plot(fit, "qqnorm")
  if (kind != "Gaussian") {
    panels[[paste(kind, "adjusted")]] <- prepare_plot(fit, "funnel", sampling_bias = FALSE)
  }
}
panels$selection <- prepare_plot(single$Selection, "weightfunction")
panels$PET <- prepare_plot(single$PET, "pet_peese")
panels$PEESE <- prepare_plot(single$PEESE, "pet_peese", xlim = c(0, .2))
panels$matrix <- prepare_plot(standard, "models")
panels$members <- prepare_plot(standard, "models", "bias", component_view = "individual")
panels$averaged_weights <- prepare_plot(standard, "weightfunction")
panels$averaged_slope <- prepare_plot(standard, "pet_peese")
for (model in c("BMA", "RoBMA")) {
  fit <- ensemble[[model]]
  panels[[paste(model, "funnel")]] <- prepare_plot(fit, "funnel")
  panels[[paste(model, "qqnorm")]] <- prepare_plot(fit, "qqnorm")
}
stopifnot(identical(panels$matrix$payload$models, panels$members$payload$models))
plot_scenario <- function() {
  message("Rendering ", length(panels), " saved displays and z curves")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  restored <- unserialize(serialize(panels, NULL))
  for (name in names(restored)) {
    panel <- restored[[name]]
    args <- switch(name, PET = , averaged_slope = list(ylim = c(-1,5)), PEESE = list(ylim = c(-.5,1)),
                   matrix = list(legend = TRUE), list())
    do.call(draw_plot, c(list(panel), args))
    print(do.call(draw_plot, c(list(panel, "ggplot"), args)))
  }
  plot(p, q, xlim = c(0,.3), ylim = c(0,.3), pch = 16,
       xlab = "Standard", ylab = "Reversed direction")
  abline(0, 1, lty = 2)
  for (table in list(selection_bf, pet_bf)) {
    ids <- intersect(c("quadrature", "bridge", "IWMDE", "qCMDE", "normal"), names(table))
    matplot(table$mu, log(as.matrix(table[ids])), type = "b", xlab = "Point null", ylab = "log BF10")
    legend("top", legend = ids, col = seq_along(ids), lty = seq_along(ids), bty = "n")
  }
  hist(as_zplot(single$Selection), from = -4)
  lines(as_zplot(single$Gaussian))
  lines(as_zplot(single$Selection), col = "blue")
  lines(as_zplot(single$PET), col = "red")
  hist(as_zplot(standard), from = -4)
  lines(as_zplot(ensemble$BMA))
  lines(as_zplot(standard), col = "blue")
}
plot_scenario()

plot_densities <- function() {
  message("Comparing posterior density estimators for single models and mixtures")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(1)
  plot(single$Gaussian, "mu", prior = TRUE, ylim = c(0,12.5), xlim = c(-.5,.5))
  lines(single$Gaussian, "mu", density_method = "IWMDE", lty = 2)
  lines(single$Selection, "mu", col = "blue")
  # This model can fail the curve precision check at the historical default.
  # Keep the original request and report the rejected estimates explicitly.
  tryCatch(
    lines(single$Selection, "mu", density_method = "IWMDE", lty = 2, col = "blue"),
    RoBMA_density_plot_error = function(e) {
      d <- e$diagnostics
      if (!is.data.frame(d) || !nrow(d) || !all(d$density_method == "IWMDE")) stop(e)
      print(d[, c("evaluation_value", "evaluated_rows", "ordinate", "relative_mcse",
                  "ess", "max_weight_share", "target_met")])
      warning("Selection IWMDE overlay rejected at the original budget. ", conditionMessage(e),
              call. = FALSE)
    }
  )
  lines(single$PET, "mu", col = "red")
  lines(single$PET, "mu", density_method = "qCMDE", lty = 2, col = "red",
        density_control = list(samples = 2000))
  plot(ensemble$BMA, "mu", prior = TRUE, conditional = TRUE, ylim = c(0,12.5), xlim = c(-.5,.5))
  lines(ensemble$BMA, "mu", density_method = "IWMDE", conditional = TRUE, lty = 2)
  lines(ensemble$BMA_included, "mu", density_method = "IWMDE", lty = 3)
  lines(standard, "mu", conditional = TRUE, col = "blue")
  lines(ensemble$RoBMA_included, "mu", density_method = "qCMDE", lty = 3, col = "blue",
        density_control = list(samples = 3000))
  # Declare the shared probability scale on each layer. This keeps the
  # spike heights comparable after serializing and reloading the panels.
  plot(ensemble$BMA, "mu", prior = TRUE, xlim = c(-.5,.5), ylim = c(0,12.5), ylim2 = c(0,1))
  lines(ensemble$BMA, "mu", density_method = "qCMDE", lty = 2,
        ylim = c(0,12.5), ylim2 = c(0,1))
  lines(standard, "mu", col = "blue", ylim = c(0,12.5), ylim2 = c(0,1))
  lines(standard, "mu", density_method = "qCMDE", density_control = list(samples = 2000),
        lty = 2, col = "blue", ylim = c(0,12.5), ylim2 = c(0,1))
}
plot_densities()
