# Location and log-SD regressions, retaining all original study and MCMC settings.
library(RoBMA)
set.seed(1)
data("dat.bangertdrowns2004", package = "metadat")
dat <- dat.bangertdrowns2004
dat$ni100 <- dat$ni / 100
reference <- list(
  simple = metafor::rma(yi, vi, data = dat),
  location = metafor::rma(yi, vi, mods = ~ni100, data = dat),
  scale = metafor::rma(yi, vi, scale = ~ni100, data = dat),
  both = metafor::rma(yi, vi, mods = ~ni100, scale = ~ni100, data = dat)
)
fits <- list(
  simple = brma(yi = yi, vi = vi, data = dat, measure = "SMD", seed = 1),
  location = brma(yi = yi, vi = vi, mods = ~ni100, data = dat, measure = "SMD", seed = 1),
  scale = brma(yi = yi, vi = vi, scale = ~ni100, data = dat, measure = "SMD", seed = 1),
  both = brma(yi = yi, vi = vi, mods = ~ni100, scale = ~ni100, data = dat, measure = "SMD", seed = 1)
)
for (key in names(fits)) {
  fit <- add_marglik(add_loo(fits[[key]]))
  fits[[key]] <- fit
  print(as.data.frame(summary(fit)))
  mu <- as.matrix(predict(fit, type = "terms"))
  tau <- as.matrix(predict(fit, type = "scale"))
  pooled <- as.numeric(pooled_heterogeneity(fit))
  stopifnot(identical(dim(mu), c(15000L, nrow(dat))), identical(dim(mu), dim(tau)),
            max(abs(as.numeric(pooled_effect(fit)) - rowMeans(mu))) < 1e-5,
            max(abs(pooled - rowMeans(tau))) < 1e-5, is.finite(logml(fit)))
  expected <- stats::dnorm(rep(dat$yi, each = nrow(mu)), mu,
                           sqrt(sweep(tau^2, 2L, dat$vi, "+")), log = TRUE)
  stopifnot(max(abs(log_lik(fit) - expected)) < 1e-5)
  baseline <- stats::fitted(reference[[key]])
  if (is.list(baseline)) baseline <- baseline$location
  print(data.frame(model = key, metafor_location = mean(baseline),
                   fitted_location = mean(mu), pooled_tau = mean(pooled)))
}
print(post_prob(fits$simple, fits$location, fits$scale, fits$both))
print(loo_model_weights(fits$simple, fits$location, fits$scale, fits$both))
print(c(scale = bf(fits$scale, fits$simple)$bf,
        scale_given_location = bf(fits$both, fits$location)$bf,
        location_given_scale = bf(fits$both, fits$scale)$bf))

# Both sets use one row per estimate. The Bayesian deletion moments and
# metafor refits are different estimators, so report rather than equate them.
diag_fit <- stats::influence(fits$location)
diag_ref <- metafor::influence.rma.uni(reference$location)
observed <- cbind(residual = stats::residuals(fits$location),
                  rstandard = stats::rstandard(fits$location)$z, diag_fit$inf)
target <- c(list(residual = stats::residuals(reference$location),
                 rstandard = stats::rstandard(reference$location)$z), unclass(diag_ref$inf))
metrics <- c("residual", "rstandard", "rstudent", "dffits", "cook.d", "cov.r", "hat")
print(data.frame(metric = metrics, correlation = vapply(metrics, function(id) {
  stats::cor(observed[[id]], target[[id]])
}, numeric(1L))))
dfb_ref <- stats::dfbetas(reference$location)
print(data.frame(coefficient = names(diag_fit$dfbs), correlation = vapply(seq_len(ncol(diag_fit$dfbs)), function(j) {
  stats::cor(diag_fit$dfbs[[j]], dfb_ref[[j]])
}, numeric(1L))))
stopifnot(abs(sum(observed$hat) - 2) < 1e-5)

averaged <- BMA(yi = yi, vi = vi, mods = ~ni100, scale = ~ni100, data = dat, measure = "SMD", seed = 1)
averaged <- add_loo(averaged)
print(as.data.frame(summary_models(averaged, type = "individual")))
newdata <- data.frame(ni100 = c(.5, 1, 2), vi = c(.01,.04,.09))
grid <- stats::predict(reference$both, newmods = newdata$ni100, newscale = newdata$ni100)
scale_grid <- stats::predict(reference$both, newscale = newdata$ni100)
print(data.frame(ni100 = newdata$ni100, metafor = grid$pred,
                 location = colMeans(predict(fits$both, newdata, type = "terms")),
                 averaged = colMeans(predict(averaged, newdata, type = "terms")),
                 metafor_tau = sqrt(exp(scale_grid$pred)),
                 tau = colMeans(predict(fits$both, newdata, type = "scale")),
                 averaged_tau = colMeans(predict(averaged, newdata, type = "scale"))))
fixed <- as.matrix(predict(fits$both, type = "terms"))
deviations <- as.matrix(ranef(fits$both))
shrunken <- as.matrix(blup(fits$both))
stopifnot(max(abs(fixed + deviations - shrunken)) < 1e-5)
print(c(location = cor(colMeans(fixed), fitted(reference$both)$location),
        blup = cor(colMeans(shrunken), metafor::blup(reference$both)$pred),
        random = cor(colMeans(deviations), metafor::ranef(reference$both)$pred)))
