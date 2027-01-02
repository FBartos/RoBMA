# Niel-Weise paired Poisson incidence rates. Keep the three original fits.
library(RoBMA)
set.seed(1)
data("dat.nielweise2008", package = "metadat")
dat <- dat.nielweise2008
dat$label <- paste0(dat$study, ". ", dat$authors)
reference <- metafor::rma.glmm(measure = "IRR", x1i = x1i, t1i = t1i,
                               x2i = x2i, t2i = t2i, slab = label, data = dat, model = "UM.FS")
fit <- brma.glmm(x1i = x1i, t1i = t1i, x2i = x2i, t2i = t2i, slab = label,
                 data = dat, measure = "IRR", seed = 1, silent = TRUE)
fit <- add_marglik(add_loo(fit))
null <- brma.glmm(x1i = x1i, t1i = t1i, x2i = x2i, t2i = t2i, slab = label,
                  data = dat, prior_effect = NULL, measure = "IRR", seed = 1, silent = TRUE)
null <- add_marglik(add_loo(null))
averaged <- BMA.glmm(x1i = x1i, t1i = t1i, x2i = x2i, t2i = t2i, slab = label,
                     data = dat, measure = "IRR", seed = 1, silent = TRUE)
averaged <- add_loo(averaged)

# Conditional on the log rate ratio, the event total is Poisson and the
# arm count is Binomial. Integrating out the baseline with lambda = total
# expected events gives a Gamma(total, 1) integral divided by the total.
midpoint <- log(sum(dat$x1i + dat$x2i) / sum(dat$t1i + dat$t2i))
oracle <- function(i, mu, tau) {
  count <- dat$x1i[i] + dat$x2i[i]
  stopifnot(count > 0)
  joint <- function(z) {
    theta <- mu + tau * z
    p <- plogis(theta + log(dat$t1i[i] / dat$t2i[i]))
    log_exposure <- if (theta >= 0) {
      theta / 2 + log(dat$t1i[i] + dat$t2i[i] * exp(-theta))
    } else {
      -theta / 2 + log(dat$t2i[i] + dat$t1i[i] * exp(theta))
    }
    prior_integral <- integrate(function(lambda) {
      dgamma(lambda, count, 1) * dnorm(log(lambda) - log_exposure, midpoint, 1)
    }, 0, Inf, rel.tol = 1e-8, abs.tol = 1e-14)$value
    dnorm(z) * dbinom(dat$x1i[i], count, p) * prior_integral / count
  }
  log(integrate(function(z) vapply(z, joint, numeric(1L)), -Inf, Inf,
                rel.tol = 1e-7, abs.tol = 1e-14)$value)
}
samples <- as.data.frame(as_draws_matrix(fit))
check <- data.frame(draw = c(1L, 7096L, 15000L), study = c(5L, 1L, 7L))
check$reference <- vapply(seq_len(nrow(check)), function(i) {
  s <- check$draw[i]
  oracle(check$study[i], samples[s, "mu"], samples[s, "tau"])
}, numeric(1L))
check$observed <- log_lik(fit)[cbind(check$draw, check$study)]
print(check)
stopifnot(max(abs(check$observed - check$reference)) < 1e-5)

for (model in list(fit, null, averaged)) {
  ll <- log_lik(model)
  stopifnot(identical(dim(ll), c(15000L, nrow(dat))), all(is.finite(ll)),
            inherits(loo(model), "loo"))
  print(as.data.frame(summary(model)))
}
stopifnot(all(as_draws_matrix(null)[, "mu"] == 0))
print(as.data.frame(summary_models(averaged)))
print(as.data.frame(summary_heterogeneity(fit)))
print(as.data.frame(summary(pooled_heterogeneity(fit))))
print(data.frame(metafor = unname(stats::residuals(reference)), RoBMA = stats::residuals(fit)))
pooled <- pooled_effect(fit)
print(stats::predict(reference))
print(as.data.frame(summary(pooled)))
estimate <- bf(fit, null)$bf
stopifnot(is.finite(estimate), abs(log(estimate) - (logml(fit) - logml(null))) < 1e-5)
print(c(bridge_BF = estimate))
ratio <- pooled_effect(fit, transform = "EXP")
stopifnot(max(abs(as.numeric(ratio) - exp(as.numeric(pooled)))) < 1e-5)
log_scale <- as.data.frame(summary(pooled))
natural <- as.data.frame(summary(ratio))
for (nm in c("PI_0.025", "PI_0.975")) {
  stopifnot(abs(natural[[nm]] - exp(log_scale[[nm]])) < 1e-5)
}
print(natural)
