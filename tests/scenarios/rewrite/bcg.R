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
