# Longitudinal sampling dependence is fixed in V. True effects have their own AR law.
library(RoBMA)
set.seed(1)
data("dat.ishak2007", package = "metadat")
dat <- reshape(dat.ishak2007, direction = "long", idvar = "study", v.names = c("yi", "vi"),
               varying = list(c(2, 4, 6, 8), c(3, 5, 7, 9)))
dat <- dat[order(dat$study, dat$time), ]
dat <- dat[!is.na(dat$yi), ]
dat$time_factor <- factor(dat$time)
V <- metafor::vcalc(vi, cluster = study, time1 = time, phi = .97, data = dat)
uisd <- estimate_unit_information_sd(sei = sqrt(14.3), ni = 15)
time_prior <- prior_factor("normal", list(0, uisd), contrast = "independent")
independent <- prior_random(study = random_block(covariance = random_covariance(cor = prior("point", list(0)))))
models <- list(har = ~har(time | study), har0 = ~har(time | study), ar = ~ar(time | study))
seeds <- c(har = 3, har0 = 5, ar = 4)
fits <- list()
for (id in names(models)) {
  fit <- brma.mv(yi = yi, V = V, measure = "GEN", mods = ~0 + time_factor, random = models[[id]],
                 prior_effect = NULL, prior_mods = time_prior, prior_unit_information_sd = uisd,
                 prior_heterogeneity = if (id == "har0") independent else prior_random(),
                 data = dat, chains = 3, sample = 10000, burnin = 4000, adapt = 2000, seed = seeds[[id]],
                 silent = FALSE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  fit <- add_marglik(add_loo(fit))
  scores <- log_lik(fit)
  stopifnot(identical(dim(scores), c(30000L, nrow(dat))), all(is.finite(scores)), is.finite(logml(fit)))
  reference <- metafor::rma.mv(yi, V, mods = ~0 + time_factor, random = ~time | study, data = dat,
                              struct = if (id == "ar") "AR" else "HAR", rho = if (id == "har0") 0 else NA_real_)
  print(coef(reference))
  print(summary(fit))
  print(summary_heterogeneity(fit))
  fits[[id]] <- fit
}
print(post_prob(fits$har, fits$har0, fits$ar))
print(loo_model_weights(fits$har, fits$har0, fits$ar))
