# Dependence across samples and nested study effects are separate sources.
library(RoBMA)
set.seed(1)
data("dat.assink2016", package = "metadat")
dat <- dat.assink2016
dat$effect <- interaction(dat$study, dat$esid, drop = TRUE)
V <- metafor::vcalc(vi, cluster = study, type = deltype, obs = esid, rho = c(.7, .5), data = dat)
random <- ~1 | study / esid
compare <- function(V, random, mods = ~1, reference_random = random) {
  fit <- brma.mv(yi = yi, V = V, mods = mods, random = random, data = dat, measure = "SMD", seed = 1)
  fit <- add_marglik(add_loo(fit))
  scores <- log_lik(fit)
  stopifnot(identical(dim(scores), c(15000L, nrow(dat))), all(is.finite(scores)), is.finite(logml(fit)))
  reference <- metafor::rma.mv(dat$yi, V, mods = mods, random = reference_random, data = dat)
  print(coef(reference))
  print(summary(fit))
  print(summary_heterogeneity(fit))
  fit
}
nested <- compare(V, random)
separate <- compare(V, list(~1 | study:esid, ~1 | study), reference_random = ~1 | study / esid)
# Identical kernels and shared seed permit a paired comparison.
stopifnot(max(abs(log_lik(nested) - log_lik(separate))) < 1e-5)
regression <- compare(V, random, ~deltype)
study <- compare(V, ~1 | study)
estimate <- compare(V, ~1 | study:esid, reference_random = ~1 | effect)
diagonal <- compare(diag(dat$vi), random)
clustered <- brma(yi = yi, vi = vi, cluster = study, measure = "SMD", data = dat, seed = 1)
print(summary(clustered))
print(summary(diagonal))
averaged <- BMA.mv(yi = yi, V = V, measure = "SMD", random = random, data = dat, seed = 1)
print(summary(add_loo(averaged)))
print(post_prob(nested, study, estimate))
