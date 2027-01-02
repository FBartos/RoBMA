# O'Brien. Integrate the fitted random block, preserving its law on the
# standardized predictor. The historical fit sampled mean-centered latents.
library(RoBMA)
set.seed(1)
data("dat.obrien2003", package = "metadat")
dat <- metafor::escalc(measure = "PR", xi = cases, ni = total, data = dat.obrien2003)
dat$bmicent <- with(dat, bmi - ave(bmi, study))
dat$yi <- 100 * dat$yi
dat$vi <- 100^2 * dat$vi
models <- list(us = ~(1 + bmicent | study), diagonal = ~(1 + bmicent || study),
               nested = ~1 | study / grp)
fits <- list()
for (id in names(models)) {
  fit <- brma.mv(yi = yi, V = vi, ni = total, mods = ~bmicent, random = models[[id]],
                 data = dat, measure = "GEN", seed = 1)
  fit <- add_marglik(add_loo(fit))
  scores <- log_lik(fit)
  stopifnot(identical(dim(scores), c(15000L, nrow(dat))), all(is.finite(scores)), is.finite(logml(fit)))
  reference <- if (id == "nested") {
    metafor::rma.mv(yi, vi, mods = ~bmicent, random = ~1 | study / grp, data = dat)
  } else {
    metafor::rma.mv(yi, vi, mods = ~bmicent, random = ~bmicent | study,
                    struct = if (id == "us") "GEN" else "GDIAG", data = dat)
  }
  print(coef(reference))
  print(summary(fit))
  print(summary_heterogeneity(fit))
  fits[[id]] <- fit
}
settings <- data.frame(bmicent = c(-5, 0, 5))
location <- as.matrix(predict(fits$us, newdata = settings, type = "terms"))
stopifnot(max(abs(location[, 1] + location[, 3] - 2 * location[, 2])) < 1e-5)
print(colMeans(location))
print(post_prob(fits$us, fits$diagonal, fits$nested))
