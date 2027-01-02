# White et al. Two independent random intercepts and each deletion model.
library(RoBMA)
set.seed(1)
data("dat.white2020", package = "metadat")
dat <- metafor::escalc(measure = "ZCOR", ri = r, ni = n, data = dat.white2020)
reference <- list(
  both = metafor::rma.mv(yi, vi, random = list(~1 | study_id, ~1 | obs), data = dat),
  study = metafor::rma.mv(yi, vi, random = ~1 | study_id, data = dat),
  observation = metafor::rma.mv(yi, vi, random = ~1 | obs, data = dat)
)
fits <- list(
  both = brma.mv(yi = yi, V = vi, ni = n, random = list(study = ~1 | study_id, observation = ~1 | obs),
                 data = dat, measure = "ZCOR", seed = 1),
  study = brma.mv(yi = yi, V = vi, ni = n, random = list(study = ~1 | study_id),
                  data = dat, measure = "ZCOR", seed = 1),
  observation = brma.mv(yi = yi, V = vi, ni = n, random = list(observation = ~1 | obs),
                        data = dat, measure = "ZCOR", seed = 1)
)

for (key in names(fits)) {
  fit <- add_marglik(add_loo(fits[[key]]))
  fits[[key]] <- fit
  scores <- log_lik(fit)
  stopifnot(identical(dim(scores), c(15000L, nrow(dat))),
            all(is.finite(scores)), is.finite(logml(fit)))
  effects <- as.numeric(pooled_effect(fit))
  tau <- as.numeric(pooled_heterogeneity(fit, component = "total"))
  ref <- reference[[key]]
  print(data.frame(model = key, implementation = c("metafor", "RoBMA"),
                   location = c(as.numeric(stats::coef(ref)), mean(effects)),
                   total_sd = c(sqrt(sum(ref$sigma2)), mean(tau))))
  print(as.data.frame(summary(fit, include_mcmc_diagnostics = FALSE)))
  print(as.data.frame(summary_heterogeneity(fit)))
}
components <- pooled_heterogeneity(fits$both)
stopifnot(setequal(names(components), c("study", "observation")))
total <- as.numeric(pooled_heterogeneity(fits$both, component = "total"))
stopifnot(max(abs(total^2 - as.numeric(components$study)^2 -
                    as.numeric(components$observation)^2)) < 1e-5)
mass <- post_prob(fits$both, fits$study, fits$observation)
predictive <- loo_model_weights(fits$both, fits$study, fits$observation)
stopifnot(abs(sum(mass) - 1) < 1e-5, abs(sum(predictive) - 1) < 1e-5)
print(data.frame(model = names(fits), marginal = as.numeric(mass), stacking = as.numeric(predictive)))
print(c(study = bf(fits$both, fits$observation)$bf, observation = bf(fits$both, fits$study)$bf))
