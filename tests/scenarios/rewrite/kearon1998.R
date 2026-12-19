# Bivariate logit sensitivity and specificity. No common-intercept surrogate:
# each group has its own mean and the study term follows the specified law.
library(RoBMA)
set.seed(1)
data("dat.kearon1998", package = "metadat")
dat <- metafor::to.long(measure = "OR", ai = tp, n1i = np, ci = tn, n2i = nn,
                        data = dat.kearon1998, subset = patients == "asymptomatic", append = FALSE)
dat$group <- factor(dat$group, levels = c(1,2), labels = c("sensitivity", "specificity"))
dat <- metafor::escalc(measure = "PLO", xi = out1, mi = out2, data = dat, add = .5, to = "all")

unstructured <- metafor::rma.mv(yi, vi, mods = ~0 + group, random = ~group | study,
                                struct = "UN", data = dat)
diagonal <- metafor::rma.mv(yi, vi, mods = ~0 + group, random = ~group | study,
                            struct = "DIAG", data = dat)
both <- prior_random(study = random_block(contrasts = c(group = "independent")))
no_correlation <- prior_random(study = random_block(covariance = random_covariance(
  cor = prior("spike", list(0)))))
models <- list(
  us = brma.mv(yi = yi, V = vi, ni = out1 + out2, mods = ~0 + group, random = ~us(0 + group | study),
               set_contrast_factor_predictors = "independent", prior_heterogeneity = both,
               data = dat, measure = "GEN", seed = 1),
  hcs = brma.mv(yi = yi, V = vi, ni = out1 + out2, mods = ~0 + group, random = ~hcs(group | study),
                set_contrast_factor_predictors = "independent", data = dat, measure = "GEN", seed = 1),
  diagonal = brma.mv(yi = yi, V = vi, ni = out1 + out2, mods = ~0 + group, random = ~diag(0 + group | study),
                     set_contrast_factor_predictors = "independent", prior_heterogeneity = both,
                     data = dat, measure = "GEN", seed = 1),
  hcs0 = brma.mv(yi = yi, V = vi, ni = out1 + out2, mods = ~0 + group, random = ~hcs(group | study),
                 set_contrast_factor_predictors = "independent", prior_heterogeneity = no_correlation,
                 data = dat, measure = "GEN", seed = 1)
)

for (key in names(models)) {
  fit <- add_marglik(add_loo(models[[key]]))
  models[[key]] <- fit
  scores <- log_lik(fit)
  stopifnot(identical(dim(scores), c(15000L, nrow(dat))), all(is.finite(scores)), is.finite(logml(fit)))
  estimates <- as.matrix(predict(fit, type = "terms"))
  predicted <- as.matrix(blup(fit))
  deviation <- as.matrix(ranef(fit, component = "total", expand = TRUE))
  stopifnot(max(abs(predicted - estimates - deviation)) < 1e-5)
  grouped <- vapply(levels(dat$group), function(id) {
    panel <- estimates[, dat$group == id, drop = FALSE]
    stopifnot(max(abs(panel - panel[, 1L])) < 1e-5)
    mean(panel[, 1L])
  }, numeric(1L))
  baseline <- if (key %in% c("us", "hcs")) unstructured else diagonal
  print(data.frame(model = key, group = levels(dat$group), metafor = as.numeric(coef(baseline)),
                   RoBMA = grouped))
  print(as.data.frame(summary(fit)))
  print(as.data.frame(summary_heterogeneity(fit)))
  print(as.data.frame(summary(marginal_means(fit, parameter = "group", bf = FALSE))))
}

# For each pair, the likelihood and prior law are equivalent. Report their
# Monte Carlo discrepancy alongside the two tests of correlation.
print(c(us_vs_diagonal = bf(models$us, models$diagonal, log = TRUE)$bf,
        hcs_vs_hcs0 = bf(models$hcs, models$hcs0, log = TRUE)$bf,
        hcs_vs_us = bf(models$hcs, models$us, log = TRUE)$bf,
        hcs0_vs_diagonal = bf(models$hcs0, models$diagonal, log = TRUE)$bf))

# Cross-check bridge evidence against two Savage-Dickey estimators.
set.seed(1)
test <- c(us = "rho(group[sensitivity],group[specificity]) = 0", hcs = "rho = 0")
evidence <- lapply(names(test), function(key) {
  fit <- models[[key]]
  expr <- test[[key]]
  kde <- hypothesis(fit, expr, density_method = "KDE")
  cmde <- hypothesis(fit, expr, density_method = "qCMDE", density_control = list(samples = 1000L))
  comparison <- if (key == "us") models$diagonal else models$hcs0
  data.frame(model = key, bridge = bf(fit, comparison)$bf, KDE = kde$BF10,
             qCMDE = cmde$BF10, qCMDE_error = cmde$BF_error)
})
table <- do.call(rbind, evidence)
print(table)
stopifnot(all(is.finite(table$KDE)), all(is.finite(table$qCMDE)))
