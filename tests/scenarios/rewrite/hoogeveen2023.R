# Many-Analysts Religion Project. The common median sampling error gives a
# rank-one covariance. Compare three kernels for between-analysis variation.
library(RoBMA)
set.seed(1)
data("Hoogeveen2023", package = "RoBMA")
dat <- Hoogeveen2023[trimws(Hoogeveen2023$type) == "beta", ]
dat$analysis <- factor(seq_len(nrow(dat)))
common_se <- rep(median(dat$sei), nrow(dat))
V <- tcrossprod(common_se)
uisd <- estimate_unit_information_sd(common_se, dat$ni)
quality <- dat$team_knowledge / 5
# Outcome-derived weights are only a sensitivity analysis.
signal <- (dat$yi - .02) / max(dat$yi - .02)
kernel <- function(weights) {
  K <- diag(1 / weights)
  dimnames(K) <- list(levels(dat$analysis), levels(dat$analysis))
  list(analysis = K)
}
kernels <- list(independent = NULL, quality = kernel(quality), outcome = kernel(signal))

fit_pair <- function(R) {
  baseline <- metafor::rma.mv(yi, V = V, random = ~1 | analysis, R = R, Rscale = "none",
                              data = dat, method = "REML", test = "t")
  free <- brma.mv(yi = yi, V = V, random = ~1 | analysis, R = R, Rscale = "none",
                  data = dat, measure = "GEN", prior_unit_information_sd = uisd,
                  seed = 1, silent = TRUE)
  null <- brma.mv(yi = yi, V = V, random = ~1 | analysis, R = R, Rscale = "none",
                  data = dat, measure = "GEN", prior_unit_information_sd = uisd,
                  prior_effect = prior("point", list(0)), seed = 1, silent = TRUE)
  list(reference = baseline, free = add_marglik(add_loo(free)), null = add_marglik(add_loo(null)))
}

# The weighted mean has variance s^2 + tau^2/sum(w), plus the prior
# variance of mu after integrating over the effect. The n-1 residual
# directions contain only tau. Integrate over its half-normal law.
reference_log_BF <- function(R) {
  w <- if (is.null(R)) rep(1, nrow(dat)) else 1 / diag(R$analysis)
  center <- weighted.mean(dat$yi, w)
  df <- nrow(dat) - 1
  rss <- sum(w * (dat$yi - center)^2)
  unit <- sqrt(rss / df)
  sd_tau <- uisd * RoBMA.get_option("default_UISD.heterogeneity")
  log_evidence <- function(sd_mu) {
    log_kernel <- function(t) {
      tau <- t * unit
      sd <- sqrt(common_se[1L]^2 + sd_mu^2 + tau^2 / sum(w))
      -df * log(t) - rss / (2 * tau^2) + dnorm(center, 0, sd, log = TRUE) +
        dnorm(tau, 0, sd_tau, log = TRUE)
    }
    peak <- log_kernel(1)
    f <- function(t) exp(log_kernel(t) - peak)
    peak + log(integrate(f, 0, 1, rel.tol = 1e-8)$value +
               integrate(f, 1, Inf, rel.tol = 1e-8)$value)
  }
  log_evidence(uisd * RoBMA.get_option("default_UISD.effect")) - log_evidence(0)
}

# Each fit uses the exact singular V. metafor flags the zero eigenvalues
# before adding the independent analysis variances.
models <- lapply(kernels, fit_pair)
agreement <- panels <- list()
for (key in names(models)) {
  fit <- models[[key]]$free
  null <- models[[key]]$null
  ref <- models[[key]]$reference
  cat("\nAnalysis kernel", key, "\n")
  print(summary(fit, include_mcmc_diagnostics = FALSE))
  print(summary_heterogeneity(fit))

  # Compare the SD coefficient multiplying the kernel. Individual analysis
  # SDs differ whenever the kernel has a varying diagonal.
  draws <- as.matrix(as_draws_matrix(fit))
  mu <- draws[, "mu_intercept"]
  print(data.frame(method = c("REML", "Bayesian"),
                   mu = c(coef(ref)[[1]], mean(mu)), uncertainty = c(ref$se, sd(mu)),
                   lower = c(ref$ci.lb, quantile(mu, .025)), upper = c(ref$ci.ub, quantile(mu, .975)),
                   tau = c(sqrt(ref$sigma2), median(draws[, "tau"])), row.names = NULL))

  # Zero can be many posterior SDs away from the observations. Leave
  # an unresolved kernel density explicit on this log-evidence comparison.
  kde <- tryCatch(hypothesis(fit, "mu = 0", density_method = "KDE", logBF = TRUE)$log_BF10,
    RoBMA_density_ordinate_error = function(e) {
      message("KDE unavailable for ", key, ". ", conditionMessage(e))
      NA_real_
    })
  q <- hypothesis(fit, "mu = 0", logBF = TRUE, density_method = "qCMDE",
                  density_control = list(samples = 1000L))
  print(data.frame(quadrature = reference_log_BF(kernels[[key]]), bridge = bf(fit, null, log = TRUE)$bf,
                   qCMDE = q$log_BF10, qCMDE_error_pct = q$BF_error, KDE = kde,
                   normal = hypothesis(fit, "mu = 0", logBF = TRUE, density_method = "normal")$log_BF10))

  effects <- colMeans(as.matrix(ranef(fit, component = "analysis", expand = TRUE)))
  agreement[[key]] <- data.frame(analysis = dat$analysis, metafor = metafor::ranef(ref)$analysis$intrcpt,
                                 RoBMA = unname(effects))
  print(with(agreement[[key]], c(correlation = cor(metafor, RoBMA),
                                max_abs_difference = max(abs(metafor - RoBMA)))))
  residual_comparison <- data.frame(analysis = dat$analysis, observed = dat$yi,
                                    metafor = residuals(ref), RoBMA = residuals(fit), loo_z = rstudent(fit)$z)
  print(head(residual_comparison[order(-abs(residual_comparison$loo_z)), ]))
  panels[[key]] <- list(
    mu = prepare_plot(fit, "posterior", "mu", prior = key == "independent"),
    mu_q = prepare_plot(fit, "posterior", "mu", density_method = "qCMDE"),
    tau = prepare_plot(fit, "posterior", "tau", prior = key == "independent"),
    tau_q = prepare_plot(fit, "posterior", "tau", density_method = "qCMDE"),
    funnel = prepare_plot(fit, "funnel", residual = key != "independent"),
    qq = prepare_plot(fit, "qqnorm"))
}
print(loo_model_weights(models$independent$free, models$independent$null,
                        models$quality$free, models$quality$null,
                        models$outcome$free, models$outcome$null))
predictive <- prepare_plot(models$independent$free, "bfunnel")
quality_z <- prepare_plot(models$quality$free, "zplot", from = 0, to = 20, by.lines = 1,
                          plot_extrapolation = TRUE)
colors <- c(independent = "#0072B2", quality = "#009E73", outcome = "#D55E00")
for (term in c("mu", "tau")) {
  xlim <- if (term == "mu") c(0, .30) else c(0, .10)
  q_term <- paste0(term, "_q")
  ymax <- max(vapply(panels, function(p) max(p[[term]]$payload$curves$y, p[[q_term]]$payload$curves$y), 0))
  draw_plot(panels$independent[[term]], xlim = xlim, ylim = c(0, 1.1 * ymax),
            col = colors[[1L]], xlab = term, main = "Posterior by analysis kernel")
  for (key in names(panels)) {
    if (key != "independent") draw_plot(panels[[key]][[term]], col = colors[[key]], add = TRUE)
    draw_plot(panels[[key]][[q_term]], col = colors[[key]], add = TRUE, lty = 2L)
  }
  legend("topright", legend = names(colors), col = colors, lty = 1L, bty = "n")
  legend("topleft", legend = c("KDE", "qCMDE"), lty = 1:2, bty = "n")
}
for (key in names(panels)) {
  draw_plot(panels[[key]]$funnel, main = key)
  draw_plot(panels[[key]]$qq, main = key)
}
draw_plot(predictive)
draw_plot(quality_z)
for (key in names(agreement)) {
  plot(RoBMA ~ metafor, data = agreement[[key]], main = key, asp = 1)
  abline(0, 1, lty = 2)
}
