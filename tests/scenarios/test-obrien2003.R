if (file.exists("helper-scenarios.R")) source("helper-scenarios.R") else source("tests/scenarios/helper-scenarios.R")
scenario_start("obrien2003")
# testthat::test_file("tests/scenarios/test-obrien2003.R")

### Description
# compare a random intercept and slope meta-regression (correlated and
# uncorrelated) and the multilevel random-intercept model with the documented
# dat.obrien2003 metafor analyses, including the printed and plotted priors of
# the random-slope SD, which RoBMA specifies on the standardized predictor scale.

testthat::test_that("O'Brien random-slope meta-regression", {

  set.seed(1)
  data("dat.obrien2003", package = "metadat")

  # Follow the metadat example: within-study centered BMI and preeclampsia
  # prevalence in percent.
  dat <- dat.obrien2003
  dat$bmicent <- with(dat, bmi - ave(bmi, study))
  dat <- metafor::escalc(measure = "PR", xi = cases, ni = total, data = dat)
  dat$yi <- dat$yi * 100
  dat$vi <- dat$vi * 100^2

  # The sampling SEs (0.02 to 4.2) are small relative to the between-study
  # SDs, so the data inform each study's intercept and slope well and the
  # default noncentered block mixes poorly (ESS ~ 10 after 3 x 10000 draws).
  # Mean centering only changes the sampled representation, not the priors.
  prior_study_mean_centered <- prior_random(study = random_block(parameterization = "mean_centered"))

  ### Model fits ----
  fit_metafor_us    <- metafor::rma.mv(yi, vi, mods = ~ bmicent, random = ~ bmicent | study, struct = "GEN",   data = dat)
  fit_metafor_diag  <- metafor::rma.mv(yi, vi, mods = ~ bmicent, random = ~ bmicent | study, struct = "GDIAG", data = dat)
  fit_metafor_multi <- metafor::rma.mv(yi, vi, mods = ~ bmicent, random = ~ 1 | study / grp, data = dat)

  # cache_version 1: refitted with BayesTools #122, which stores the rescaling
  # declaration of the allocation-derived slope SD (its scale in the parameter
  # map), from which the original-scale prior law is derived.
  fit_brma_us <- scenario_fit("fit_brma_us", {
    temp_fit <- brma.mv(yi = yi, V = vi, ni = total, mods = ~ bmicent, random = ~ (1 + bmicent | study), prior_heterogeneity = prior_study_mean_centered, data = dat, measure = "GEN", seed = 1)
    temp_fit <- add_loo(temp_fit)
    temp_fit <- add_marglik(temp_fit)
    return(temp_fit)
  }, cache_version = 1L)
  fit_brma_diag <- scenario_fit("fit_brma_diag", {
    temp_fit <- brma.mv(yi = yi, V = vi, ni = total, mods = ~ bmicent, random = ~ (1 + bmicent || study), prior_heterogeneity = prior_study_mean_centered, data = dat, measure = "GEN", seed = 1)
    temp_fit <- add_loo(temp_fit)
    temp_fit <- add_marglik(temp_fit)
    return(temp_fit)
  }, cache_version = 1L)
  fit_brma_multi <- scenario_fit("fit_brma_multi", {
    temp_fit <- brma.mv(yi = yi, V = vi, ni = total, mods = ~ bmicent, random = ~ 1 | study / grp, prior_heterogeneity = prior_study_mean_centered, data = dat, measure = "GEN", seed = 1)
    temp_fit <- add_loo(temp_fit)
    temp_fit <- add_marglik(temp_fit)
    return(temp_fit)
  })

  ### Model summaries ----
  fit_metafor_us
  scenario_text("summary-fit_brma_us", summary(fit_brma_us))
  scenario_text("summary-heterogeneity-us", summary_heterogeneity(fit_brma_us))

  fit_metafor_diag
  scenario_text("summary-fit_brma_diag", summary(fit_brma_diag))
  scenario_text("summary-heterogeneity-diag", summary_heterogeneity(fit_brma_diag))

  fit_metafor_multi
  scenario_text("summary-fit_brma_multi", summary(fit_brma_multi))
  scenario_text("summary-heterogeneity-multi", summary_heterogeneity(fit_brma_multi))

  # REML point estimates versus posterior means; the posterior correlation is
  # pulled from metafor's 0.87 toward the uniform LKJ(1) prior with 13 studies.
  metafor_parameters_slope <- c("intercept", "bmicent", tau_intercept = "tau[1]",         tau_bmicent = "tau[2]",       correlation = "rho")
  robma_parameters_slope   <- c("intercept", "bmicent", tau_intercept = "tau(intercept)", tau_bmicent = "tau(bmicent)", correlation = "rho(intercept,bmicent)")
  scenario_text("metafor-comparison-slope", data.frame(
    model          = rep(c("correlated (GEN)", "uncorrelated (GDIAG)"), each = 2L),
    implementation = rep(c("metafor", "RoBMA"), 2L),
    rbind(
      ex_m(fit_metafor_us, metafor_parameters_slope),        ex_r(fit_brma_us, robma_parameters_slope, component = c(NA, NA, "study", "study", "study")),
      c(ex_m(fit_metafor_diag, metafor_parameters_slope[1:4]), correlation = NA), c(ex_r(fit_brma_diag, robma_parameters_slope[1:4], component = c(NA, NA, "study", "study")), correlation = NA)
    ),
    row.names = NULL
  ))

  metafor_parameters_multi <- c("intercept", "bmicent", tau_study = "sigma[1]", tau_grp = "sigma[2]")
  robma_parameters_multi   <- c("intercept", "bmicent", tau_study = "tau",      tau_grp = "tau")
  scenario_text("metafor-comparison-multi", data.frame(
    implementation = c("metafor", "RoBMA"),
    rbind(
      ex_m(fit_metafor_multi, metafor_parameters_multi),
      ex_r(fit_brma_multi, robma_parameters_multi, component = c(NA, NA, "study", "grp_study"))
    ),
    row.names = NULL
  ))

  # The fixed-effect predictions at BMI 5 kg/m^2 below, at, and above the study
  # mean match metafor's CIs; the random slope does not enter these terms.
  scenario_text("metafor-comparison-predict", data.frame(
    bmicent = rep(c(-5, 0, 5), 2L),
    implementation = rep(c("metafor", "RoBMA"), each = 3L),
    rbind(
      data.frame(predict(fit_metafor_us, newmods = c(-5, 0, 5)))[, c("pred", "ci.lb", "ci.ub")],
      stats::setNames(as.data.frame(summary(predict(fit_brma_us, newdata = data.frame(bmicent = c(-5, 0, 5)), type = "terms")))[, c("Mean", "CI_0.025", "CI_0.975")], c("pred", "ci.lb", "ci.ub"))
    ),
    row.names = NULL
  ))

  ### Priors ----
  # The SD priors are declared for the standardized predictor through the
  # mean-variance allocation sigma_common * sqrt(2 * w[j]), the root that the
  # per-quantity derivations below share.
  scenario_text("print-prior-fit_brma_us",   print_prior(fit_brma_us))
  scenario_text("print-prior-fit_brma_diag", print_prior(fit_brma_diag))
  scenario_text("print-prior-random-us-standardized", print_prior(fit_brma_us, c("tau(intercept)", "tau(bmicent)", "tau2(bmicent)", "rho(intercept,bmicent)", "tau2_prop(bmicent)")))
  # On the original BMI scale the slope SD is exactly the fitted SD divided by
  # sd(bmicent) = 3.77, so its prior is the fitted law rescaled by 1 / 3.77.
  scenario_text("print-prior-random-us-original", print_prior(fit_brma_us, c("tau(bmicent)", "tau2(bmicent)"), standardized_coefficients = FALSE))

  # the slope SD on the fitted scale and on the original BMI scale (third and
  # fourth panels): the same law in units 3.77 times smaller
  scenario_plot("prior-random-us", {
    par(mfrow = c(2, 4), mar = c(4, 4, 2, 1))
    plot_prior(fit_brma_us, "tau_common")
    plot_prior(fit_brma_us, "tau(intercept)")
    plot_prior(fit_brma_us, "tau(bmicent)")
    plot_prior(fit_brma_us, "tau(bmicent)", standardized_coefficients = FALSE, par_name = "tau(bmicent), original scale")
    plot_prior(fit_brma_diag, "tau(bmicent)")
    plot_prior(fit_brma_us, "rho(intercept,bmicent)")
    plot_prior(fit_brma_us, "tau2_prop(bmicent)")
  })

  ### Posterior plots ----
  qcmde_control <- list(samples = 1000L)
  # Prior overlays and qCMDE on the fitted (standardized predictor) scale (no
  # qCMDE for the LKJ correlation); correlated model in black, uncorrelated in
  # blue.
  scenario_plot("random-parameters-us", {
    par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

    plot(fit_brma_us, "tau(intercept)", prior = TRUE, standardized_coefficients = TRUE)
    lines(fit_brma_us, "tau(intercept)", density_method = "qCMDE", density_control = qcmde_control, lty = 2, standardized_coefficients = TRUE)
    lines(fit_brma_diag, "tau(intercept)", col = "blue", standardized_coefficients = TRUE)

    plot(fit_brma_us, "tau(bmicent)", prior = TRUE, standardized_coefficients = TRUE)
    lines(fit_brma_us, "tau(bmicent)", density_method = "qCMDE", density_control = qcmde_control, lty = 2, standardized_coefficients = TRUE)
    lines(fit_brma_diag, "tau(bmicent)", col = "blue", standardized_coefficients = TRUE)

    plot(fit_brma_us, "rho(intercept,bmicent)", prior = TRUE, standardized_coefficients = TRUE)

    plot(fit_brma_us, "tau2_prop(bmicent)", prior = TRUE, standardized_coefficients = TRUE)
    lines(fit_brma_us, "tau2_prop(bmicent)", density_method = "qCMDE", density_control = qcmde_control, lty = 2, standardized_coefficients = TRUE)
    lines(fit_brma_diag, "tau2_prop(bmicent)", col = "blue", standardized_coefficients = TRUE)
  })

  # Original BMI scale (the plot default). The slope SD is the fitted SD
  # rescaled by 1 / sd(bmicent), with its prior curve and qCMDE, on the range of
  # the posteriors and metafor estimates (the prior extends further). The intercept
  # SD stays posterior-only: the within-study centred bmicent has mean -1.65e-16,
  # not exactly zero, so the original intercept SD combines both fitted SDs and
  # their correlation and has no prior law. Vertical lines mark the metafor
  # REML estimates (GEN black, GDIAG blue).
  scenario_plot("random-parameters-us-original", {
    par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))

    plot(fit_brma_us, "tau(intercept)")
    lines(fit_brma_diag, "tau(intercept)", col = "blue")
    abline(v = sqrt(c(fit_metafor_us$tau2[1], fit_metafor_diag$tau2[1])), col = c("black", "blue"), lty = 3)

    plot(fit_brma_us, "tau(bmicent)", prior = TRUE, xlim = c(0, 1.5))
    lines(fit_brma_us, "tau(bmicent)", density_method = "qCMDE", density_control = qcmde_control, lty = 2)
    lines(fit_brma_diag, "tau(bmicent)", col = "blue")
    abline(v = sqrt(c(fit_metafor_us$tau2[2], fit_metafor_diag$tau2[2])), col = c("black", "blue"), lty = 3)
  })

  # correlated (black), uncorrelated (blue), and multilevel (red) slope
  scenario_plot("bmicent", {
    plot(fit_brma_us, "bmicent", prior = TRUE, ylim = c(0, 5.5))
    lines(fit_brma_diag, "bmicent", col = "blue")
    lines(fit_brma_multi, "bmicent", col = "red")
  })

  # The plotted moderator is the random-slope predictor, so the RoBMA
  # prediction band has variance tau0^2 + 2 rho tau0 tau1 x + tau1^2 x^2 and
  # widens with BMI; metafor draws no prediction interval for this model.
  scenario_plot("regplot", {
    par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
    regplot(fit_brma_us, mod = "bmicent", pi = TRUE, si = TRUE, ylim = c(0, 18))
    metafor::regplot(fit_metafor_us, mod = "bmicent", ylim = c(0, 18))
  })

  ### Correlation and model comparison ----
  # The uncorrelated model is the correlated model with rho = 0 and the same
  # SD and allocation priors, so the bridge Bayes factor is the reference for
  # the Savage-Dickey KDE estimate (qCMDE has no LKJ correlation coordinate).
  anova(fit_metafor_diag, fit_metafor_us)
  scenario_text("robma-correlation-density-test", {
    bf_bridge <- bf(fit_brma_us, fit_brma_diag)
    bf_kde    <- hypothesis(fit_brma_us, "rho(intercept,bmicent) = 0", density_method = "KDE", standardized_coefficients = TRUE)

    data.frame(bridge = bf_bridge$bf, KDE = bf_kde$BF)
  })

  # Metafor's AIC and the RoBMA marginal and predictive fit order the three
  # random-effect structures.
  scenario_text("metafor-structure-comparison", data.frame(model = c("correlated", "uncorrelated", "multilevel"), AIC = c(AIC(fit_metafor_us), AIC(fit_metafor_diag), AIC(fit_metafor_multi))))
  scenario_text("robma-structure-comparison-marglik", round(post_prob(fit_brma_us, fit_brma_diag, fit_brma_multi), 3))
  scenario_text("robma-structure-comparison-loo", loo_model_weights(fit_brma_us, fit_brma_diag, fit_brma_multi))

  ### Random effects ----
  # Per-estimate study contributions u0 + u1 * bmicent.
  ranef_metafor_us <- metafor::ranef(fit_metafor_us)
  scenario_plot("ranef-agreement", {
    ranef_metafor_rows <- ranef_metafor_us[as.character(dat$study), "intrcpt"] + ranef_metafor_us[as.character(dat$study), "bmicent"] * dat$bmicent
    ranef_brma_rows    <- as.data.frame(summary(ranef(fit_brma_us, expand = TRUE)))[["Mean"]]

    par(mar = c(4, 4, 2, 1))
    scenario_agreement_plot(ranef_metafor_rows, ranef_brma_rows, "Study intercept + slope contributions")
  })

  ### Diagnostics ----
  # Hat values, Cook's distances, and DFBETAS depend on the variance
  # components (posterior rho 0.72 vs REML 0.87): metafor with tau2 and rho
  # fixed at the RoBMA posterior means moves to RoBMA (largest Cook's distance
  # 1.16 -> 0.18; RoBMA 0.35).
  scenario_plot("marginal_diagnostics", suppressWarnings(plot_marginal_diagnostics(fit_metafor_us, fit_brma_us)))
})
