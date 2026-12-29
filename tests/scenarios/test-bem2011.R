if (file.exists("helper-scenarios.R")) source("helper-scenarios.R") else source("tests/scenarios/helper-scenarios.R")
scenario_start("bem2011")
# testthat::test_file("tests/scenarios/test-bem2011.R")

### Description
# use the bem dataset to fully test the feature suit for publication bias-adjusted meta-analysis

testthat::test_that("Bem simple models", {
  set.seed(1)

  data(Bem2011, package = "RoBMA")

  fit_simple_metafor <- metafor::rma(yi = d, sei = se, data = Bem2011, method = "ML")
  fit_3PSM_metafor   <- metafor::selmodel(fit_simple_metafor, type = "step", steps = c(0.025))
  fit_PET_metafor    <- metafor::rma(yi = d, sei = se, mods = ~ se, data = Bem2011, method = "ML")
  fit_PEESE_metafor  <- metafor::rma(yi = d, sei = se, mods = ~ I(se^2), data = Bem2011, method = "ML")

  fit_simple <- scenario_fit("fit_simple", {
    tmp <- brma(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1)
    tmp <- add_loo(tmp)
    tmp <- add_marglik(tmp)
    return(tmp)
  })
  fit_3PSM <- scenario_fit("fit_3PSM", {
    # More posterior draws are needed for precise density evidence at mu = 0.
    tmp <- bselmodel(yi = d, sei = se, data = Bem2011, measure = "SMD", sample = 20000, seed = 1)
    tmp <- add_loo(tmp)
    tmp <- add_marglik(tmp)
    return(tmp)
  }, cache_version = 1L)
  fit_PET <- scenario_fit("fit_PET", {
    tmp <- bPET(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                sample = 20000, adapt = 5000, burnin = 5000)
    tmp <- add_loo(tmp)
    tmp <- add_marglik(tmp)
    return(tmp)
  })
  fit_PEESE <- scenario_fit("fit_PEESE", {
    tmp <- bPEESE(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                  sample = 20000, adapt = 5000, burnin = 5000)
    tmp <- add_loo(tmp)
    tmp <- add_marglik(tmp)
    return(tmp)
  })

  ### simple summary ----
  scenario_text("fit_simple_summary", {summary(fit_simple)})
  scenario_text("fit_3PSM_summary", {summary(fit_3PSM)})
  scenario_text("fit_PET_summary", {summary(fit_PET)})
  scenario_text("fit_PEESE_summary", {summary(fit_PEESE)})

  # simple model comparison
  scenario_text("fit_bf_comparison", {post_prob(fit_simple, fit_3PSM, fit_PET, fit_PEESE)})
  scenario_text("fit_loo_comparison", {loo_model_weights(fit_simple, fit_3PSM, fit_PET, fit_PEESE)})

  ### basic fit plots ----
  set.seed(1)
  scenario_plot("fit_posterior_mu", {
    plot(fit_simple, "mu", ylim = c(0, 12.5), xlim = c(-0.5, 0.5), prior = TRUE)
    lines(fit_simple, "mu", density_method = "IWMDE", lty = 2)

    lines(fit_3PSM, "mu", col = "blue")
    lines(fit_3PSM, "mu", density_method = "IWMDE", lty = 2, col = "blue")

    lines(fit_PET, "mu", col = "red")
    lines(fit_PET, "mu", density_method = "qCMDE", lty = 2, col = "red", density_control = list(samples = 2000))
  })

  ### bias specific plots ----
  set.seed(1)
  scenario_plot("fit_weight", {plot_weightfunction(fit_3PSM)})
  scenario_plot("fit_PET", {plot_pet_peese(fit_PET, ylim = c(-1, 5), xlim = c(0, 1))})
  scenario_plot("fit_PEESE", {plot_pet_peese(fit_PEESE, ylim = c(-0.5, 1), xlim = c(0, 0.2))})

  ### fit specific plots ----
  set.seed(1)

  scenario_plot("zplot", {
    z_fit_simple <- as_zplot(fit_simple)
    z_fit_3PSM   <- as_zplot(fit_3PSM)
    z_fit_PET    <- as_zplot(fit_PET)

    hist(z_fit_3PSM, from = -4)

    lines(z_fit_simple)
    lines(z_fit_3PSM, col = "blue")
    lines(z_fit_PET, col = "red")
  })

  set.seed(1)
  scenario_plot("funnel_simple", {funnel(fit_simple)})
  scenario_plot("funnel_3PSM", {funnel(fit_3PSM)})
  scenario_plot("funnel_PET", {funnel(fit_PET)})

  scenario_plot("funnel_3PSM_no_bias", {funnel(fit_3PSM, sampling_bias = FALSE)})
  scenario_plot("funnel_PET_no_bias", {funnel(fit_PET, sampling_bias = FALSE)})

  set.seed(1)
  scenario_plot("bfunnel_simple", {bfunnel(fit_simple)})
  scenario_plot("bfunnel_3PSM", {bfunnel(fit_3PSM)})
  scenario_plot("bfunnel_PET", {bfunnel(fit_PET)})

  set.seed(1)
  scenario_plot("qqnorm_simple", {qqnorm(fit_simple)})
  scenario_plot("qqnorm_3PSM", {qqnorm(fit_3PSM)})
  scenario_plot("qqnorm_PET", {qqnorm(fit_PET)})

  ### point hypothesis tests for publication bias adjustment ----
  set.seed(1)
  mu0_seq <- c(-0.25, 0, 0.25)
  fit_3PSM_null_list <- list()
  fit_PET_null_list  <- list()
  for(i in seq_along(mu0_seq)){
    fit_3PSM_null_list[[i]] <- scenario_fit(paste0("fit_3PSM_null_", mu0_seq[i]), {
      tmp <- bselmodel(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                  prior_effect = prior("spike", list(mu0_seq[i])))
      tmp <- add_marglik(tmp)
      return(tmp)
    }, cache_version = 1L)
    fit_PET_null_list[[i]] <- scenario_fit(paste0("fit_PET_null_", mu0_seq[i]), {
      tmp <- bPET(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                       prior_effect = prior("spike", list(mu0_seq[i])))
      tmp <- add_marglik(tmp)
      return(tmp)
    })
  }

  names(fit_3PSM_null_list) <- paste0("mu=",mu0_seq)
  names(fit_PET_null_list)  <- paste0("mu=",mu0_seq)

  # BF10 compares the unrestricted mean with the indicated point null.
  BFs_3PSM_marglik <- sapply(fit_3PSM_null_list, function(fit0) bf(fit_3PSM, fit0))
  BFs_PET_marglik  <- sapply(fit_PET_null_list,  function(fit0) bf(fit_PET,  fit0))

  # compute via density methods
  set.seed(1)
  BFs_3PSM_IWMDE  <- scenario_time("BFs_3PSM_IWMDE",   lapply(mu0_seq, function(mu0) hypothesis(fit_3PSM, hypothesis = paste0("mu=",mu0), density_method = "IWMDE", density_control = list(samples = Inf))))
  BFs_3PSM_qCMDE  <- scenario_time("BFs_3PSM_qCMDE",   lapply(mu0_seq, function(mu0) hypothesis(fit_3PSM, hypothesis = paste0("mu=",mu0), density_method = "qCMDE", density_control = list(samples = Inf))))
  BFs_3PSM_normal <- scenario_time("BFs_3PSM_normal",  lapply(mu0_seq, function(mu0) hypothesis(fit_3PSM, hypothesis = paste0("mu=",mu0), density_method = "normal")))

  BFs_PET_IWMDE   <- scenario_time("BFs_PET_IWMDE",   lapply(mu0_seq, function(mu0) hypothesis(fit_PET, hypothesis = paste0("mu=",mu0), density_method = "IWMDE", density_control = list(samples = Inf))))
  BFs_PET_qCMDE   <- scenario_time("BFs_PET_qCMDE",   lapply(mu0_seq, function(mu0) hypothesis(fit_PET, hypothesis = paste0("mu=",mu0), density_method = "qCMDE")))
  BFs_PET_normal  <- scenario_time("BFs_PET_normal",  lapply(mu0_seq, function(mu0) hypothesis(fit_PET, hypothesis = paste0("mu=",mu0), density_method = "normal")))

  # Bridge CVs refer to each marginal likelihood; density errors refer to BF10.
  # The normal approximation remains a descriptive comparison.
  get_col <- function(xs, nm) vapply(xs, function(x) as.numeric(x[[nm]])[1L], numeric(1L))
  scenario_text("mu_BF_3PSM_uncertainty", data.frame(
    mu0                      = mu0_seq,
    bridge_BF10              = unlist(BFs_3PSM_marglik["bf", ]),
    bridge_H1_CV_percent     = 100 * bridgesampling::error_measures(bridge_sampler(fit_3PSM))[["cv"]],
    bridge_H0_CV_percent     = vapply(fit_3PSM_null_list, function(fit0) 100 * bridgesampling::error_measures(bridge_sampler(fit0))[["cv"]], numeric(1)),
    IWMDE_BF10               = get_col(BFs_3PSM_IWMDE,  "BF"),
    IWMDE_error_percent      = get_col(BFs_3PSM_IWMDE,  "BF_error"),
    qCMDE_BF10               = get_col(BFs_3PSM_qCMDE,  "BF"),
    qCMDE_error_percent      = get_col(BFs_3PSM_qCMDE,  "BF_error"),
    normal_BF10              = get_col(BFs_3PSM_normal, "BF"),
    normal_error_percent     = get_col(BFs_3PSM_normal, "BF_error"),
    row.names = NULL
  ))

  # Direct evidence for the Bem PET model. Gauss-Legendre nodes on (0, 1)
  # integrate the half-Cauchy(0, 1) slope and half-normal(0, sqrt(1/8)) tau priors.
  BFs_PET_quadrature <- local({
    rule <- statmod::gauss.quad.prob(256, dist = "uniform")
    slope <- qcauchy((1 + rule$nodes) / 2)
    tau <- qnorm((1 + rule$nodes) / 2, sd = sqrt(1 / 8))
    y <- Bem2011$d
    se <- Bem2011$se
    residuals <- matrix(y, nrow = length(slope), ncol = length(y), byrow = TRUE) - outer(slope, se)

    # Integrating the common normal mean adds its variance to every covariance entry.
    # A point null has zero prior variance and a fixed mean mu0.
    evidence <- function(mu0, prior_variance) {
      conditional <- vapply(tau, function(t) {
        covariance <- diag(se^2 + t^2) + prior_variance
        sum(rule$weights * mvtnorm::dmvnorm(residuals - mu0, sigma = covariance))
      }, numeric(1))
      sum(rule$weights * conditional)
    }
    evidence(0, prior_variance = 1 / 2) / vapply(mu0_seq, evidence, numeric(1), prior_variance = 0)
  })

  PET_BF10 <- cbind(
    Quadrature = BFs_PET_quadrature,
    Bridge     = unlist(BFs_PET_marglik["bf", ]),
    IWMDE      = get_col(BFs_PET_IWMDE,  "BF"),
    qCMDE      = get_col(BFs_PET_qCMDE,  "BF"),
    Normal     = get_col(BFs_PET_normal, "BF")
  )
  scenario_text("mu_BF_PET_uncertainty", {
    cat("BF10 compares the unrestricted mean with each point null.\n")
    print(data.frame(mu0 = mu0_seq, PET_BF10,
                     IWMDE_nominal_error_percent = get_col(BFs_PET_IWMDE, "BF_error"), row.names = NULL))
    cat("IWMDE uses all eligible draws. At small tau the fitted Gaussian proposal gives importance weights with infinite variance.\n",
        "The nominal IWMDE error percentages are unreliable for these Bayes factors.\n", sep = "")
  })

  # compare
  scenario_plot("mu_BF_3PSM_comparison", {
    # Inspect the reported errors, especially for the distant null at -0.25.
    plot(mu0_seq, log(unlist(BFs_3PSM_marglik[1,])), type = "b", ylab = "log BF10", ylim = c(-1, 10))
    lines(mu0_seq + 0.01, log(get_col(BFs_3PSM_IWMDE,  "BF")), lty = 2)
    lines(mu0_seq + 0.02, log(get_col(BFs_3PSM_qCMDE,  "BF")), lty = 3)
    lines(mu0_seq + 0.03, log(get_col(BFs_3PSM_normal, "BF")), lty = 4)
  })
  scenario_plot("mu_BF_PET_comparison", {
    log_bf <- log(PET_BF10)
    limits <- range(log_bf)
    limits[2] <- limits[2] + 0.2 * diff(limits)
    cols <- c("black", "grey35", "#D55E00", "#0072B2", "grey55")
    matplot(mu0_seq, log_bf, type = "b", col = cols, lty = 1:5, pch = c(16, 1:4), xaxt = "n",
            xlab = expression(mu[0]), ylab = "log BF10", ylim = limits)
    axis(1, at = mu0_seq)
    legend("top", legend = colnames(PET_BF10), col = cols, lty = 1:5, pch = c(16, 1:4), horiz = TRUE, bty = "n")
  })

})

testthat::test_that("Bem BMA models", {
  set.seed(1)

  data(Bem2011, package = "RoBMA")
  Bem2011_reverse   <- Bem2011
  Bem2011_reverse$d <- -Bem2011_reverse$d

  fit_BMA <- scenario_fit("fit_BMA", {
    tmp <- BMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1)
    tmp <- add_loo(tmp)
    return(tmp)
  })
  fit_RoBMA <- scenario_fit("fit_RoBMA", {
    tmp <- RoBMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                 adapt = 5000, burnin = 5000, sample = 20000)
    tmp <- add_loo(tmp)
    return(tmp)
  }, cache_version = 1L)
  fit_RoBMA_reverse <- scenario_fit("fit_RoBMA_reverse", {
    RoBMA(yi = d, sei = se, data = Bem2011_reverse, measure = "SMD", effect_direction = "negative", seed = 1,
          adapt = 5000, burnin = 5000, sample = 20000)
  }, cache_version = 1L)
  fit_BMA_con <- scenario_fit("fit_BMA_con", {
    tmp <- BMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
               prior_effect_null = FALSE)
    tmp <- add_loo(tmp)
    return(tmp)
  })
  fit_RoBMA_con <- scenario_fit("fit_RoBMA_con", {
    tmp <- RoBMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1,
                 prior_effect_null = FALSE,
                 adapt = 5000, burnin = 5000, sample = 20000)
    tmp <- add_loo(tmp)
    return(tmp)
  }, cache_version = 1L)

  ### simple summary ----
  scenario_text("fit_BMA_summary",   {summary(fit_BMA)})
  scenario_text("fit_RoBMA_summary", {summary(fit_RoBMA)})
  scenario_text("fit_BMA_summary_con",   {summary(fit_BMA_con)})
  scenario_text("fit_RoBMA_summary_con", {summary(fit_RoBMA_con)})
  scenario_text("fit_BMA_summary_con2",   {summary(fit_BMA, conditional = TRUE)})
  scenario_text("fit_RoBMA_summary_con2", {summary(fit_RoBMA, conditional = TRUE)})

  scenario_text("fit_BMA_summary_models",   {summary_models(fit_BMA)})
  scenario_text("fit_RoBMA_summary_models", {summary_models(fit_RoBMA)})

  ### Posterior model probabilities ----
  # Column widths are joint model probabilities. Start with overall bias
  # inclusion, then show which bias adjustment each model uses.
  scenario_text("posterior-model-probabilities", {
    models <- summary_models(fit_RoBMA, type = "individual", include_mcmc_diagnostics = FALSE)
    individual <- models[["individual"]]
    models[["individual"]] <- individual[order(individual[["post_prob"]], decreasing = TRUE), ]
    models
  })
  scenario_plot("posterior-model-matrix", {
    plot_models(fit_RoBMA, legend = TRUE)
  })
  scenario_plot("posterior-model-bias-members", {
    plot_models(fit_RoBMA, parameter = "bias", component_view = "individual",
                plot_type = "ggplot")
  })

  ### effect direction symmetry ----
  fit_RoBMA_reverse_coef       <- coef(fit_RoBMA_reverse)
  fit_RoBMA_reverse_coef["mu"] <- -fit_RoBMA_reverse_coef["mu"]
  scenario_text("fit_RoBMA_reverse_coefficients", {data.frame(
    standard          = coef(fit_RoBMA),
    reverse_corrected = fit_RoBMA_reverse_coef
  )})
  scenario_text("fit_RoBMA_reverse_fitted", {data.frame(
    standard          = fitted(fit_RoBMA),
    reverse_corrected = -fitted(fit_RoBMA_reverse)
  )})

  fit_RoBMA_models         <- summary_models(fit_RoBMA,         type = "individual")[["individual"]][["post_prob"]]
  fit_RoBMA_reverse_models <- summary_models(fit_RoBMA_reverse, type = "individual")[["individual"]][["post_prob"]]
  scenario_plot("fit_RoBMA_reverse_model_probabilities", {
    plot(fit_RoBMA_models, fit_RoBMA_reverse_models,
         xlim = c(0, 0.3), ylim = c(0, 0.3), pch = 16,
         xlab = "Standard", ylab = "Reverse direction")
    abline(a = 0, b = 1, lty = 2)
  })


  ### basic fit plots ----
  set.seed(1)
  scenario_plot("fit_average_posterior_mu", {
    par(mar = c(4, 4, 1, 4))
    plot(fit_BMA, "mu", ylim = c(0, 12.5), xlim = c(-0.5, 0.5), ylim2 = c(0, 1), prior = TRUE)
    lines(fit_BMA, "mu", density_method = "qCMDE", lty = 2)

    lines(fit_RoBMA, "mu", col = "blue")
    lines(fit_RoBMA, "mu", density_method = "qCMDE", lty = 2, col = "blue", density_control = list(samples = 2000))
  })

  set.seed(1)
  scenario_plot("fit_conditional_posterior_mu", {
    plot(fit_BMA, "mu", ylim = c(0, 12.5), xlim = c(-0.5, 0.5), prior = TRUE, conditional = TRUE)
    lines(fit_BMA, "mu", density_method = "IWMDE", lty = 2, conditional = TRUE)
    lines(fit_BMA_con, "mu", density_method = "IWMDE", lty = 3)

    lines(fit_RoBMA, "mu", col = "blue", conditional = TRUE)
    # fails on ESS
    # lines(fit_RoBMA, "mu", density_method = "qCMDE", lty = 2, col = "blue", density_control = list(samples = Inf), conditional = TRUE)
    lines(fit_RoBMA_con, "mu", density_method = "qCMDE", lty = 3, col = "blue", density_control = list(samples = 3000))
  })

  ### bias specific plots ----
  set.seed(1)
  scenario_plot("fit_RoBMA_weight", {plot_weightfunction(fit_RoBMA)})
  scenario_plot("fit_RoBMA_PET",    {plot_pet_peese(fit_RoBMA, ylim = c(-1, 5), xlim = c(0, 1))})

  ### fit specific plots ----
  set.seed(1)
  z_fit_BMA   <- as_zplot(fit_BMA)
  z_fit_RoBMA <- as_zplot(fit_RoBMA)

  scenario_plot("zplot_averaged", {
    hist(z_fit_RoBMA, from = -4)

    lines(z_fit_BMA)
    lines(z_fit_RoBMA, col = "blue")
  })

  set.seed(1)
  scenario_plot("funnel_BMA",   {funnel(fit_BMA)})
  scenario_plot("funnel_RoBMA", {funnel(fit_RoBMA)})

  set.seed(1)
  scenario_plot("qqnorm_BMA",   {qqnorm(fit_BMA)})
  scenario_plot("qqnorm_RoBMA", {qqnorm(fit_RoBMA)})

  ### hypotheses ----

  # Compare with fit_RoBMA's displayed product-space BF and its reported error.
  scenario_text("density_test_at_0", rbind(
    hypothesis(fit_RoBMA,     hypothesis = "mu = 0", density_method = "qCMDE", density_control = list(samples = 2000), conditional = TRUE),
    hypothesis(fit_RoBMA_con, hypothesis = "mu = 0", density_method = "qCMDE", density_control = list(samples = 2000))
  ))

  scenario_text("density_ineq", rbind(
    hypothesis(fit_BMA, hypothesis = "mu > 0.2 vs mu < 0.2", conditional = FALSE), # model-averaged fit
    hypothesis(fit_BMA,     hypothesis = "mu > 0.2 vs mu < 0.2", conditional = TRUE),
    hypothesis(fit_BMA_con, hypothesis = "mu > 0.2 vs mu < 0.2")
  ))

  # check loo comparison works
  scenario_text("fit_loo_comparison_RoBMA", {loo_model_weights(fit_BMA, fit_BMA_con, fit_RoBMA, fit_RoBMA_con)})

})
