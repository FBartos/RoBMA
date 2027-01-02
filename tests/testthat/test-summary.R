test_that("a model containing several bias branches keeps their separate joint counts", {
  branch <- c(2L, 3L, 2L, 1L, 3L, 3L)
  a <- list(draws = cbind(bias_indicator = branch), bias = list(kind = c("none", "PET", "PEESE")),
            events = cbind(intercept = TRUE, tau = FALSE, bias = branch != 1L))
  occupied <- .model_groups(a)
  expect_identical(unname(occupied), list(c(2L, 5L, 6L), c(1L, 3L), 4L))
})

test_that("one-state occupancy bounds retain their direction and unrounded probabilities", {
  rows <- list(Effect = .inclusion_row(rep(TRUE, 10), .25, rep(1:2, each = 5), TRUE, TRUE),
               Heterogeneity = .inclusion_row(rep(FALSE, 10), .25, rep(1:2, each = 5), TRUE, TRUE))
  forward <- .inclusion_bt_table(rows, "Inclusion", TRUE, "inc", "inclusion")
  reverse <- .inclusion_bt_table(rows, "Inclusion", TRUE, "inc", "inclusion", logBF = TRUE, BF01 = TRUE)
  expect_identical(forward$post_prob, c(1, 0))
  expect_equal(as.numeric(forward$inclusion_BF), c(27, 1/3))
  expect_identical(forward$cells$bound_operator, c(">", "<"))
  expect_equal(as.numeric(reverse$inclusion_BF), -log(c(27, 1/3)))
  expect_identical(reverse$cells$bound_operator, c("<", ">"))
  expect_true(all(is.na(forward$BF_error_percent)))
})

test_that("convergence checks distinguish fixed values from constant sampled trajectories", {
  a <- list(draws = cbind(mu_intercept = rep(0, 20), tau = rep(.2, 20)),
            chain = rep(1:2, each = 10), events = cbind(intercept = rep(TRUE, 20)),
            priors = list(mu_intercept = prior("normal", list(0, 1)), tau = prior("point", list(.2))),
            fit = list(model = list(groups = c(mu_intercept = "intercept", tau = "tau"))))
  expect_warning(.check_chains(a, set_convergence_checks()), class = "RoBMA_convergence_warning")
  expect_silent(.check_chains(a, set_convergence_checks(monitor = "tau")))
  expect_silent(.check_chains(a, set_convergence_checks(allow_not_assessable = TRUE)))
  expect_error(.check_chains(a, set_convergence_checks(monitor = "unknown")), class = "RoBMA_input_error")
  a$fit$model$gates <- c(intercept = "included")
  expect_warning(.check_chains(a, set_convergence_checks(monitor = "tau", check_indicators = TRUE)),
                 "intercept_indicator")
})

.summary_data <- function() {
  data.frame(y = c(.12, -.1, .2, .5, -.11, .13, .32, .04, .1, .44, -.01, -.02),
             se = rep(c(.18, .24, .3), 4), g = factor(rep(c("a", "b"), 6)))
}

test_that("summary diagnostics and data frames use the retained raw chain geometry", {
  skip_if_not_installed("rjags")
  fit <- brma(yi = y, sei = se, data = .summary_data(), measure = "GEN",
              prior_unit_information_sd = 1, chains = 2L, adapt = 100L, burnin = 100L,
              sample = 200L, seed = 41L, silent = TRUE,
              convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  record <- .analysis(fit)
  x <- record$draws[, "mu_intercept"]
  chains <- coda::mcmc.list(lapply(split(x, record$chain), coda::mcmc))
  s <- summary(fit)
  expect_s3_class(s, "summary.brma")
  expect_identical(rownames(s$estimates), c("mu", "tau"))
  expect_equal(s$estimates$Mean[1], mean(x))
  expect_equal(s$estimates$SD[1], stats::sd(x))
  expect_equal(s$estimates$MCMC_error[1], unname(summary(chains)$statistics[4]))
  expect_equal(s$estimates$ESS[1], unname(coda::effectiveSize(chains)))
  expect_equal(s$estimates$R_hat[1],
               unname(coda::gelman.diag(chains, autoburnin = FALSE, multivariate = FALSE)$psrf[1, 1]))
  expect_identical(as.data.frame(fit), as.data.frame(s))
  small <- as.data.frame(summary(fit, probs = c(.1, .9), include_mcmc_diagnostics = FALSE))
  expect_identical(names(small), c("component", "parameter", "Mean", "SD", "CI_0.1", "CI_0.9"))
  expect_equal(small$CI_0.1[1], unname(stats::quantile(x, .1)))
  expect_error(summary(fit, conditional = TRUE), class = "RoBMA_input_error")
  expect_error(summary(fit, probs = c(.5, .5)), class = "RoBMA_input_error")
  expect_error(summary_models(fit), class = "RoBMA_input_error")
})

test_that("factor summaries share one inclusion event while retaining level effects", {
  skip_if_not_installed("rjags")
  fit <- BMA(yi = y, sei = se, data = .summary_data(), mods = ~ g, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, adapt = 100L, burnin = 100L,
             sample = 300L, seed = 43L, silent = TRUE,
             convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  a <- .analysis(fit)
  active <- a$events[, "g"]
  effect <- a$draws[, "mu_g"]
  s <- summary(fit, conditional = TRUE, include_mcmc_diagnostics = FALSE)
  expect_identical(rownames(s$estimates_mods), c("intercept", "g[dif: a]", "g[dif: b]"))
  expect_equal(s$estimates_mods$Mean[2:3], c(-1, 1) * mean(effect))
  if (any(active)) {
    expect_equal(s$estimates_mods_conditional$Mean[2:3], c(-1, 1) * mean(effect[active]))
  } else {
    expect_true(all(is.na(s$estimates_mods_conditional$Mean[2:3])))
  }
  expect_equal(s$inclusion_mods$post_prob, mean(active))
  expect_equal(coef(fit)[["(mu) g (inclusion)"]], mean(active))
  expect_equal(coef(fit)[["(mu) g[dif: b]"]], mean(effect))
  flat <- as.data.frame(s)
  expect_true(all(c("inclusion location", "conditional location", "common") %in% flat$component))
  expect_false(any(c("ESS", "MCMC_error", "BF_error_percent") %in% names(flat)))
  marginal <- as.data.frame(summary_models(fit, include_mcmc_diagnostics = FALSE))
  expect_equal(nrow(marginal), 6L)
  joint <- as.data.frame(summary_models(fit, type = "individual", include_mcmc_diagnostics = FALSE))
  id <- 1L + a$events[, "intercept"] + 2L * active + 4L * a$events[, "tau"]
  expect_equal(joint$post_prob, tabulate(id, nbins = 8L) / nrow(a$draws))
  expect_equal(joint$prior_prob, rep(.125, 8))
  expect_error(summary_models(fit, type = "unexpected"), class = "RoBMA_input_error")
})

test_that("a single two-sided selection model reports each p-value interval once", {
  skip_if_not_installed("rjags")
  law <- prior_weightfunction("two-sided", steps = c(.05, .1), weights = wf_fixed(c(1, .8, .25)))
  fit <- bselmodel(yi = y, sei = se, data = .summary_data(), measure = "GEN",
                   prior_unit_information_sd = 1, prior_bias = law, chains = 1L,
                   adapt = 100L, burnin = 100L, sample = 100L, seed = 49L, silent = TRUE,
                   convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  reported <- summary(fit, include_mcmc_diagnostics = FALSE)$estimates_bias
  labels <- c("omega[0,0.05]", "omega[0.05,0.1]", "omega[0.1,1]")
  expect_identical(rownames(reported), labels)
  expect_equal(reported$Mean, c(1, .8, .25))
  expect_identical(grep("^omega", names(coef(fit)), value = TRUE), labels)
})

test_that("bias estimates condition on the requested mechanism", {
  skip_if_not_installed("rjags")
  fit <- RoBMA(yi = y, sei = se, data = .summary_data(), measure = "GEN",
               prior_unit_information_sd = 1, model_type = "PP", chains = 2L,
               adapt = 100L, burnin = 100L, sample = 300L, seed = 47L, silent = TRUE,
               convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  a <- .analysis(fit)
  kind <- a$bias$kind[a$draws[, "bias_indicator"]]
  s <- summary(fit, conditional = TRUE, include_mcmc_diagnostics = FALSE)
  for (term in c("PET", "PEESE")) {
    actual <- s$estimates_bias_conditional[term, "Mean"]
    if (any(kind == term)) {
      expect_equal(actual, mean(a$draws[kind == term, term]))
    } else expect_true(is.na(actual))
  }
  expect_equal(s$inclusion_components["Publication Bias", "post_prob"], mean(kind != "none"))
  expect_equal(nrow(as.data.frame(summary_models(fit, "individual", FALSE))), 12L)
})
