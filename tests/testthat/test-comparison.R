comparison_fit <- function(effect = .05, sample = 150L, y = c(.1, -.2, .15, .12, -.04, .09)) {
  brma(yi = y, sei = rep(.25, length(y)), measure = "GEN",
       prior_effect = prior("point", list(effect)),
       prior_heterogeneity = prior("point", list(0)),
       chains = 2L, sample = sample, burnin = 50L, adapt = 100L, seed = 41L,
       silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
}

test_that("constant predictive scores use exact uniform deletion weights", {
  a <- comparison_fit()
  x <- add_waic(add_loo(a))
  expect_null(.analysis(a)$results$loo)
  expect_identical(waic(x), .analysis(x)$results$waic)
  expect_identical(loo(x), .analysis(x)$results$loo)
  expect_equal(stats::nobs(x), 6L)
  expect_equal(dim(stats::logLik(x)), c(300L, 6L))
  expect_equal(as.numeric(stats::logLik(x)), as.numeric(log_lik(x)))
  expect_error(stats::AIC(x), "AIC.*not defined")
  expect_error(stats::BIC(x), "BIC.*not defined")
  expect_equal(loo(x)$diagnostics$pareto_k, rep(0, 6L))
  expect_equal(loo(x)$diagnostics$n_eff, rep(300, 6L))
  expect_equal(unname(loo_weights(x)), matrix(1 / 300, 300, 6L))
  expect_invisible(check_loo(x))
  expect_equal(loo(x)$estimates["elpd_loo", "Estimate"], sum(log_lik(x)[1L, ]))
  expect_equal(waic(x)$estimates["elpd_waic", "Estimate"], loo(x)$estimates["elpd_loo", "Estimate"])
  expect_error(loo_weights(x, x), "loo_model_weights")
  expect_error(add_loo(a, r_eff = c(1, 1)), "relative efficiency")
  # Updating creates a fresh PSIS object on all draws. The original weights remain unchanged.
  next_fit <- update(x, sample_extend = 20L, adapt = 50L)
  expect_equal(dim(loo_weights(next_fit)), c(340L, 6L))
  expect_equal(dim(loo_weights(x)), c(300L, 6L))
  expect_equal(dim(.analysis(next_fit)$results$waic), c(340L, 6L))
  expect_length(.analysis(update(x, sample_extend = 20L, adapt = 50L, recompute = "drop"))$results, 0)
})

test_that("score comparisons require identical target, data and metric", {
  a <- add_loo(comparison_fit())
  b <- add_loo(comparison_fit(-.08, sample = 200L))
  changed <- comparison_fit(y = rep(.2, 6))
  lpd <- cbind(log_lik(a)[1L, ], log_lik(b)[1L, ])
  expected <- loo::stacking_weights(lpd)
  expect_equal(as.numeric(loo_model_weights(a, b)), as.numeric(expected))
  expect_equal(as.numeric(loo::loo_model_weights(a, b)), as.numeric(expected))
  weights <- loo_model_weights(a, b, method = "pseudobma", BB = FALSE)
  expect_identical(names(weights), c("a", "b"))
  expect_equal(as.numeric(weights), as.numeric(loo::pseudobma_weights(lpd, BB = FALSE)))
  compare <- loo_compare(a, b)
  expect_equal(min(compare[, "elpd_diff"]), -abs(sum(lpd[, 1] - lpd[, 2])))
  expect_equal(loo_compare(loo(a), loo(b)), compare)
  expect_equal(loo::loo_compare(a, b), compare)
  expect_error(loo_compare(a, changed), "same outcome data")
  expect_error(loo_model_weights(a, changed), "same outcome data")
  expect_error(loo_compare(a, waic(b)), "separate")
  score <- loo(a)
  attr(score, "RoBMA_target") <- NULL
  expect_error(loo_compare(score, loo(b)), "same outcome data")
  score <- loo(a)
  attr(score, "RoBMA_target")$retained_context <- "another"
  expect_error(loo_compare(score, loo(b)), "same outcome data")
})

test_that("Bayes factors and model probabilities operate on complete joint evidence", {
  a <- add_marglik(comparison_fit())
  b <- add_marglik(comparison_fit(-.10))
  exact <- sum(log_lik(a)[1L, ] - log_lik(b)[1L, ])
  expect_equal(BayesTools::logml(a) - logml(b), exact)
  expect_equal(BayesTools::bf(a, b, log = TRUE)$bf, exact)
  expect_equal(bayes_factor(a, b)$bf, exp(exact))
  expect_s3_class(bf(a, b), "bf_default")
  expect_equal(BayesTools::bayes_factor(a, b)$bf, exp(exact))
  expect_equal(post_prob(a, b, prior_prob = c(3, 1)), c(a = plogis(exact + log(3)), b = plogis(-exact - log(3))))
  expect_identical(BayesTools::post_prob(a, b, prior_prob = c(0, 1)), c(a = 0, b = 1))
  expect_error(post_prob(a, b, prior_prob = c(0, 0)), "positive total")
  expect_error(bf(a, comparison_fit()), "add_marglik")
  expect_error(bf(a, add_marglik(comparison_fit(y = rep(1, 6)))), "same outcome data")
  expect_error(bridge_sampler(a), "No bridge")
})

test_that("cluster comparison checks partitions and retains both score caches", {
  fixed <- prior("point", list(0))
  fit <- function(id) {
    brma(yi = c(-.14, -.1, .08, .11, -.04, .11), sei = rep(.25, 6),
         cluster = id, measure = "SMD", prior_effect = fixed, prior_heterogeneity = fixed,
         prior_heterogeneity_allocation = prior("point", list(.5)),
         chains = 2L, sample = 150L, burnin = 100L, adapt = 200L, seed = 71L,
         silent = TRUE, convergence_checks = NULL)
  }
  a <- add_loo(add_loo(fit(rep(1:3, each = 2L))), unit = "cluster")
  b <- add_loo(fit(rep(1:3, 2L)), unit = "cluster")
  expect_equal(dim(loo_weights(a)), c(300L, 6L))
  expect_equal(dim(loo_weights(a, unit = "cluster")), c(300L, 3L))
  expect_equal(attr(loo(a, unit = "cluster"), "RoBMA_target")$partition, rep(1:3, each = 2L))
  expect_error(loo_compare(a, b, unit = "cluster"), "partition")
  # clusters of one estimate
  single <- loo(a)
  cluster <- single
  target <- attr(single, "RoBMA_target")
  attr(cluster, "RoBMA_target")[c("unit", "target", "partition", "cluster_partition")] <- list("cluster", "cluster_joint", seq_len(target$n), as.list(seq_len(target$n)))
  attr(cluster, "RoBMA_target")$sampling_deletion_policy <- NULL
  expect_equal(nrow(loo_compare(single, cluster)), 2L)
  # other labels of the same clusters
  score <- loo(a, unit = "cluster")
  attr(score, "RoBMA_target")$targets <- LETTERS[1:3]
  expect_equal(nrow(loo_compare(score, loo(a, unit = "cluster"))), 2L)
  expect_error(loo_compare(loo(a, unit = "cluster"), loo(a)), "same outcome data")
})

test_that("comparison metadata tracks the deletion target, not a Gaussian backend", {
  a <- comparison_fit()
  aa <- .analysis(a)
  b <- brma.mv(yi = aa$y, V = diag(aa$se^2), measure = "GEN",
    prior_effect = prior("point", list(-.10)), chains = 2L, sample = 80L,
    burnin = 50L, adapt = 100L, seed = 41L, silent = TRUE, convergence_checks = NULL)
  sa <- loo(a)
  sb <- loo(b)
  expect_identical(attr(sa, "RoBMA_target"), attr(sb, "RoBMA_target"))
  expect_identical(attr(sa, "RoBMA_target")$target, "estimate_log_score")
  expect_equal(nrow(loo_compare(sa, sb)), 2L)
  expect_equal(loo(a, r_eff = NA_real_)$diagnostics$r_eff, rep(1, nobs(a)))
  weights <- loo_model_weights(x = a, other = b, r_eff_list = list(1, 1))
  expect_identical(names(weights), c("x", "other"))
  expect_equal(sum(weights), 1)
  # Scores at sampled random effects give the same LOO but not the same WAIC.
  tamper <- function(x) {
    attr(x, "RoBMA_target")$sampled_effects <- "study"
    x
  }
  expect_no_warning(loo_compare(sa, tamper(sb)))
  expect_warning(compare <- loo_compare(waic(a), tamper(waic(b))), "(study)", fixed = TRUE, class = "RoBMA_waic_warning")
  expect_equal(compare, loo_compare(waic(a), waic(b)))
  # WAIC of older versions does not say whether it uses sampled effects
  old <- waic(a)
  attr(old, "RoBMA_target")$sampled_effects <- NULL
  expect_error(loo_compare(old, waic(b)), "Compute WAIC again")
})

test_that("stacking is stable for very small joint predictive densities", {
  y <- c(200, -200, 201, -201, 202, -202)
  a <- comparison_fit(.05, y = y)
  b <- comparison_fit(-.05, y = y)
  weights <- loo_model_weights(a, b)
  expect_equal(as.numeric(weights), c(.5, .5), tolerance = 1e-5)
  a <- add_marglik(a)
  b <- add_marglik(b)
  expect_warning(p <- post_prob(a, NULL, b), "ignored")
  expect_equal(p, post_prob(a, b))
})

test_that("product and best selection can be compared by LOO", {
  d <- data.frame(y = c(.15, .12, -.04, .09, .18, .07, .1, -.02), se = rep(.2, 8),
                  cl = factor(rep(1:4, each = 2L)), other = factor(rep(1:4, 2L)))
  point <- function(x) prior("point", list(x))
  fit <- function(rule, condition = "condition", ...) {
    model <- selection_model(other_random_effects = condition, weight_rule = rule, ...)
    bselmodel(yi = y, sei = se, data = d, cluster = cl, measure = "SMD",
      prior_effect = point(.1), prior_heterogeneity = point(.1),
      prior_heterogeneity_allocation = point(.25),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .6)), model = model),
      chains = 2L, sample = 350L, burnin = 150L, adapt = 500L, seed = 41L,
      silent = TRUE, convergence_checks = NULL)
  }
  product <- fit("product")
  best <- fit("best")
  for (unit in c("estimate", "cluster")) {
    a <- add_loo(product, unit = unit)
    b <- add_loo(best, unit = unit)
    expect_equal(nrow(loo_compare(a, b, unit = unit)), 2L)
    expect_equal(nrow(suppressWarnings(loo_compare(waic(product, unit = unit), waic(best, unit = unit)))), 2L)
  }
  target <- attr(log_lik(best), "RoBMA_target")
  # Scores that average over all effects do not depend on how the model declares them.
  expect_identical(target, attr(log_lik(fit("best", condition = "integrate")), "RoBMA_target"))
  # Publications across clusters keep the effects of the other clusters at their sampled values, not those of the deleted estimates.
  crossed <- fit("best", group = "other")
  expect_identical(target, attr(log_lik(crossed), "RoBMA_target"))
  expect_equal(nrow(suppressWarnings(loo_compare(add_loo(product), add_loo(crossed)))), 2L)
  scores <- suppressWarnings(list(waic(product), waic(crossed)))
  expect_no_warning(compare <- loo_compare(scores[[1L]], scores[[2L]]), class = "RoBMA_waic_warning")
  expect_equal(nrow(compare), 2L)
})

test_that("evidence generics are shared between the paired packages", {
  for (generic in c("bridge_sampler", "bf", "bayes_factor", "logml", "post_prob")) {
    expect_identical(getExportedValue("RoBMA", generic), getExportedValue("BayesTools", generic))
  }
})

test_that("a scalar numeric evidence comparison has a full-precision tabular value", {
  for (logarithm in c(FALSE, TRUE)) {
    value <- bf(.5, -1, log = logarithm)
    table <- as.data.frame(value)
    expect_identical(names(table), c("component", "parameter", "value"))
    expect_identical(as.character(table$parameter), if (logarithm) "log_BF" else "BF")
    expect_equal(table$value, if (logarithm) 1.5 else exp(1.5))
    expect_equal(data.frame(value), table)
  }
})

test_that("numeric repetitions keep the same estimate and summary layout as fitted models", {
  numerator <- c(-1, -3, -2)
  denominator <- c(-3, -4, -7)
  value <- bayes_factor(numerator, denominator, log = TRUE)
  table <- as.data.frame(value)
  expect_equal(data.frame(value), table)
  expect_identical(as.character(table$component), c(rep("repetitions", 3), rep("summary", 4)))
  expect_equal(table$value[1:3], numerator - denominator)
  expect_equal(table$value[4], median(numerator) - median(denominator))
  expect_equal(table$value[5:7], c(range(numerator - denominator), IQR(numerator - denominator)))
})
