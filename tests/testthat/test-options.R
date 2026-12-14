test_that("session option changes are exact and commit only after full validation", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  expect_identical(RoBMA.get_option("silent"), old$silent)
  expect_error(RoBMA.get_option("sil"), class = "RoBMA_input_error")
  expect_error(RoBMA.options(1), class = "RoBMA_input_error")
  expect_error(RoBMA.options(silent = TRUE, silent = FALSE), class = "RoBMA_input_error")
  expect_error(RoBMA.options(silent = !old$silent, max_cores = 0), class = "RoBMA_input_error")
  expect_identical(RoBMA.options(), old)
  expect_error(RoBMA.options(default_UISD.effect = -1), class = "RoBMA_input_error")
  expect_error(RoBMA.options(default_lograte.sd = NA_real_), class = "RoBMA_input_error")
  expect_error(RoBMA.options(sampler.gates = 0), class = "RoBMA_input_error")
  expect_error(RoBMA.options(sampler.joint = "unrecognized"), class = "RoBMA_input_error")
  expect_error(RoBMA.options(native_threads = 0L), class = "RoBMA_input_error")
  expect_error(RoBMA.options(cluster_likelihood.n_gamma=2),class="RoBMA_input_error")
  expect_invisible(RoBMA.options(silent = TRUE, max_cores = 1))
  expect_identical(RoBMA.get_option("max_cores"), 1L)
  expect_true(RoBMA.get_option("silent"))
})

test_that("fitting options govern newly declared laws and do not rewrite old fits", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  RoBMA.options(default_UISD.effect = .3, default_UISD.heterogeneity = .15,
                default_UISD.mods = .1, default_bias_weightfunction.alpha = .75)
  d <- data.frame(y = c(.1,.2,-.15,.25), se = .2, x = 1:4)
  fit <- brma(yi = y, sei = se, data = d, mods = ~x, measure = "GEN",
              prior_unit_information_sd = 2, only_priors = TRUE)
  do.call(RoBMA.options, old)
  a <- .analysis(fit, allow_prior = TRUE)
  expect_equal(a$priors$mu_intercept$parameters$sd, .6)
  expect_equal(a$priors$tau$parameters$sd, .3)
  expect_equal(a$priors$mu_x$parameters$sd, .2)
})

test_that("unit information uses all observations and the declared scale", {
  n <- c(100, 25, 30)
  s <- c(.08, .1, .2)
  reference <- sqrt(sum(n) / sum(s^-2))
  expect_equal(estimate_unit_information_sd(s, n), reference)
  expect_equal(estimate_unit_information_sd(s * 1e-160, n) / 1e-160, reference)
  expect_equal(estimate_unit_information_sd(s * 2, n), 2 * reference)
  for (bad in list(0, -1, NA, NULL, 1:2, c(1, NA, 3), c(0,1,1))) {
    expect_error(estimate_unit_information_sd(bad, n), class = "RoBMA_input_error")
    expect_error(estimate_unit_information_sd(s, bad), class = "RoBMA_input_error")
  }
})

test_that("public contrast matrices agree with the fitted design across axes", {
  for (k in 2:8) {
    levels <- letters[seq_len(k)]
    orthogonal <- contr.orthonormal(levels)
    centered <- contr.meandif(k)
    expect_equal(crossprod(orthogonal), diag(k - 1L), tolerance = 1e-12)
    expect_equal(rowSums(centered^2), rep(1, k), tolerance = 1e-12)
    expect_equal(colSums(centered), rep(0, k - 1L), tolerance = 1e-12)
    expect_identical(contr.independent(levels), diag(k))
    expect_identical(contr.meandif(levels, FALSE), diag(k))
    d <- BayesTools::bt_design(~group, data.frame(group = factor(levels)))
    expect_identical(unname(d$matrix[, -1L, drop = FALSE]), centered)
  }
  expect_error(contr.meandif(1), class = "RoBMA_input_error")
  expect_error(contr.independent(3, NA), class = "RoBMA_input_error")
})

test_that("the fit remembers requested and effective sampler policies independently", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options,old),add=TRUE)
  RoBMA.options(selection.sampler="jags.default",sampler.gates=FALSE,sampler.blocks=FALSE,
                sampler.joint="off",sampler.nested.weights=FALSE)
  f <- bselmodel(yi=c(.1,.2,-.12),sei=rep(.2,3),measure="SMD",sample=50,adapt=500,
                 burnin=100,chains=1,seed=12,silent=TRUE,convergence_checks=NULL)
  do.call(RoBMA.options,old)
  info <- selection_sampler_info(fit=f)
  expect_identical(attr(info,"effective"),"jags.default")
  expect_identical(attr(info,"requested")$sampler.joint,"off")
  expect_false(attr(info,"requested")$sampler.gates)
  expect_identical(attr(info,"assignments"),f$analysis$fit$execution$samplers)
  expect_equal(info$samplers,0L)
  expect_gt(length(attr(info,"assignments")),0L)
  expect_true(is.na(info$acceptance_rate))
})
