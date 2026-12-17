test_that("retained random-slope selection fits cleanly and supports marglik and LOO", {
  skip_on_cran()
  set.seed(101L)
  d <- data.frame(
    yi = c(0.12, 0.35, -0.05, 0.28, 0.19, 0.42, 0.08, 0.31, 0.15, 0.22, -0.02, 0.38),
    vi = rep(c(0.04, 0.06, 0.05), 4L),
    x = rep(c(-1, 1), 6L),
    study = factor(rep(1:6, each = 2L)),
    obs = factor(1:12)
  )
  fit <- suppressWarnings(bselmodel.mv(
    yi = yi, V = vi, mods = ~ x,
    random = list(~ 1 + x | study, ~ 1 | obs),
    data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    chains = 2L, adapt = 150L, burnin = 150L, sample = 200L, seed = 1L, silent = TRUE
  ))
  expect_s3_class(fit, "brma")
  ml <- suppressWarnings(add_marglik(fit, repetitions = 1L, maxiter = 200L, silent = TRUE))
  expect_true(is.finite(BayesTools::logml(ml)))
  ll <- suppressWarnings(add_loo(fit))
  expect_true(is.finite(loo::loo(ll)$estimates["elpd_loo", "Estimate"]))
})

test_that("auto one-to-one random intercept blocks marginalize alongside mean_centered parents", {
  skip_on_cran()
  set.seed(202L)
  grp <- factor(rep(1:6, each = 4L))
  d <- data.frame(
    yi = rnorm(24L, rep(c(-0.3, 0.2, 0.5, -0.1, 0.4, 0.0), each = 4L), 0.25),
    vi = rep(0.04, 24L),
    x = seq(-1, 1, length.out = 24L),
    grp_study = grp,
    study = factor(seq_len(24L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, mods = ~ x,
    random = list(~ 1 | grp_study, ~ 1 | study),
    data = d, measure = "SMD",
    prior_heterogeneity = prior_random(
      grp_study = random_block(parameterization = "mean_centered")
    ),
    chains = 2L, adapt = 250L, burnin = 250L, sample = 400L, seed = 2L, silent = TRUE
  ))
  expect_identical(fit$analysis$random_backend$grp_study$mode, "mean_centered")
  expect_identical(fit$analysis$random_backend$study$mode, "marginal")
  s <- summary(fit)
  expect_true(all(c("tau_total", "tau2_prop(component 1)", "tau2_prop(component 2)") %in% rownames(s$estimates)))
  expect_equal(length(s$estimates_random), 0L)
  expect_lt(max(s$estimates[, "R_hat"], na.rm = TRUE), 1.1)
})

test_that("joint bias-location sampler mixes well across PET/PEESE and selection branches", {
  skip_on_cran()
  set.seed(305L)
  se <- seq(0.08, 0.35, length.out = 20L)
  d <- data.frame(y = rnorm(20L, 0.25 + 0.5 * se, sqrt(se^2 + 0.02)), se = se)
  fit <- suppressWarnings(RoBMA(
    yi = d$y, sei = d$se, measure = "SMD",
    chains = 2L, adapt = 250L, burnin = 250L, sample = 500L, seed = 1L, silent = TRUE
  ))
  s <- summary(fit)
  expect_lt(max(s$estimates[, "R_hat"], na.rm = TRUE), 1.05)
  expect_gt(min(s$estimates[, "ESS"], na.rm = TRUE), 200)
})

test_that("structured CS random blocks deduplicate identical covariance kernels", {
  set.seed(303L)
  d <- data.frame(
    yi = rnorm(18L, 0.2, 0.3),
    vi = rep(0.04, 18L),
    cluster = factor(rep(1:3, each = 6L)),
    id = factor(seq_len(18L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, random = ~ cs(id | cluster),
    data = d, measure = "SMD",
    chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 3L, silent = TRUE
  ))
  prog_lines <- strsplit(fit$analysis$fit$model$program, "\n", fixed = TRUE)[[1L]]
  expect_lte(sum(grepl("^\\s*kernelWeight\\[", prog_lines)), 2L)
})

test_that("indicator-basis US brma.mv preserves 5.0.0 default summary layout", {
  set.seed(404L)
  d <- data.frame(
    yi = rnorm(16L, rep(c(0.5, -0.5), 8L), 0.3),
    vi = rep(0.05, 16L),
    type = factor(rep(c("sens", "spec"), 8L)),
    id = factor(rep(1:8, each = 2L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, mods = ~ 0 + type,
    random = ~ us(0 + type | id),
    data = d, measure = "SMD",
    set_contrast_factor_predictors = c(type = "independent"),
    chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 4L, silent = TRUE
  ))
  s <- summary(fit)
  expect_true(all(c("tau_common", "tau2_mult(type[sens])", "tau2_mult(type[spec])", "rho(type[sens],type[spec])") %in% rownames(s$estimates)))
  expect_equal(length(s$estimates_random), 0L)
})

test_that("malformed pub_groups is rejected by the C selection entrypoint", {
  spec <- list(
    y = c(0.2, 0.3), se = c(0.1, 0.1), cuts = 1.96, reflected = 0,
    bin = c(1, 2), pub_groups = c(1, 2, 3), best = FALSE,
    ranks = matrix(c(1, 2), nrow = 1L), opt_base = c(0, 1, 1, 1e-4, 5e-3, 1, 0),
    branch = 1L, omega = matrix(c(1, 0.5), nrow = 1L),
    loc = matrix(c(0, 0), nrow = 1L), fixed = matrix(c(0.01, 0, 0, 0.01), nrow = 2L),
    kernels = list(), weights = matrix(0, nrow = 1L, ncol = 0L),
    roots = list(), root_index = integer(0)
  )
  expect_error(
    .Call(RoBMA:::C_rm_selection_eval_block, spec, FALSE, 1L),
    "publication group"
  )
})

test_that("parameter_ref parser and formatter handle qualified, nested, and factor labels", {
  r1 <- RoBMA:::.parse_parameter_ref("(mu) article: tau2_prop(pairing)")
  expect_true(r1$mu_prefix)
  expect_identical(r1$owner, "article")
  expect_identical(r1$key, "tau2_prop")
  expect_identical(r1$arg, "pairing")
  expect_identical(r1$family, "proportion")
  expect_identical(RoBMA:::.format_parameter_ref(r1, include_mu = TRUE), "(mu) article: tau2_prop(pairing)")

  r2 <- RoBMA:::.parse_parameter_ref("a:b: tau(x)", blocks = c("a", "a:b"))
  expect_identical(r2$owner, "a:b")
  expect_identical(r2$key, "tau")
  expect_identical(r2$arg, "x")

  r3 <- RoBMA:::.parse_parameter_ref("rho(a: b, c: d)")
  expect_null(r3$owner)
  expect_identical(r3$key, "rho")
  expect_identical(r3$arg, "a: b, c: d")
  expect_true(RoBMA:::.is_random_coordinate("rho(a: b, c: d)"))

  r4 <- RoBMA:::.parse_parameter_ref("foo[dif: a]")
  expect_null(r4$owner)
  expect_identical(r4$key, "foo[dif: a]")
  expect_false(RoBMA:::.is_random_coordinate("foo[dif: a]"))
})

test_that("scalar branch kind tagging assigns explicit tags and rejects conflicts", {
  p0 <- prior("point", list(0))
  p1 <- prior("normal", list(0, 1))
  b_fix <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p0, TRUE, 1))
  expect_identical(b_fix$kind, "fixed")

  b_dir <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p1, TRUE, 1))
  expect_identical(b_dir$kind, "direct")

  b_bad <- b_dir
  b_bad$exchange <- list(info = list(total = TRUE))
  b_bad$scale_shift <- list(prior = data.frame(mean = 0, sd = 1, probability = 1))
  expect_error(RoBMA:::.normalize_scalar_branch(b_bad), "Conflicting scalar branch modifiers")

  b_bad2 <- b_dir
  b_bad2$secondary <- list(id = "u", law = prior("beta", list(1, 1)), reverse = FALSE)
  expect_error(RoBMA:::.normalize_scalar_branch(b_bad2), "secondary split without a primary split")
})
