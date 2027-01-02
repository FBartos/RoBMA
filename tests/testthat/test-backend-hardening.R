test_that("RoBMA does not shadow loo_compare, stats::covratio, or metafor generics", {
  # Plain loo::loo() objects (as from brms/rstanarm) still work through loo_compare()
  set.seed(11)
  ll1 <- matrix(stats::dnorm(rnorm(60), 0, 1, log = TRUE), nrow = 20, ncol = 3)
  ll2 <- matrix(stats::dnorm(rnorm(60), 0.1, 1, log = TRUE), nrow = 20, ncol = 3)
  l1 <- suppressWarnings(loo::loo(ll1))
  l2 <- suppressWarnings(loo::loo(ll2))
  cmp <- loo_compare(l1, l2)
  expect_true(inherits(cmp, "compare.loo"))

  # stats::covratio on base lm works
  lm_fit <- stats::lm(mpg ~ wt, data = mtcars)
  expect_equal(covratio(lm_fit), stats::covratio(lm_fit))

  # metafor generics forward cleanly to metafor when installed
  if (requireNamespace("metafor", quietly = TRUE)) {
    rma_fit <- metafor::rma(yi = c(0.1, 0.2, 0.0, 0.3), sei = c(0.2, 0.2, 0.2, 0.2))
    expect_true(is.list(blup(rma_fit)))
    expect_true(is.list(ranef(rma_fit)))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_silent(galbraith(rma_fit))
    expect_silent(radial(rma_fit))
    expect_silent(funnel(rma_fit))
    rma_mod <- metafor::rma(yi = c(0.1, 0.2, 0.0, 0.3), sei = c(0.2, 0.2, 0.2, 0.2), mods = ~ I(1:4))
    expect_silent(regplot(rma_mod))
  }
})

test_that("moderators named mu_x, x + mu_x, and rho resolve cleanly across all consumers", {
  d <- data.frame(
    y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1),
    se = rep(0.2, 6),
    x = 1:6,
    mu_x = c(4, 3, 6, 1, 2, 5),
    rho = (1:6) / 10
  )
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)

  fit_mu_x <- BMA(y, sei = se, data = d, mods = ~mu_x, measure = "OR",
                  sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 19,
                  silent = TRUE, convergence_checks = checks)
  co <- coef(fit_mu_x)
  expect_true("(mu) mu_x" %in% names(co))
  expect_s3_class(summary(fit_mu_x), "summary.brma")
  hyp <- hypothesis(fit_mu_x, "mu_x > 0")
  expect_true(is.finite(hyp$BF))
  hq <- hypothesis_quantities(fit_mu_x)
  expect_true("mu_x" %in% hq$term)
  pp_post <- prepare_plot(fit_mu_x, "posterior", parameter_mods = "mu_x", prior = TRUE)
  expect_identical(pp_post$kind, "posterior")
  expect_false(is.null(pp_post$payload$prior))
  pp_prior <- prepare_plot(fit_mu_x, "prior", parameter_mods = "mu_x")
  expect_identical(pp_prior$kind, "prior")

  fit_both <- BMA(y, sei = se, data = d, mods = ~x + mu_x, measure = "OR",
                  sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 21,
                  silent = TRUE, convergence_checks = checks)
  expect_setequal(unique(fit_both$analysis$design$terms), c("intercept", "x", "mu_x"))
  expect_true(all(c("(mu) x", "(mu) mu_x") %in% names(coef(fit_both))))
  expect_true(is.finite(hypothesis(fit_both, "x > 0")$BF))
  # The draws have both mu_x, the effect of x, and mu_mu_x
  expect_error(hypothesis(fit_both, "mu_x > 0"), "Write 'mu_mu_x'", fixed = TRUE, class = "BayesTools_hypothesis_ambiguous")
  expect_equal(hypothesis(fit_both, "mu_mu_x > 0", seed = 1L)$BF, hypothesis(fit_both, "mu_x > 0", component = "mods", seed = 1L)$BF)
  quantities <- hypothesis_quantities(fit_both)
  for (alias in quantities$alias[quantities$component == "location"]) expect_no_error(hypothesis(fit_both, paste(alias, "> 0")))

  fit_rho <- BMA(y, sei = se, data = d, mods = ~rho, measure = "OR",
                 sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 23,
                 silent = TRUE, convergence_checks = checks)
  sm <- summary_models(fit_rho)
  expect_true("Location: rho" %in% names(sm$marginal))
  expect_false("Heterogeneity allocation" %in% names(sm$marginal))
  pm <- prepare_plot(fit_rho, "models")
  rho_row <- pm$payload$rows[pm$payload$rows$owner == "rho", , drop = FALSE]
  expect_identical(rho_row$group, "Location")
  pp_rho <- prepare_plot(fit_rho, "posterior", parameter_mods = "rho", prior = TRUE)
  expect_identical(pp_rho$kind, "posterior")
  expect_false(is.null(pp_rho$payload$prior))
})

test_that("fitted objects strip caller environments from model.frame inputs", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  make_fit <- function() {
    sentinel_blob <- raw(100000)
    mf <- stats::model.frame(y ~ x + se, data = d)
    BMA(y, sei = se, data = mf, mods = ~x, measure = "OR",
        sample = 100, burnin = 50, adapt = 50, chains = 2, seed = 19,
        silent = TRUE, convergence_checks = checks)
  }
  f <- make_fit()
  expect_null(attr(f$analysis$raw_data, "terms", exact = TRUE))
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(f, tmp)
  f2 <- readRDS(tmp)
  expect_null(attr(f2$analysis$raw_data, "terms", exact = TRUE))
  expect_equal(coef(f2), coef(f))
})

test_that("attaching same-population results preserves zplot_brma class and record", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- BMA(y, sei = se, data = d, mods = ~x, measure = "OR",
           sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 19,
           silent = TRUE, convergence_checks = checks)
  z <- as_zplot(f, significance_level = 1.8)
  a <- suppressWarnings(add_waic(z))
  b <- as_zplot(suppressWarnings(add_waic(f)), significance_level = 1.8)
  expect_s3_class(a, "zplot_brma")
  expect_identical(a$zplot, z$zplot)
  expect_identical(class(summary(a))[1L], class(summary(b))[1L])
  a_loo <- suppressWarnings(add_loo(z))
  expect_s3_class(a_loo, "zplot_brma")
  expect_identical(a_loo$zplot, z$zplot)
  f2 <- BMA(y, sei = se, data = d, measure = "OR",
            sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 21,
            silent = TRUE, convergence_checks = checks)
  expect_true(inherits(suppressWarnings(loo_compare(loo(f), loo(f2))), "compare.loo"))
})

test_that("public boundary errors and warnings use RoBMA condition hierarchy and release wording", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- BMA(y, sei = se, data = d, mods = ~x, measure = "OR",
           sample = 100, burnin = 50, adapt = 50, chains = 2, seed = 19,
           silent = TRUE, convergence_checks = checks)
  expect_error(plot(f, "x", as_data = TRUE, density_method = "bad"), class = "RoBMA_unsupported_plot")
  expect_error(plot(f, "x", as_data = TRUE, density_method = "bad"), class = "RoBMA_error")
  expect_warning(predict(f, typo = TRUE), class = "RoBMA_unused_argument")
  err <- tryCatch(predict(f, newdata = d, type = "true"), error = identity)
  expect_s3_class(err, "RoBMA_unavailable")
  expect_s3_class(err, "RoBMA_error")
  expect_false(grepl("rewrite build", conditionMessage(err), fixed = TRUE))

  # All error classes inherit from RoBMA_error
  expect_error(BMA(y, sei = c(-0.1, rep(0.2, 5)), data = d, measure = "SMD"), class = "RoBMA_error")
  expect_error(plot_prior(f, parameter_mods = "x", component = "scale"), class = "RoBMA_error")
  expect_error(brma(y, sei = se, data = d, scale = ~x, prior_scale = list(intercept = prior("normal", list(0, 1)))),
               class = "RoBMA_error")
})

test_that("frame sanitization handles matrix dimnames (scale/poly), NULL list columns, and nested data frames", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  d$xs <- scale(d["x"])
  d$P <- stats::poly(d$x, 2)
  d$lst <- I(list("A", NULL, 1L, "D", NULL, 2L))
  e_nest <- new.env(parent = emptyenv())
  e_nest$secret <- 101L
  d$nested <- I(data.frame(v = 1:6))
  attr(d$nested, "leak") <- e_nest
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- brma(y, sei = se, data = d, measure = "SMD",
            sample = 80, burnin = 40, adapt = 200, chains = 1, seed = 41,
            silent = TRUE, convergence_checks = NULL)
  expect_s3_class(f, "brma")
  expect_null(attr(f$analysis$raw_data$nested, "leak", exact = TRUE))
})

test_that("Phase 2 parameter identity regressions: mu_x marginal means, (log_tau) scale, log_tau_x prior, cs rho", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1, -0.05, 0.25),
                  se = rep(0.2, 8),
                  x = c(-2, -1, 0, 1, 2, -1, 0, 1),
                  mu_x = c(1, -1, 2, -2, 0, 1, -1, 0),
                  log_tau_x = c(0, 1, -1, 2, -2, 1, 0, -1),
                  rho = c(1, -1, 0, 2, -1, 1, 0, -2),
                  g = factor(rep(c("a", "b"), 4)),
                  id = rep(1:4, each = 2))

  # 1. Marginal means for x and mu_x must be distinct (not repeat x)
  f_mux <- brma(y, sei = se, data = d, mods = ~ x + mu_x, measure = "SMD",
                sample = 80, burnin = 40, adapt = 200, chains = 1, seed = 42,
                silent = TRUE, convergence_checks = NULL)
  mm <- marginal_means(f_mux, parameter = c("x", "mu_x"), bf = FALSE)
  s_mm <- as.data.frame(summary(mm))
  expect_false(identical(s_mm$Mean[1:3], s_mm$Mean[4:6]))
  mm_only <- marginal_means(f_mux, parameter = "mu_x", bf = FALSE)
  expect_identical(mm_only$terms, "mu_x")

  # 2. (log_tau) x selects scale:x, NOT scale:log_tau_x
  f_sc <- brma(y, sei = se, data = d, scale = ~ x + log_tau_x, measure = "SMD",
               sample = 80, burnin = 40, adapt = 200, chains = 1, seed = 43,
               silent = TRUE, convergence_checks = NULL)
  h_a <- hypothesis(f_sc, "scale:x > 0", seed = 1L)
  h_b <- hypothesis(f_sc, "`(log_tau) x` > 0", seed = 1L)
  expect_true(is.numeric(h_a$BF) && length(h_a$BF) == 1L && is.finite(h_a$BF))
  expect_equal(h_a$BF, h_b$BF, tolerance = 1e-10)

  # 3. mods = ~log_tau_x, scale = ~x: the name has two meanings without a component
  f_lt <- brma(y, sei = se, data = d, mods = ~ log_tau_x, scale = ~ x, measure = "SMD",
               prior_mods = list(log_tau_x = prior("normal", list(0, 2))),
               sample = 80, burnin = 40, adapt = 200, chains = 1, seed = 44,
               silent = TRUE, convergence_checks = NULL)
  for (type in c("prior", "posterior", "diagnostic")) {
    expect_error(prepare_plot(f_lt, type, "log_tau_x"), "Write 'mu_log_tau_x'", fixed = TRUE, class = "BayesTools_hypothesis_ambiguous")
  }
  expect_error(hypothesis(f_lt, "log_tau_x > 0"), "'x' with component = \"scale\"", fixed = TRUE, class = "BayesTools_hypothesis_ambiguous")
  pr_mods <- prepare_plot(f_lt, "prior", "log_tau_x", component = "mods")
  expect_equal(prepare_plot(f_lt, "prior", "mu_log_tau_x")$payload$curves$y, pr_mods$payload$curves$y, tolerance = 1e-10)
  draws <- unclass(as_draws_matrix(f_lt))
  share <- function(...) hypothesis(f_lt, ..., include_probabilities = TRUE, density_method = "KDE")$posterior_prob_alt
  expect_equal(share("mu_log_tau_x > 0"), mean(draws[, "mu_log_tau_x"] > 0))
  expect_equal(share("log_tau_x > 0", component = "mods"), mean(draws[, "mu_log_tau_x"] > 0))
  expect_equal(share("x > 0", component = "scale"), mean(draws[, "log_tau_x"] > 0))
  hq <- hypothesis_quantities(f_lt)
  expect_false(anyDuplicated(hq$alias) > 0L)

  # 4. Explicit scale selection for scale = ~mu_x succeeds
  f_smux <- brma(y, sei = se, data = d, mods = ~ x, scale = ~ mu_x, measure = "SMD",
                 sample = 80, burnin = 40, adapt = 200, chains = 1, seed = 45,
                 silent = TRUE, convergence_checks = NULL)
  expect_no_error(hypothesis_quantities(f_smux))
  expect_no_error(prepare_plot(f_smux, "posterior", parameter_scale = "mu_x"))

  # 5. Moderator named rho collides with cs() random correlation at construction;
  #    POSIXlt unused column sanitizes without stack overflow; scale*x interaction rejected
  expect_error(
    brma.mv(y, sei = se, data = d, mods = ~ rho, random = ~ cs(g | id), measure = "SMD",
            sample = 40, burnin = 20, adapt = 20, chains = 1, seed = 46, silent = TRUE),
    class = "RoBMA_error"
  )
  d_ts <- d
  d_ts$ts <- as.POSIXlt(as.POSIXct("2026-01-01", tz = "UTC") + seq_len(nrow(d_ts)))
  expect_s3_class(brma(y, sei = se, data = d_ts, measure = "SMD",
                       sample = 40, burnin = 20, adapt = 100, chains = 1, seed = 47,
                       silent = TRUE, convergence_checks = NULL), "brma")
  d_sc <- d
  d_sc$scale <- d$x
  expect_error(
    brma(y, sei = se, data = d_sc, mods = ~ scale * rho, measure = "SMD",
         sample = 40, burnin = 20, adapt = 20, chains = 1, seed = 48, silent = TRUE),
    class = "RoBMA_error"
  )
})

test_that("external generic forwarding works without recursion for vif, funnel, and ranef", {
  car_pkg <- "car"
  if (nzchar(system.file(package = car_pkg))) {
    loadNamespace(car_pkg)
    m <- stats::lm(mpg ~ wt + cyl, data = mtcars)
    car_vif <- getExportedValue(asNamespace(car_pkg), "vif")
    expect_equal(vif(m), car_vif(m))
  }
  if (requireNamespace("metafor", quietly = TRUE)) {
    loadNamespace("metafor")
    d <- data.frame(yi = c(0.1, 0.2, -0.1, 0.3, 0.05), vi = rep(0.04, 5), x = 1:5)
    rma_fit <- metafor::rma(yi, vi, mods = ~ x, data = d)
    expect_equal(vif(rma_fit), metafor::vif(rma_fit))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(funnel(d$yi, sei = sqrt(d$vi)))
  }
})
