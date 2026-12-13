test_that("a zplot is a design-weighted density with threshold summaries", {
  y <- c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02)
  se <- rep(c(.15, .21, .24), 4)
  fit <- brma(yi = y, sei = se, measure = "GEN", prior_unit_information_sd = 1,
              chains = 2L, sample = 250L, seed = 35L, burnin = 100L, adapt = 500L,
              silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  z <- as_zplot(fit, significance_level = 1.8, max_samples = Inf)
  raw <- .analysis(fit)$draws
  mu <- raw[, "mu_intercept"]
  tau <- raw[, "tau"]
  probabilities <- vapply(se, function(s) {
    sd <- sqrt(tau^2 + s^2)
    stats::pnorm(-1.8 * s, mu, sd) + stats::pnorm(1.8 * s, mu, sd, lower.tail = FALSE)
  }, numeric(length(mu)))
  expect_equal(z$zplot$estimates$EDR, rowMeans(probabilities), tolerance = 1e-5)
  expect_equal(z$zplot$estimates$weights, rep(1, nrow(raw)))
  expect_identical(as.data.frame(z), as.data.frame(summary(z)))
  line <- graphics::lines(z, by = .5, as_data = TRUE, max_samples = Inf)
  i <- which(line$x == 1)
  expected <- rowMeans(vapply(se, function(s) s * stats::dnorm(s, mu, sqrt(tau^2 + s^2)), numeric(length(mu))))
  expect_equal(line$y[i], mean(expected))
  n <- length(expected)
  hd <- diff(stats::pbeta((0:n) / n, (n + 1) * .975, (n + 1) * .025))
  expect_equal(line$y_uCI[i], sum(sort(expected) * hd), tolerance = 1e-5)
  bars <- graphics::hist(z, from = -1, to = 1, by = .3, as_data = TRUE)
  expect_equal(sum(bars$density * bars$breaks), mean(abs(y/se) <= 1))
  data <- prepare_plot(z, "zplot", plot_extrapolation = TRUE, by.lines = .5)
  expect_equal(data$payload$fitted, line)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::hist(z, from = -4)
  expect_no_error(graphics::lines(z, col = "blue"))
  detached <- prepare_plot(z, "zplot_lines", from = -1, to = 1, by = .5)
  expect_no_error(draw_plot(detached, add = TRUE))
  expect_no_error(draw_plot(detached, "ggplot", add = TRUE))
  expect_equal(data$payload$extrapolated, line)
  bad <- data
  bad$payload$fitted$y[1L] <- NA_real_
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  updated <- stats::update(z, sample_extend = 50L, adapt = 500L)
  expect_length(updated$zplot$estimates$EDR, 600L)
  expect_identical(updated$zplot$data$significance_level, 1.8)
  expect_false(inherits(stats::update(z, sample_extend = 10L, adapt = 500L, recompute = "drop"), "zplot_brma"))
  expect_s3_class(plot(z, plot_type = "ggplot"), "ggplot")
  expect_s3_class(zplot(fit, plot_type = "ggplot"), "ggplot")
  rm(fit, z, updated)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(135)
  before <- .Random.seed
  expect_invisible(draw_plot(data))
  expect_gt(length(ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data), 3L)
  expect_identical(.Random.seed, before)
})

test_that("a selected zplot retains jumps, exemption weights and inverse selection scaling", {
  y <- c(.3, .15, -.2, .4, .21, -.1)
  se <- rep(.2, 6)
  exempt <- c(TRUE, rep(FALSE, 5))
  fixed <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .4)))
  fit <- bselmodel(yi = y, sei = se, measure = "SMD", prior_bias = fixed,
                   effect_direction = "positive", bias_exempt = exempt,
                   prior_effect = prior("point", list(0)),
                   prior_heterogeneity = prior("point", list(0)),
                   chains = 1, sample = 10, adapt = 0, burnin = 0, seed = 13, silent = TRUE, convergence_checks = NULL)
  z <- as_zplot(fit)
  norm <- .025 + .975 * .4
  weight <- (1 + 5 / norm) / 6
  expect_equal(z$zplot$estimates$EDR, rep(.05, 10), tolerance = 1e-5)
  expect_equal(z$zplot$estimates$weights, rep(weight, 10))
  line <- graphics::lines(z, as_data = TRUE)
  at <- which(abs(line$x - stats::qnorm(.975)) < 1e-12)
  expect_length(at, 2L)
  height <- stats::dnorm(stats::qnorm(.975))
  expect_equal(line$y[at], height * (1 + 5 * c(.4, 1) / norm) / 6)
  extrapolated <- graphics::lines(z, as_data = TRUE, extrapolate = TRUE)
  expect_equal(extrapolated$y, stats::dnorm(extrapolated$x) * weight)
  p <- prepare_plot(z, "zplot", plot_extrapolation = TRUE)
  expect_equal(p$payload$thresholds, stats::qnorm(.975))
  expect_true(any(abs(p$payload$histogram$x + p$payload$histogram$breaks/2 - stats::qnorm(.975)) < 1e-12))
})

test_that("a random slope changes marginal discovery and precision at each observed design", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), se = .25,
                  x = 1:9, id = rep(1:3, each = 3))
  fit <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD", random = ~id(0 + x | id),
                 prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
                 chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE,
                 seed = 35L, convergence_checks = NULL)
  slope <- prepare_plot(fit, "diagnostic", "tau(x)", component = "random")$payload$values
  expect_equal(slope$y, rep(.3 / stats::sd(d$x), 300L), tolerance = 1e-5)
  sd <- sqrt(d$se^2 + (.3 * as.numeric(scale(d$x)))^2)
  threshold <- stats::qnorm(.975) * d$se
  expected <- mean(stats::pnorm(-threshold, .1, sd) + stats::pnorm(threshold, .1, sd, lower.tail = FALSE))
  z <- as_zplot(fit)
  expect_equal(z$zplot$estimates$EDR, rep(expected, 300L), tolerance = 1e-5)
  curve <- prepare_plot(z, "zplot_lines", from = -1, to = 1, by = 1)
  height <- vapply(-1:1, function(x) mean(d$se * stats::dnorm(x * d$se, .1, sd)), 0)
  expect_equal(curve$payload$curve$y, height, tolerance = 1e-5)
  expect_equal(prepare_plot(fit, "radial")$payload$points$x, 1 / sd, tolerance = 1e-5)
  expect_error(prepare_plot(fit, "bfunnel"), class = "RoBMA_unavailable")
  forest <- prepare_plot(fit, "forest", addpred = TRUE)
  expect_equal(forest$payload$prediction$pi.lb, .1, tolerance = 1e-5)
  expect_equal(forest$payload$prediction$pi.ub, .1, tolerance = 1e-5)
  other <- prepare_plot(fit, "forest", addpred = TRUE, newdata = data.frame(x = 9))
  expected_sd <- .3 * (9 - mean(d$x)) / stats::sd(d$x)
  expect_equal(other$payload$prediction$pi.ub, .1 + stats::qnorm(.975) * expected_sd, tolerance = 1e-5)
})
