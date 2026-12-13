.plot_fixture <- function(formula = NULL, average = FALSE) {
  dat <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                    sei = rep(c(.15, .21, .24), 4), g = factor(rep(c("a","b"), 6)), x = 1:12)
  settings <- list(yi = dat$yi, sei = dat$sei, data = dat, measure = "GEN",
                   prior_unit_information_sd = 1, chains = 2L, sample = 250L, seed = 35L,
                   burnin = 100L, adapt = 500L, silent = TRUE,
                   convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  if (!is.null(formula)) settings$mods <- formula
  do.call(if (average) BMA else brma, settings)
}

test_that("quantile envelopes and centered radial coordinates have independent references", {
  fit <- .plot_fixture()
  qq <- stats::qqnorm(fit, type = "rstandard", smooth = FALSE, level = 90, as_data = TRUE)
  i <- seq_len(qq$K)
  expect_equal(qq$x, stats::qnorm(stats::ppoints(qq$K)))
  expect_equal(qq$y, sort(stats::rstandard(fit)$z), ignore_attr = TRUE)
  expect_equal(qq$envelope$lower, stats::qnorm(stats::qbeta(.05, i, 1 + qq$K - i)))
  expect_equal(qq$envelope$upper, -rev(qq$envelope$lower))
  centered <- galbraith(fit, center = TRUE, as_data = TRUE)
  a <- .analysis(fit)
  sd <- sqrt(a$se^2 + mean(a$draws[, "tau"])^2)
  expect_equal(centered$points$x, 1/sd)
  expect_equal(centered$points$z, (a$y - mean(a$draws[, "mu_intercept"]))/sd)
  expect_equal(centered$refline$z, c(0,0))
  expect_equal(centered$arc_ticks$z / centered$arc_ticks$x, centered$aty)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(radial(fit))
  expect_identical(stats::qqnorm(fit, type = "rstandard", smooth = FALSE, level = 90),
                   qq[c("x","y")])
  expect_s3_class(plot_diagnostic_density(fit, "mu", plot_type = "ggplot"), "ggplot")
  ac <- prepare_plot(fit, "diagnostic", "mu", type = "autocorrelation", lags = 4)
  expect_equal(ac$payload$values$x, rep(0:4, 2L))
  expect_equal(ac$payload$values$y[1L], 1)
  expect_error(prepare_plot(fit, "diagnostic", "mu", type = "autocorrelation", lags = 250L),
               class = "RoBMA_plot_data_error")
  expect_s3_class(plot_diagnostic_autocorrelation(fit, "mu", lags = 5, plot_type = "ggplot"), "ggplot")
})

test_that("funnel and bfunnel invert the requested pooled distribution", {
  fit <- .plot_fixture()
  a <- .analysis(fit)
  ordinary <- funnel(fit, sampling_bias = FALSE, as_data = TRUE)
  posterior <- bfunnel(fit, sampling_bias = FALSE, as_data = TRUE)
  expect_identical(ordinary$estimand, "plugin")
  expect_identical(posterior$estimand, "posterior_predictive")
  grid <- ordinary$refline$y
  mu <- a$draws[, "mu_intercept"]
  tau <- a$draws[, "tau"]
  expected <- mean(mu) + stats::qnorm(.975) * sqrt(mean(tau^2) + grid^2)
  expect_equal(ordinary$funnel_edge2$x, expected)
  for (j in c(1L, 50L, 100L)) {
    se <- posterior$refline$y[j]
    q <- posterior$funnel_edge1$x[j]
    expect_lt(abs(mean(stats::pnorm(q, mu, sqrt(tau^2 + se^2))) - .025), 1e-5)
  }
  expect_error(bfunnel(fit, residual = FALSE))
  avg <- .plot_fixture(average = TRUE)
  sample <- .analysis(avg)$draws
  mid <- bfunnel(avg, sampling_heterogeneity = FALSE, as_data = TRUE)$refline
  expect_equal(mid$x[1L], unname(stats::quantile(sample[, "mu_intercept"], .5, type = 1)))
})

test_that("regression bands honor covariates, conditional means and predictive variance", {
  fit <- .plot_fixture(~x * g)
  grid <- c(2, 6, 11)
  reg <- regplot(fit, mod = "x", by = "g", at = grid, pi = TRUE, si = TRUE,
                 sei = .2, as_data = TRUE)
  expected <- stats::predict(fit, newdata = expand.grid(x = grid, g = c("a","b")), quiet = TRUE)
  expect_equal(reg$pred$y, unname(colMeans(expected)))
  expect_equal(reg$pred$x, rep(grid, 2L))
  n <- nrow(expected)
  hd <- diff(stats::pbeta((0:n) / n, (n + 1) * .975, (n + 1) * .025))
  expect_lt(abs(reg$ci$upper[1L] - sum(sort(expected[, 1L]) * hd)), 1e-5)
  tau <- .analysis(fit)$draws[, "tau"]
  prob <- mean(stats::pnorm(reg$si$upper[2L], expected[, 2L], sqrt(tau^2 + .2^2)))
  expect_lt(abs(prob - .975), 1e-5)
  expect_error(radial(fit))
  expect_error(bfunnel(fit))
  cat <- prepare_plot(fit, "regplot", mod = "g")
  expect_identical(cat$payload$levels, c("a","b"))
  expect_identical(cat$payload$mod_type, "categorical")
})

test_that("detached scatter panels redraw without source data or random draws", {
  fit <- .plot_fixture()
  m <- .plot_fixture(~x)
  panels <- list(prepare_plot(fit, "qqnorm", type = "rstandard"),
                 prepare_plot(fit, "radial"), prepare_plot(fit, "funnel"),
                 prepare_plot(fit, "bfunnel", max_samples = 60L),
                 prepare_plot(m, "regplot", mod = "x"))
  bad <- panels[[1L]]
  bad$payload$rows[1L] <- bad$payload$rows[2L]
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  rm(fit, m)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(232)
  seed <- .Random.seed
  for (p in unserialize(serialize(panels, NULL))) {
    expect_invisible(draw_plot(p))
    expect_gt(length(ggplot2::ggplot_build(draw_plot(p, "ggplot"))$data), 0L)
  }
  expect_identical(.Random.seed, seed)
})

test_that("forest conversion stores study limits and pooled summaries", {
  skip_if_not_installed("metafor")
  fit <- .plot_fixture()
  p <- prepare_plot(fit, "forest", addpred = TRUE, atransf = exp)
  study <- p$payload$studies
  expect_equal(study$ci.lb, study$yi + stats::qnorm(.025) * study$sei)
  expect_equal(p$payload$prediction$estimate, mean(.analysis(fit)$draws[, "mu_intercept"]))
  data <- metafor::forest(fit, addpred = TRUE, as_data = TRUE)
  expect_s3_class(data, "metafor_forest.brma")
  expect_equal(data$prediction, p$payload$prediction)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(p))
  expect_invisible(metafor::forest(data))
  expect_error(prepare_plot(fit, "forest", atransf = function(x) x))
})

test_that("a detached forest uses the stored study and posterior intervals on ggplot", {
  fit <- .plot_fixture()
  records <- lapply(c("line", "bar", "polygon"), function(style) {
    prepare_plot(fit, "forest", addpred = TRUE, predstyle = style, atransf = exp)
  })
  bare <- prepare_plot(fit, "forest", addfit = FALSE)
  bad <- records[[1L]]
  bad$payload$forest_args$slab[1L] <- "changed"
  expect_error(draw_plot(bad, "ggplot"), class = "RoBMA_plot_data_error")
  rm(fit)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(917)
  before <- .Random.seed
  for (record in unserialize(serialize(records, NULL))) {
    p <- record$payload
    chart <- draw_plot(record, "ggplot")
    expect_s3_class(chart, "ggplot")
    layers <- ggplot2::ggplot_build(chart)$data
    expect_equal(layers[[2L]]$x, p$studies$ci.lb)
    expect_equal(layers[[2L]]$xend, p$studies$ci.ub)
    expect_equal(layers[[3L]]$x, p$studies$yi)
    expect_equal(layers[[3L]]$y, rev(seq_len(nrow(p$studies))))
    pi <- layers[[4L]]
    expect_equal(range(pi$x, pi$xend), c(p$prediction$pi.lb, p$prediction$pi.ub))
    ci <- layers[[length(layers)]]
    expect_equal(range(ci$x), c(p$prediction$ci.lb, p$prediction$ci.ub))
    expect_equal(as.numeric(chart$scales$get_scales("x")$labels(0)), 1)
    print(chart)
  }
  expect_length(ggplot2::ggplot_build(draw_plot(bare, "ggplot"))$data, 3L)
  expect_identical(before, .Random.seed)
})

test_that("both funnel renderers put the most precise estimates at the top", {
  fit <- .plot_fixture()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (kind in c("funnel", "bfunnel")) {
    panel <- prepare_plot(fit, kind)
    draw_plot(panel)
    expect_lt(diff(graphics::par("usr")[3:4]), 0)
    graph <- draw_plot(panel, "ggplot")
    expect_equal(graph$scales$get_scales("y")$transform(c(0, 1)), c(0, -1))
  }
})
