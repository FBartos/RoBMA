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
  radial_panel <- prepare_plot(fit, "radial", arc.res = 48L, aty = c(-.3, .1),
                               transf = function(x, pars) x + pars$offset, targs = list(offset = .3))
  expect_equal(nrow(radial_panel$payload$arc), 49L)
  expect_equal(as.numeric(radial_panel$payload$aty_labels), c(0, .4))
  expect_s3_class(draw_plot(radial_panel, "ggplot", back = "grey90", size = 2.5), "ggplot")
  qqpanel <- prepare_plot(fit, "qqnorm", type = "rstandard", smooth = FALSE)
  sizes <- seq(.9, 2, length.out = length(a$se))
  chart <- draw_plot(qqpanel, "ggplot", size = sizes, col.envelope = "teal", col.refline = "blue")
  layers <- ggplot2::ggplot_build(chart)$data
  expect_equal(layers[[length(layers)]]$size, sizes[qqpanel$payload$rows])
  expect_identical(unique(layers[[2L]]$colour), "teal")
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
  cat <- prepare_plot(.plot_fixture(~g), "regplot", mod = "g")
  expect_identical(cat$payload$levels, c("a","b"))
  expect_identical(cat$payload$mod_type, "categorical")
  set.seed(87L)
  seed <- .Random.seed
  styles <- list(jitter = .15, box.width = .4, col.ci = "orange", alpha.ci = .6, lcol = "red")
  graph <- do.call(draw_plot, c(list(cat, "ggplot"), styles))
  layers <- ggplot2::ggplot_build(graph)$data
  expect_identical(unique(layers[[1L]]$fill), "orange")
  expect_equal(layers[[1L]]$xmax - layers[[1L]]$xmin, rep(.4, 2L))
  expect_equal(diff(range(layers[[length(layers)]]$x)), 1.3, tolerance = 1e-5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(do.call(draw_plot, c(list(cat), styles)))
  expect_identical(.Random.seed, seed)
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

test_that("a portable forest includes study columns, transformed ticks and predictive density", {
  fit <- .plot_fixture()
  a <- .analysis(fit)
  columns <- cbind(study = seq_along(a$se), SE = a$se)
  p <- prepare_plot(fit, "forest", addpred = TRUE, predstyle = "shade", atransf = exp,
                    xlim = c(-4, 2), alim = c(-2, 1), at = log(c(.25, 1, 2)),
                    ilab = columns, ilab.xpos = c(-3.2, -2.6), ilab.pos = 2,
                    ilab.lab = c("ID", "SE"), header = c("Study", "OR"))
  expect_identical(p$payload$forest_args$ilab, columns)
  expect_equal(p$payload$forest_args$ylim, c(-3, nrow(columns) + 3))
  distribution <- p$payload$addpoly_args$preddist
  y <- distribution$density
  mass <- sum(diff(distribution$x) * (y[-1L] + y[-length(y)]) / 2)
  expect_equal(mass, 1, tolerance = .002)
  expect_equal(distribution$pi.lb, p$payload$prediction$pi.lb)
  expect_equal(distribution$pi.ub, p$payload$prediction$pi.ub)
  data <- as_metafor_forest(fit, addpred = TRUE, atransf = exp, ilab = columns)
  expect_identical(data$forest_args$sei, a$se)
  expect_identical(data$addpoly_args$atransf, exp)
  expect_equal(.forest_limits(3L, -1, -10, "line", 3), c(-13, 0))
  expect_error(prepare_plot(fit, "forest", ilab = columns[-1L, ]), class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(fit, "forest", predstyle = "bar"))
  rm(fit, a)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (style in c("shade", "dist")) {
    p$payload$addpoly_args$predstyle <- style
    detached <- unserialize(serialize(p, NULL))
    chart <- draw_plot(detached, "ggplot")
    expect_s3_class(chart, "ggplot")
    print(chart)
    if (requireNamespace("metafor", quietly = TRUE)) expect_invisible(draw_plot(detached))
  }
})

test_that("a retained random effect precedes selection in interval calculations", {
  cut <- stats::qnorm(.95)
  probs <- c(.025, .5, .975)
  law <- list(weights = matrix(c(.3, 1), 1L), cuts = cut)
  q <- .chart_conditioned(probs, .1, .14, .2, NULL, law, .12)
  actual <- vapply(q, function(x) stats::integrate(function(z) {
    mu <- .1 + .12 * z
    sd <- sqrt(.14^2 + .2^2)
    left <- stats::pnorm(cut * .2, mu, sd)
    full <- stats::pnorm(x, mu, sd)
    stats::dnorm(z) * (.3 * full + .7 * pmax(0, full - left)) / (1 - .7 * left)
  }, -Inf, Inf, rel.tol = 1e-8)$value, 0)
  expect_equal(actual, probs, tolerance = 1e-5)
  deterministic <- .chart_conditioned(probs, .1, 0, 0, NULL, law, .12)
  expect_equal(deterministic, stats::qnorm(probs, .1, .12))
  law$weights[1L] <- 0
  expect_error(.chart_conditioned(probs, .1, 0, 0, NULL, law, .12), class = "RoBMA_unavailable")
})

test_that("a precision moderator determines both the design and the sampling interval", {
  d <- data.frame(yi = seq(.2,.7,.1), sei = rep(c(.1,.2,.3), each = 2L), x = rep(1:2,3L))
  d$vi <- d$sei^2
  point <- function(x) prior("point", list(x))
  fit <- brma(yi = yi, sei = sei, data = d, mods = ~ x + sei + vi, measure = "SMD",
              standardize_continuous_predictors = FALSE, prior_effect = point(.1),
              prior_mods = list(x = point(.1), sei = point(1), vi = point(1)),
              prior_heterogeneity = point(0), chains = 1L, sample = 25L, seed = 49L,
              adapt = 0L, burnin = 0L, silent = TRUE, convergence_checks = NULL)
  at <- c(.1,.2,.3)
  panel <- prepare_plot(fit, "regplot", mod = "sei", at = at, si = TRUE)$payload
  expected <- .1 + mean(d$x) * .1 + at + at^2
  expect_equal(panel$pred$y, expected)
  expect_equal(panel$si$upper[1:3], expected + stats::qnorm(.975) * at, tolerance = 1e-5)
  grouped <- prepare_plot(fit, "regplot", mod = "x", by = "vi", at = 1:2, si = TRUE)$payload
  sei <- rep(sqrt(mean(d$vi) + c(-1,0,1) * stats::sd(d$vi)), each = 2L)
  expect_equal(grouped$sei, sei)
  expect_equal(grouped$pred$y, .1 + .1 * rep(1:2,3L) + sei + sei^2)
  expect_error(prepare_plot(fit, "regplot", mod = "sei", sei = .1), class = "RoBMA_input_error")
})
