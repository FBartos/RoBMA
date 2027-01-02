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

test_that("a replicated estimate integrates conditional variability before adding sampling noise", {
  y <- c(.23,-.02,.08,.04,.18,-.21)
  se <- c(.20,.15,.13,.18,.23,.22)
  fit <- brma(yi = y, sei = se, measure = "SMD", prior_effect = prior("point", list(.1)),
              prior_heterogeneity = prior("point", list(.3)), sample = 25L, chains = 1L,
              adapt = 0L, burnin = 0L, silent = TRUE, seed = 12L, convergence_checks = NULL)
  control <- set_selection_likelihood_control(relative_tolerance = .005)
  z <- as_zplot(fit, conditioning_depth = "estimate", integration_control = control)
  gain <- .3^2 / (.3^2 + se^2)
  center <- .1 + gain * (y - .1)
  sd <- se * sqrt(1 + gain)
  q <- stats::qnorm(.975) * se
  p <- mean(stats::pnorm(-q, center, sd) + stats::pnorm(q, center, sd, lower.tail = FALSE))
  expect_equal(z$zplot$estimates$EDR, rep(p, 25L), tolerance = 1e-5)
  expect_identical(z$zplot$data$integration_control, control)
  expect_s3_class(print(z), "summary.zplot_brma")
  raw <- prepare_plot(z, "zplot_lines", from = -1, to = 1, by = 1, parallel = TRUE, cores = 1L)
  expect_equal(raw$payload$curve$y[2L], mean(se * stats::dnorm(0, center, sd)), tolerance = 1e-5)
  whole <- prepare_plot(fit, "zplot", conditioning_depth = "estimate",
                        from = -1, to = 1, by.lines = 1, dots_fit = list(integration_control = control))
  expect_equal(whole$payload$fitted, raw$payload$curve)
  expect_error(prepare_plot(z, "zplot_lines", integration_control = list()), class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(z, "zplot", dots_fit = list(integration_control = NULL)), class = "RoBMA_plot_data_error")
  expect_error(as_zplot(fit, conditioning_depth = "cluster"))
  expect_error(
    prepare_plot(z, "zplot", plot_ci = FALSE, plot_extrapolation = TRUE,
                 dots_fit = list(color = "red", col = "orange")),
    class = "RoBMA_plot_data_error"
  )
  style <- prepare_plot(z, "zplot", plot_ci = FALSE, plot_extrapolation = TRUE,
                        dots_fit = list(color = "red", linetype = 2, lwd = 2),
                        dots_extrapolation = list(col = "blue", lty = 3, linewidth = 3))
  chart <- draw_plot(style, "ggplot", color = "purple", linewidth = .5)
  layers <- ggplot2::ggplot_build(chart)$data
  expect_identical(unique(layers[[2L]]$colour), "red")
  expect_equal(unique(layers[[2L]]$linetype), 2)
  expect_equal(unique(layers[[3L]]$linewidth), 3)
})

test_that("a retained cluster normalizes selection inside a fresh-context integral", {
  d <- data.frame(y = c(.12, -.3, .04, .28, -.1, .4), study = rep(1:3, each = 2), obs = 1:6)
  common <- list(yi = d$y, vi = rep(.04,6), data = d, measure = "SMD", effect_direction = "positive",
                 prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
                 prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1,.3))),
                 chains = 1L, sample = 100L, burnin = 100L, adapt = 1000L, seed = 21L,
                 convergence_checks = NULL, silent = TRUE)
  cluster <- do.call(bselmodel, c(common, list(cluster = d$study,
    prior_heterogeneity_allocation = prior("point", list(.5)))))
  mv <- do.call(bselmodel.mv, c(common, list(random = ~1 | study)))
  control <- set_selection_likelihood_control(relative_tolerance = 1e-6)
  first <- as_zplot(cluster, integration_control = control)
  second <- as_zplot(mv, integration_control = control)
  shift <- function(u) .5 + sqrt(.5) * u
  within <- sqrt(1.5)
  cut <- stats::qnorm(.95)
  sig <- stats::qnorm(.975)
  inverse <- function(u) stats::dnorm(u) / (.3 + .7 * stats::pnorm(cut, shift(u), within, lower.tail = FALSE))
  integrate <- function(f) stats::integrate(f, -Inf, Inf, rel.tol = 1e-9)$value
  avg <- integrate(inverse)
  expected <- integrate(function(u) inverse(u) * (stats::pnorm(-sig, shift(u), within) +
    stats::pnorm(sig, shift(u), within, lower.tail = FALSE))) / avg
  expect_equal(mean(first$zplot$estimates$EDR), expected, tolerance = 1e-5)
  expect_equal(mean(first$zplot$estimates$weights), avg, tolerance = 1e-5)
  # One MV intercept has all random variance between studies.
  inverse_mv <- function(u) stats::dnorm(u) / (.3 + .7 * stats::pnorm(cut, .5 + u, 1, lower.tail = FALSE))
  mass_mv <- integrate(inverse_mv)
  expect_equal(mean(second$zplot$estimates$weights), mass_mv, tolerance = 1e-5)
  expect_equal(mean(second$zplot$estimates$EDR), integrate(function(u) inverse_mv(u) *
    (stats::pnorm(-sig, .5 + u) + stats::pnorm(sig, .5 + u, lower.tail = FALSE))) / mass_mv, tolerance = 1e-5)
  fitted <- function(x) prepare_plot(x, "zplot_lines", from = -1, to = 2, by = 1)$payload$curve
  line <- fitted(first)
  reference <- integrate(function(u) inverse(u) * stats::dnorm(0, shift(u), within))
  expect_equal(line$y[line$x == 0], .3 * reference, tolerance = 1e-5)
  # For one MV intercept all random variance is between studies.
  mv_y <- vapply(line$x, function(x) integrate(function(u) {
    stats::dnorm(u) * stats::dnorm(x, .5 + u, 1) /
      (.3 + .7 * stats::pnorm(cut, .5 + u, 1, lower.tail = FALSE))
  }), 0)
  mass <- ifelse(line$x < cut | (line$x == cut & duplicated(line$x, fromLast = TRUE)), .3, 1)
  expect_equal(mv_y * mass, fitted(second)$y, tolerance = 1e-5)
  unweighted <- prepare_plot(first, "zplot_lines", from = -1, to = 1, by = 1,
                             extrapolate = TRUE)$payload$curve
  expect_equal(unweighted$y[2L], reference, tolerance = 1e-5)
})

test_that("a best-result z projection retains both members of the publication event", {
  d <- data.frame(y = c(.48, -.07, .35, .02), sei = .2, paper = rep(1:2, each = 2L))
  plan <- selection_model(weight_rule = "best", group = "paper")
  fit <- bselmodel(yi = y, sei = sei, data = d, measure = "SMD", effect_direction = "positive",
                   prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.3)), model = plan),
                   prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                   chains = 1L, sample = 10L, adapt = 0L, burnin = 0L, seed = 41L,
                   convergence_checks = NULL, silent = TRUE)
  z <- as_zplot(fit)
  normalizer <- 1 - .7 * .95^2
  expect_equal(z$zplot$estimates$weights, rep(1 / normalizer, 10L), tolerance = 1e-5)
  expect_equal(z$zplot$estimates$EDR, rep(.05, 10L))
  expect_identical(z$zplot$target$fitted, "best")
  p <- prepare_plot(z, "zplot", plot_extrapolation = TRUE, from = -2, to = 2, by.lines = .5,
                    max_samples = 2L)$payload
  x <- p$fitted$x
  cut <- p$thresholds
  right <- x > cut | (x == cut & duplicated(x))
  expect_equal(p$fitted$y, stats::dnorm(x) * ifelse(right, 1, .05 + .3 * .95) / normalizer,
               tolerance = 1e-5)
  expect_equal(p$extrapolated$y, stats::dnorm(p$extrapolated$x) / normalizer, tolerance = 1e-5)
  expect_error(prepare_plot(fit, "funnel"), class = "RoBMA_unavailable")
  expect_equal(prepare_plot(fit, "funnel", sampling_bias = FALSE)$payload$refline$x, rep(0,100L),
               tolerance = 1e-5)
})

test_that("a zero reporting step vetoes a product row but a sibling may win", {
  d <- data.frame(id = factor(1:2), y = c(.6,.55), paper = c(1L,1L))
  V <- matrix(c(.04,.01,.01,.04), 2L)
  threshold <- stats::qnorm(.975)
  sd <- sqrt(.08)
  cut <- threshold * .2
  rho <- .01 / sd^2
  marginal <- function(y) stats::dnorm(y, .5, sd)
  sibling <- function(y) stats::pnorm(cut, .5 + rho * (y - .5), sd * sqrt(1 - rho^2), lower.tail = FALSE)
  both <- stats::integrate(function(y) marginal(y) * sibling(y), cut, Inf, rel.tol = 1e-10)$value
  either <- 2 * stats::pnorm(cut, .5, sd, lower.tail = FALSE) - both
  for (rule in c("product", "best")) {
    plan <- if (rule == "best") selection_model(weight_rule = "best", group = "paper") else selection_model()
    fit <- bselmodel.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
      prior_effect = prior("point", list(.5)), prior_heterogeneity = prior("point", list(.2)),
      prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,0)), model = plan),
      effect_direction = "positive", chains = 1L, adapt = 20L, burnin = 20L, sample = 20L,
      seed = 1L, parallel = FALSE, silent = TRUE, convergence_checks = NULL)
    panel <- prepare_plot(fit, "zplot", max_samples = 2L)
    line <- panel$payload$fitted
    y <- line$x * .2
    right <- line$x > threshold | (line$x == threshold & duplicated(line$x))
    probability <- if (rule == "product") right * sibling(y) / both else ifelse(right, 1, sibling(y)) / either
    expect_equal(line$y, .2 * marginal(y) * probability, tolerance = 1e-5)
    expect_equal(sum(line$x == threshold), 2L)
    if (rule == "product") expect_true(all(line$y[!right] == 0)) else expect_true(any(line$y[!right] > 0))
    expect_s3_class(draw_plot(panel, "ggplot"), "ggplot")
  }
})

test_that("a two-cluster zplot shares normalization and preserves the conditional event", {
  d <- data.frame(id = factor(1:4), pub = factor(c(1,1,2,2)), y = c(.5,.1,.4,.2))
  V <- diag(.036, 4L) + .004
  fit <- bselmodel.mv(yi = y, V = V, random = ~1 | pub / id, data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2))),
    effect_direction = "positive", chains = 1L, adapt = 500L, burnin = 100L, sample = 2L,
    seed = 1L, parallel = FALSE, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  grid <- c(-1,0,1,2,3)
  line <- prepare_plot(fit, "zplot_lines", from = -1, to = 3, by = 1)$payload$curve
  # Independent normal integration. For retained contexts u and v, the
  # common sampling factor t is inside one four-outcome denominator.
  reference <- function(i) {
    nodes <- seq(-8, 8, by = .2)
    mass <- stats::dnorm(nodes) * .2
    tau <- a$draws[i, "tau"]
    shares <- c(1 - a$draws[i, "rho"], a$draws[i, "rho"])
    between <- match("pub", names(a$mv$blocks))
    loading <- tau * sqrt(shares[between])
    sd <- sqrt(.036 + tau^2 * shares[3L - between])
    means <- a$draws[i, "mu_intercept"] + outer(nodes * loading, nodes * sqrt(.004), "+")
    cut <- stats::qnorm(.95)
    weight <- .2 + .8 * stats::pnorm(cut * .2, means, sd, lower.tail = FALSE)
    rest <- mass * t(weight^2)
    normalizer <- weight^2 %*% rest
    vapply(grid, function(z) {
      at <- stats::dnorm(z*.2, means, sd) * .2 * if (z > cut) 1 else .2
      numerator <- (weight * at) %*% rest
      sum(outer(mass, mass) * numerator / normalizer)
    }, 0)
  }
  expect_equal(line$y[match(grid, line$x)], (reference(1L) + reference(2L)) / 2, tolerance = 1e-5)
  expect_true(all(is.finite(line$y)))
})

test_that("a retained correlation crossing best groups cancels outside each publication", {
  d <- data.frame(id = 1:4, pub = rep(1:2,each = 2L), y = c(.45,.1,.4,.2))
  V <- .036 * diag(4) + .004
  plan <- selection_model(known_sampling_variance = "condition", weight_rule = "best", group = "pub")
  fit <- bselmodel.mv(y, V, data = d, random = ~1 | id, measure = "SMD",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    effect_direction = "positive", prior_bias = prior_weightfunction(steps = .025,
      weights = wf_fixed(c(1,.2)), model = plan), chains = 1L, sample = 4L, burnin = 10L,
    adapt = 500L, seed = 30L, silent = TRUE, convergence_checks = NULL)
  line <- prepare_plot(fit, "zplot_lines", from = -2, to = 3, by = .5, max_samples = 1L)$payload$curve
  # The two known errors in one publication have correlation .1. Given
  # those errors the two estimates have independent Normal innovations.
  nodes <- seq(-8,8,by = .1)
  mass <- stats::dnorm(nodes) * .1
  first <- .1 + .2 * nodes
  second <- .1 + .2 * outer(.1 * nodes, sqrt(.99) * nodes, "+")
  cut <- stats::qnorm(.975)
  missed <- stats::pnorm(cut * .2, second, .2)
  event <- 1 - .8 * stats::pnorm(cut * .2, first, .2) * missed
  published <- outer(mass,mass) / event
  right <- line$x > cut | (line$x == cut & duplicated(line$x))
  expected <- vapply(seq_along(right), function(i) {
    numerator <- if (right[i]) 1 else 1 - .8 * missed
    sum(published * numerator * .2 * stats::dnorm(.2 * line$x[i], first, .2))
  }, 0)
  expect_equal(line$y, expected, tolerance = 1e-5)
})

test_that("a product zplot with correlated retained sampling errors has scalar marginals", {
  V <- diag(.04,4)
  V[1,2] <- V[2,1] <- V[3,4] <- V[4,3] <- .02
  V[2,3] <- V[3,2] <- .01
  d <- data.frame(y = c(.45,.25,.50,.15), id = 1:4)
  plan <- selection_model(known_sampling_variance = "condition")
  fit <- bselmodel.mv(y, V, data = d, random = ~1 | id, measure = "SMD",
    effect_direction = "positive", prior_effect = prior("normal", list(0,1)),
    prior_heterogeneity = prior("point", list(.15)),
    prior_bias = prior_weightfunction(steps = .025, weights = wf_fixed(c(1,.2)), model = plan),
    chains = 1L, adapt = 500L, burnin = 50L, sample = 10L, seed = 12L, silent = TRUE,
    convergence_checks = NULL)
  a <- .analysis(fit)
  grid <- seq(-2,3,length.out = 5L)
  actual <- .selection_z_density(a, 1L, grid, rep(0L,5), NULL)
  mu <- a$draws[1L, "mu_intercept"]
  cut <- stats::qnorm(.975)
  expected <- vapply(grid, function(z) {
    stats::integrate(function(u) {
      center <- mu + .2*u
      weight <- if (z > cut) 1 else .2
      prob <- .2 + .8 * stats::pnorm(cut * .2, center, .15, lower.tail = FALSE)
      stats::dnorm(u) * weight * .2 * stats::dnorm(z*.2, center, .15) / prob
    }, -Inf, Inf, rel.tol = 1e-8)$value
  }, 0)
  expect_equal(as.numeric(actual), expected, tolerance = 1e-5)
})

test_that("a selection setting for absent random effects does not change the model or its z-plot", {
  d <- data.frame(y = c(.5, .1, .32, .45, -.1, .38), se = c(.2, .15, .16, .2, .2, .18), id = 1:6)
  fit <- function(role, fun = bselmodel, ...) suppressWarnings(fun(
    data = d, measure = "SMD", effect_direction = "positive", ...,
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(other_random_effects = role)),
    chains = 1L, sample = 300L, burnin = 100L, adapt = 300L, seed = 3L, silent = TRUE, convergence_checks = NULL))
  z <- lapply(c("condition", "integrate"), function(role) as_zplot(fit(role, yi = d$y, sei = d$se))$zplot)
  expect_identical(z[[2L]]$estimates, z[[1L]]$estimates)
  expect_identical(z[[2L]]$target$reference, "conducted_studies")
  expect_false(is.null(z[[2L]]$estimates$weights))
  # An estimate-level random formula has no other effects either.
  m <- fit("integrate", bselmodel.mv, yi = d$y, V = d$se^2, random = ~1 | id)
  expect_null(m$analysis$selection)
  expect_identical(attr(log_lik(m), "retained_context"), "other_estimates")
})
