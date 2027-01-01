# The prior of the total heterogeneity is divided by prior_R2() between the
# moderators and the random effects. Results are compared with integration over
# the total, the share and its division, with the mean integrated analytically.
bcg <- local({
  y <- c(-.8893, -1.5854, -1.3481, -1.4416, -.2175, -.7861, -1.6209, .0120, -.4694, -1.3713, -.3394, .4459, -.0173)
  v <- c(.3256, .1946, .4154, .0200, .0512, .0069, .2230, .0040, .0564, .0730, .0124, .5325, .0714)
  data.frame(y = y, v = v, lat = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33),
             year = c(48, 49, 60, 77, 73, 53, 73, 80, 68, 61, 74, 69, 76), kind = rep(c("a", "b", "c"), length.out = 13), lab = rep(1:5, length.out = 13))
})
effect <- prior("normal", list(0, 1))
total <- prior("normal", list(0, .5), list(0, Inf))
fitted_model <- function(fun, ..., sample = 6000L, seed = 1L, data = bcg) {
  do.call(fun, c(list(quote(y), quote(v)), list(...), list(data = data, measure = "RR", prior_effect = effect, prior_heterogeneity = total,
          sample = sample, burnin = 500L, adapt = 500L, chains = 2L, seed = seed, silent = TRUE, convergence_checks = NULL)))
}
x_both <- cbind(lat = drop(scale(bcg$lat)), year = drop(scale(bcg$year)))

# Log likelihood with the effect 'mu' integrated, without it when effect = FALSE
integrated_loglik <- function(mean, tau, effect = TRUE, data = bcg) {
  w <- 1 / outer(tau^2, data$v, "+")
  r <- matrix(data$y, length(tau), nrow(data), byrow = TRUE) - mean
  out <- .5 * rowSums(log(w / (2 * pi))) - .5 * rowSums(w * r^2)
  if (!effect) return(out)
  precision <- rowSums(w) + 1
  out - .5 * log(precision) + .5 * rowSums(w * r)^2 / precision
}

# The grid of a model with the terms 'open', of which the parts of the others
# belong to the random effects or leave the model. 'k' terms divide the share.
grid_model <- function(open, k = length(open), effect = TRUE, n = 80L, x = x_both, remove = FALSE, data = bcg) {
  q <- (seq_len(n) - .5) / n
  size <- colMeans(x^2)
  g <- expand.grid(total = .5 * stats::qnorm(.5 + q / 2), r2 = q, part = if (k > 1L) q else 1, s1 = c(-1, 1), s2 = if (k > 1L) c(-1, 1) else 1)
  parts <- cbind(g$part, 1 - g$part)
  slope <- cbind(g$s1, g$s2) * sqrt(g$total^2 * g$r2 * parts * rep(size^-1, each = nrow(g))) * rep(c(1, 2) %in% open, each = nrow(g))
  tau <- g$total * sqrt(1 - g$r2 * if (remove) 1 else rowSums(parts[, open, drop = FALSE]))
  loglik <- integrated_loglik(slope %*% t(x), tau, effect, data)
  peak <- max(loglik)
  weight <- exp(loglik - peak)
  list(evidence = peak + log(mean(weight)), weight = weight / sum(weight), tau = tau, slope = slope, total = g$total, r2 = g$r2)
}

test_that("a divided total heterogeneity has the posterior and the marginal likelihood of its definition", {
  fit <- add_marglik(fitted_model(brma, mods = ~ lat, prior_mods = prior_R2()))
  truth <- grid_model(1, n = 300L)
  draws <- unclass(posterior::as_draws_matrix(fit))
  expect_true(all(c("total_heterogeneity", "R2") %in% colnames(draws)))
  expect_lt(abs(mean(draws[, "tau"]) - sum(truth$weight * truth$tau)), .012)
  expect_lt(abs(mean(draws[, "total_heterogeneity"]) - sum(truth$weight * truth$total)), .012)
  explained <- 1 - draws[, "tau"]^2 / draws[, "total_heterogeneity"]^2
  expect_equal(unname(explained), unname(draws[, "R2"]), tolerance = 1e-8)
  slope <- unclass(posterior::as_draws_matrix(fit, standardized_coefficients = TRUE))[, "mu_lat"]
  expect_lt(abs(mean(slope) - sum(truth$weight * truth$slope[, 1L])), .01)
  expect_lt(abs(logml(fit) - truth$evidence), .03)

  # the Bayes factor of a point, from cells around it
  at <- -.4
  cell <- abs(truth$slope[, 1L] - at) < .05
  ratio <- mean(cell) / sum(truth$weight[cell])
  result <- as.data.frame(hypothesis(fit, "lat = -.4", standardized_coefficients = TRUE))
  expect_lt(abs(log(result$BF10) - log(ratio)), .12)

  # Only summary_R2() reports the division.
  expect_false(any(c("total_heterogeneity", "R2") %in% as.data.frame(summary(fit))$parameter))
  division <- as.data.frame(summary_R2(fit))
  expect_equal(division$Mean[1:4], unname(c(mean(draws[, "total_heterogeneity"]), mean(sqrt(draws[, "total_heterogeneity"]^2 - draws[, "tau"]^2)),
                                            mean(draws[, "tau"]), mean(draws[, "R2"]))), tolerance = 1e-6)
  expect_error(hypothesis(fit, "lat = 0"), class = "RoBMA_total_heterogeneity_point")
  expect_error(hypothesis(fit, "tau = 0"), class = "RoBMA_total_heterogeneity_point")
  expect_error(hypothesis(fit, "tau2 = 0"), class = "RoBMA_total_heterogeneity_point")

  # All parts have tests. The prior weights of the grid are equal.
  values <- list(total_heterogeneity = truth$total, R2 = truth$r2, tau = truth$tau, tau2 = truth$tau^2)
  points <- c(total_heterogeneity = .4, R2 = .6, tau = .25, tau2 = .06)
  for (part in names(values)) {
    value <- values[[part]]
    at <- points[[part]]
    odds <- function(p) p / (1 - p)
    interval <- as.data.frame(hypothesis(fit, paste(part, "<", at)))$BF10
    expect_lt(abs(log(interval) - log(odds(sum(truth$weight[value < at])) / odds(mean(value < at)))), .12)
    cell <- abs(value - at) < .1 * at
    for (method in c("qCMDE", "KDE")) {
      point <- as.data.frame(hypothesis(fit, paste(part, "=", at), density_method = method))$BF10
      expect_lt(abs(log(point) - log(mean(cell) / sum(truth$weight[cell]))), .12)
    }
  }
})

test_that("BMA() compares moderators that divide the total heterogeneity", {
  for (action in c("absorb", "redistribute", "remove")) {
    fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(gate_action = action), sample = 10000L)
    states <- list(integer(), 1, 2, 1:2)
    evidence <- unlist(lapply(c(TRUE, FALSE), function(effect) vapply(states, function(open) {
      # The only included moderator has the whole share.
      if (action == "redistribute" && length(open) == 1L) return(grid_model(1, 1L, effect, 200L, x_both[, c(open, open)])$evidence)
      if (action == "redistribute" && !length(open)) return(grid_model(open, 1L, effect)$evidence)
      grid_model(open, 2L, effect, 40L, remove = action == "remove")$evidence
    }, 0)))
    weight <- exp(evidence - max(evidence))
    posterior <- rowSums(matrix(weight, 4L)) / sum(weight)
    table <- as.data.frame(summary(fit))
    row <- function(name) table[table$parameter == name & table$component == "inclusion location", ]
    expect_equal(row("lat")$prior_prob, .5)
    expect_lt(abs(row("lat")$post_prob - (posterior[2L] + posterior[4L])), .025)
    expect_lt(abs(row("year")$post_prob - (posterior[3L] + posterior[4L])), .025)
    models <- as.data.frame(summary_models(fit, type = "individual"))
    expect_identical(nrow(models), 10L)
    expect_equal(sum(models$prior_prob), 1)
    expect_equal(sum(models$post_prob), 1)
  }
  # the few draws limit the precision of the Bayes factor
  means <- suppressWarnings(as.data.frame(marginal_means(fit)), classes = "RoBMA_density_warning")
  expect_true(is.na(means$BF10[means$parameter == "lat[-1SD]"]) && is.finite(means$BF10[means$parameter == "intercept"]))
})

test_that("a removed share of a moderator reduces the total heterogeneity", {
  prior_mods <- prior_R2(gate_action = "remove")
  fit <- add_marglik(BMA(y, v, mods = ~ lat + year, data = bcg, measure = "RR", prior_effect = effect, prior_effect_null = NULL, prior_heterogeneity = total,
                         prior_heterogeneity_null = NULL, prior_mods = prior_mods, sample = 10000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L,
                         silent = TRUE, convergence_checks = NULL))
  # Grids of the four models with the same prior probability
  states <- list(integer(), 1, 2, 1:2)
  grids <- lapply(states, grid_model, k = 2L, n = 60L, remove = TRUE)
  evidence <- vapply(grids, `[[`, 0, "evidence")
  probability <- exp(evidence - max(evidence)) / sum(exp(evidence - max(evidence)))
  expect_lt(abs(logml(fit) - max(evidence) - log(mean(exp(evidence - max(evidence))))), .03)
  variance <- lapply(grids, function(g) g$slope^2 %*% colMeans(x_both^2))
  values <- list(tau = lapply(grids, `[[`, "tau"), total_heterogeneity = Map(function(g, v) drop(sqrt(g$tau^2 + v)), grids, variance),
                 R2 = Map(function(g, v) drop(v / (g$tau^2 + v)), grids, variance))
  draws <- unclass(posterior::as_draws_matrix(fit))
  odds <- function(p) p / (1 - p)
  points <- c(tau = .25, total_heterogeneity = .4, R2 = .6)
  for (part in names(values)) {
    value <- values[[part]]
    after <- function(f) sum(probability * mapply(function(g, x) sum(g$weight * f(x)), grids, value))
    before <- function(f) mean(vapply(value, function(x) mean(f(x)), 0))
    expect_lt(abs(mean(draws[, part]) - after(identity)) / stats::sd(draws[, part]), .04, label = part)
    at <- points[[part]]
    below <- function(x) x < at
    interval <- as.data.frame(hypothesis(fit, paste(part, "<", at), conditional = FALSE))$BF10
    expect_lt(abs(log(interval) - log(odds(after(below)) / odds(before(below)))), .1, label = part)
    near <- function(x) abs(x - at) < .1 * at
    for (method in c("qCMDE", "KDE")) {
      point <- suppressWarnings(as.data.frame(hypothesis(fit, paste(part, "=", at), density_method = method, conditional = FALSE)))$BF10
      expect_lt(abs(log(point) - log(before(near) / after(near))), .12, label = paste(part, method))
    }
    expect_no_error(plot(fit, parameter = part, prior = TRUE, as_data = TRUE))
  }
  # At a total of zero all models have the same likelihood, also those without a moderator.
  low <- transform(bcg, v = .5)
  evidence <- vapply(states, function(open) grid_model(open, 2L, n = 60L, remove = TRUE, data = low)$evidence, 0)
  exact <- log(mean(exp(evidence))) - integrated_loglik(0, 0, data = low)
  small <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_mods, prior_effect_null = NULL, prior_heterogeneity_null = NULL, data = low)
  for (method in c("qCMDE", "IWMDE", "KDE")) {
    point <- suppressWarnings(as.data.frame(hypothesis(small, "total_heterogeneity = 0", density_method = method, conditional = FALSE)))$BF10
    expect_lt(abs(log(point) - exact), .12, label = method)
  }
  division <- as.data.frame(summary_R2(fit))
  expect_equal(division$Mean[division$parameter == "total (prior)"], mean(draws[, "total_heterogeneity"]), tolerance = 1e-6)
  expect_output(print(summary_R2(fit)), "'prior_heterogeneity' is the prior of the total with all moderators", fixed = TRUE)
  expect_output(print_prior(fit), "total_heterogeneity (before the exclusion of moderators): Normal(0, 0.5)[0, Inf]", fixed = TRUE)
  # Infinite densities at the ends leave these out of the curves.
  grid <- function(fit, part) suppressWarnings(plot(fit, parameter = part, density_method = "qCMDE", as_data = TRUE))$curves
  poles <- fitted_model(BMA, mods = ~ lat, prior_mods = prior_R2(prior("beta", list(.5, .5)), gate_action = "remove"), sample = 1000L, data = low)
  for (part in names(values)) {
    curve <- grid(poles, part)
    expect_gt(nrow(curve), 90L)
    expect_true(all(is.finite(curve$y)) && !any(curve$x %in% 0:1), label = part)
  }
  curve <- grid(small, "total_heterogeneity")
  expect_true(curve$x[1L] == 0 && all(is.finite(curve$y)))
  # The prior of the total is infinite at zero.
  pole <- BMA(y, v, mods = ~ lat, data = low, measure = "RR", prior_effect = effect, prior_heterogeneity = prior("gamma", list(.5, 1)), prior_mods = prior_mods,
              sample = 1000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  curve <- grid(pole, "tau")
  expect_true(nrow(curve) > 90L && all(is.finite(curve$y)))
  # Every moderator is part of the model of brma(), whose total has the stated prior.
  whole <- function(...) fitted_model(brma, mods = ~ lat + year, prior_mods = prior_R2(...), sample = 200L)
  expect_equal(posterior::as_draws_matrix(whole(gate_action = "remove")), posterior::as_draws_matrix(whole()))
  clusters <- fitted_model(RoBMA, mods = ~ lat, prior_mods = prior_mods, cluster = quote(lab), prior_unit_information_sd = 2, sample = 400L)
  expect_true(all(is.finite(as.data.frame(summary_R2(clusters))$Mean)))
  slopes <- fitted_model(BMA.mv, mods = ~ lat, prior_mods = prior_mods, random = ~ 1 + year | lab, sample = 400L)
  expect_true(is.finite(suppressWarnings(as.data.frame(hypothesis(slopes, "total_heterogeneity = .3")))$BF10))
})

test_that("other models divide the total heterogeneity", {
  few <- function(...) fitted_model(..., sample = 400L)
  fits <- list(
    few(brma, mods = ~ lat + kind, prior_mods = prior_R2()),
    few(brma, mods = ~ lat, prior_mods = prior_R2(), cluster = quote(lab)),
    few(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = ~ 1 | lab),
    few(bPET, mods = ~ lat, prior_mods = prior_R2()),
    few(bselmodel, mods = ~ lat, prior_mods = prior_R2(), steps = .025),
    few(RoBMA, mods = ~ lat, prior_mods = prior_R2(inclusion = list(lat = .3)), prior_unit_information_sd = 2)
  )
  for (fit in fits) {
    draws <- unclass(posterior::as_draws_matrix(fit))
    expect_true(all(c("total_heterogeneity", "R2") %in% colnames(draws)))
    expect_identical(unname(is.na(draws[, "R2"])), unname(draws[, "total_heterogeneity"] == 0))
    expect_true(all(draws[, "R2"] >= 0 & draws[, "R2"] <= 1, na.rm = TRUE))
  }
  table <- as.data.frame(summary(fits[[6L]]))
  expect_equal(table$prior_prob[table$parameter == "lat" & table$component == "inclusion location"], .3)
})

test_that("moderators without an inclusion probability are excluded with the total heterogeneity", {
  # Estimates near zero, with models that have no heterogeneity
  data <- transform(bcg, y = y / 5, v = v + .3)
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(inclusion = list(lat = 1)), sample = 2000L, data = data)
  table <- as.data.frame(summary(fit))
  expect_false("lat" %in% table$parameter[table$component == "inclusion location"])
  expect_true("year" %in% table$parameter[table$component == "inclusion location"])
  with <- posterior::as_draws_matrix(fit)[, "total_heterogeneity"] > 0
  above <- mean(unclass(posterior::as_draws_matrix(fit))[with, "mu_lat"] > 0)
  test <- as.data.frame(hypothesis(fit, "lat > 0", conditional = TRUE))
  expect_equal(test$BF10, above / (1 - above), tolerance = .02)
  # the effect without heterogeneity contributes to a test of both
  both <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "intercept + lat = .1", standardized_coefficients = TRUE, density_method = method)))$BF10
  expect_equal(both("qCMDE"), both("KDE"), tolerance = .1)
  expect_output(print_prior(fit, standardized_coefficients = TRUE), "lat: (1/2) Spike(0) + (1/2) R2 share", fixed = TRUE)
  # models with and without moderators have different proposals
  tau <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "tau = .1", density_method = method))$BF10)
  expect_equal(tau("IWMDE"), tau("qCMDE"), tolerance = .1)
})

test_that("a bounded share has marginal likelihoods and point tests", {
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(prior("beta", list(1, 1), list(0, .5))), sample = 4000L,
                      data = transform(bcg, y = y / 5, v = v + .3))
  expect_true(is.finite(logml(add_marglik(fit))))
  expect_true(is.finite(suppressWarnings(as.data.frame(hypothesis(fit, "lat = -.1", standardized_coefficients = TRUE)))$BF10))
  expect_true(is.finite(suppressWarnings(as.data.frame(hypothesis(fit, "tau = .1")))$BF10))
  expect_output(print_prior(fit), "R2 (all moderators included): Beta(1, 1)[0, 0.5]", fixed = TRUE)
})

test_that("point tests hold with little heterogeneity and a bounded share", {
  # Draws with a small total have conditional densities on two scales
  data <- transform(bcg, y = y / 5, v = v + .3)
  fit <- fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(prior("beta", list(1, 1), list(0, .5))), data = data)
  q <- (seq_len(1500L) - .5) / 1500
  grid <- expand.grid(total = .5 * stats::qnorm(.5 + q / 2), r2 = q / 2, sign = c(-1, 1))
  slope <- grid$sign * grid$total * sqrt(grid$r2 / mean(x_both[, "lat"]^2))
  tau <- grid$total * sqrt(1 - grid$r2)
  evaluate <- function(value, at, width) {
    cell <- abs(value - at) < width
    # a sample of the grid is enough for the evidence of the whole model
    some <- seq(1L, nrow(grid), by = 101L)
    loglik <- function(rows) {
      w <- 1 / outer(tau[rows]^2, data$v, "+")
      r <- matrix(data$y, length(rows), nrow(data), byrow = TRUE) - outer(slope[rows], x_both[, "lat"])
      precision <- rowSums(w) + 1
      .5 * rowSums(log(w)) - .5 * rowSums(w * r^2) - .5 * log(precision) + .5 * rowSums(w * r)^2 / precision
    }
    log(mean(exp(loglik(some)))) - log(mean(exp(loglik(which(cell)))))
  }
  bf <- function(statement) suppressWarnings(as.data.frame(hypothesis(fit, statement, standardized_coefficients = TRUE)))$BF10
  expect_lt(abs(log(bf("lat = -.1")) - evaluate(slope, -.1, .005)), .15)
  expect_lt(abs(log(bf("tau = .1")) - evaluate(tau, .1, .005)), .15)
  # The total and the share are independent, so that zero is a value like others
  expect_lt(abs(log(bf("R2 = 0")) - evaluate(grid$r2, 0, .001)), .15)
  expect_lt(abs(log(bf("total_heterogeneity = 0")) - evaluate(grid$total, 0, .001)), .15)
})

test_that("a share with much prior mass at one has tests and marginal means", {
  fit <- fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(prior("beta", list(.5, .5))))
  bf <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "lat = -.3", standardized_coefficients = TRUE, density_method = method))$BF10)
  expect_equal(bf("qCMDE"), bf("KDE"), tolerance = .15)
  expect_true(all(is.finite(suppressWarnings(as.data.frame(marginal_means(fit, bf = TRUE)))$BF10)))
})

test_that("marginal means keep the intercept next to a predictor in large units", {
  data <- transform(bcg, time = 1.65e12 + 1e10 * lat)
  fit <- suppressWarnings(fitted_model(BMA, mods = ~ time, prior_mods = prior("normal", list(0, 1e-11)), data = data, sample = 1000L,
                                       standardize_continuous_predictors = FALSE))
  means <- suppressWarnings(as.data.frame(marginal_means(fit, type = "averaged", bf = FALSE)))
  draws <- unclass(posterior::as_draws_matrix(fit))
  expect_equal(means$Mean[means$parameter == "time[0SD]"], mean(draws[, "mu_intercept"] + mean(data$time) * draws[, "mu_time"]), tolerance = 1e-6)
})

test_that("all parts of the total heterogeneity have tests and plots of their priors", {
  fit <- fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(), cluster = quote(lab), sample = 400L)
  expect_no_error(plot(fit, parameter = "tau(between)", prior = FALSE, as_data = TRUE))
  for (part in c("tau(between)", "tau2", "R2", "total_heterogeneity")) expect_no_error(plot(fit, parameter = part, prior = TRUE, as_data = TRUE))
  single <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = ~ 1 | lab, sample = 400L)
  expect_true("R2" %in% as.data.frame(summary_R2(single))$parameter)
  nested <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = ~ 1 | kind / lab / year, sample = 400L)
  expect_true(is.finite(as.data.frame(hypothesis(nested, "tau < .2"))$BF10))
  expect_equal(as.data.frame(hypothesis(nested, "tau_total < .2"))$BF10, as.data.frame(hypothesis(nested, "tau < .2"))$BF10, tolerance = 1e-5)
  expect_no_error(plot(nested, parameter = "tau2", prior = FALSE, as_data = TRUE))
  for (part in c("tau2", "tau_total", "tau(kind)")) expect_no_error(plot_prior(nested, part, as_data = TRUE))
  listed <- hypothesis_quantities(nested)
  expect_true(all(listed$point_test[match(c("tau", "tau_total", "tau(kind)", "total_heterogeneity", "R2"), listed$alias)]))

  # A part of tau is the total times the roots of independent shares.
  set.seed(1)
  share <- stats::rbeta(1e5, 1, 1)
  part <- .5 * abs(stats::rnorm(1e5)) * sqrt(stats::runif(1e5) * share)
  two <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = ~ 1 | kind / lab, sample = 4000L)
  draws <- unclass(posterior::as_draws_matrix(two))[, "tau(kind)"]
  odds <- function(p) p / (1 - p)
  expect_equal(as.data.frame(hypothesis(two, "tau(kind) < .1"))$BF10, odds(mean(draws < .1)) / odds(mean(part < .1)), tolerance = .03)
  tested <- function(method) as.data.frame(hypothesis(two, "tau(kind) = .1", density_method = method))$BF10
  expect_equal(tested("qCMDE"), tested("KDE"), tolerance = .15)
})

test_that("a division that is not defined is refused", {
  try_fit <- function(...) fitted_model(brma, ..., sample = 100L)
  expect_error(try_fit(prior_mods = prior_R2()), class = "RoBMA_input_error")
  expect_error(try_fit(mods = ~ lat, prior_mods = prior_R2(inclusion = list(size = .5))), "size", class = "RoBMA_input_error")
  expect_error(fitted_model(BMA, mods = ~ lat, prior_mods = prior_R2(), prior_mods_null = prior("point", list(0))), class = "RoBMA_input_error")
  expect_error(try_fit(mods = ~ lat, prior_mods = prior_R2(prior("point", list(.5)))), class = "RoBMA_unavailable")
  expect_error(try_fit(mods = ~ lat, prior_mods = list(lat = prior_R2())), "prior_mods = prior_R2()", fixed = TRUE, class = "RoBMA_input_error")
  expect_error(brma(y, v, mods = ~ lat, scale = ~ year, prior_scale = prior_R2(), data = bcg, measure = "RR"), "prior_mods = prior_R2()", fixed = TRUE, class = "RoBMA_input_error")
  expect_error(brma(y, v, mods = ~ lat, prior_mods = prior_R2(), prior_heterogeneity = prior_jeffreys("scale"), data = bcg, measure = "RR"),
               class = "RoBMA_improper_prior")
  expect_error(brma(y, v, mods = ~ 0 + kind, prior_mods = prior_R2(), set_contrast_factor_predictors = "independent", prior_heterogeneity = total, data = bcg, measure = "RR"),
               "their average", class = "RoBMA_input_error")
  own <- prior_random(kind = random_block(sd = total))
  expect_error(brma.mv(y, v, mods = ~ lat, prior_mods = prior_R2(), random = ~ 1 | kind, prior_heterogeneity = own, data = bcg, measure = "RR"),
               class = "RoBMA_unavailable")
  same <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = ~ cs(kind | lab), sample = 200L)
  expect_true("R2" %in% as.data.frame(summary_R2(same))$parameter)
})

# Posterior means and the marginal likelihood by weighted draws of the prior.
# 'shape' returns the covariance of the random effects of a draw if tau is one.
weighted_prior <- function(fit, shape, mean_variance = function(k) mean(diag(k)), n = 20000L) {
  a <- fit$analysis
  others <- setdiff(names(a$priors), c(a$budget$ids, a$design$ids))
  set.seed(1)
  values <- if (length(others)) BayesTools::bt_prior_draws(a$model, n, others)$values else matrix(0, n, 0L)
  whole <- .5 * abs(stats::rnorm(n))
  share <- stats::runif(n)
  beta <- sample(c(-1, 1), n, TRUE) * whole * sqrt(share / mean(x_both[, "lat"]^2))
  loglik <- tau <- numeric(n)
  for (i in seq_len(n)) {
    k <- shape(values[i, ])
    tau[i] <- whole[i] * sqrt((1 - share[i]) / mean_variance(k))
    root <- chol(k * tau[i]^2 + diag(bcg$v) + 1)
    loglik[i] <- -sum(log(diag(root))) - .5 * sum(backsolve(root, bcg$y - beta[i] * x_both[, "lat"], transpose = TRUE)^2) - 6.5 * log(2 * pi)
  }
  list(draws = cbind(lat = beta, tau = tau, total = whole, R2 = share, values), weight = exp(loglik), prior_tau = tau)
}
same_group <- function(g) outer(g, g, "==") * 1

test_that("the mean variance of unequal random effects divides the total", {
  known <- diag(1:5)
  dimnames(known) <- rep(list(as.character(1:5)), 2L)
  blocks <- c("kind", "lab_kind")
  gated <- prior_random(random_variance_allocation("split", terms = blocks, sd = total, inclusion = stats::setNames(list(.5, .5), blocks)))
  level <- as.integer(factor(bcg$kind))
  z <- x_both[, "year"]
  cases <- list(
    scale = list(brma, list(scale = ~ year), function(p) diag(exp(2 * p[["log_tau_year"]] * z))),
    slope = list(brma.mv, list(random = ~ 1 + year | lab), function(p) {
      sd <- sqrt(2 * c(p[["share1"]], 1 - p[["share1"]]))
      Z <- cbind(sd[1L], sd[2L] * z)
      (Z %*% matrix(c(1, p[["correlation"]], p[["correlation"]], 1), 2L) %*% t(Z)) * same_group(bcg$lab)
    }),
    hcs = list(brma.mv, list(random = ~ hcs(kind | lab)), function(p) {
      share <- c(p[["share1"]], (1 - p[["share1"]]) * c(p[["share2"]], 1 - p[["share2"]]))
      sd <- sqrt(3 * share)[level]
      tcrossprod(sd) * same_group(bcg$lab) * ifelse(same_group(level) == 1, 1, p[["correlation"]])
    }),
    known = list(brma.mv, list(random = ~ 1 | lab, R = list(lab = known), Rscale = "none"), function(p) same_group(bcg$lab) * bcg$lab),
    gated = list(brma.mv, list(random = ~ 1 | kind / lab, prior_heterogeneity = gated), function(p) {
      p[["allocationGate1"]] * p[["allocation1share1"]] * same_group(bcg$kind) +
        p[["allocationGate2"]] * (1 - p[["allocation1share1"]]) * same_group(paste(bcg$kind, bcg$lab))
    })
  )
  for (name in names(cases)) {
    case <- cases[[name]]
    settings <- list(mods = ~ lat, prior_mods = prior_R2(), prior_heterogeneity = total, prior_effect = effect, data = bcg, measure = "RR",
                     sample = 5000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)
    settings[names(case[[2L]])] <- case[[2L]]
    fit <- do.call(case[[1L]], c(list(quote(y), quote(v)), settings))
    a <- fit$analysis
    exact <- weighted_prior(fit, case[[3L]], if (name == "gated") function(k) 1 else function(k) mean(diag(k)))
    own <- BayesTools::bt_total_budget_draws(a$budget, a$draws)
    sampled <- cbind(lat = a$draws[, setdiff(a$budget$ids, "tau")], tau = a$draws[, "tau"], total = own$total, R2 = own$R2)
    reference <- colSums(exact$draws[, colnames(sampled)] * exact$weight) / sum(exact$weight)
    expect_lt(max(abs(colMeans(sampled) - reference) / apply(sampled, 2L, stats::sd)), .1, label = name)
    expect_lt(abs(logml(add_marglik(fit)) - log(mean(exact$weight))), .08, label = name)
    p <- c(.1, .5, .9)
    expect_lt(max(abs(BayesTools::bt_cdf(a$priors$tau, stats::quantile(exact$prior_tau, p)) - p)), .015, label = name)
    summary <- as.data.frame(summary_R2(fit))
    label <- if (name == "gated") "total (prior)" else "total"
    expect_equal(summary$Mean[summary$parameter == label], mean(own$total), info = name)
    # Every part of tau has the same test by its conditional density and by the kernel density.
    parts <- switch(name, slope = c("tau", "tau(intercept)", "tau(year)"), hcs = c("tau", "tau(kind[b])", "correlation"), scale = c("tau", "(log_tau) year"),
                    gated = c("tau_total", "tau(kind)"), "tau")
    for (part in c(parts, "total_heterogeneity")) {
      bf <- vapply(c("qCMDE", "KDE"), function(method) {
        table <- suppressWarnings(hypothesis(fit, paste(part, "= .3"), density_method = method, standardized_coefficients = TRUE, conditional = name == "gated"))
        as.data.frame(table)$BF10
      }, 0)
      expect_lt(abs(log(bf[[1L]] / bf[[2L]])), .25, label = paste(name, part))
    }
    expect_output(print_prior(fit), "tau")
  }
})

test_that("the share of a factor counts its levels equally", {
  few <- transform(bcg, kind = rep(c("a", "b", "c"), c(2, 4, 7)))
  fit <- fitted_model(brma, mods = ~ kind, prior_mods = prior_R2(), set_contrast_factor_predictors = "meandif", data = few, sample = 500L)
  a <- fit$analysis
  own <- BayesTools::bt_total_budget_draws(a$budget, a$draws)
  levels <- a$draws[, a$design$ids[a$design$terms == "kind"]] %*% t(unique(a$design$matrix[, a$design$terms == "kind"]))
  expect_equal(rowMeans(levels^2), as.numeric(own$total^2 * own$R2), tolerance = 1e-8)
  expect_output(print(summary_R2(fit)), "count the levels of factors equally")
  # The number of estimates per level does not change the prior.
  even <- fitted_model(brma, mods = ~ kind, prior_mods = prior_R2(), set_contrast_factor_predictors = "meandif", only_priors = TRUE)
  uneven <- fitted_model(brma, mods = ~ kind, prior_mods = prior_R2(), set_contrast_factor_predictors = "meandif", data = few, only_priors = TRUE)
  curve <- function(fit) plot_prior(fit, "kind[a]", prior_range = c(-1, 1), as_data = TRUE)$curves$y
  expect_equal(curve(uneven), curve(even), tolerance = 1e-6)
})

test_that("a moderator that cannot be near zero has displays and tests", {
  fit <- suppressWarnings(brma(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_heterogeneity = prior("uniform", list(.5, .6)),
                               prior_mods = prior_R2(prior("beta", list(1, 1), list(.4, .8))), silent = TRUE, sample = 1500, seed = 1))
  for (standardized in c(TRUE, FALSE)) {
    expect_output(print_prior(fit, standardized_coefficients = standardized), "lat")
    expect_no_error(plot_prior(fit, "lat", standardized_coefficients = standardized, as_data = TRUE))
  }
  listed <- hypothesis_quantities(fit)
  expect_true(listed$point_test[listed$alias == "lat"])
  bf <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "lat = -.42", standardized_coefficients = TRUE, density_method = method))$BF10)
  expect_equal(bf("KDE"), bf("qCMDE"), tolerance = .15)
})

test_that("constants of a statement cancel", {
  fit <- fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(inclusion = .4), sample = 400L)
  for (statement in c("lat = 0", "lat + .1 + .2 = .3", "lat = .1 + .2 - .3", "lat = 1.2 - 1.1 - .1")) {
    expect_error(hypothesis(fit, statement, conditional = FALSE), class = "BayesTools_point_mass_at_null")
  }
  interval <- function(statement) as.data.frame(hypothesis(fit, statement, conditional = FALSE))$BF10
  expect_equal(interval(".3 < lat + .1 + .2 < .4"), interval("0 < lat < .1"))
})

test_that("weights, mixtures of the total and a shared inclusion rate have their definition", {
  # Weights are powers of the likelihood. Shares of the variance have equal weights.
  power <- rep(c(1, 2, .5), length.out = 13)
  fit <- add_marglik(fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(), weights = power))
  weighted <- function(mean, tau) {
    w <- 1 / outer(tau^2, bcg$v, "+")
    r <- matrix(bcg$y, length(tau), nrow(bcg), byrow = TRUE) - mean
    p <- rep(power, each = length(tau))
    precision <- rowSums(p * w) + 1
    .5 * rowSums(p * log(w / (2 * pi))) - .5 * rowSums(p * w * r^2) - .5 * log(precision) + .5 * rowSums(p * w * r)^2 / precision
  }
  grid <- grid_model(1, n = 300L)
  loglik <- weighted(grid$slope %*% t(x_both), grid$tau)
  expect_lt(abs(logml(fit) - max(loglik) - log(mean(exp(loglik - max(loglik))))), .03)
  slope <- unclass(posterior::as_draws_matrix(fit, standardized_coefficients = TRUE))[, "mu_lat"]
  expect_lt(abs(mean(slope) - sum(exp(loglik) * grid$slope[, 1L]) / sum(exp(loglik))), .015)

  # A mixture has the average of the marginal likelihoods
  narrow <- prior("normal", list(0, .1), list(0, Inf))
  single <- function(law) {
    logml(add_marglik(brma(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = law,
                           sample = 4000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)))
  }
  parts <- c(single(total), single(narrow))
  expect_lt(abs(single(BayesTools::prior_mixture(list(total, narrow))) - log(mean(exp(parts)))), .04)

  shared <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(inclusion = prior("beta", list(1, 1))), sample = 10000L)
  states <- list(integer(), 1, 2, 1:2)
  evidence <- vapply(c(TRUE, FALSE), function(effect) vapply(states, function(open) grid_model(open, 2L, effect, 40L)$evidence, 0), numeric(4))
  weight <- rowSums(exp(evidence - max(evidence))) * c(2, 1, 1, 2)
  table <- as.data.frame(summary(shared))
  row <- table[table$parameter == "lat" & table$component == "inclusion location", ]
  expect_equal(row$prior_prob, .5)
  expect_lt(abs(row$post_prob - sum(weight[c(2, 4)]) / sum(weight)), .025)
})

test_that("a formula without an intercept and separate components divide the total", {
  fit <- brma(y, v, mods = ~ 0 + lat, data = bcg, measure = "RR", prior_mods = prior_R2(), prior_heterogeneity = total, sample = 400L, seed = 1, silent = TRUE)
  draws <- unclass(posterior::as_draws_matrix(fit, standardized_coefficients = TRUE))
  division <- unclass(posterior::as_draws_matrix(fit))
  expect_equal(unname(draws[, "mu_lat"]^2 * mean(x_both[, "lat"]^2) + draws[, "tau"]^2), unname(division[, "total_heterogeneity"]^2), tolerance = 1e-6)
  listed <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = list(~ 1 | lab, ~ 1 | kind), sample = 400L)
  expect_true(all(c("lab", "kind", "R2") %in% as.data.frame(summary_R2(listed))$parameter))
})

weak <- transform(bcg, y = y / 5, v = v + .3)

test_that("slopes of the scale move the prior of tau and the moderators", {
  # References by integration over 400000 draws of the prior
  fit <- fitted_model(brma, mods = ~ lat, scale = ~ kind, prior_mods = prior_R2(), data = weak, sample = 10000L,
                      prior_scale = list(kind = prior_ordered(prior("normal", list(0, 1.2)))))
  exact <- c("log_tau_kind[c] = 0" = 1.0077, "log_tau_kind[c] = 1.5" = .9898, "log_tau_kind[b] = .3" = .9973, "log_tau_kind[c] - log_tau_kind[b] = .3" = 1.0031)
  for (method in c("qCMDE", "IWMDE")) for (statement in names(exact)) {
    bf <- suppressWarnings(as.data.frame(hypothesis(fit, statement, density_method = method)))$BF10
    expect_lt(abs(log(bf / exact[[statement]])), .1, label = paste(method, statement))
  }

  # The SDs of clusters at the mean of the predictor, compared with the draws and the prior around the value
  fit <- fitted_model(brma, mods = ~ lat, scale = ~ year, prior_mods = prior_R2(), cluster = quote(lab), data = weak, sample = 10000L)
  for (part in c("tau(between)", "tau(within)")) {
    bf <- suppressWarnings(as.data.frame(hypothesis(fit, paste(part, "= .1"))))$BF10
    around <- as.data.frame(hypothesis(fit, sprintf("(%1$s > .08) & (%1$s < .12)", part), include_probabilities = TRUE))
    expect_lt(abs(log(bf * around$posterior_prob_alt / around$prior_prob_alt)), .15)
    expect_equal(plot_prior(fit, part, standardized_coefficients = FALSE, as_data = TRUE), plot_prior(fit, part, as_data = TRUE))
  }
  below <- function(...) BayesTools::bt_cdf(.prior_request(fit, "exp(intercept)", "auto", ..., FALSE)[[1L]][[1L]]$law, .1)
  expect_gt(below(FALSE), below(TRUE) + .05)
  # one is not the limit of an SD
  bf <- function(statement) suppressWarnings(as.data.frame(hypothesis(fit, statement)))$BF10
  expect_equal(bf("log_tau_intercept = 0"), bf("exp(intercept) = 1"))
})

test_that("heavy tails and an intercept of the scale divide the total", {
  for (law in list(prior("cauchy", list(0, .5)), prior("t", list(0, .5, 3)))) {
    fit <- fitted_model(brma, mods = ~ lat, scale = ~ year, prior_mods = prior_R2(), prior_scale = law, sample = 400L)
    expect_true(all(is.finite(as.data.frame(summary_R2(fit))$Mean)))
    expect_true(is.finite(as.data.frame(hypothesis(fit, "tau < .2"))$BF10))
  }
  constant <- fitted_model(brma, mods = ~ lat, scale = ~ 1, prior_mods = prior_R2(), sample = 400L)
  expect_true("R2" %in% as.data.frame(summary_R2(constant))$parameter)
})

test_that("names of the heterogeneity denote one quantity in tests and displays", {
  allocation <- prior_random(random_variance_allocation("split", terms = c("lab", "kind"), sd = total, scale = "mean_variance"))
  fit <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = list(~ 1 | lab, ~ 1 | kind), sample = 2000L)
  bf <- function(fit, statement, ...) as.data.frame(hypothesis(fit, statement, ...))$BF10
  expect_equal(bf(fit, "tau2 < .04"), bf(fit, "tau < .2"), tolerance = 1e-4)
  average <- brma.mv(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = allocation,
                     random = list(~ 1 | lab, ~ 1 | kind), sample = 1000L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_equal(bf(average, "tau2 < .04"), bf(average, "tau < .2"), tolerance = 1e-4)
  expect_equal(bf(average, "tau2 < .04"), bf(average, "tau_total < .2828427"), tolerance = 1e-4)

  small <- .04 * diag(5)
  dimnames(small) <- rep(list(as.character(1:5)), 2L)
  known <- brma.mv(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = prior("uniform", list(0, .6)),
                   random = ~ 1 | lab, R = list(lab = small), Rscale = "none", sample = 2000L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_equal(bf(known, "tau = 1", density_method = "KDE"), bf(known, "tau2 = 1", density_method = "KDE"), tolerance = .02)
  expect_no_error(plot(known, parameter = "tau", as_data = TRUE))

  # An excluded random effect leaves a smaller total.
  gated <- fitted_model(BMA.mv, mods = ~ lat, prior_mods = prior_R2(), random = list(~ 1 | lab, ~ 1 | kind), only_priors = TRUE)
  mass <- function(name) sum(vapply(.prior_request(gated, name, "auto", TRUE, FALSE)[[1L]], function(part) if (part$law$distribution == "point") part$mass else 0, 0))
  expect_equal(c(mass("tau"), mass("tau_total"), mass("tau_slab")), c(.25, .25, 0))
})

test_that("displays of parts of the total need no posterior draws", {
  priors <- function(...) fitted_model(..., mods = ~ lat, prior_mods = prior_R2(), only_priors = TRUE)
  cases <- list(
    list(priors(brma.mv, random = ~ 1 + year | lab), c("tau", "tau2", "tau(year)")),
    list(priors(brma.mv, random = ~ hcs(kind | lab)), c("tau2", "tau(kind[a])")),
    list(priors(brma.mv, random = list(~ 1 | lab, ~ 1 | kind)), c("tau(lab)", "tau_total")),
    list(priors(brma, scale = ~ year, cluster = quote(lab)), c("tau", "tau2", "log_tau_intercept", "tau(between)"))
  )
  for (case in cases) for (name in case[[2L]]) for (standardized in c(TRUE, FALSE)) {
    expect_output(print_prior(case[[1L]], name, standardized_coefficients = standardized))
    expect_no_error(plot_prior(case[[1L]], name, standardized_coefficients = standardized, as_data = TRUE))
  }
})

test_that("alternatives of the total have their own model probabilities", {
  fit <- BMA(y, v, mods = ~ lat, data = weak, measure = "RR", prior_effect = effect, prior_mods = prior_R2(),
             prior_heterogeneity = list(total, prior("normal", list(0, .1), list(0, Inf))),
             sample = 10000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  models <- as.data.frame(summary_models(fit, type = "individual"))
  expect_equal(models$prior_prob, rep(c(1 / 6, 1 / 12), c(2, 8)))
  # Integration over 400000 draws of the prior: no heterogeneity, then both alternatives by moderator and effect
  exact <- c(.3595, .0859, .0654, .0158, .0646, .0157, .1582, .0382, .1583, .0385)
  expect_lt(max(abs(models$post_prob - exact)), .02)
  heterogeneity <- as.data.frame(summary_models(fit))
  heterogeneity <- heterogeneity[grepl("eterogeneity", heterogeneity$component), ]
  expect_equal(heterogeneity$prior_prob, rep(1 / 3, 3))
  expect_lt(abs(logml(add_marglik(fit)) + 7.758), .03)

  # A share is undefined without heterogeneity, and zero without a moderator.
  draws <- unclass(posterior::as_draws_matrix(fit))
  expect_identical(unname(is.na(draws[, "R2"])), unname(draws[, "tau"] == 0))
  division <- summary_R2(fit)
  expect_equal(mean(draws[, "R2"], na.rm = TRUE), as.data.frame(division)$Mean[4L])
  given <- unclass(posterior::as_draws_matrix(fit, conditional = TRUE))
  expect_equal(mean(!is.na(given[, "R2"])), mean(!is.na(given[, "mu_lat"])))
  bf <- function(statement) as.data.frame(hypothesis(fit, statement, conditional = TRUE))$BF10
  expect_equal(bf("R2 = 0"), bf("R2 = .00001"), tolerance = .01)
})

test_that("draws with small effects of all moderators do not prevent a point test", {
  set.seed(6)
  data <- data.frame(age = round(rnorm(40, 40, 8), 1), year = round(runif(40, 1990, 2020)), dose = round(rexp(40, .1), 1))
  sample(40)
  data$v <- runif(40, .01, .08)
  data$y <- .3 + .005 * (data$age - 40) + rnorm(40, 0, sqrt(data$v + .03))
  fit <- brma(y, v, mods = ~ age + year + dose, prior_mods = prior_R2(), prior_effect = effect, prior_heterogeneity = total, data = data, measure = "SMD",
              sample = 1500L, burnin = 300L, adapt = 300L, chains = 2L, seed = 6L, silent = TRUE, convergence_checks = NULL)
  bf <- function(statement) suppressWarnings(as.data.frame(hypothesis(fit, statement)))$BF10
  # By importance sampling with 400000 draws of the prior
  expect_equal(bf("dose = .005"), .477, tolerance = .05)
  expect_equal(bf("age = .01"), .813, tolerance = .05)
})

test_that("a share of zero has its Bayes factor with several moderators", {
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(prior("beta", list(2, 2))), data = weak, sample = 4000L)
  bf <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "R2 = 0", conditional = TRUE, density_method = method)))$BF10
  # By integration over 320000 draws of the prior, with an error of .0003
  expect_equal(bf("qCMDE"), .9973, tolerance = .02)
  expect_equal(bf("IWMDE"), .9973, tolerance = .03)
  # With a narrow prior the share differs between the sets of moderators.
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(prior("beta", list(10, 10))), data = weak, sample = 4000L)
  test <- as.data.frame(hypothesis(fit, "R2 = 0", conditional = TRUE, density_method = "IWMDE", include_densities = TRUE))
  expect_equal(test$prior_density, 2 / 3 * 19 / 9, tolerance = 1e-5)
  expect_equal(test$BF10, .9976, tolerance = .06)
  # Rare sets of moderators do not prevent a test.
  fit <- fitted_model(BMA, mods = ~ lat + year + lab, prior_mods = prior_R2(inclusion = .1), data = weak, sample = 2000L)
  for (method in c("qCMDE", "IWMDE")) {
    test <- suppressWarnings(as.data.frame(hypothesis(fit, "R2 = .3", conditional = TRUE, density_method = method)))
    expect_equal(test$BF10, 1.004, tolerance = .08)
  }
  # Sets with another prior of the share do not use the proposal of the common set.
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(concentration = c(lat = .1, year = 1), inclusion = list(lat = .5, year = .01)),
                      data = weak, sample = 3000L, seed = 8L)
  test <- suppressWarnings(as.data.frame(hypothesis(fit, "R2 = .8", conditional = TRUE, density_method = "IWMDE", density_control = list(samples = Inf))))
  # 1.034 by integration, and 1.129 with the shares of the sets among these draws
  expect_equal(test$BF10, 1.129, tolerance = .08)
  # A sample of the draws includes the rare sets: 1.235 by integration with their shares among all draws.
  fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(concentration = c(lat = .25, year = 1), inclusion = list(lat = .9, year = .01)),
                      data = weak, sample = 3000L, seed = 2L)
  test <- suppressWarnings(as.data.frame(hypothesis(fit, "R2 = .95", conditional = TRUE)))
  expect_equal(test$BF10, 1.235, tolerance = .06)
  # So do draws with and without a moderator for the remaining SD.
  small <- transform(weak, y = y / 5, v = v / 25)
  fit <- BMA(y, v, mods = ~ lat, data = small, measure = "RR", prior_effect = prior("normal", list(0, .2)), prior_mods = prior_R2(inclusion = .01),
             prior_heterogeneity = prior("normal", list(0, .1), list(0, Inf)), sample = 1500L, burnin = 500L, adapt = 500L, chains = 2L, seed = 3L,
             silent = TRUE, convergence_checks = NULL)
  for (method in c("qCMDE", "IWMDE")) {
    expect_equal(as.data.frame(hypothesis(fit, "tau = .02", conditional = TRUE, density_method = method))$BF10, .4238, tolerance = .06)
  }
  # The share is uniform with one moderator, and its density is one at both ends.
  fit <- fitted_model(brma, mods = ~ lat, prior_mods = prior_R2(), data = weak, sample = 1000L)
  bf <- function(at) as.data.frame(hypothesis(fit, paste("R2 =", at)))$BF10
  expect_equal(bf(1), bf(.99999), tolerance = .001)
})

test_that("tests in original units accept heavy tails of the total", {
  heavy <- random_variance_allocation("split", terms = c("kind", "lab_kind"), sd = prior("cauchy", list(0, .5), list(0, Inf)))
  fit <- brma.mv(y, v, mods = ~ lat, scale = ~ year, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), random = ~ 1 | kind / lab,
                 prior_heterogeneity = prior_random(heavy), sample = 400L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  test <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "exp(intercept) = .1", density_method = method)))$BF10
  expect_equal(test("IWMDE"), test("qCMDE"), tolerance = .15)
})

test_that("IWMDE follows the scale of a divided total", {
  # Rare models with a scale moderator have most of the density at a small SD in original units.
  set.seed(1)
  data <- data.frame(x = rnorm(30), age = round(rnorm(30, 65, 5), 1), v = runif(30, .02, .06))
  data$y <- .35 + .35 * data$x + rnorm(30, 0, sqrt(.15^2 + data$v))
  scaled <- function(weight) {
    suppressWarnings(BMA(y, v, mods = ~ x, scale = ~ age, prior_mods = prior_R2(), data = data, measure = "SMD", prior_effect = prior("normal", list(0, 1)),
                         prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), prior_scale = prior("normal", list(.3, .1), prior_weights = weight),
                         sample = 2000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  }
  fit <- scaled(.05)
  test <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "exp(intercept) = .005", density_method = method, density_control = list(samples = Inf))))$BF10
  # 2.184 by integration over the parameters and models
  expect_equal(test("IWMDE"), 2.184, tolerance = .1)
  expect_equal(test("qCMDE"), 2.184, tolerance = .1)
  # Few draws with the moderator have most of this density. The error shows that.
  few <- scaled(.02)
  data$study <- seq_len(30)
  # The same for the scale of one random effect
  part <- suppressWarnings(BMA.mv(y, diag(data$v), mods = ~ x, random = list(study = ~ 1 | study), scale = list(study = ~ age), data = data, measure = "SMD",
                                  prior_effect = prior("normal", list(0, 1)),
                                  prior_scale = list(study = list(intercept = prior("normal", list(0, .5), list(0, Inf)), age = prior("normal", list(.3, .1), prior_weights = .02))),
                                  sample = 2000L, burnin = 500L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  for (fitted in list(few, part)) {
    a <- RoBMA:::.analysis(fitted)
    gate <- grep("^scale:", colnames(a$events), value = TRUE)
    expect_length(gate, 1L)
    # The density of the SD uses draws with heterogeneity.
    included <- a$events[a$events[, grep("^tau", colnames(a$events))] == 1, gate]
    expect_gt(sum(included), 5)
    for (method in c("IWMDE", "qCMDE")) {
      value <- suppressWarnings(hypothesis(fitted, "exp(intercept) = .001", density_method = method, density_control = list(samples = 200L)))
      diagnostics <- density_diagnostics(value)
      # 50 draws of each model of the scale are added to a proportional sample.
      expect_gte(diagnostics$evaluated_rows, 198 + max(0, min(sum(included), 50) - 200 * mean(included)))
      expect_false(diagnostics$bf_grade_met)
    }
  }
  # A concentrated share ties the remaining SD to the effects.
  fit <- fitted_model(brma, mods = ~ lat + year, prior_mods = prior_R2(prior("beta", list(10, 10))), sample = 1800L, data = weak)
  test <- function(method) as.data.frame(hypothesis(fit, "tau = .1", density_method = method, density_control = list(samples = Inf)))$BF10
  expect_equal(test("IWMDE"), test("qCMDE"), tolerance = .05)
})

test_that("parts of tau keep the draws of an unscaled random effect", {
  known <- 9 * diag(5)
  dimnames(known) <- rep(list(as.character(1:5)), 2L)
  fit <- fitted_model(brma.mv, mods = ~ lat, prior_mods = prior_R2(), random = list(~ 1 | lab, ~ 1 | kind), R = list(lab = known), Rscale = "none",
                      only_priors = TRUE)
  # By integration over the uniform share of 'kind'
  below <- vapply(c("tau(lab)", "tau(kind)"), function(part) BayesTools::bt_cdf(print_prior(fit, part, silent = TRUE), .1), 0)
  expect_equal(unname(below), c(.7033, .6761), tolerance = .003)
})

test_that("tests of ordered moderators need no common SD and no unique scale slopes", {
  bf <- function(fit, statement, method) suppressWarnings(as.data.frame(hypothesis(fit, statement, density_method = method, density_control = list(samples = 200L))))$BF10
  separate <- brma.mv(y, v, mods = ~ kind, data = transform(bcg, kind = factor(kind, ordered = TRUE)), measure = "RR", prior_effect = effect,
                      prior_mods = list(kind = prior_ordered(prior("point", list(.5)))), random = list(~ 1 | lab, ~ 1 | year),
                      prior_heterogeneity = prior_random(sd = total), sample = 400L, adapt = 1000L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_true(is.finite(bf(separate, "kind[b] = .2", "qCMDE")))

  # The levels of 'kind' are sums of the levels of 'lab'.
  nested <- transform(weak, kind = ordered(c("a", "b", "b", "c", "c")[lab]), lab = factor(lab))
  fit <- suppressWarnings(fitted_model(brma, mods = ~ lat, scale = ~ kind + lab, prior_mods = prior_R2(), data = nested, sample = 1000L,
                      prior_scale = list(kind = prior_ordered(prior("point", list(.5))), lab = prior("normal", list(0, .3)))))
  expect_lt(abs(log(bf(fit, "log_tau_kind[b] = .2", "qCMDE"))), .1)
})

test_that("tau and tau2 of gated random effects have one meaning in tests and displays", {
  gated <- prior_random(random_variance_allocation("split", terms = c("kind", "lab_kind"), sd = total, inclusion = list(kind = .5, lab_kind = .5)))
  bf <- function(fit, statement, ...) as.data.frame(hypothesis(fit, statement, standardized_coefficients = TRUE, ...))$BF10
  for (law in list(prior_R2(), prior("normal", list(0, .5)))) {
    fit <- brma.mv(y, v, mods = ~ lat, scale = ~ year, data = bcg, measure = "RR", prior_effect = effect, prior_mods = law, random = ~ 1 | kind / lab,
                   prior_heterogeneity = gated, sample = 1000L, seed = 1L, silent = TRUE, convergence_checks = NULL)
    mass <- function(name) sum(vapply(.prior_request(fit, name, "auto", TRUE, FALSE)[[1L]], function(part) if (part$law$distribution == "point") part$mass else 0, 0))
    expect_equal(vapply(c("tau", "tau2", "exp(intercept)", "tau_total", "tau2_total"), mass, 0, USE.NAMES = FALSE), c(0, 0, 0, .25, .25))
    expect_equal(plot_prior(fit, "tau2", component = "scale", as_data = TRUE)$curves, plot_prior(fit, "tau2", as_data = TRUE)$curves)
    expect_equal(bf(fit, "tau2 < .01"), bf(fit, "tau < .1"), tolerance = 1e-4)
    expect_equal(bf(fit, "tau < .1"), bf(fit, "exp(intercept) < .1"))
    shown <- function(name) sum(.density_values(fit, .analysis(fit), .plot_selector(.analysis(fit), name), FALSE, TRUE)$atom)
    expect_equal(c(shown("tau"), shown("tau2"), shown("exp(intercept)")), c(0, 0, 0))
    expect_gt(shown("tau_total"), 0)
    # The total in the summary includes the gates.
    spread <- function(...) as.data.frame(summary_heterogeneity(fit, ...))
    parts <- spread()
    total_only <- spread(component = "total")
    expect_equal(total_only$Mean[1:2], parts$Mean[match(c("tau_total", "tau2_total"), parts$parameter)])
    trace <- function(name) .diagnostic_values(fit, .analysis(fit), name)$values
    expect_equal(trace("tau2"), trace("tau")^2)
    expect_gt(min(trace("tau2")), 0)
  }
  # Without a scale regression they are the realized SD.
  fit <- fitted_model(BMA.mv, mods = ~ lat, prior_mods = prior_R2(), random = list(~ 1 | lab, ~ 1 | kind), sample = 400L)
  expect_equal(vapply(c("tau", "tau2", "tau_total"), mass, 0, USE.NAMES = FALSE), c(.25, .25, .25))
  expect_equal(bf(fit, "tau < .1"), bf(fit, "tau_total < .1"))
  expect_equal(c(shown("tau"), shown("tau2")), rep(shown("tau_total"), 2))
})

test_that("a mixture of the total is the only difference between models", {
  fit <- BMA(y, v, mods = ~ lat, data = weak, measure = "RR", prior_effect = effect, prior_effect_null = NULL, prior_heterogeneity_null = NULL,
             prior_mods = prior_R2(inclusion = 1), prior_heterogeneity = list(total, prior("normal", list(0, .1), list(0, Inf))),
             sample = 400L, burnin = 300L, adapt = 500L, chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  indicator <- unclass(posterior::as_draws_matrix(fit))[, "tau_indicator"]
  expect_equal(as.numeric(table(factor(indicator, 1:2))) / length(indicator), as.data.frame(summary_models(fit))$post_prob)
})

test_that("IWMDE of the scale intercept in original units does not fit a proposal in each model of the scale", {
  set.seed(78)
  data <- data.frame(x = rnorm(40), v = runif(40, .02, .06))
  data$y <- .35 + .35 * data$x + rnorm(40, 0, sqrt(.15^2 + data$v))
  for (i in 1:4) data[[paste0("z", i)]] <- rnorm(40, .3, 1)
  fit <- suppressWarnings(BMA(y, v, mods = ~ x, scale = ~ z1 + z2 + z3 + z4, data = data, measure = "RR", prior_effect = prior("normal", list(0, 1)),
                              prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), prior_mods = prior("normal", list(0, .5)), prior_scale = prior("normal", list(0, .1)),
                              sample = 1500L, seed = 12L, chains = 2L, adapt = 500L, burnin = 500L, silent = TRUE, convergence_checks = NULL))
  test <- function(method) suppressWarnings(as.data.frame(hypothesis(fit, "exp(intercept) = .15", density_method = method, density_control = list(samples = Inf))))$BF10
  expect_equal(test("IWMDE"), test("qCMDE"), tolerance = 1e-3)
})

test_that("the prior of the remaining variance does not start at a false zero", {
  fit <- brma(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = prior("uniform", list(.1, .6)), only_priors = TRUE)
  # V = T^2 (1 - R) has the density E[1 / T^2] below .1^2.
  for (range in list(c(0, .25), c(0, .05), c(-.01, .24))) {
    curve <- ggplot2::ggplot_build(plot_prior(fit, "tau2", prior_range = range, n_points = 51L, plot_type = "ggplot"))$data[[1L]]
    # The first row at zero is the foot of the vertical line at the bound.
    near <- curve$x >= 0 & curve$x < .01 & curve$y > 0
    expect_equal(min(curve$x[near]), 0)
    expect_equal(curve$y[near], rep(1 / (.1 * .6), sum(near)), tolerance = .02)
  }
  # The density has a pole at zero, which a range from zero leaves out.
  pole <- brma(y, v, mods = ~ lat, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = prior("gamma", list(1.5, 5)), only_priors = TRUE)
  expect_true(all(is.finite(plot_prior(pole, "tau2", prior_range = c(0, .25), as_data = TRUE)$curves$y)))
  # A scale predictor does not change the prior at its mean.
  steep <- brma(y, v, mods = ~ lat, scale = ~ year, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(), prior_heterogeneity = prior("uniform", list(.1, .6)), only_priors = TRUE)
  curve <- plot_prior(steep, "tau2", standardized_coefficients = FALSE, prior_range = c(0, .25), as_data = TRUE)$curves
  expect_equal(curve, plot_prior(steep, "tau2", prior_range = c(0, .25), as_data = TRUE)$curves)
  # Doubles do not resolve it for a scale at year zero far from recent years.
  recent <- brma(y, v, mods = ~ lat, scale = ~ year, data = transform(bcg, year = 2015 + (0:12) %/% 2), measure = "RR", prior_effect = effect, prior_mods = prior_R2(),
                 prior_heterogeneity = prior("invgamma", list(1, .15)), only_priors = TRUE)
  expect_true(all(is.finite(plot_prior(recent, "exp(intercept)", standardized_coefficients = FALSE, prior_range = c(0, .25), as_data = TRUE)$curves$y)))
  expect_no_error(utils::capture.output(print_prior(recent, "tau2", standardized_coefficients = FALSE)))
  # A share of the moderators whose prior vanishes at one gives a zero.
  bounded <- brma(y, v, mods = ~ lat, scale = ~ year, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(prior("beta", list(3, 3))), prior_heterogeneity = prior("uniform", list(.1, .6)), only_priors = TRUE)
  expect_equal(plot_prior(bounded, "tau2", prior_range = c(0, .25), as_data = TRUE)$curves$y[1L], 0)
  # The share of a random effect has simulated multiples with a scale regression.
  part <- BMA.mv(y, diag(v), mods = ~ lat, scale = ~ year, random = ~ 1 | kind / lab, data = bcg, measure = "RR", prior_effect = effect, prior_mods = prior_R2(prior("beta", list(1, 2))),
                 prior_heterogeneity = prior("uniform", list(.1, .6)), only_priors = TRUE)
  curve <- plot_prior(part, "tau2(kind)", prior_range = c(0, .25), n_points = 51L, as_data = TRUE)$curves
  expect_lt(abs(log(curve$y[1L] / curve$y[2L])), .3)
})
