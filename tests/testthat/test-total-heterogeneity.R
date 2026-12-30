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
fitted_model <- function(fun, ..., sample = 6000L, seed = 1L) {
  do.call(fun, c(list(quote(y), quote(v)), list(...), list(data = bcg, measure = "RR", prior_effect = effect, prior_heterogeneity = total,
          sample = sample, burnin = 500L, adapt = 500L, chains = 2L, seed = seed, silent = TRUE, convergence_checks = NULL)))
}
x_both <- cbind(lat = drop(scale(bcg$lat)), year = drop(scale(bcg$year)))

# Log likelihood with the effect 'mu' integrated, without it when effect = FALSE
integrated_loglik <- function(mean, tau, effect = TRUE) {
  w <- 1 / outer(tau^2, bcg$v, "+")
  r <- matrix(bcg$y, length(tau), nrow(bcg), byrow = TRUE) - mean
  out <- .5 * rowSums(log(w / (2 * pi))) - .5 * rowSums(w * r^2)
  if (!effect) return(out)
  precision <- rowSums(w) + 1
  out - .5 * log(precision) + .5 * rowSums(w * r)^2 / precision
}

# The grid of a model with the terms 'open', of which the parts of the others
# belong to the random effects. 'k' terms divide the share.
grid_model <- function(open, k = length(open), effect = TRUE, n = 80L, x = x_both) {
  q <- (seq_len(n) - .5) / n
  size <- colMeans(x^2)
  g <- expand.grid(total = .5 * stats::qnorm(.5 + q / 2), r2 = q, part = if (k > 1L) q else 1, s1 = c(-1, 1), s2 = if (k > 1L) c(-1, 1) else 1)
  parts <- cbind(g$part, 1 - g$part)
  slope <- cbind(g$s1, g$s2) * sqrt(g$total^2 * g$r2 * parts * rep(size^-1, each = nrow(g))) * rep(c(1, 2) %in% open, each = nrow(g))
  tau <- g$total * sqrt(1 - g$r2 * rowSums(parts[, open, drop = FALSE]))
  loglik <- integrated_loglik(slope %*% t(x), tau, effect)
  peak <- max(loglik)
  weight <- exp(loglik - peak)
  list(evidence = peak + log(mean(weight)), weight = weight / sum(weight), tau = tau, slope = slope, total = g$total)
}

test_that("a divided total heterogeneity has the posterior and the marginal likelihood of its definition", {
  fit <- add_marglik(fitted_model(brma, mods = ~ lat, prior_mods = prior_R2()))
  truth <- grid_model(1, n = 300L)
  draws <- unclass(posterior::as_draws_matrix(fit))
  expect_true(all(c("tau_all", "R2") %in% colnames(draws)))
  expect_lt(abs(mean(draws[, "tau"]) - sum(truth$weight * truth$tau)), .012)
  expect_lt(abs(mean(draws[, "tau_all"]) - sum(truth$weight * truth$total)), .012)
  explained <- 1 - draws[, "tau"]^2 / draws[, "tau_all"]^2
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

  parameters <- as.data.frame(summary(fit))$parameter
  expect_true(all(c("tau", "tau_all", "R2") %in% parameters))
  expect_true("tau_all" %in% as.data.frame(summary_heterogeneity(fit))$parameter)
  expect_error(hypothesis(fit, "lat = 0"), class = "RoBMA_total_heterogeneity_point")
  expect_error(hypothesis(fit, "tau = 0"), class = "RoBMA_total_heterogeneity_point")
  expect_error(hypothesis(fit, "tau_all < .2"), class = "RoBMA_unavailable")
  expect_error(hypothesis(fit, "tau2 < .2"), class = "RoBMA_unavailable")
})

test_that("BMA() compares moderators that divide the total heterogeneity", {
  for (action in c("remove", "redistribute")) {
    fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(gate_action = action), sample = 10000L)
    states <- list(integer(), 1, 2, 1:2)
    evidence <- unlist(lapply(c(TRUE, FALSE), function(effect) vapply(states, function(open) {
      # The only included moderator has the whole share.
      if (action == "redistribute" && length(open) == 1L) return(grid_model(1, 1L, effect, 200L, x_both[, c(open, open)])$evidence)
      if (action == "redistribute" && !length(open)) return(grid_model(open, 1L, effect)$evidence)
      grid_model(open, 2L, effect, 40L)$evidence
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
  means <- as.data.frame(marginal_means(fit))
  expect_true(is.na(means$BF10[means$parameter == "lat[-1SD]"]) && is.finite(means$BF10[means$parameter == "intercept"]))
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
    expect_true(all(c("tau_all", "R2") %in% colnames(draws)))
    expect_true(all(draws[, "R2"] >= 0 & draws[, "R2"] <= 1))
  }
  table <- as.data.frame(summary(fits[[6L]]))
  expect_equal(table$prior_prob[table$parameter == "lat" & table$component == "inclusion location"], .3)
})

test_that("a division that is not defined is refused", {
  try_fit <- function(...) fitted_model(brma, ..., sample = 100L)
  expect_error(try_fit(prior_mods = prior_R2()), class = "RoBMA_input_error")
  expect_error(try_fit(mods = ~ 0 + lat, prior_mods = prior_R2()), class = "RoBMA_input_error")
  expect_error(try_fit(mods = ~ lat, prior_mods = prior_R2(), scale = ~ year), class = "RoBMA_unavailable")
  expect_error(try_fit(mods = ~ lat, prior_mods = prior_R2(inclusion = list(size = .5))), "size", class = "RoBMA_input_error")
  expect_error(fitted_model(BMA, mods = ~ lat, prior_mods = prior_R2(), prior_mods_null = prior("point", list(0))), class = "RoBMA_input_error")
  expect_error(try_fit(mods = ~ lat, prior_mods = prior_R2(dilution = 1)), class = "BayesTools_total_budget_unavailable")
})
