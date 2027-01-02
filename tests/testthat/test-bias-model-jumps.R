.jump_plan_of <- function(fit) fit$analysis$model$sampler_plan_spec$jumps

test_that("jumps between bias models preserve their probabilities and parameters", {
  y <- c(.55, .43, .61, .12, .38, .50, .71, .29)
  se <- c(.20, .17, .25, .09, .16, .22, .30, .12)
  fit <- RoBMA(yi = y, sei = se, measure = "SMD", effect_direction = "positive",
               prior_effect = prior("normal", list(0, .5)), prior_heterogeneity = prior("normal", list(0, .3), list(0, Inf)),
               prior_bias = list(prior_PET("cauchy", list(0, 1), list(0, Inf)),
                                 prior_weightfunction("one-sided", .025, wf_cumulative(c(1, 1)))),
               prior_bias_null = prior_none(), chains = 2L, sample = 8000L, burnin = 300L, adapt = 500L,
               seed = 91L, parallel = FALSE, silent = TRUE, autofit = FALSE, convergence_checks = NULL)
  a <- .analysis(fit)
  expect_setequal(.jump_plan_of(fit)$switches, c(unname(a$model$gates), "branch"))
  expect_length(.jump_plan_of(fit)$nodes, 4L)

  # Quadrature of the effect, the heterogeneity and the bias parameter
  points <- function(n, width) width * (seq_len(n) - .5) / n
  mus <- points(90L, 3) - 1.5
  taus <- points(50L, 1.5)
  u <- points(50L, 1)
  kinds <- a$bias$kind
  cells <- list()
  for (j in seq_along(kinds)) for (effect in 0:1) for (spread in 0:1) {
    grid <- expand.grid(mu = if (effect) mus else 0, tau = if (spread) taus else 0, u = if (kinds[j] == "none") 0 else u)
    s <- sqrt(outer(rep(1, nrow(grid)), se^2) + grid$tau^2)
    slope <- if (kinds[j] == "PET") grid$u / (1 - grid$u) else 0
    mean <- grid$mu + outer(slope * rep(1, nrow(grid)), se)
    value <- rowSums(stats::dnorm(outer(rep(1, nrow(grid)), y), mean, s, log = TRUE))
    if (effect) value <- value + stats::dnorm(grid$mu, 0, .5, log = TRUE)
    if (spread) value <- value + log(2) + stats::dnorm(grid$tau, 0, .3, log = TRUE)
    if (kinds[j] == "PET") value <- value + log(2) + stats::dcauchy(slope, log = TRUE) - 2 * log1p(-grid$u)
    if (kinds[j] == "selection") {
      hit <- stats::pnorm(outer(rep(1, nrow(grid)), stats::qnorm(.975) * se), mean, s, lower.tail = FALSE)
      value <- value + log(grid$u) * sum(y / se < stats::qnorm(.975)) - rowSums(log(hit + grid$u * (1 - hit)))
    }
    size <- (if (effect) 3 else 1) * (if (spread) 1.5 else 1) / nrow(grid)
    cells[[length(cells) + 1L]] <- cbind(value + log(size * a$bias$prior[j] / 4), j, effect, spread, grid$mu, grid$tau, grid$u)
  }
  cells <- do.call(rbind, cells)
  weight <- exp(cells[, 1L] - max(cells[, 1L]))
  weight <- weight / sum(weight)
  label <- a$draws[, "bias_indicator"]
  same <- function(draw, exact) {
    expect_lt(abs(mean(draw) - sum(weight * exact)), 4 * BayesTools::bt_mean_mcse(as.numeric(draw), a$chain) + 3e-3)
  }
  for (j in seq_along(kinds)) {
    same(label == j, cells[, 2L] == j)
    same(label == j & a$draws[, "mu_intercept"] != 0, cells[, 2L] == j & cells[, 3L] == 1)
    same(label == j & a$draws[, "tau"] != 0, cells[, 2L] == j & cells[, 4L] == 1)
  }
  same(a$draws[, "mu_intercept"], cells[, 5L])
  same(a$draws[, "tau"], cells[, 6L])
  same(a$draws[, "PET"] < .5 & label == which(kinds == "PET"), cells[, 2L] == which(kinds == "PET") & cells[, 7L] < 1 / 3)
  same(a$draws[, "omega[2]"] * (label == which(kinds == "selection")), cells[, 7L] * (cells[, 2L] == which(kinds == "selection")))
})

test_that("only averages over bias models of independent estimates jump", {
  y <- c(.55, .43, .61, .12, .38, .50, .71, .29)
  se <- c(.20, .17, .25, .09, .16, .22, .30, .12)
  run <- function(f = RoBMA, ...) {
    f(yi = y, sei = se, measure = "SMD", chains = 1L, sample = 30L, burnin = 10L, adapt = 500L, seed = 5L,
      silent = TRUE, autofit = FALSE, convergence_checks = NULL, ...)
  }
  x <- c(-1, 0, 1, 1, 0, -1, 1, -1)
  expect_length(.jump_plan_of(run())$switches, 3L)
  expect_length(.jump_plan_of(run(mods = ~ x))$switches, 4L)
  expect_null(.jump_plan_of(run(BMA)))
  fixed <- run(prior_effect = NULL, prior_heterogeneity = NULL, prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .5))))
  expect_null(.jump_plan_of(fixed))
  expect_null(.jump_plan_of(run(bselmodel)))
  expect_null(.jump_plan_of(run(cluster = rep(1:4, 2))))

  d <- data.frame(y, se, x, estimate = seq_along(y), study = rep(1:4, each = 2))
  independent <- run(RoBMA.mv, random = ~ 1 | estimate, data = d)
  expect_length(.jump_plan_of(independent)$switches, 3L)
  pp <- run(RoBMA.mv, random = ~ 1 | estimate, data = d, model_type = "PP")
  slope <- run(RoBMA.mv, random = ~ us(1 + x | estimate), data = d, model_type = "PP")
  expect_length(.jump_plan_of(pp)$switches, 3L)
  expect_length(.jump_plan_of(slope)$switches, 3L)
  scaled <- run(RoBMA.mv, random = ~ 1 | estimate, data = d, mods = ~ x, scale = ~ x)
  expect_true("branch" %in% .jump_plan_of(scaled)$switches)
  divided <- run(RoBMA.mv, random = ~ 1 | estimate, data = d, mods = ~ x,
                 prior_mods = prior_R2(), prior_unit_information_sd = 2)
  expect_null(.jump_plan_of(divided))
  repeated <- run(RoBMA, data = d, weights = rep(c(1, 2), 4),
                  selection = selection_model(estimate_random_effects = "condition"))
  expect_null(.jump_plan_of(repeated))
  expect_null(.jump_plan_of(run(RoBMA.mv, random = ~ 1 | study, data = d, model_type = "PP")))
  expect_null(.jump_plan_of(run(RoBMA.mv, random = ~ 1 | estimate, data = d, model_type = "PP",
    prior_heterogeneity = prior_random(parameterization = "noncentered"))))
  expect_null(.jump_plan_of(run(RoBMA.mv, random = ~ 1 | estimate, data = d,
    selection = selection_model(estimate_random_effects = "condition"))))
  expect_null(.jump_plan_of(run(RoBMA.mv, random = ~ 1 | estimate, data = d,
    selection = selection_model(weight_rule = "best", group = "study"))))

  correlated <- RoBMA.mv(yi = y, V = diag(se^2) + .002, measure = "SMD", model_type = "PP", chains = 1L, sample = 30L, burnin = 10L,
                         adapt = 500L, seed = 5L, silent = TRUE, autofit = FALSE, convergence_checks = NULL)
  expect_null(.jump_plan_of(correlated))
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous))
  RoBMA.options(sampler.joint = "off")
  expect_null(.jump_plan_of(run()))
})
