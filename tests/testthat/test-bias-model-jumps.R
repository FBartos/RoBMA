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

test_that("clustered jumps preserve selection probabilities with a negative effect direction", {
  # Interleaved studies, with signed outcomes for the quadrature below.
  y <- c(.45, .23, .42, -.14, .25, .02)
  se <- c(.15, .16, .21, .22, .17, .13)
  study <- rep(1:2, 3)
  steps <- c(.025, .05, .5, .95, .975)
  weights <- lapply(1:6, function(j) c(1, .9, .8, .7, .8, .9)^j)
  selection <- lapply(weights, function(w) prior_weightfunction("one-sided", steps, wf_fixed(w)))
  fit <- RoBMA(yi = -y, sei = se, cluster = study, measure = "SMD", effect_direction = "negative",
               prior_effect = prior("point", list(-.20)), prior_effect_null = NULL,
               prior_heterogeneity = prior("point", list(.30)), prior_heterogeneity_null = NULL,
               prior_heterogeneity_allocation = prior("point", list(.60)),
               prior_bias = c(selection, list(prior_PET("normal", list(0, 1)), prior_PEESE("normal", list(0, 1)))),
               prior_bias_null = prior_none(), sample = 3000L, chains = 2L, adapt = 500L, burnin = 300L,
               seed = 227L, parallel = FALSE, silent = TRUE, autofit = FALSE, convergence_checks = NULL)
  expect_equal(.jump_plan_of(fit)$cluster$sign, -1)
  # Evidence ratios relative to no bias. Integrate each study intercept
  # under its Gaussian conditional, with the selection adjustment inside.
  within <- se^2 + .30^2 * .40
  between <- .30^2 * .60
  region <- findInterval(stats::pnorm(-y / se), steps) + 1L
  cuts <- stats::qnorm(steps, lower.tail = FALSE)
  selected <- function(w) {
    ratio <- function(i) {
      variance <- 1 / (1 / between + sum(1 / within[i]))
      location <- .20 + variance * sum((y[i] - .20) / within[i])
      integrand <- function(mu) {
        density <- stats::dnorm(mu, location, sqrt(variance))
        for (r in i) {
          prob <- stats::pnorm(outer(mu, cuts * se[r], "-") / sqrt(within[r]))
          density <- density * w[region[r]] / drop(w[6] - prob %*% diff(w))
        }
        density
      }
      stats::integrate(integrand, -Inf, Inf, rel.tol = 1e-8)$value
    }
    prod(vapply(split(seq_along(y), study), ratio, 0))
  }
  # Gaussian random intercepts and a positive half-normal slope.
  precision <- solve(diag(within) + between * outer(study, study, "=="))
  slope <- function(x) {
    q <- 1 + sum(x * (precision %*% x))
    t <- sum(x * (precision %*% (y - .20))) / sqrt(q)
    2 * stats::pnorm(t) * exp(t^2 / 2) / sqrt(q)
  }
  probability <- c(1, vapply(weights, selected, 0), slope(se), slope(se^2))
  probability <- probability / sum(probability)
  a <- .analysis(fit)
  for (j in seq_along(probability)) {
    active <- as.numeric(a$draws[, "bias_indicator"] == j)
    expect_lt(abs(mean(active) - probability[j]), 5 * BayesTools::bt_mean_mcse(active, a$chain) + .001)
  }
})

test_that("jumps between bias models require an eligible observation structure", {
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
  study <- rep(1:4, 2)
  clustered <- .jump_plan_of(run(cluster = study))
  expect_equal(clustered$cluster$group, study)
  expect_length(clustered$cluster$innovations, 4L)
  expect_false(any(clustered$cluster$innovations %in% clustered$nodes))
  expect_null(.jump_plan_of(run(cluster = study, bias_exempt = study == 2L)))
  expect_null(.jump_plan_of(run(cluster = study, prior_heterogeneity = prior("invgamma", list(2, .3)))))
  expect_null(.jump_plan_of(run(cluster = study, model_type = "PP")))
  # Four indicators and nine branches exceed the limit of 100 separate fits.
  u <- c(.1, -.2, .8, .2, -.8, -.3, .7, .4)
  expect_null(.jump_plan_of(run(cluster = study, mods = ~ x + u)))
  expect_length(.jump_plan_of(run(mods = ~ x + u))$switches, 5L)
  expect_null(.jump_plan_of(run(cluster = study, weights = rep(c(1, 2), 4))))
  expect_null(.jump_plan_of(run(cluster = study, scale = ~ x, prior_heterogeneity_null = NULL)))
  expect_null(.jump_plan_of(run(cluster = study, mods = ~ x, prior_mods = prior_R2(),
                                prior_unit_information_sd = 2)))

  d <- data.frame(y, se, x, estimate = seq_along(y), study = rep(1:4, each = 2))
  nested <- run(RoBMA.mv, random = ~ 1 | study/estimate, data = d)
  expect_equal(.jump_plan_of(nested)$cluster$group, d$study)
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
  expect_null(.jump_plan_of(run(cluster = study)))
})
