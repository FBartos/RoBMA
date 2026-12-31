test_that("a change from correlation to odds preserves continuous mass", {
  # Start from r = d / sqrt(4 + d^2) and the logistic SD.
  r <- c(-.55, .1, .48)
  odds <- function(x) exp(pi / sqrt(3) * 2 * x / sqrt(1 - x^2))
  out <- .effect_transform(r, "COR", "OR", "EXP", derivative = TRUE)
  expect_equal(out$value, odds(r))
  h <- 1e-6
  expect_equal(out$derivative, (odds(r + h) - odds(r - h)) / (2 * h), tolerance = 1e-8)
  expect_equal(.invert_display_xlim(range(out$value), "COR", "OR", "EXP"), range(r))
})

test_that("point and region scores use one population with distinct denominators", {
  x <- rep(c(-1, -.4, .1, .3, .9, 1.2, 1.7), 40)
  law <- prior("normal", list(.2, 1.3))
  h <- .scalar_hypothesis(x, "x < 0 vs x = 0 vs x > 0", prior = law,
                  parameter = "x", density_method = "normal")
  p <- stats::pnorm(0, .2, 1.3)
  scores <- c(mean(x < 0) / p,
              stats::dnorm(0, mean(x), stats::sd(x)) / stats::dnorm(0, .2, 1.3),
              mean(x > 0) / (1 - p))
  expected <- vapply(1:3, function(i) scores[i] / mean(scores[-i]), 0)
  expect_equal(as.numeric(h$BF), expected)

  # -2 x + 1 <= .4 is x >= .3. The equality belongs to the event.
  region <- .scalar_hypothesis(x, "-2 * x + 1 <= 0.4", prior = law, parameter = "x",
                       include_probabilities = TRUE)
  expect_equal(region$prior_prob_alt, stats::pnorm(.3, .2, 1.3, lower.tail = FALSE))
  expect_equal(region$posterior_prob_alt, mean(x >= .3))
})

test_that("a scaled variance keeps boundary atoms and continuous mass", {
  # X is zero with probability 1/4, otherwise uniform on (0,2).
  # Four of five posterior rows are on the continuous branch.
  draws <- c(0, .2, .7, 1.1, 1.3)
  active <- draws > 0
  cases <- list(.scalar_case("x", prior("point", list(0)), !active, .25, FALSE),
                .scalar_case("x", prior("uniform", list(0, 2)), active, .75))
  a <- list(draws = cbind(x = draws))
  target <- list(weights = c(x = -3), cases = cases, power = 2L, gate = "x")
  cells <- .prior_partition_masses(a, target, c(-3, 0), FALSE)
  expect_equal(cells, c(.375, 0, .375, .25, 0))
  expect_equal(.prior_partition_masses(a, target, c(-3, 0), TRUE), c(.5, 0, .5, 0, 0))
  # P(-3 X^2 <= t | active) = 1 - sqrt(-t/3)/2 inside (-12,0).
  point <- .point_evidence(a, target, -3, FALSE, "normal", NULL, "x")
  expected <- .8 * stats::dnorm(1, mean(draws[active]), stats::sd(draws[active])) / 6
  expect_equal(point$prior_density, .75 / 12)
  expect_equal(point$posterior_density, expected)
  expect_equal(point$log_bf, log((.75 / 12) / expected))
  expect_equal(.point_masses(c(.1 + .2, 1, .3), c(.1, .6, .3)),
               data.frame(x = c(.3, 1), mass = c(.4, .6)))
})

test_that("nuisance levels have equal weights before and after the SD link", {
  cells <- expand.grid(f = factor(c("a", "b")), g = factor(c("u", "v")),
                       k = factor(c("p", "q", "r")))
  training <- rbind(cells, cells[c(1, 1, 1, 4), ])
  d <- BayesTools::bt_design(~ f * g + k, training, contrast = "treatment")
  ids <- d$ids[d$terms != "intercept"]
  grid <- .grid(list(design = d), "f")
  # Compare with explicit treatment columns on the balanced grid.
  coding <- list(f = "contr.treatment", g = "contr.treatment", k = "contr.treatment")
  X <- stats::model.matrix(~ f * g + k, cells, contrasts.arg = coding)
  expect_equal(unname(grid$matrix[2, ]), unname(colMeans(X[cells$f == "b", ])))
  slopes <- matrix(c(.4, -.2, .1, .5, .6), nrow = 1, dimnames = list(NULL, ids))
  base <- .3
  result <- .marginal_design_sd(slopes, d, base, ids, data.frame(), character())
  expect_equal(result, mean(base * exp(X[, -1] %*% t(slopes))))
})

test_that("a marginal random design retains both covariance cross terms", {
  spec <- list(axis = "arm", levels = c("a", "b"))
  plan <- list(type = "hcs", pairs = rbind(c(1, 1), c(1, 2), c(2, 2)))
  mv <- list(blocks = list(study = 1), kernel = list(1, 1, 1),
             prediction_groups = list(study = spec), structure = plan)
  a <- list(mv = mv, draws = cbind(tau = c(.3, .6)))
  G <- matrix(c(.7, -.2, -.2, 1.3), 2)
  packed <- matrix(c(.7, -.2, 1.3), 2, 3, byrow = TRUE)
  actual <- .marginal_scale(a, "intercept", data.frame(), mv_weights = packed)
  q <- c(.5, .5)
  expected <- vapply(c(.3, .6), function(tau) sqrt(drop(q %*% (tau^2 * G) %*% q)), 0)
  expect_equal(actual, expected)
})
