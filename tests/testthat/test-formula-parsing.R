test_that("one coding choice is retained for location, scale and random slopes", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:2)
  d$id <- rep(1:4, each = 3)
  d$y <- seq_len(nrow(d))/100
  d$se <- .2
  h <- brma.mv(yi = y ~ g + g:x, V = diag(.04,12), data = d, scale = list(id = ~ h + h:x),
               random = ~us(1+g:x|id), measure = "SMD", formula_parsing = "R", only_priors = TRUE)
  a <- .analysis(h, allow_prior = TRUE)
  frame <- transform(d, x = as.numeric(scale(x)))
  references <- list(stats::model.matrix(~g+g:x, frame), stats::model.matrix(~h+h:x, frame),
                     stats::model.matrix(~1+g:x, frame))
  designs <- list(a$design, a$component_scale$roots[[1L]]$design, a$mv$structure$design)
  for (j in seq_along(designs)) {
    expect_identical(designs[[j]]$coding, "R")
    expect_equal(as.numeric(designs[[j]]$matrix), as.numeric(references[[j]]))
  }
  expect_identical(a$formula_parsing, "R")
  expect_identical(attr(a$raw_data, "formula_parsing"), "R")
  expect_error(brma(yi = y ~g, sei = se, mods = ~x, data = d, measure = "SMD", only_priors = TRUE),
               class = "RoBMA_input_error")
  for (parsing in c("R", "declared")) {
    expect_error(brma(yi = y, sei = se, data = d, scale = ~0+g, measure = "SMD", formula_parsing = parsing, only_priors = TRUE),
                 "Use scale = ~ g. For a separate SD of each level", fixed = TRUE, class = "RoBMA_input_error")
  }
})

test_that("only treatment contrasts follow the parsing of the formula", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:2)
  d$flag <- rep(c(TRUE, FALSE), 6)
  d$y <- seq_len(nrow(d))/100
  d$se <- .2
  specification <- function(..., fn = BMA) {
    suppressMessages(fn(yi = y, sei = se, data = d, measure = "SMD", formula_parsing = "R", ..., only_priors = TRUE))
  }
  contrasts <- function(...) .analysis(specification(...), allow_prior = TRUE)$design$term_contrast
  expect_identical(contrasts(mods = ~g+g:h)[["g:h"]], c(g = "meandif", h = "meandif"))
  expect_identical(contrasts(mods = ~g+g:h, set_contrast_factor_predictors = "treatment")[["g:h"]], c(g = "independent", h = "treatment"))
  # a predictor of TRUE and FALSE is a factor
  expect_identical(contrasts(fn = brma, mods = ~0+flag, standardize_continuous_predictors = FALSE)$flag, c(flag = "independent"))
  ordered <- suppressWarnings(contrasts(fn = brma, mods = ~0+g, prior_mods = prior_ordered(prior("normal", list(0,1)))))
  expect_identical(ordered$g, c(g = "cumulative"))

  treatment <- prior_factor("normal", list(0,.3), contrast = "treatment")
  centered <- prior_factor("mnormal", list(0, .5))
  # the main effect sets the contrast of its factor, and a prior of an interaction has to fit
  h <- specification(mods = ~g+g:x, prior_mods = list(g = treatment, "g:x" = treatment))
  a <- .analysis(h, allow_prior = TRUE)
  expect_identical(a$design$term_contrast$g, c(g = "treatment"))
  expect_identical(a$design$term_contrast[["g:x"]], c(g = "independent"))
  expect_length(prepare_plot(h,"prior","g:x")$payload$labels, 3L)
  expect_identical(contrasts(mods = ~g+g:x, prior_mods = list("g:x" = centered))[["g:x"]], c(g = "meandif"))
  for (law in list(treatment, prior("t", list(0, .5, 4)), prior("normal", list(.1, .5)))) {
    expect_error(specification(mods = ~g+g:x, prior_mods = list("g:x" = law)), "need a multivariate prior of g:x", class = "BayesTools_contrast_prior")
  }
  expect_error(specification(mods = ~g+g:x, prior_mods = list(g = treatment, "g:x" = centered)), "need a univariate prior of g:x", class = "BayesTools_contrast_prior")
  # A shrinkage group of the remaining terms is the same as one for all terms.
  for (contrast in c("treatment", "meandif")) for (mods in list(~0+g, ~g+g:x, ~g:x)) {
    program <- function(prior) .analysis(specification(fn = brma, mods = mods, prior_mods = prior, set_contrast_factor_predictors = contrast), allow_prior = TRUE)$model$program
    expect_identical(program(list(pool = prior_regularized("lasso", 1))), program(prior_regularized("lasso", 1)))
  }
  expect_error(specification(mods = structure(~g, coding = "declared")), class = "RoBMA_formula_coding")
  expect_warning(specification(fn = brma, mods = ~g:h), class = "RoBMA_formula_parsing_overspecified")
  expect_message(brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~g+g:h, set_contrast_factor_predictors = "meandif", only_priors = TRUE),
                 "If you wish to estimate an independent effect of h for each level, specify independent contrasts for g.", fixed = TRUE)
})

test_that("the written predictor shape survives fitting and newdata", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:3)
  d$y <- seq_len(nrow(d))/100
  d$se <- .2
  h <- brma(yi = y, sei = se, data = d, mods = ~g+g:h+g:x, measure = "SMD", formula_parsing = "R",
            sample = 350L, chains = 2L, adapt = 1000L, burnin = 150L, silent = TRUE,
            convergence_checks = NULL, seed = 12L)
  held <- d[c(2L, 6L, 7L), ]
  held$x <- c(3, -1, 0)
  standardized <- transform(held, x = (x - mean(d$x)) / stats::sd(d$x))
  X <- stats::model.matrix(~g+g:h+g:x, standardized)
  a <- .analysis(h)
  expected <- a$draws[, a$design$ids] %*% t(X)
  predicted <- as.matrix(predict(h, newdata = held, type = "terms"))
  expect_lt(max(abs(expected - predicted)), 1e-5)
  expect_true(all(c("g[a]:x", "g[a]:h[B]") %in% rownames(summary(h)$estimates_mods)))
  slope <- a$draws[, "mu_g__xXx__x[1]"]
  expect_equal(hypothesis(h, "g[a]:x > 0")$BF, mean(slope>0)/mean(slope<=0), tolerance = 1e-5)
})

test_that("slopes of levels without their factor give effects of the levels in original units", {
  d <- data.frame(y = 1:9/100, se = .3, x = 1:9, g = factor(rep(letters[1:3], 3)))
  h <- brma(yi = y, sei = se, data = d, mods = ~g:x, measure = "SMD", formula_parsing = "R",
            sample = 100L, chains = 2L, adapt = 500L, burnin = 100L, silent = TRUE,
            convergence_checks = NULL, seed = 9L)
  raw <- unclass(as_draws_matrix(h))
  fitted <- unclass(as_draws_matrix(h, standardized_coefficients = TRUE))
  slopes <- paste0("mu_g[", letters[1:3], "]:x")
  effects <- c("mu_g[b]", "mu_g[c]")
  expect_setequal(setdiff(colnames(raw), colnames(fitted)), effects)
  expect_equal(raw[, slopes], fitted[, slopes] / stats::sd(d$x))
  expect_equal(unname(raw[, effects]), unname(-mean(d$x) * (raw[, slopes[2:3]] - raw[, slopes[1L]])))
  expect_equal(raw[, "mu_intercept"], fitted[, "mu_intercept"] - mean(d$x) * raw[, slopes[1L]])
  expect_equal(unname(summary(h)$estimates_mods[sub("mu_", "", effects), "Mean"]), unname(colMeans(raw[, effects])))
})
