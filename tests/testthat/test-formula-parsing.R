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
    expect_identical(designs[[j]]$raw_column_names, colnames(references[[j]]))
    expect_equal(as.numeric(designs[[j]]$matrix), as.numeric(references[[j]]))
  }
  expect_identical(a$formula_parsing, "R")
  expect_identical(attr(a$raw_data, "formula_parsing"), "R")
  expect_error(brma(yi = y ~g, sei = se, mods = ~x, data = d, measure = "SMD", only_priors = TRUE),
               class = "RoBMA_input_error")
  expect_warning(repaired <- brma(yi = y, sei = se, data = d, scale = ~0+g,
    measure = "SMD", formula_parsing = "R", only_priors = TRUE), "Intercept cannot be omitted")
  expect_identical(.analysis(repaired, allow_prior = TRUE)$scale$terms, c("intercept","g","g"))
})

test_that("level-coded terms require a compatible prior declaration", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:2)
  d$flag <- rep(c(TRUE, FALSE), 6)
  d$y <- seq_len(nrow(d))/100
  d$se <- .2
  specification <- function(..., fn = BMA) {
    fn(yi = y, sei = se, data = d, measure = "SMD", formula_parsing = "R", ..., only_priors = TRUE)
  }
  err <- tryCatch(specification(mods = ~g+g:h), error = identity)
  expect_s3_class(err, "RoBMA_formula_parsing_prior")
  expect_equal(err$term, "g:h")
  expect_equal(err$predictors, "g")
  expect_identical(err$argument, "prior_mods")
  expect_error(specification(scale = ~g+g:x), class = "RoBMA_formula_parsing_prior")
  expect_error(specification(fn = brma, mods = ~0+g,
    prior_mods = prior_ordered(prior("normal", list(0,1)))), class = "RoBMA_formula_parsing_prior")
  expect_error(specification(fn = brma, mods = ~0+flag, standardize_continuous_predictors = FALSE),
               class = "RoBMA_formula_parsing_logical")
  treatment <- prior_factor("normal", list(0,.3), contrast = "treatment")
  independent <- prior_factor("normal", list(0,.5), contrast = "independent")
  expect_error(specification(mods = ~g+g:x, prior_mods = list("g:x" = treatment),
    prior_mods_null = list("g:x" = independent)), class = "RoBMA_prior_contrast_conflict")
  h <- specification(mods = ~g+g:x, prior_mods = list("g:x" = treatment))
  a <- .analysis(h, allow_prior = TRUE)
  expect_identical(a$design$term_contrast$g, c(g = "meandif"))
  expect_identical(a$design$term_contrast[["g:x"]], c(g = "independent"))
  expect_length(prepare_plot(h,"prior","g:x")$payload$labels, 3L)
  # A univariate prior fits the coefficients of the levels, whatever the contrasts of g are.
  for (law in list(prior("t", list(0, .5, 4)), prior("normal", list(.1, .5)))) {
    h <- specification(mods = ~g+g:x, prior_mods = list(g = prior_factor("mnormal", list(0, .5)), "g:x" = law))
    expect_identical(.analysis(h, allow_prior = TRUE)$design$term_contrast[["g:x"]], c(g = "independent"))
  }
  expect_error(specification(mods = ~g+g:x, prior_mods = list("g:x" = prior_factor("mnormal", list(0, .5)))), class = "RoBMA_formula_parsing_prior")
  # Names of the coefficients and a shrinkage group of the remaining terms state the same priors.
  law <- prior("t", list(0, .5, 4))
  priors <- function(...) .analysis(specification(fn = brma, ...), allow_prior = TRUE)
  for (mods in list(~0+g, ~g+g:x, ~g:x)) {
    term <- tail(attr(terms(mods), "term.labels"), 1L)
    named <- priors(mods = mods, prior_mods = setNames(list(law), term))
    ids <- named$design$ids[named$design$terms == term]
    expect_identical(priors(mods = mods, prior_mods = setNames(rep(list(law), length(ids)), ids))$model$program, named$model$program)
    expect_identical(priors(mods = mods, prior_mods = list(pool = prior_regularized("lasso", 1)))$model$program,
                     priors(mods = mods, prior_mods = prior_regularized("lasso", 1))$model$program)
  }
  expect_error(specification(mods = structure(~g, coding = "declared")), class = "RoBMA_formula_coding")
  expect_warning(specification(fn = brma, mods = ~g:h), class = "RoBMA_formula_parsing_overspecified")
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
  expect_equal(hypothesis(h, "g:x[a] > 0")$BF, mean(slope>0)/mean(slope<=0), tolerance = 1e-5)
})

test_that("an unrepresentable centering shift keeps the affected formula on its fitted basis", {
  d <- data.frame(y = 1:9/100, se = .3, x = 1:9, g = factor(rep(letters[1:3], 3)))
  h <- brma(yi = y, sei = se, data = d, mods = ~g:x, measure = "SMD", formula_parsing = "R",
            sample = 100L, chains = 2L, adapt = 500L, burnin = 100L, silent = TRUE,
            convergence_checks = NULL, seed = 9L)
  raw <- summary(h)
  fitted_basis <- summary(h, standardized_coefficients = TRUE)
  expect_equal(raw$estimates_mods, fitted_basis$estimates_mods)
  expect_warning(tab <- as.data.frame(raw), class = "RoBMA_original_scale_unavailable")
  expect_match(attr(tab, "original_scale_unavailable"), "mods")
  expect_null(attr(fitted_basis, "original_scale_unavailable"))
})
