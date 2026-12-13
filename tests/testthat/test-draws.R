test_that("a joint array preserves chain-major rows in all public posterior formats", {
  x <- matrix(c(1, 2, 10, 20, 3, 4, 30, 40, 5, 6, 50, 60), nrow = 4L,
              dimnames = list(NULL, c("alpha", "beta[1]", "beta[2]")))
  sample <- .new_brma_samples(x, rep(1:2, each = 2L))
  expect_identical(attr(sample, "nchains"), 2L)
  expect_identical(attr(sample, "niter"), 2L)
  expect_identical(as.matrix(sample), x)
  expect_identical(as.data.frame(sample), as.data.frame(x))
  expect_s3_class(as_draws(sample), "draws_matrix")
  formats <- c("as_draws", "as_draws_array", "as_draws_df", "as_draws_list", "as_draws_matrix", "as_draws_rvars")
  for (format in formats) {
    convert <- getExportedValue("posterior", format)
    draws <- convert(sample)
    expect_identical(posterior::nchains(draws), 2L)
    expect_equal(posterior::niterations(draws), 2L)
    array <- posterior::as_draws_array(draws)
    expect_identical(as.numeric(array), as.numeric(x))
    expect_equal(as.numeric(array[, 2L, "beta[1]"]), c(30, 40))
    expect_identical(getExportedValue("RoBMA", format), convert)
    forward <- getExportedValue("RoBMA", format)(x)
    expect_identical(posterior::as_draws_array(forward), posterior::as_draws_array(convert(x)))
  }
  df <- posterior::as_draws_df(sample)
  expect_equal(df$.chain, c(1L, 1L, 2L, 2L))
  expect_equal(df$.iteration, c(1L, 2L, 1L, 2L))
  expect_identical(posterior::variables(as_draws_rvars(sample)), c("alpha", "beta"))
})

test_that("conditional predictions keep their selected rows in one chain", {
  fit <- BMA(yi = c(.2, -.2, .4, .1, -.1, .2), sei = rep(.25, 6), measure = "SMD",
             sample = 400L, chains = 2L, burnin = 150L, adapt = 500L,
             silent = TRUE, seed = 35L, convergence_checks = NULL)
  observed <- posterior::as_draws_matrix(fit)
  expect_s3_class(as_draws(fit), "draws_array")
  expect_equal(dim(as_draws_array(fit))[1:2], c(400L, 2L))
  expect_error(as_draws(fit, include_auxiliary = 1), class = "RoBMA_input_error")
  for (convert in list(as_draws_array, as_draws_matrix, as_draws_rvars, as_draws_df, as_draws_list)) {
    expect_identical(as.numeric(posterior::as_draws_matrix(convert(fit))), as.numeric(observed))
  }
  on <- as.numeric(observed[, "mu_indicator"]) == 2
  expect_true(any(on) && any(!on))
  full <- predict(fit, quiet = TRUE)
  selected <- predict(fit, quiet = TRUE, conditional = TRUE)
  expect_equal(nrow(selected), sum(on))
  expect_equal(dim(as_draws_array(selected))[1:2], c(sum(on), 1L))
  expect_identical(as.numeric(as_draws_matrix(selected)), as.numeric(as.matrix(full)[on, ]))
  restored <- unserialize(serialize(full, NULL))
  expect_identical(as_draws_array(restored), as_draws_array(full))
})

test_that("invalid chain shapes and ambiguous variable names fail before conversion", {
  x <- cbind(one = 1:4, two = 5:8)
  for (chain in list(c(1, 2, 1, 2), 1:3, c(1, 1, 1, 2), c(1, NA, 2, 2))) {
    expect_error(.new_brma_samples(x, chain), class = "RoBMA_input_error")
  }
  s <- .new_brma_samples(x, c(1, 1, 2, 2))
  attr(s, "nchains") <- 1L
  expect_error(as_draws_df(s), class = "RoBMA_input_error")
  colnames(x) <- c("a", "a[1]")
  expect_error(as_draws_rvars(.new_brma_samples(x, rep(1, 4))), class = "RoBMA_input_error")
  colnames(x) <- c("a", "a")
  expect_error(.new_brma_samples(x, rep(1, 4)), class = "RoBMA_input_error")
})

test_that("summary export preserves singleton and heterogeneous intervals", {
  x <- matrix(1:8, ncol = 2L, dimnames = list(NULL, c("a", "b")))
  sample <- .new_brma_samples(x, rep(1L, 4L), component = "location")
  pred <- .new_brma_samples(x, rep(1L, 4L), predictive_draws = x * 2)
  fixed <- .new_brma_samples(x, rep(1L, 4L), prediction_intervals = cbind("PI_0.025" = c(1, 5), "PI_0.975" = c(4, 8)))
  expect_equal(summary(fixed)$PI_0.025, c(1, 5))
  expect_error(summary(fixed, probs = .5), class = "RoBMA_input_error")
  expect_equal(summary(pred, probs = .5)$PI_0.5, c(5, 13))
  expect_equal(summary(sample, probs = .5)$CI_0.5, c(2.5, 6.5))
  expect_identical(as.data.frame(summary(sample))$component, rep("location", 2L))
  expect_identical(class(as.data.frame(summary(sample))), "data.frame")
  expect_identical(as.data.frame(sample), data.frame(sample))
  both <- .new_brma_samples_list(list(location = list(group = sample), prediction = pred))
  tab <- as.data.frame(both)
  expect_identical(names(tab), c("component", "parameter", "Mean", "Median",
                                 "CI_0.025", "CI_0.975", "PI_0.025", "PI_0.975"))
  expect_true(all(is.na(tab$PI_0.025[1:2])))
  expect_identical(tab$component, rep(c("location/group", "prediction"), each = 2L))
  expect_identical(as.data.frame(both, format = "list")$location$group$parameter, c("a", "b"))
  expect_identical(data.frame(both), tab)
  expect_error(as.data.frame(both, format = "list", row.names = letters[1:4]), class = "RoBMA_input_error")
  for (v in list(both, sample, summary(pred))) {
    txt <- capture.output(printed <- withVisible(print(v)))
    expect_true(length(txt) > 0L)
    expect_false(printed$visible)
    expect_identical(printed$value, v)
  }
})

test_that("paired binomial quantities are retained only on explicit auxiliary requests", {
  fit <- brma.glmm(ai = c(3,5,8,7,9,2), bi = c(10,21,14,9,11,8),
                   ci = c(1,6,6,4,7,3), di = c(14,18,16,14,9,7), measure = "OR",
                   chains = 2L, sample = 150L, burnin = 150L, adapt = 500L,
                   convergence_checks = NULL, seed = 5L, silent = TRUE)
  ordinary <- as_draws_matrix(fit)
  raw <- as_draws_matrix(fit, include_auxiliary = TRUE)
  expect_identical(colnames(ordinary), c("mu", "tau"))
  expect_identical(as.numeric(ordinary), as.numeric(raw[, colnames(ordinary)]))
  expect_true(all(c("pi[1]", "pi[6]", "theta[1]", "theta[6]") %in% colnames(raw)))
  expect_setequal(posterior::variables(as_draws_rvars(fit, include_auxiliary = TRUE)),
                  c("mu", "tau", "pi", "theta"))
})
