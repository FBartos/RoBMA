context("Post-fit methods of fits with formula_parsing = \"R\"")

source(testthat::test_path("common-functions.R"))

# The fits of test-01-formula-parsing.R: every post-fit method uses the
# design that R's coding gave the fitted formula, and the setting survives
# update().

.fp_draws <- function(prediction) {

  as.matrix(prediction)
}

# Posterior means and MCMC errors of the coefficients in the summary table.
.fp_coefficients <- function(fit, parameters) {

  table <- as.data.frame(summary(fit))
  rows  <- table[table[["parameter"]] %in% parameters, , drop = FALSE]
  rows[match(parameters, rows[["parameter"]]), c("parameter", "Mean", "MCMC_error")]
}


test_that("the two-intercept model ~ 0 + h reproduces the subgroup estimates of the matching ~ h model", {

  two      <- load_fit("formula_parsing_two_intercepts")
  matching <- load_fit("formula_parsing_two_intercepts_matching")

  design <- .fitted_formula_design(two, "mu")
  expect_identical(design[["coding"]], "R")
  expect_identical(design[["raw_column_names"]], c("(Intercept)", "hu", "hv"))
  expect_identical(attr(two[["data"]], "formula_parsing"), "R")
  expect_null(attr(matching[["data"]], "formula_parsing"))

  levels   <- c("h[u]", "h[v]")
  estimate <- .fp_coefficients(two, levels)
  expected <- .fp_coefficients(matching, levels)
  expect_identical(estimate[["parameter"]], levels)
  expect_identical(expected[["parameter"]], levels)
  # within four Monte Carlo standard errors of the difference
  expect_true(all(abs(estimate[["Mean"]] - expected[["Mean"]]) <
                    4 * sqrt(estimate[["MCMC_error"]]^2 + expected[["MCMC_error"]]^2)))

  # the subgroup predictions are the level coefficients, also in marginal means
  draws     <- .fp_draws(predict(two, newdata = data.frame(h = c("u", "v")), type = "terms"))
  posterior <- unclass(as.matrix(.get_posterior_samples(two[["fit"]])[, c("mu_h[1]", "mu_h[2]")]))
  expect_equal(matrix(draws, ncol = 2L), matrix(posterior, ncol = 2L))
  means <- as.data.frame(marginal_means(two))
  expect_equal(means[["Mean"]][match(levels, means[["parameter"]])], unname(colMeans(posterior)))

  hypothesis <- as.data.frame(hypothesis(two, "h[u] = h[v]"))
  expect_true(is.finite(hypothesis[["BF10"]]) && hypothesis[["BF10"]] > 0)

  printed <- utils::capture.output(print_prior(two))
  expect_true(any(grepl("independent contrast: Normal(0, 1)", printed, fixed = TRUE)))
})


test_that("the level cells and slopes of ~ g + g:h + g:x are the coefficients of R's design, draw by draw", {

  fit    <- load_fit("formula_parsing_cells")
  data   <- load_info("formula_parsing_cells")[["data"]]
  design <- .fitted_formula_design(fit, "mu")
  # R's design with treatment contrasts: 'g' by level indicators in 'g:h'
  # and 'g:x', 'h' by its contrast
  expect_identical(design[["raw_column_names"]], colnames(stats::model.matrix(~ g + g:h + g:x, data)))
  expect_identical(design[["raw_column_names"]],
                   c("(Intercept)", "gb", "gc", "ga:hv", "gb:hv", "gc:hv", "ga:x", "gb:x", "gc:x"))

  posterior    <- unclass(as.matrix(.get_posterior_samples(fit[["fit"]])))
  coefficients <- posterior[, c("mu_intercept", sprintf("mu_g[%d]", 1:2), sprintf("mu_g__xXx__h[%d]", 1:3),
                                sprintf("mu_g__xXx__x[%d]", 1:3))]
  draws <- .fp_draws(predict(fit, type = "terms"))
  expect_equal(unname(draws), unname(coefficients %*% t(as.matrix(design[["model_matrix"]]))))
  # the reference cell (g = a, h = u) at the centre of the standardized 'x'
  # has the intercept alone: no coefficient that R's design omits
  reference <- .fp_draws(predict(fit, newdata = data.frame(g = "a", h = "u", x = mean(data[["x"]])), type = "terms"))
  expect_lt(max(abs(reference[, 1L] - posterior[, "mu_intercept"])), 1e-12)
})


test_that("predictions with and without newdata use the fitted R-coded design", {

  for (name in c("formula_parsing_two_intercepts", "formula_parsing_cells", "formula_parsing_BMA",
                 "formula_parsing_brma.mv")) {
    fit  <- load_fit(name)
    data <- load_info(name)[["data"]]
    expect_equal(
      unname(.fp_draws(predict(fit, newdata = data, type = "terms"))),
      unname(.fp_draws(predict(fit, type = "terms"))),
      info = name
    )
    expect_s3_class(summary(fit), "summary.brma")
    expect_true(nrow(as.data.frame(marginal_means(fit))) > 0L, info = name)
  }

  bma    <- load_fit("formula_parsing_BMA")
  design <- .fitted_formula_design(bma, "mu")
  expect_identical(design[["raw_column_names"]], c("(Intercept)", "ga", "gb", "gc", "x", "gb:x", "gc:x"))
  priors <- bma[["priors"]][["mods"]]
  expect_true(all(vapply(priors[["g"]], BayesTools::is.prior.treatment, logical(1))))
  expect_true(all(vapply(priors[["g:x"]], BayesTools::is.prior.treatment, logical(1))))
  coefficients <- as.data.frame(summary(bma))[["parameter"]]
  expect_true(all(c("g[a]", "g[b]", "g[c]") %in% coefficients))

  mv    <- load_fit("formula_parsing_brma.mv")
  block <- .fitted_formula_design(mv, "mu")[["random_effects"]][[1L]]
  expect_identical(block[["raw_column_names"]], c("(Intercept)", "ga:x", "gb:x", "gc:x"))
})


test_that("update() keeps formula_parsing and the fitted design, for labels and extensions", {

  fit  <- load_fit("formula_parsing_two_intercepts")
  data <- load_info("formula_parsing_two_intercepts")[["data"]]

  labelled <- update(fit, slab = paste0("study ", seq_len(nrow(data))))
  expect_identical(attr(labelled[["data"]], "formula_parsing"), "R")
  expect_identical(.fitted_formula_design(labelled, "mu"), .fitted_formula_design(fit, "mu"))

  extended <- suppressWarnings(update(fit, sample_extend = 50))
  expect_identical(attr(extended[["data"]], "formula_parsing"), "R")
  expect_identical(
    .fitted_formula_design(extended, "mu")[c("coding", "raw_column_names", "factor_codes")],
    .fitted_formula_design(fit, "mu")[c("coding", "raw_column_names", "factor_codes")]
  )
  expect_identical(nrow(.fp_draws(predict(extended, newdata = data.frame(h = c("u", "v")), type = "terms"))),
                   nrow(.fp_draws(predict(fit, newdata = data.frame(h = c("u", "v")), type = "terms"))) + 2L * 50L)
  expect_identical(.fp_coefficients(extended, c("h[u]", "h[v]"))[["parameter"]], c("h[u]", "h[v]"))
})
