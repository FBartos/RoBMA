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

  # a finite Bayes factor of the contrast: the density method is not under test
  hypothesis <- as.data.frame(hypothesis(two, "h[u] = h[v]", density_method = "KDE"))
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


test_that("a named scale formula has R's design and its heterogeneity draws are the design times the draws", {

  fit    <- load_fit("formula_parsing_scale")
  data   <- load_info("formula_parsing_scale")[["data"]]
  design <- .fitted_formula_design(fit, "log_tau_id")
  expect_identical(design[["coding"]], "R")
  # R's design of ~ h + h:x: one slope of 'x' per level of 'h'
  expect_identical(design[["raw_column_names"]], colnames(stats::model.matrix(~ h + h:x, data)))
  expect_identical(design[["raw_column_names"]], c("(Intercept)", "hv", "hu:x", "hv:x"))

  posterior <- unclass(as.matrix(.get_posterior_samples(fit[["fit"]])))
  intercept <- posterior[, "log_tau_id_intercept"]
  # the scale formula is log(intercept) + X beta (BayesTools' "log(intercept)")
  expect_true(isTRUE(design[["log_intercept"]]))
  slopes   <- posterior[, c("log_tau_id_h", "log_tau_id_h__xXx__x[1]", "log_tau_id_h__xXx__x[2]")]
  expected <- log(intercept) + slopes %*% t(as.matrix(design[["model_matrix"]])[, -1L])
  tau      <- predict(fit, type = "terms.scale")[["id"]]
  expect_equal(unname(log(unclass(as.matrix(tau)))), unname(expected))
  expect_equal(unname(unclass(as.matrix(predict(fit, newdata = data, type = "terms.scale")[["id"]]))),
               unname(unclass(as.matrix(tau))))
  # level 'u' at the centre of the standardized 'x' has the intercept alone
  centre <- predict(fit, newdata = data.frame(g = "a", h = "u", x = mean(data[["x"]]), id = "s01"),
                    type = "terms.scale")[["id"]]
  expect_lt(max(abs(log(unclass(as.matrix(centre)))[, 1L] - log(intercept))), 1e-12)
})


test_that("hypothesis() tests one level coefficient of a level-coded interaction, by its selector only", {

  fit       <- load_fit("formula_parsing_cells")
  posterior <- unclass(as.matrix(.get_posterior_samples(fit[["fit"]])))
  slope_a   <- posterior[, "mu_g__xXx__x[1]"]
  slope_b   <- posterior[, "mu_g__xXx__x[2]"]
  cell_bv   <- posterior[, "mu_g__xXx__h[2]"]

  # the summary labels place the level inside the term
  labels <- as.data.frame(summary(fit))[["parameter"]]
  expect_true(all(c("g[a]:x", "g[b]:x", "g[a]:h[v]", "g[b]:h[v]") %in% labels))

  # the selectors by term and level test that one coefficient (the priors are
  # symmetric about zero and exchangeable, so the prior odds are one)
  direction <- as.data.frame(hypothesis(fit, "g:x[a] > 0"))
  expect_identical(nrow(direction), 1L)
  expect_equal(direction[["BF10"]], mean(slope_a > 0) / mean(slope_a <= 0), tolerance = 1e-10)
  expect_equal(as.data.frame(hypothesis(fit, "mu_g__xXx__x[a] > 0"))[["BF10"]], direction[["BF10"]])
  cell <- as.data.frame(hypothesis(fit, "g:h[g=b, h=v] > 0"))
  expect_equal(cell[["BF10"]], mean(cell_bv > 0) / mean(cell_bv <= 0), tolerance = 1e-10)
  order <- as.data.frame(hypothesis(fit, "g:x[a] > g:x[b]"))
  expect_identical(nrow(order), 1L)
  expect_equal(order[["BF10"]], mean(slope_a > slope_b) / mean(slope_a <= slope_b), tolerance = 0.05)
  equality <- as.data.frame(hypothesis(fit, "g:x[a] = g:x[b]", density_method = "normal"))
  expect_identical(nrow(equality), 1L)
  expect_true(is.finite(equality[["BF10"]]) && equality[["BF10"]] > 0)

  # the summary labels are refused with the selector (BayesTools would test
  # the whole term, or another coefficient of it)
  refusal <- function(statement) tryCatch(hypothesis(fit, statement), RoBMA_hypothesis_label = identity)
  slope <- refusal("g[a]:x > 0")
  expect_identical(class(slope), c("RoBMA_hypothesis_label", "BayesTools_hypothesis_statement", "error", "condition"))
  expect_identical(conditionMessage(slope), paste0(
    "Hypothesis names 'g[a]:x', the summary label of one coefficient of the term 'g:x', ",
    "which hypothesis() selects by the term and its level: use 'g:x[a]'."
  ))
  expect_identical(refusal("(mu) g[b]:x > 0")[["selectors"]], "g:x[b]")
  expect_identical(refusal("g[a]:x = g[b]:x")[["selectors"]], "g:x[a]")
  expect_identical(refusal("g[b]:h[v] > 0")[["selectors"]], "g:h[g=b, h=v]")
  # a level of a main effect keeps its label
  expect_identical(nrow(as.data.frame(hypothesis(fit, "(mu) g[b] > 0"))), 1L)
})


test_that("predictions with and without newdata use the fitted R-coded design", {

  for (name in c("formula_parsing_two_intercepts", "formula_parsing_cells", "formula_parsing_BMA",
                 "formula_parsing_brma.mv", "formula_parsing_scale")) {
    fit  <- load_fit(name)
    data <- load_info(name)[["data"]]
    expect_equal(
      unname(.fp_draws(predict(fit, newdata = data, type = "terms"))),
      unname(.fp_draws(predict(fit, type = "terms"))),
      info = name
    )
    expect_s3_class(summary(fit), "summary.brma")
    # the table has rows; its inclusion Bayes factors are not asserted
    expect_true(nrow(as.data.frame(marginal_means(fit, bf = FALSE))) > 0L, info = name)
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


test_that("model averaging keeps the complete R-coded basis and fixes a removed term at zero", {

  # ~ 0 + g * x with treatment contrasts: in the models without 'x', the slope
  # of the reference level 'a' is zero and the other levels keep their
  # contrast slopes 'gb:x', 'gc:x'; R's coding of ~ 0 + g + g:x would instead
  # give every level a free slope
  bma       <- load_fit("formula_parsing_BMA")
  posterior <- unclass(as.matrix(.get_posterior_samples(bma[["fit"]])))
  # the indicators are 1 for the null and 2 for the alternative component
  without_x <- posterior[, "mu_x_indicator"] == 1 & posterior[, "mu_g__xXx__x_indicator"] == 2
  expect_gt(sum(without_x), 100L)

  draws <- .fp_draws(predict(bma, newdata = data.frame(g = c("a", "a", "b", "b"), x = c(0, 1, 0, 1)),
                             type = "terms"))
  slope_a <- draws[, 2L] - draws[, 1L]
  slope_b <- draws[, 4L] - draws[, 3L]
  expect_identical(max(abs(slope_a[without_x])), 0)
  expect_equal(slope_b[without_x], unname(posterior[without_x, "mu_g__xXx__x[1]"]))
  expect_true(all(slope_b[without_x] != 0))
  # in the other models the slope of 'a' is the coefficient of 'x'
  expect_equal(slope_a[!without_x], unname(posterior[!without_x, "mu_x"]))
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
