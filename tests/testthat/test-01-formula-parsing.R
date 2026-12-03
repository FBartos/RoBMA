context("Cached fits with formula_parsing = \"R\"")

source(testthat::test_path("common-functions.R"))

# Small fits whose formulas R codes by level indicators: the two-intercept
# model ~ 0 + h with the matching ~ h model (declared coding, structural zero
# intercept and the same independent prior on the levels), level cells and
# level slopes next to contrast-coded factors (~ g + g:h + g:x), a
# model-averaged ~ 0 + g * x with treatment priors, a brma.mv() block
# us(1 + g:x | id), and a brma.mv() scale formula list(id = ~ h + h:x).
# test-02-formula-parsing.R checks their post-fit methods.
.formula_parsing_fit_data <- function() {

  set.seed(11)
  k    <- 36L
  data <- data.frame(
    g   = factor(rep(c("a", "b", "c"), length.out = k)),
    h   = factor(rep(c("u", "v"), each = k / 2L)),
    x   = round(stats::rnorm(k), 3),
    sei = round(stats::runif(k, 0.1, 0.3), 3),
    id  = factor(rep(sprintf("s%02d", seq_len(12L)), each = 3L))
  )
  data[["yi"]] <- round(
    c(0.1, 0.4)[as.integer(data[["h"]])] +
      c(0.1, 0.3, -0.1)[as.integer(data[["g"]])] * data[["x"]] +
      stats::rnorm(k, 0, data[["sei"]]),
    3
  )

  data
}

test_that("formula_parsing fits are cached", {

  skip_on_cran()
  keys <- c("formula_parsing_two_intercepts", "formula_parsing_two_intercepts_matching",
            "formula_parsing_cells", "formula_parsing_BMA", "formula_parsing_brma.mv",
            "formula_parsing_scale")
  if (!any(keys %in% active_fit_catalog()$name)) skip("No formula_parsing fits are active.")
  refit <- is_true_env("ROBMA_TEST_FORCE_REFIT") || is_false_env("ROBMA_TEST_SKIP_REFIT")
  if (!refit && all(vapply(keys, is_cached_fit_valid, logical(1)))) skip("Valid cached fits already exist.")

  data     <- .formula_parsing_fit_data()
  settings <- list(chains = 2, sample = 2000, burnin = 500, adapt = 250, seed = 1, silent = TRUE)
  common   <- c(list(yi = quote(yi), sei = quote(sei), data = data, measure = "SMD"), settings)
  levels   <- list(h = prior_factor("normal", list(0, 1), contrast = "independent"))

  two_intercepts <- do.call(brma, c(common, list(
    mods = ~ 0 + h, formula_parsing = "R", prior_mods = levels
  )))
  # another seed: the estimates agree within Monte Carlo error, not draw by draw
  matching <- do.call(brma, c(common[names(common) != "seed"], list(
    mods = ~ h, prior_effect = prior("spike", list(0)), prior_mods = levels, seed = 2
  )))
  cells <- do.call(brma, c(common, list(mods = ~ g + g:h + g:x, formula_parsing = "R")))
  # unstandardized: standardized, R's coding of ~ 0 + g * x is refused
  # (RoBMA_formula_parsing_scale), since BayesTools cannot map its
  # coefficients to the original scale
  bma   <- do.call(BMA, c(common, list(
    mods = ~ 0 + g * x, formula_parsing = "R", set_contrast_factor_predictors = "treatment",
    standardize_continuous_predictors = FALSE
  )))
  mv  <- do.call(brma.mv, c(list(
    yi = quote(yi), V = diag(data[["sei"]]^2), data = data, measure = "SMD",
    mods = ~ g, random = ~ us(1 + g:x | id), formula_parsing = "R"
  ), settings))
  # a named scale formula (the heterogeneity of the 'id' component) that R codes
  # with one slope per level of 'h'
  scale <- do.call(brma.mv, c(list(
    yi = quote(yi), V = diag(data[["sei"]]^2), data = data, measure = "SMD",
    mods = ~ g + g:x, random = ~ 1 | id, scale = list(id = ~ h + h:x), formula_parsing = "R"
  ), settings))

  save_fit("formula_parsing_two_intercepts", two_intercepts, info = list(data = data))
  save_fit("formula_parsing_two_intercepts_matching", matching, info = list(data = data))
  save_fit("formula_parsing_cells", cells, info = list(data = data))
  save_fit("formula_parsing_BMA", bma, info = list(data = data))
  save_fit("formula_parsing_brma.mv", mv, info = list(data = data))
  save_fit("formula_parsing_scale", scale, info = list(data = data))
  expect_true(all(vapply(keys, is_cached_fit_valid, logical(1))))
})
