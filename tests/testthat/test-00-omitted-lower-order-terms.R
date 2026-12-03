context("Factor interactions whose lower-order term is omitted")

# A factor keeps its declared contrast in an interaction whose lower-order term
# the formula omits (`g:x` in `~ g + g:x` or `~ g / x`), as BayesTools codes
# such terms: the omitted term `x` is zero in the coordinates of that contrast.
# The model-averaging constructors (mean-difference contrasts by default)
# accept these formulas, and their slopes of `x` average to zero over the
# levels of `g`. The single-model constructors (treatment contrasts by
# default) fix the slope of the reference level at zero and say so in one note
# per call (test-00-formula-reference-zero-note.R). An independent prior on the
# term gives one slope per level. Only the prior construction is checked (no
# fitting).

.omitted_term_data <- function() {

  data.frame(
    yi  = c(-0.2, 0.1, 0.4, 0.5, 0.3, 0.0, 0.2, 0.6, -0.1),
    sei = rep(0.2, 9),
    g   = factor(rep(c("a", "b", "c"), 3)),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5),
    id  = factor(rep(c("s1", "s2", "s3"), each = 3))
  )
}

.omitted_term_arguments <- function(dat) {

  list(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE
  )
}

.all_components <- function(prior, predicate) {

  all(c(predicate(prior), vapply(prior, predicate, logical(1))))
}

# The value of 'expr' and the notes about treatment-coded terms without their
# lower-order term that it signalled (muffled; they keep BayesTools' class).
.with_coding_notes <- function(expr) {

  notes <- list()
  value <- withCallingHandlers(
    expr,
    BayesTools_formula_reference_zero = function(condition) {
      notes[[length(notes) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    }
  )

  list(value = value, notes = notes)
}

# The coefficient columns of the first random-coefficient block of a
# prior-only object.
.omitted_term_block_columns <- function(object) {

  output <- .with_coding_notes(.object_bayestools_formula(object, "mu", "location"))[["value"]]

  output[["formula_design"]][["random_effects"]][[1L]][["raw_column_names"]]
}


test_that("model-averaging constructors keep mean-difference and orthonormal contrasts in such terms", {

  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)

  check_contrast <- function(priors, predicate, info) {
    factor_prior <- priors[["g:x"]]
    design       <- attr(factor_prior, "factor_design")
    components   <- if (BayesTools::is.prior.mixture(factor_prior)) unclass(factor_prior) else list(factor_prior)
    expect_true(all(vapply(components, predicate, logical(1))), info = info)
    expect_identical(dim(design), c(3L, 2L), info = info)
    # the coding of 'g' in its main effect; the level slopes of 'x' are its
    # contrasts and average to zero
    expect_identical(design, attr(priors[["g"]], "factor_design"), info = info)
    expect_lt(max(abs(colSums(design))), 1e-12)
  }

  for (constructor in c("BMA.norm", "RoBMA", "BMA.mv", "RoBMA.mv")) {
    for (mods in list(~ g + g:x, ~ g / x)) {
      info   <- paste(constructor, deparse(mods))
      result <- .with_coding_notes(do.call(constructor, c(common, list(mods = mods))))
      expect_length(result[["notes"]], 0L)
      check_contrast(result[["value"]][["priors"]][["mods"]], BayesTools::is.prior.meandif, info)
    }
  }

  orthonormal <- do.call("BMA.norm", c(common, list(
    mods = ~ g + g:x, set_contrast_factor_predictors = "orthonormal"
  )))
  check_contrast(orthonormal[["priors"]][["mods"]], BayesTools::is.prior.orthonormal, "orthonormal")
  # explicitly requested mean-difference contrasts in a single-model fit
  meandif <- do.call("brma", c(common, list(
    mods = ~ g / x, set_contrast_factor_predictors = "meandif"
  )))
  check_contrast(meandif[["priors"]][["mods"]], BayesTools::is.prior.meandif, "brma meandif")
  # scale formulas use the same default contrast
  scale <- suppressWarnings(do.call("BMA.norm", c(common, list(mods = ~ x, scale = ~ g + g:x))))
  check_contrast(scale[["priors"]][["scale"]], BayesTools::is.prior.meandif, "scale")

  counts <- data.frame(
    ai = c(4, 6, 3, 62, 33, 180, 8, 505, 29),
    bi = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470),
    ci = c(11, 29, 11, 248, 47, 372, 10, 499, 45),
    di = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232),
    g  = dat[["g"]],
    x  = dat[["x"]]
  )
  glmm <- BMA.glmm(
    ai = ai, bi = bi, ci = ci, di = di, data = counts, measure = "OR",
    mods = ~ g + g:x, only_priors = TRUE
  )
  check_contrast(glmm[["priors"]][["mods"]], BayesTools::is.prior.meandif, "BMA.glmm")
})


test_that("single-model constructors fix the slope of the reference level at zero with a note", {

  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)
  common[["sei"]] <- NULL

  for (constructor in c("brma", "brma.mv")) {
    variance <- if (constructor == "brma.mv") list(V = dat[["sei"]]^2) else list(sei = dat[["sei"]])
    for (mods in list(~ g + g:x, ~ g / x)) {
      info   <- paste(constructor, deparse(mods))
      result <- .with_coding_notes(do.call(constructor, c(common, variance, list(mods = mods))))
      expect_length(result[["notes"]], 1L)
      note <- result[["notes"]][[1L]]
      expect_identical(note[["terms"]], "g:x", info = info)
      expect_identical(note[["predictors"]], "g", info = info)
      expect_identical(note[["blocks"]], character(), info = info)

      priors <- result[["value"]][["priors"]][["mods"]]
      expect_true(BayesTools::is.prior.treatment(priors[["g:x"]]), info = info)
      # columns for the levels 'b' and 'c' only
      expect_identical(attr(priors[["g:x"]], "factor_design"), unname(stats::contr.treatment(3)), info = info)
      expect_identical(attr(priors[["g:x"]], "factor_design"), attr(priors[["g"]], "factor_design"), info = info)
    }
  }

  # an independent prior on the term has one slope per level and no note
  independent <- .with_coding_notes(do.call("brma", c(common, list(
    sei = dat[["sei"]], mods = ~ g + g:x,
    prior_mods = list("g:x" = prior_factor("normal", list(0, 0.5), contrast = "independent"))
  ))))
  expect_length(independent[["notes"]], 0L)
  priors <- independent[["value"]][["priors"]][["mods"]]
  expect_true(BayesTools::is.prior.independent(priors[["g:x"]]))
  expect_identical(attr(priors[["g:x"]], "factor_design"), diag(3))
  expect_true(BayesTools::is.prior.treatment(priors[["g"]]))
})


test_that("an independent prior gives one coefficient per level in model-averaging constructors", {

  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)

  for (constructor in c("BMA.norm", "RoBMA")) {
    for (mods in list(~ g + g:x, ~ g / x)) {

      independent <- do.call(constructor, c(common, list(
        mods       = mods,
        prior_mods = list("g:x" = prior_factor(
          "normal", list(0, 0.5), contrast = "independent"
        ))
      )))
      priors <- independent[["priors"]][["mods"]]
      expect_true(.all_components(priors[["g:x"]], BayesTools::is.prior.independent))
      expect_true(.all_components(priors[["g"]], BayesTools::is.prior.meandif))
      matching <- do.call(constructor, c(common, list(
        mods       = mods,
        prior_mods = list("g:x" = prior_factor(
          "normal", list(0, 0.5), contrast = "independent"
        )),
        prior_mods_null = list("g:x" = prior_factor(
          "point", list(0), contrast = "independent"
        ))
      )))
      expect_identical(independent[["priors"]], matching[["priors"]])
      factor_prior <- priors[["g:x"]]
      expect_identical(attr(factor_prior, "components"), c("null", "alternative"))
      expect_identical(attr(factor_prior, "prior_weights"), c(1, 1))
      expect_identical(attr(factor_prior, "K"), 3L)
      expect_identical(attr(factor_prior, "factor_design"), diag(3))
      expect_identical(attr(factor_prior, "levels"), 3L)
      expect_true(BayesTools::is.prior.point(factor_prior[[1L]]))
      expect_equal(factor_prior[[1L]][["parameters"]][["location"]], 0)
      expect_equal(factor_prior[[2L]][["parameters"]][["sd"]], 0.5)
      for (component in factor_prior) {
        expect_identical(attr(component, "factor_design"), diag(3))
        expect_identical(attr(component, "factor_contrasts"), c(g = "contr.independent"))
        expect_identical(component[["prior_weights"]], 1)
      }

      alternative <- list("g:x" = prior_factor("normal", list(0, 0.5), contrast = "independent"))
      # a null with another declared contrast conflicts with the alternative
      expect_error(
        do.call(constructor, c(common, list(mods = mods, prior_mods = alternative,
          prior_mods_null = list("g:x" = prior_factor("point", list(0), contrast = "meandif"))))),
        paste0("The factor term 'g:x' uses the 'independent' contrast in 'prior_mods' but ",
               "the 'meandif' contrast in 'prior_mods_null'"),
        class = "RoBMA_prior_contrast_conflict", fixed = TRUE
      )
      # The conflict is found before the null formula is compiled, where the
      # mean-difference null of 'g:x' next to the treatment null of 'g' would
      # stop BayesTools first with an error naming neither term nor argument.
      treatment_alternative <- list(
        g     = prior_factor("normal", list(0, 0.5), contrast = "treatment"),
        "g:x" = prior_factor("normal", list(0, 0.5), contrast = "treatment")
      )
      expect_error(
        suppressMessages(do.call(constructor, c(common, list(mods = mods,
          prior_mods = treatment_alternative,
          prior_mods_null = list("g:x" = prior_factor("point", list(0), contrast = "meandif")))))),
        paste0("The factor term 'g:x' uses the 'treatment' contrast in 'prior_mods' but ",
               "the 'meandif' contrast in 'prior_mods_null'"),
        class = "RoBMA_prior_contrast_conflict", fixed = TRUE
      )
      # a plain point prior at zero declares no contrast and follows the
      # alternative: the null is the independent zero spike
      plain <- do.call(constructor, c(common, list(mods = mods, prior_mods = alternative,
        prior_mods_null = list("g:x" = BayesTools::prior("point", list(0))))))
      expect_identical(plain[["priors"]], matching[["priors"]])

      treatment <- .with_coding_notes(do.call(constructor, c(common, list(
        mods = mods, set_contrast_factor_predictors = "treatment"
      ))))
      expect_length(treatment[["notes"]], 1L)
      priors <- treatment[["value"]][["priors"]][["mods"]]
      expect_true(.all_components(priors[["g:x"]], BayesTools::is.prior.treatment))
      expect_true(.all_components(priors[["g"]], BayesTools::is.prior.treatment))
      expect_identical(attr(priors[["g:x"]], "K"), 2L)
    }

    full <- do.call(constructor, c(common, list(mods = ~ g * x)))
    priors <- full[["priors"]][["mods"]]
    expect_setequal(names(priors), c("intercept", "g", "x", "g:x"))
    expect_true(.all_components(priors[["g:x"]], BayesTools::is.prior.meandif))
  }
})


test_that("the terms of a factor use one contrast", {

  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)
  message <- "Factor predictor 'g' has conflicting contrast priors across formula terms."

  expect_error(
    do.call("BMA.norm", c(common, list(mods = ~ g + g:x, prior_mods = list(
      "g:x" = prior_factor("normal", list(0, 0.5), contrast = "treatment")
    )))),
    message, fixed = TRUE
  )
  expect_error(
    do.call("brma", c(common, list(mods = ~ g / x, prior_mods = list(
      "g:x" = prior_factor("mnormal", list(0, 0.5), contrast = "meandif")
    )))),
    message, fixed = TRUE
  )
})


test_that("random-coefficient blocks code a factor by its contrast in a slope whose lower-order term they omit", {

  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)
  common[["sei"]] <- NULL
  block  <- list(V = dat[["sei"]]^2, mods = ~ x, random = ~ us(1 + g:x | id))

  for (constructor in c("brma.mv", "BMA.mv")) {
    # 'g' is not in the fixed formula and takes treatment contrasts: the
    # reference level has no random slope
    result <- .with_coding_notes(do.call(constructor, c(common, block)))
    expect_length(result[["notes"]], 1L)
    note <- result[["notes"]][[1L]]
    expect_identical(note[["blocks"]], "id", info = constructor)
    expect_identical(note[["predictors"]], "g", info = constructor)
    expect_identical(note[["terms"]], character(), info = constructor)
    expect_identical(.omitted_term_block_columns(result[["value"]]),
                     c("(Intercept)", "gb:x", "gc:x"), info = constructor)

    independent <- .with_coding_notes(do.call(constructor, c(common, block, list(
      prior_heterogeneity = prior_random(id = random_block(contrasts = c(g = "independent")))
    ))))
    expect_length(independent[["notes"]], 0L)
    expect_identical(.omitted_term_block_columns(independent[["value"]]),
                     c("(Intercept)", "ga:x", "gb:x", "gc:x"), info = constructor)
  }
})


test_that("model-averaging constructors refuse us() blocks that correlate several mean-difference factor terms", {

  # 'g' and 'g:x' of `~ g * x` are mean-difference units in the model-averaging
  # constructors; an unstructured block cannot correlate two such units. A
  # treatment-coded block (or 'diag()') is accepted.
  dat    <- .omitted_term_data()
  common <- .omitted_term_arguments(dat)
  common[["sei"]] <- NULL
  block  <- list(V = dat[["sei"]]^2, mods = ~ g * x, random = ~ us(1 + g + g:x | id))

  for (constructor in c("BMA.mv", "RoBMA.mv")) {
    expect_error(
      do.call(constructor, c(common, block)),
      class = "BayesTools_random_effects_exchangeable_units_unavailable"
    )
    treatment <- .with_coding_notes(do.call(constructor, c(common, block, list(
      prior_heterogeneity = prior_random(id = random_block(contrasts = c(g = "treatment")))
    ))))
    expect_identical(.omitted_term_block_columns(treatment[["value"]]),
                     c("(Intercept)", "gb", "gc", "gb:x", "gc:x"), info = constructor)
    expect_true(.all_components(treatment[["value"]][["priors"]][["mods"]][["g:x"]],
                                BayesTools::is.prior.meandif), info = constructor)
  }
})
