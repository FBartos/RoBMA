context("formula_parsing = \"R\": R's coding of every formula of a call")

# With formula_parsing = "R", every formula of a call (mods or a 'yi'
# formula, scale, random) has the design stats::model.matrix() gives for it
# with the contrasts of its priors, the priors are those of the declared
# coding, and the stored priors have the dimensions of the fitted design.
# Only prior-only objects are built (no fitting); the fitted objects are
# checked in test-02-formula-parsing.R.

.fp_families <- c(
  brma      = "norm", bPET      = "norm", bPEESE    = "norm", bselmodel    = "norm",
  BMA       = "norm", RoBMA     = "norm", brma.glmm = "glmm", BMA.glmm     = "glmm",
  brma.mv   = "mv",   bPET.mv   = "mv",   bPEESE.mv = "mv",   bselmodel.mv = "mv",
  BMA.mv    = "mv",   RoBMA.mv  = "mv"
)
.fp_model_averaging <- c("BMA", "RoBMA", "BMA.glmm", "BMA.mv", "RoBMA.mv")
# The matrices of constructors and formulas run every formula on the
# representative constructors, the corners of {no model averaging, model
# averaging} x {univariate, multivariate}, and one formula, '~ g + g:x', on each
# other constructor. The formulas are compiled by code shared by all
# constructors (R/input-data.R, R/input-priors-formula.R), which branches on the
# model-averaged priors and on the multivariate random-effect component, the two
# dimensions that the representatives span. A constructor differs from them by
# the components it adds and by the arguments it forwards, which its one cell
# checks.
.fp_representatives <- c("brma", "RoBMA", "brma.mv", "RoBMA.mv")
.fp_one_formula     <- list(~ g + g:x)

.fp_data <- function() {

  data.frame(
    yi  = c(-0.2, 0.1, 0.4, 0.5, 0.3, 0.0, 0.2, 0.6, -0.1, 0.3, 0.2, 0.1),
    sei = rep(c(0.2, 0.25), 6),
    ai  = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 12, 40, 7),
    bi  = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 300, 1200, 250),
    ci  = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 20, 52, 9),
    di  = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 310, 1150, 240),
    g   = factor(rep(c("a", "b", "c"), 4)),
    h   = factor(rep(c("u", "v"), each = 6)),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5, 0.3, -1.1, 0.7),
    id  = factor(rep(c("s1", "s2", "s3", "s4"), each = 3))
  )
}

# The prior-only object of 'constructor' (by default with unstandardized
# continuous predictors, so that designs compare with stats::model.matrix();
# the arguments '...' replace the defaults), and the reference-zero notes its
# call signalled (muffled).
.fp_build <- function(constructor, ..., data = .fp_data()) {

  dat  <- data
  type <- .fp_families[[constructor]]
  args <- c(
    switch(
      type,
      norm = list(yi = dat[["yi"]], sei = dat[["sei"]], prior_unit_information_sd = 1),
      glmm = list(ai = dat[["ai"]], bi = dat[["bi"]], ci = dat[["ci"]], di = dat[["di"]]),
      mv   = list(yi = dat[["yi"]], V = dat[["sei"]]^2, prior_unit_information_sd = 1)
    ),
    list(
      data = dat, measure = if (type == "glmm") "OR" else "GEN",
      standardize_continuous_predictors = FALSE, only_priors = TRUE
    )
  )
  extra <- list(...)
  args[names(extra)] <- extra

  notes <- list()
  value <- withCallingHandlers(
    do.call(constructor, args),
    BayesTools_formula_reference_zero = function(condition) {
      notes[[length(notes) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    }
  )

  list(value = value, notes = notes)
}

# The compiled formula design of a formula parameter of a prior-only object.
.fp_design <- function(object, parameter = "mu") {

  .object_bayestools_formula(
    object, parameter, .fitted_formula_source(parameter, object[["data"]])
  )[["formula_design"]]
}

# The design stats::model.matrix() gives for 'formula' on the data, with the
# contrasts 'contrasts' (named by factor) and the structural zero intercept
# column of a formula without an intercept (kept by BayesTools).
.fp_model_matrix <- function(formula, contrasts = NULL) {

  dat    <- .fp_data()
  design <- stats::model.matrix(formula, data = dat, contrasts.arg = contrasts)
  structural <- attr(stats::terms(formula), "intercept") == 0L
  if (structural) {
    design <- cbind("(Intercept)" = 1, design)
  }
  attr(design, "assign")    <- NULL
  attr(design, "contrasts") <- NULL
  attr(design, "structural_intercept") <- structural

  design
}

# The fixed design of a compiled formula design equals the model matrix
# 'expected' (columns, values and rank; the intercept column of a formula
# without an intercept is not compared, as its coefficient is the structural
# zero).
.fp_expect_design <- function(design, expected, info) {

  actual <- unname(as.matrix(design[["model_matrix"]]))
  keep   <- if (isTRUE(attr(expected, "structural_intercept"))) -1L else seq_len(ncol(expected))
  expect_identical(design[["raw_column_names"]], colnames(expected), info = info)
  expect_equal(actual[, -1L, drop = FALSE], unname(expected)[, -1L, drop = FALSE], info = info)
  expect_identical(qr(actual[, keep, drop = FALSE])[["rank"]], qr(unname(expected)[, keep, drop = FALSE])[["rank"]],
                   info = paste(info, "rank"))
}

# The number of coefficients of each component of the stored prior of a
# factor term equals the number of design columns of the term.
.fp_expect_prior_dimensions <- function(object, design, priors, info) {

  columns <- table(factor(
    design[["assign"]][design[["assign"]] > 0L],
    levels = seq_along(attr(design[["terms"]], "term.labels"))
  ))
  names(columns) <- attr(design[["terms"]], "term.labels")
  for (term in intersect(names(priors), names(columns))) {
    prior <- priors[[term]]
    if (!BayesTools::is.prior.factor(prior) && !BayesTools::is.prior.mixture(prior)) {
      next
    }
    components <- if (BayesTools::is.prior.mixture(prior)) unclass(prior) else list(prior)
    for (component in Filter(BayesTools::is.prior.factor, components)) {
      expect_identical(ncol(attr(component, "factor_design")), as.integer(columns[[term]]),
                       info = paste(info, term))
    }
  }
}

.fp_independent <- function(sd = 1) {

  prior_factor("normal", list(0, sd), contrast = "independent")
}

.fp_treatment <- function(sd = 1) {

  prior_factor("normal", list(0, sd), contrast = "treatment")
}

.fp_contrast <- function(prior) {

  component <- if (BayesTools::is.prior.mixture(prior)) prior[[length(prior)]] else prior
  c("treatment", "meandif", "orthonormal", "independent")[c(
    BayesTools::is.prior.treatment(component), BayesTools::is.prior.meandif(component),
    BayesTools::is.prior.orthonormal(component), BayesTools::is.prior.independent(component)
  )]
}

# The cases in which R codes a factor by level indicators while another
# factor (or the same factor in another term) keeps its contrast, so that
# replacing a term's prior would change the coding of the other columns.
.fp_cases <- list(~ g + g:h, ~ 0 + g * x, ~ g + g:x, ~ 0 + g + h)


test_that("every constructor gives the model matrix of the fixed formula, priors of its dimensions and no note", {

  formulas <- c(list(~ 0 + h, ~ 0 + g, ~ g / x), .fp_cases)
  for (constructor in names(.fp_families)) {
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)

    # all seven formulas on the representatives (.fp_representatives), '~ g + g:x' on the others
    for (formula in if (constructor %in% .fp_representatives) formulas else .fp_one_formula) {
      info   <- paste(constructor, deparse(formula))
      result <- do.call(.fp_build, c(list(
        constructor, mods = formula, formula_parsing = "R",
        set_contrast_factor_predictors = "treatment"
      ), extra))
      object <- result[["value"]]
      design <- .fp_design(object)

      expect_length(result[["notes"]], 0L)
      expect_identical(attr(object[["data"]], "formula_parsing"), "R", info = info)
      expect_identical(design[["coding"]], "R", info = info)
      .fp_expect_design(design, .fp_model_matrix(formula), info)
      .fp_expect_prior_dimensions(object, design, object[["priors"]][["mods"]], info)
      # the priors are those of the declared coding
      declared <- do.call(.fp_build, c(list(
        constructor, mods = formula, set_contrast_factor_predictors = "treatment"
      ), extra))[["value"]][["priors"]][["mods"]]
      expect_identical(names(object[["priors"]][["mods"]]), names(declared), info = info)
      for (term in setdiff(names(declared), "intercept")) {
        expect_identical(.fp_contrast(object[["priors"]][["mods"]][[term]]), .fp_contrast(declared[[term]]),
                         info = paste(info, term))
      }
    }
  }
})


test_that("the model-averaging defaults refuse level-coded terms, and explicit treatment priors give R's design", {

  # the model matrix with the contrasts of the priors: mean-difference
  # defaults, treatment for the terms given explicitly
  explicit <- list(
    "~g + g:h"     = list(priors = c("g:h"),      contrasts = list(g = BayesTools::contr.meandif, h = stats::contr.treatment)),
    "~0 + g * x"   = list(priors = c("g", "g:x"), contrasts = list(g = stats::contr.treatment)),
    "~g + g:x"     = list(priors = c("g:x"),      contrasts = list(g = BayesTools::contr.meandif)),
    "~0 + g + h"   = list(priors = c("g"),        contrasts = list(h = BayesTools::contr.meandif))
  )
  refused <- c("~g + g:h" = "g:h", "~0 + g * x" = "g", "~g + g:x" = "g:x", "~0 + g + h" = "g")

  # all four cases on the representative model-averaging constructors, '~ g + g:x' on the others
  for (constructor in .fp_model_averaging) {
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)
    for (formula in if (constructor %in% .fp_representatives) .fp_cases else .fp_one_formula) {
      key  <- deparse(formula)
      info <- paste(constructor, key)

      refusal <- tryCatch(
        do.call(.fp_build, c(list(constructor, mods = formula, formula_parsing = "R"), extra)),
        RoBMA_formula_parsing_prior = identity
      )
      expect_s3_class(refusal, "RoBMA_formula_parsing_prior")
      expect_identical(refusal[["term"]], refused[[key]], info = info)
      expect_identical(refusal[["argument"]], "prior_mods", info = info)

      priors <- stats::setNames(
        rep(list(.fp_treatment()), length(explicit[[key]][["priors"]])), explicit[[key]][["priors"]]
      )
      object <- do.call(.fp_build, c(list(constructor, mods = formula, formula_parsing = "R",
                                          prior_mods = priors), extra))[["value"]]
      design <- .fp_design(object)
      .fp_expect_design(design, .fp_model_matrix(formula, explicit[[key]][["contrasts"]]), info)
      .fp_expect_prior_dimensions(object, design, object[["priors"]][["mods"]], info)
      # the null of an explicit treatment prior follows its contrast
      for (term in names(priors)) {
        expect_true(all(vapply(object[["priors"]][["mods"]][[term]], BayesTools::is.prior.treatment, logical(1))),
                    info = paste(info, term))
      }
    }
  }
})


test_that("every constructor gives the model matrix of scale formulas and of random-coefficient blocks", {

  # the scale formula on every constructor, all three random-coefficient blocks
  # on the representatives (.fp_representatives), the first block on the other
  # multivariate constructors
  blocks <- list(~ us(1 + g:x | id), ~ us(0 + g | id), ~ diag(1 + g + g:x | id))
  for (constructor in names(.fp_families)) {
    info <- constructor
    mv   <- .fp_families[[constructor]] == "mv"
    if (mv) {
      parameter <- "log_tau_id"
      scale     <- list(id = ~ g + g:x)
      extra     <- list(random = ~ 1 | id)
    } else {
      parameter <- "log_tau"
      scale     <- ~ g + g:x
      extra     <- if (constructor %in% c("BMA", "RoBMA", "BMA.glmm")) list(prior_heterogeneity_null = NULL)
    }
    result <- do.call(.fp_build, c(list(
      constructor, mods = ~ x, scale = scale, formula_parsing = "R",
      set_contrast_factor_predictors = "treatment"
    ), extra))
    object <- result[["value"]]
    design <- .fp_design(object, parameter)
    expect_length(result[["notes"]], 0L)
    expect_identical(design[["coding"]], "R", info = info)
    .fp_expect_design(design, .fp_model_matrix(~ g + g:x), info)
    scale_priors <- object[["priors"]][["scale"]]
    if (inherits(scale_priors, "RoBMA_scale_priors")) {
      scale_priors <- scale_priors[[parameter]]
    }
    .fp_expect_prior_dimensions(object, design, scale_priors, info)

    if (!mv) {
      next
    }
    for (block in if (constructor %in% .fp_representatives) blocks else blocks[1L]) {
      block_info <- paste(constructor, deparse(block))
      result <- .fp_build(constructor, mods = ~ x, random = block, formula_parsing = "R")
      expect_length(result[["notes"]], 0L)
      term     <- .fp_design(result[["value"]])[["random_effects"]][[1L]]
      # the coefficient formula of the block, e.g. '~ 1 + g:x' of 'us(1 + g:x | id)'
      expected <- stats::model.matrix(
        stats::as.formula(call("~", block[[2L]][[2L]][[2L]])), data = .fp_data(),
        contrasts.arg = list(g = "contr.treatment")
      )
      expect_identical(term[["raw_column_names"]], colnames(expected), info = block_info)
      expect_equal(unname(as.matrix(term[["model_matrix"]])), unname(expected), info = block_info)
    }
  }
})


test_that("priors are passed unchanged, and mean-difference, orthonormal and ordered priors of level-coded terms are refused", {

  # the default treatment prior applies to each slope of 'g:x'
  priors   <- .fp_build("brma", mods = ~ g + g:x, formula_parsing = "R")[["value"]][["priors"]][["mods"]]
  declared <- .fp_build("brma", mods = ~ g + g:x)[["value"]][["priors"]][["mods"]]
  expect_true(BayesTools::is.prior.treatment(priors[["g:x"]]))
  expect_identical(priors[["g:x"]][["parameters"]], declared[["g:x"]][["parameters"]])
  expect_identical(ncol(attr(priors[["g:x"]], "factor_design")), 3L)
  expect_identical(names(priors), c("intercept", "g", "g:x"))
  # explicit treatment and independent priors, a treatment prior for all
  # terms, the informed treatment default, and zero points are kept
  for (prior in list(.fp_treatment(0.5), .fp_independent(0.5))) {
    priors <- .fp_build("BMA", mods = ~ g + g:x, formula_parsing = "R",
                        prior_mods = list("g:x" = prior))[["value"]][["priors"]][["mods"]]
    expect_identical(.fp_contrast(priors[["g:x"]]), .fp_contrast(prior))
    expect_identical(priors[["g:x"]][[2L]][["parameters"]][["sd"]], 0.5)
    expect_true(BayesTools::is.prior.meandif(priors[["g"]][[2L]]))
  }
  priors <- .fp_build("brma", mods = ~ 0 + g, formula_parsing = "R",
                      prior_mods = prior("normal", list(0, 0.3)))[["value"]][["priors"]][["mods"]]
  expect_true(BayesTools::is.prior.treatment(priors[["g"]]))
  expect_identical(priors[["g"]][["parameters"]][["sd"]], 0.3)
  dat <- .fp_data()
  informed <- suppressWarnings(BMA(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "SMD", mods = ~ 0 + g,
    prior_informed_field = "medicine", formula_parsing = "R", set_contrast_factor_predictors = "treatment",
    only_priors = TRUE
  ))[["priors"]][["mods"]][["g"]]
  expect_true(BayesTools::is.prior.treatment(informed[[2L]]))
  expect_identical(informed[[2L]][["distribution"]], "t")
  priors <- .fp_build("BMA", mods = ~ g + g:x, formula_parsing = "R",
                      prior_mods = list("g:x" = .fp_independent(0.5)),
                      prior_mods_null = list("g:x" = prior("point", list(0))))[["value"]][["priors"]][["mods"]]
  expect_true(all(vapply(priors[["g:x"]], BayesTools::is.prior.independent, logical(1))))

  # the refusals name the term, its level-coded factors and the argument
  refusal <- function(constructor, ...) {
    tryCatch(.fp_build(constructor, formula_parsing = "R", ...), RoBMA_formula_parsing_prior = identity)
  }
  default <- refusal("BMA", mods = ~ 0 + g)
  expect_identical(class(default), c("RoBMA_formula_parsing_prior", "RoBMA_prior_error", "error", "condition"))
  expect_identical(default[c("term", "predictors", "argument")],
                   list(term = "g", predictors = "g", argument = "prior_mods"))
  expect_identical(conditionMessage(default), paste0(
    "With formula_parsing = \"R\", the term 'g' of 'mods' codes 'g' by level ",
    "indicators (one coefficient per level), so its default 'meandif' prior ",
    "(set_contrast_factor_predictors = \"meandif\") is unavailable for it. Give 'g' ",
    "a treatment prior of its own in 'prior_mods', which applies to each level ",
    "coefficient (prior_factor(..., contrast = \"treatment\")), or an independent ",
    "prior (contrast = \"independent\"), with a null of the same contrast if ",
    "'prior_mods_null' gives it one, or use the treatment default of all factor ",
    "terms (set_contrast_factor_predictors = \"treatment\"); or use ",
    "formula_parsing = \"declared\", which codes 'g' by the contrast."
  ))
  # an independent prior would also code 'h' of 'g:h' by level indicators
  cells <- refusal("BMA", mods = ~ g + g:h)
  expect_identical(cells[c("term", "predictors")], list(term = "g:h", predictors = "g"))
  expect_false(grepl("independent", conditionMessage(cells), fixed = TRUE))
  explicit <- refusal("brma", mods = ~ g + g:x,
                      prior_mods = list("g:x" = prior_factor("mnormal", list(0, 1), contrast = "meandif")))
  expect_identical(conditionMessage(explicit), paste0(
    "With formula_parsing = \"R\", the term 'g:x' of 'mods' codes 'g' by level ",
    "indicators (one coefficient per level), so the 'meandif' prior in ",
    "'prior_mods' is unavailable for it. Give 'g:x' a treatment prior in ",
    "'prior_mods', which applies to each level coefficient ",
    "(prior_factor(..., contrast = \"treatment\")), or an independent prior ",
    "(contrast = \"independent\"); or use formula_parsing = \"declared\", which ",
    "codes 'g' by the contrast."
  ))
  orthonormal <- refusal("brma", mods = ~ g:h, prior_mods = list("g:h" = prior_factor("mnormal", list(0, 1), contrast = "orthonormal")))
  expect_identical(orthonormal[["predictors"]], c("g", "h"))
  expect_match(conditionMessage(orthonormal), "codes 'g' and 'h' by level indicators", fixed = TRUE)
  ordered <- refusal("brma", mods = ~ 0 + g, prior_mods = list(g = prior_ordered(prior("gamma", list(2, 2)))))
  expect_match(conditionMessage(ordered), "so the 'ordered' prior in 'prior_mods' is unavailable", fixed = TRUE)
  global <- refusal("BMA", mods = ~ 0 + g, prior_mods = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"))
  expect_match(conditionMessage(global), paste0(
    "so the 'orthonormal' prior given in 'prior_mods' for all terms is unavailable ",
    "for it. Give 'g' a treatment prior of its own in 'prior_mods'"
  ), fixed = TRUE)
  global <- refusal("BMA", mods = ~ 0 + g, prior_mods = prior("normal", list(0, 1)))
  expect_match(conditionMessage(global), paste0(
    "so the prior given in 'prior_mods' for all terms, which factor terms take with ",
    "the 'meandif' contrast of 'set_contrast_factor_predictors', is unavailable for it."
  ), fixed = TRUE)
  # a null of another contrast than its alternative stops first
  expect_error(
    .fp_build("BMA", mods = ~ g + g:x, formula_parsing = "R", prior_mods = list("g:x" = .fp_independent()),
              prior_mods_null = list("g:x" = prior_factor("normal", list(0, 0.1), contrast = "treatment"))),
    class = "RoBMA_prior_contrast_conflict"
  )
  scale <- refusal("brma", mods = ~ x, scale = ~ g + g:x,
                   prior_scale = list("g:x" = prior_factor("mnormal", list(0, 1), contrast = "meandif")))
  expect_identical(scale[["argument"]], "prior_scale")
  expect_match(conditionMessage(scale), "the term 'g:x' of 'scale' codes 'g'", fixed = TRUE)
  component <- refusal("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g + g:x),
                       prior_scale = list(id = list("g:x" = prior_factor("mnormal", list(0, 1), contrast = "meandif"))))
  expect_match(conditionMessage(component), paste0(
    "the term 'g:x' of the 'id' formula of 'scale' codes 'g' by level indicators ",
    "(one coefficient per level), so the 'meandif' prior in the 'id' component ",
    "of 'prior_scale' is unavailable"
  ), fixed = TRUE)
  yi <- tryCatch(brma(
    yi = yi ~ 0 + g, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
    formula_parsing = "R", prior_mods = list(g = prior_factor("mnormal", list(0, 1), contrast = "meandif")),
    only_priors = TRUE
  ), RoBMA_formula_parsing_prior = identity)
  expect_match(conditionMessage(yi), "the term 'g' of the 'yi' formula", fixed = TRUE)
  # a mean-difference regularization group (BayesTools' refusal, restated);
  # with treatment contrasts the group applies to the level coefficients
  ridge <- prior_regularized("ridge", scale = prior("normal", list(0, 1), truncation = list(0, Inf)))
  regularized <- refusal("brma", mods = ~ 0 + g, set_contrast_factor_predictors = "meandif", prior_mods = ridge)
  expect_s3_class(regularized, "RoBMA_formula_parsing_prior")
  expect_identical(regularized[c("term", "predictors")], list(term = "g", predictors = "g"))
  expect_match(conditionMessage(regularized), "so the prior of its regularization group in 'prior_mods' is unavailable", fixed = TRUE)
  expect_identical(.fp_design(.fp_build("brma", mods = ~ 0 + g, formula_parsing = "R",
                                        prior_mods = ridge)[["value"]])[["raw_column_names"]],
                   c("(Intercept)", "ga", "gb", "gc"))

  # R's own overparameterized design is reported for the terms with default
  # priors that R codes by level indicators, with the intercept
  object <- expect_warning(
    .fp_build("brma", mods = ~ g:h, formula_parsing = "R"),
    paste0(
      "The 'mods' formula is overspecified by R's coding (formula_parsing = \"R\"): ",
      "the term 'g:h' with default priors, which R codes by level indicators, and the ",
      "intercept have 7 design columns but rank 6. Add the lower-order terms that the ",
      "formula omits, or use formula_parsing = \"declared\"."
    ),
    fixed = TRUE
  )[["value"]]
  expect_identical(ncol(.fp_design(object)[["model_matrix"]]), 7L)
  # not for a term with an explicit prior, nor for a design without the deficiency
  expect_silent(.fp_build("brma", mods = ~ g:h, formula_parsing = "R", prior_mods = list("g:h" = .fp_treatment())))
  expect_silent(.fp_build("brma", mods = ~ g + g:h, formula_parsing = "R"))
  expect_silent(.fp_build("brma", mods = ~ g + g:h, formula_parsing = "R",
                          prior_mods = list("g:h" = .fp_independent())))
})


test_that("a scale formula keeps its intercept and prior plots use the R-coded design", {

  # the scale model needs its intercept (log(intercept)), also with R's coding
  object <- .fp_build("brma", mods = ~ x, scale = ~ 0 + g, formula_parsing = "R",
                      set_contrast_factor_predictors = "treatment")[["value"]]
  design <- expect_warning(.fp_design(object, "log_tau"),
                           "Intercept cannot be omitted from scale models", fixed = TRUE)
  .fp_expect_design(design, .fp_model_matrix(~ g), "scale ~ 0 + g")
  expect_identical(names(object[["priors"]][["scale"]]), c("intercept", "g"))
  expect_true(BayesTools::is.prior.treatment(object[["priors"]][["scale"]][["g"]]))

  object <- .fp_build("brma", mods = ~ g + g:x, formula_parsing = "R")[["value"]]
  plot <- plot_prior(object, parameter_mods = "g:x", plot_type = "ggplot")
  expect_s3_class(plot, "ggplot")
})


test_that("prior assignment codes a logical predictor with the standardization of the fit", {

  dat <- .fp_data()
  dat[["flag"]] <- rep(c(TRUE, FALSE), 6)
  build <- function(formula, standardize) {
    brma(yi = yi, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
         mods = formula, formula_parsing = "R",
         standardize_continuous_predictors = standardize, only_priors = TRUE)
  }
  # standardized, 'flag' is numeric and 'g' is the first factor, as in the fit
  object <- build(~ 0 + flag + g, TRUE)
  expect_identical(.fp_design(object)[["raw_column_names"]], c("(Intercept)", "flag", "ga", "gb", "gc"))
  expect_identical(names(object[["priors"]][["mods"]]), c("intercept", "flag", "g"))
  object <- build(~ 0 + flag, TRUE)
  expect_identical(.fp_design(object)[["raw_column_names"]], c("(Intercept)", "flag"))
  # unstandardized, R codes 'flag' by one indicator per level (FALSE and TRUE):
  # BayesTools' refusal, restated with RoBMA's arguments
  expected <- paste0(
    "With formula_parsing = \"R\", R's coding codes the logical predictor 'flag' of 'mods' ",
    "by one indicator per level (FALSE and TRUE) in 'flag', whose lower-order term or ",
    "intercept the formula omits, which is unavailable. Add the omitted term or the ",
    "intercept, standardize the predictor (standardize_continuous_predictors = TRUE), ",
    "convert it to a factor with a factor prior or to numeric 0/1 in the data, or use ",
    "formula_parsing = \"declared\"."
  )
  for (formula in list(~ 0 + flag, ~ 0 + flag + g)) {
    refusal <- tryCatch(build(formula, FALSE), RoBMA_formula_parsing_logical = identity)
    expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
    expect_identical(refusal[["reason"]], "logical_indicator_coding")
    expect_identical(conditionMessage(refusal), expected, info = deparse(formula))
  }
})


# Formulas whose standardized coefficients BayesTools' transformation cannot
# return to the original predictor scale (it stops, with the reason in the
# comment), or returns with the intercept that a formula without one does not
# have (FBartos/BayesTools#143), and their neighbours that it returns.
.fp_scale_data <- function() {

  dat <- .fp_data()
  dat[["flag"]] <- rep(c(TRUE, FALSE), 6)
  # a predictor whose mean is exactly zero: centering does not shift
  dat[["xc"]]   <- rep(c(-1.5, -0.5, 0.5, 1.5), 3)
  dat
}
.fp_scale_unavailable <- c(
  "~0 + x",           # induced intercept reported
  "~0 + g + x",       # induced intercept reported
  "~0 + x + g",       # induced intercept reported
  "~0 + g:h + x",     # induced intercept reported
  "~0 + flag + g",    # induced intercept reported
  "~0 + g * x",       # converted since BayesTools 0.5.0.9020
  "~0 + g + h + h:x", # original_scale_not_identified
  "~g:h + g:x",       # original_scale_not_identified
  "~0 + g + h:x",     # original_scale_not_identified
  "~0 + g:x",         # original_scale_not_representable
  "~g:x"              # original_scale_not_representable
)
# default treatment priors on these terms overspecify R's coding (a warning)
.fp_scale_overspecified <- "~g:h + g:x"


test_that("standardized predictors do not refuse formulas whose original-scale coefficients are unavailable", {

  dat   <- .fp_scale_data()
  build <- function(...) .fp_build(..., data = dat)[["value"]]

  # every constructor: both formulas on the representatives (.fp_representatives),
  # '~ 0 + g * x' on the others
  for (constructor in names(.fp_families)) {
    extra <- if (.fp_families[[constructor]] == "mv") list(random = ~ 1 | id)
    formulas <- if (constructor %in% .fp_representatives) list(~ 0 + g + x, ~ 0 + g * x) else list(~ 0 + g * x)
    for (formula in formulas) {
      object <- do.call(build, c(list(constructor, mods = formula, formula_parsing = "R",
        set_contrast_factor_predictors = "treatment", standardize_continuous_predictors = TRUE), extra))
      expect_s3_class(object, "brma")
    }
  }

  # each formula, the yi formula, a scale formula and a scale component, under
  # both codings
  for (key in .fp_scale_unavailable) {
    formula <- stats::as.formula(key)
    for (parsing in c("declared", "R")) {
      call <- function() build("brma", mods = formula, formula_parsing = parsing,
                               standardize_continuous_predictors = TRUE)
      if (parsing == "R" && key %in% .fp_scale_overspecified) {
        expect_s3_class(expect_warning(call(), "overspecified by R's coding", fixed = TRUE), "brma")
      } else {
        expect_s3_class(call(), "brma")
      }
    }
  }
  expect_s3_class(brma(yi = yi ~ 0 + g + x, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
                       formula_parsing = "R", only_priors = TRUE), "brma")
  expect_s3_class(expect_warning(build("brma", mods = ~ x, scale = ~ g:h + g:x, formula_parsing = "R",
                                       standardize_continuous_predictors = TRUE),
                                 "overspecified by R's coding", fixed = TRUE), "brma")
  for (parsing in c("declared", "R")) {
    expect_s3_class(build("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g:x),
                          formula_parsing = parsing, standardize_continuous_predictors = TRUE), "brma")
  }
})


test_that("R-coded formulas whose coefficients BayesTools returns keep their original-scale summaries and predictions", {

  dat     <- .fp_scale_data()
  newdata <- data.frame(
    g  = factor(c("a", "b", "c"), levels = c("a", "b", "c")),
    h  = factor(c("u", "v", "u"), levels = c("u", "v")),
    x  = c(0, 1, -2), xc = c(0, 1, -2), id = factor("s1", levels = levels(dat[["id"]]))
  )
  # prior-only objects replayed with draws of their priors (helper-review-replay.R)
  replay <- function(...) {
    object <- .fp_build(..., formula_parsing = "R", standardize_continuous_predictors = TRUE, data = dat)[["value"]]
    review_prior_replay(object, n = 50L)
  }
  original <- function(object) unclass(BayesTools::transform_scale_samples(object[["fit"]]))
  terms    <- function(object) unname(unclass(as.matrix(predict(object, newdata = newdata, type = "terms"))))
  works    <- function(object, info) {
    expect_s3_class(summary(object), "summary.brma")
    expect_true(all(is.finite(as.data.frame(summary(object))[["Mean"]])), info = info)
    expect_identical(dim(as.matrix(predict(object, newdata = newdata, type = "terms"))), c(50L, 3L), info = info)
  }

  # one slope per level: the shift of each level slope goes to its level
  # coefficient, so the original-scale level coefficients and slopes give the
  # predictions, draw by draw, without an intercept
  for (constructor in c("brma", "brma.mv")) {
    extra  <- if (constructor == "brma.mv") list(random = ~ 1 | id)
    object <- do.call(replay, c(list(constructor, mods = ~ 0 + g + g:x), extra))
    works(object, constructor)
    draws  <- original(object)
    expect_identical(unname(draws[, "mu_intercept"]), rep(0, 50L))
    levels <- draws[, sprintf("mu_g[%d]", 1:3)] + draws[, sprintf("mu_g__xXx__x[%d]", 1:3)] *
      rep(newdata[["x"]], each = 50L)
    expect_lt(max(abs(unname(levels) - terms(object))), 1e-10)
  }

  # a slope fixed at zero shifts nothing: the original-scale intercept and
  # slope are zero and the level coefficients give the predictions
  object <- replay("brma", mods = ~ 0 + g + x, prior_mods = list(x = prior("spike", list(0))))
  works(object, "~ 0 + g + x, x fixed at zero")
  draws  <- original(object)
  expect_identical(unname(draws[, "mu_intercept"]), rep(0, 50L))
  expect_identical(unname(draws[, "mu_x"]), rep(0, 50L))
  expect_lt(max(abs(unname(draws[, sprintf("mu_g[%d]", 1:3)]) - terms(object))), 1e-10)

  # a predictor with mean zero does not shift; an independent prior on 'h'
  # codes it by levels as 'h:x' does; a formula with the intercept keeps the
  # map of the declared coding
  independent <- prior_factor("normal", list(0, 1), contrast = "independent")
  for (case in list(list(mods = ~ 0 + g * xc), list(mods = ~ 0 + g + h + h:x, prior_mods = list(h = independent)),
                    list(mods = ~ g * x))) {
    info   <- deparse(case[["mods"]])
    object <- do.call(replay, c(list("brma"), case))
    works(object, info)
    expect_true(all(is.finite(original(object))), info = info)
  }

  # unstandardized, nothing is transformed
  object <- .fp_build("brma", mods = ~ 0 + g * x, formula_parsing = "R", data = dat)[["value"]]
  works(review_prior_replay(object, n = 50L), "~ 0 + g * x unstandardized")

  # a scale formula keeps its intercept, a scale component with the
  # lower-order term returns its shifts, and random-coefficient blocks map
  # their shifts to their own level coefficients
  scale <- expect_warning(replay("brma", mods = ~ x, scale = ~ 0 + g + x),
                          "Intercept cannot be omitted from scale models", fixed = TRUE)
  works(scale, "scale ~ 0 + g + x")
  component <- replay("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g + g:x))
  works(component, "scale list(id = ~ g + g:x)")
  expect_true(all(is.finite(original(component))))
  block <- replay("brma.mv", random = ~ diag(0 + g + x | id))
  expect_identical(.fp_design(block)[["random_effects"]][[1L]][["raw_column_names"]], c("ga", "gb", "gc", "x"))
  expect_true(all(is.finite(original(block))))
  expect_s3_class(summary_heterogeneity(block), "summary_heterogeneity.brma")
})


# A model whose original-scale coefficients BayesTools cannot derive keeps its
# fit and is summarized on the standardized scale with a note
# (.with_original_scale_fallback()).
.fp_fallback_note <- function(cause, shown = "coefficients are reported for the standardized predictors") {
  paste0("Original-scale summary unavailable (", cause, "); ", shown, ".")
}
# the post-fit steps of .fit_and_finalize_object() that read the summary
.fp_finalize <- function(object) {
  object[["summary"]]      <- .object_summary(object)
  object[["coefficients"]] <- .object_coefficients(object)
  .brma_store_print_summary(object)
}
# the value of 'expr' and the warnings of class RoBMA_original_scale_unavailable
# it signals (muffled)
.fp_warned <- function(expr) {
  warnings <- list()
  value <- withCallingHandlers(expr, RoBMA_original_scale_unavailable = function(condition) {
    warnings[[length(warnings) + 1L]] <<- condition
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}
# a data-frame export without the attribute that keeps its original-scale note
.fp_unnoted <- function(x) {
  attr(x, "original_scale_unavailable") <- NULL
  x
}
# the posterior draws of a fit on the fitted (standardized) scale
.fp_fitted_draws <- function(object) {
  BayesTools::transform_scale_samples(object[["fit"]], formula_scale = list())
}
# a prior-only object of .fp_scale_data() with standardized predictors, replayed
# with draws of its priors (helper-review-replay.R) and finalized as a fit
.fp_scale_replay <- function(..., parsing = "declared") {
  object <- .fp_build(..., formula_parsing = parsing, standardize_continuous_predictors = TRUE,
                      data = .fp_scale_data())[["value"]]
  .fp_finalize(suppressMessages(review_prior_replay(object, n = 50L)))
}


test_that("a model whose original-scale coefficients are unavailable is summarized on the standardized scale with a note", {

  dat     <- .fp_scale_data()
  newdata <- data.frame(
    g  = factor(c("a", "b", "c"), levels = c("a", "b", "c")),
    h  = factor(c("u", "v", "u"), levels = c("u", "v")),
    x  = c(0, 1, -2), id = factor("s1", levels = levels(dat[["id"]]))
  )
  # prior-only objects replayed with draws of their priors (helper-review-replay.R)
  # and finalized as a fit
  replay <- .fp_scale_replay
  falls_back <- function(object, note, reason, sections = "estimates_mods", info) {
    stored <- summary(object)
    fitted <- summary(object, standardized_coefficients = TRUE)
    # the stored summaries are those on the standardized scale, with the note
    expect_identical(object[["print_summary"]][["summary"]], stored, info = info)
    # the export keeps the note in an attribute and signals it once; its values
    # are those of the standardized export, which has no note
    exported <- .fp_warned(as.data.frame(stored))
    standard <- .fp_warned(as.data.frame(fitted))
    expect_length(exported[["warnings"]], 1L)
    expect_identical(conditionMessage(exported[["warnings"]][[1L]]), note, info = info)
    expect_length(standard[["warnings"]], 0L)
    expect_identical(unname(attr(exported[["value"]], "original_scale_unavailable")), note, info = info)
    expect_false(identical(exported[["value"]], standard[["value"]]), info = info)
    expect_equal(.fp_unnoted(exported[["value"]]), standard[["value"]], info = info)
    expect_length(.fp_warned(as.data.frame(object))[["warnings"]], 1L)
    explicit <- .fp_warned(as.data.frame(summary(object, standardized_coefficients = FALSE)))[["value"]]
    expect_equal(.fp_unnoted(explicit), standard[["value"]], info = info)
    for (section in sections) {
      expect_identical(attr(stored[[section]], "warnings"), note, info = paste(info, section))
      expect_identical(attr(stored[[section]], "original_scale_unavailable")[["reason"]], reason, info = info)
      expect_null(attr(fitted[[section]], "warnings"), info = info)
    }
    expect_identical(attr(object[["summary"]], "warnings"), note, info = info)
    expect_identical(attr(coef(object), "warnings"), note, info = info)
    rows <- rownames(object[["summary"]])
    expect_equal(unname(coef(object)[startsWith(rows, "(mu) ")]),
                 fitted[["estimates_mods"]][["Mean"]], info = info)
    expect_output(print(summary(object)), note, fixed = TRUE)
    expect_identical(dim(as.matrix(predict(object, newdata = newdata))), c(50L, 3L), info = info)
  }

  # declared coding: the lower-order term is missing
  missing_gx <- .fp_fallback_note("the term 'g:x' of 'mods' lacks lower-order terms")
  for (formula in list(~ g:x, ~ 0 + g:x)) {
    falls_back(replay("brma", mods = formula), missing_gx, "original_scale_not_representable",
               info = paste("declared", deparse(formula)))
  }

  # R's coding: a missing lower-order term, and designs whose original-scale
  # coefficients are not identified
  falls_back(replay("brma", mods = ~ g:x, parsing = "R"), missing_gx, "original_scale_not_representable",
             info = "R ~ g:x")
  not_identified <- .fp_fallback_note("the original-scale coefficients of 'mods' are not identified")
  identified <- expect_warning(replay("brma", mods = ~ g:h + g:x, parsing = "R"), "overspecified by R's coding", fixed = TRUE)
  falls_back(identified, not_identified, "original_scale_not_identified", info = "R ~ g:h + g:x")
  # the stored summary carries the reason, and printed as a fit the object
  # shows the note
  expect_identical(attr(identified[["summary"]], "original_scale_unavailable")[["reason"]],
                   "original_scale_not_identified")
  class(identified) <- setdiff(class(identified), "only_priors.brma")
  expect_output(print(identified), "the original-scale coefficients of 'mods' are not identified", fixed = TRUE)
  # BayesTools 0.5.0.9020 solves the centering shifts of a formula without an
  # intercept in its own columns, so `~ 0 + g * x` has its original-scale summary
  expect_null(attr(summary(replay("brma", mods = ~ 0 + g * x, parsing = "R"))[["estimates_mods"]], "warnings"))

  # a random-effect block: summary() reports the rows BayesTools cannot map as
  # NA (unchanged), the heterogeneity summary falls back
  block <- replay("brma.mv", mods = ~ x, random = ~ diag(1 + g:h + g:x | id), parsing = "R")
  expect_null(attr(block[["summary"]], "warnings"))
  expect_null(attr(summary(block)[["estimates_mods"]], "warnings"))
  heterogeneity <- summary_heterogeneity(block)
  expect_identical(attr(heterogeneity[["estimates"]], "warnings"), .fp_fallback_note(
    "the original-scale coefficients of the 'id' block of 'random' are not identified",
    "random-effect quantities are reported for the standardized predictors"
  ))
  expect_identical(attr(heterogeneity[["estimates"]], "original_scale_unavailable")[["reason"]],
                   "original_scale_not_identified")
  expect_identical(dim(as.matrix(predict(block, newdata = newdata))), c(50L, 3L))

  # formulas without an intercept whose transformation reports the induced
  # intercept are accepted under "R" and summarize as under "declared"
  for (parsing in c("declared", "R")) {
    object <- replay("brma", mods = ~ 0 + g + x, parsing = parsing)
    expect_null(attr(summary(object)[["estimates_mods"]], "warnings"), info = parsing)
    expect_true("intercept" %in% rownames(summary(object)[["estimates_mods"]]), info = parsing)
  }
  expect_equal(as.data.frame(summary(replay("brma", mods = ~ 0 + x, parsing = "R"))),
               as.data.frame(summary(replay("brma", mods = ~ 0 + x))))

  # working models: no note; the original-scale table and the stored
  # coefficients equal the fitted draws transformed by hand (x = (x_orig -
  # mean) / sd: slopes divided by the SD, lower-order terms shifted)
  centre <- mean(dat[["x"]])
  spread <- stats::sd(dat[["x"]])
  for (parsing in c("declared", "R")) {
    object  <- replay("brma", mods = ~ g * x, parsing = parsing)
    scaling <- attr(object[["fit"]], "formula_scale")[["mu"]][["mu_x"]]
    expect_equal(c(scaling[["mean"]], scaling[["sd"]]), c(centre, spread), info = parsing)
    draws   <- .fp_fitted_draws(object)
    column  <- function(pattern) draws[, grep(pattern, colnames(draws)), drop = FALSE]
    slope   <- column("^mu_x$")
    slopes  <- column("^mu_g__xXx__x\\[")
    expect_identical(c(ncol(column("^mu_g\\[")), ncol(slopes)), c(2L, 2L), info = parsing)
    original <- cbind(
      column("^mu_intercept$") - slope * centre / spread,
      column("^mu_g\\[") - slopes * centre / spread,
      slope / spread,
      slopes / spread
    )
    expected <- unname(colMeans(original))
    expect_equal(summary(object)[["estimates_mods"]][["Mean"]], expected, tolerance = 1e-10, info = parsing)
    coefficients <- coef(object)
    expect_equal(unname(coefficients[startsWith(names(coefficients), "(mu) ")]), expected, tolerance = 1e-10,
                 info = parsing)
    expect_null(attr(object[["summary"]], "warnings"), info = parsing)
    expect_null(attr(object[["summary"]], "original_scale_unavailable"), info = parsing)
    expect_null(attributes(coefficients)[["warnings"]], info = parsing)
  }
})


test_that("each formula keeps its original scale when another formula's transformation is unavailable", {

  dat    <- .fp_scale_data()
  replay <- function(..., parsing = "declared") {
    object <- .fp_build(..., formula_parsing = parsing, standardize_continuous_predictors = TRUE, data = dat)[["value"]]
    .fp_finalize(suppressMessages(review_prior_replay(object, n = 50L)))
  }
  centre   <- mean(dat[["x"]])
  spread   <- stats::sd(dat[["x"]])
  # the location coefficients of '~ x' on the original scale, from the fitted draws
  location <- function(object) {
    draws <- .fp_fitted_draws(object)
    unname(colMeans(cbind(draws[, "mu_intercept"] - draws[, "mu_x"] * centre / spread, draws[, "mu_x"] / spread)))
  }
  scale_note <- function(formula, shown = "coefficients are reported for the standardized predictors") {
    .fp_fallback_note(paste0("the term 'g:x' of ", formula, " lacks lower-order terms"), shown)
  }

  # mods = ~ x stays on the original scale; the scale formula ~ g:x is
  # reported on the standardized scale, with the note on its table
  for (case in list(
    list(object = replay("brma", mods = ~ x, scale = ~ g:x), formula = "'scale'", parameter = "log_tau"),
    list(object = replay("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g:x), parsing = "R"),
         formula = "the 'id' formula of 'scale'", parameter = "log_tau_id")
  )) {
    object <- case[["object"]]
    info   <- case[["formula"]]
    stored <- summary(object)
    fitted <- summary(object, standardized_coefficients = TRUE)
    expect_equal(stored[["estimates_mods"]][["Mean"]], location(object), tolerance = 1e-10, info = info)
    expect_false(isTRUE(all.equal(stored[["estimates_mods"]][["Mean"]], fitted[["estimates_mods"]][["Mean"]])))
    expect_null(attr(stored[["estimates_mods"]], "warnings"), info = info)
    expect_identical(attr(stored[["estimates_scale"]], "warnings"), scale_note(case[["formula"]]), info = info)
    expect_equal(stored[["estimates_scale"]][["Mean"]], fitted[["estimates_scale"]][["Mean"]], info = info)
    # a random-intercept block does not depend on the scale of the predictors
    expect_null(attr(stored[["estimates_random"]], "warnings"), info = info)
    expect_identical(object[["print_summary"]][["summary"]], stored, info = info)
    # the stored summary and coef() name the standardized formula
    note <- scale_note(case[["formula"]], paste0(
      "the coefficients of ", case[["formula"]], " are reported for the standardized predictors"
    ))
    expect_identical(attr(object[["summary"]], "warnings"), note, info = info)
    expect_identical(attr(coef(object), "warnings"), note, info = info)
    expect_equal(unname(coef(object)[c("(mu) intercept", "(mu) x")]), location(object), tolerance = 1e-10, info = info)
    expect_identical(attr(object[["summary"]], "original_scale_unavailable")[c("reason", "parameter", "random")],
                     list(reason = "original_scale_not_representable", parameter = case[["parameter"]], random = FALSE))
    exported <- .fp_warned(as.data.frame(object))
    expect_identical(attr(exported[["value"]], "original_scale_unavailable"), c(scale = scale_note(case[["formula"]])))
    expect_length(exported[["warnings"]], 1L)
  }

  # a failing location formula: a random block with a standardized slope is
  # reported with it on the standardized scale, a random-intercept block is
  # not affected
  slopes <- replay("brma.mv", mods = ~ g:x, random = ~ diag(1 + x | id))
  mods   <- function(shown) .fp_fallback_note("the term 'g:x' of 'mods' lacks lower-order terms", shown)
  expect_identical(.original_scale_random_parameters(slopes), "mu")
  expect_identical(.original_scale_part_labels(slopes, list(list(parameter = "mu", random = FALSE))),
                   "'mods' and 'random'")
  expect_identical(attr(summary(slopes)[["estimates_random"]], "warnings"),
                   mods("random-effect quantities are reported for the standardized predictors"))
  expect_identical(attr(slopes[["summary"]], "warnings"),
                   mods("coefficients and random-effect quantities are reported for the standardized predictors"))
  intercepts <- replay("brma.mv", mods = ~ g:x, random = ~ 1 | id)
  expect_identical(attr(summary(intercepts)[["estimates_mods"]], "warnings"),
                   mods("coefficients are reported for the standardized predictors"))
  expect_null(attr(summary(intercepts)[["estimates_random"]], "warnings"))
  expect_identical(.original_scale_random_parameters(intercepts), character())
  expect_identical(attr(intercepts[["summary"]], "warnings"),
                   mods("coefficients are reported for the standardized predictors"))

  # every failing formula of a model-averaged fit is named
  both <- replay("BMA.mv", mods = ~ g:x, random = ~ 1 | id, scale = list(id = ~ h:x),
                 set_contrast_factor_predictors = "treatment")
  expect_identical(attr(both[["summary"]], "warnings"), .fp_fallback_note(paste(
    "the term 'g:x' of 'mods' lacks lower-order terms;",
    "the term 'h:x' of the 'id' formula of 'scale' lacks lower-order terms"
  )))
  expect_identical(attr(both[["summary"]], "original_scale_unavailable")[["parameter"]], c("mu", "log_tau_id"))
  expect_identical(attr(summary(both)[["estimates_mods"]], "warnings"),
                   mods("coefficients are reported for the standardized predictors"))
  expect_identical(attr(summary(both)[["estimates_scale"]], "warnings"), .fp_fallback_note(
    "the term 'h:x' of the 'id' formula of 'scale' lacks lower-order terms"
  ))
})


test_that("hypothesis_quantities() matches the scale argument by position, partially and exactly", {

  # a univariate object with standardized location and scale slopes, whose
  # original-scale quantities differ from the fitted ones; the method is that of
  # every 'brma' object, so a multivariate object (with many more quantities to
  # list) adds nothing to the matching of the argument
  object <- .fp_scale_replay("brma", mods = ~ x, scale = ~ x)
  # the method of the previous versions passed its arguments on to BayesTools'
  # default method (NextMethod())
  previous <- utils::getS3method("hypothesis_quantities", "default", envir = asNamespace("BayesTools"))
  fitted   <- previous(object, transform_scaled = FALSE)
  expect_false(isTRUE(all.equal(fitted, previous(object))))
  expect_identical(expect_silent(hypothesis_quantities(object, FALSE)), fitted)
  expect_identical(expect_silent(hypothesis_quantities(object, transform_s = FALSE)), fitted)
  expect_identical(expect_silent(hypothesis_quantities(object, transform_scaled = FALSE)), fitted)
  expect_identical(hypothesis_quantities(object), previous(object))
  expect_identical(hypothesis_quantities(object, TRUE), previous(object, TRUE))
  expect_error(hypothesis_quantities(object, "yes"), "transform_scaled")
})


test_that("the note of the original-scale fallback names the formula and the terms of BayesTools' reason", {

  dat    <- .fp_scale_data()
  object <- function(...) .fp_build(..., standardize_continuous_predictors = TRUE, data = dat)[["value"]]
  part   <- function(reason, parameter, terms = NULL, random = FALSE, blocks = NULL) {
    list(parameter = parameter, random = random,
         condition = list(reason = reason, parameter = parameter, terms = terms, blocks = blocks))
  }
  note   <- function(object, reason, parameter, terms = NULL, ...) {
    .original_scale_note(object, list(part(reason, parameter, terms)), ...)
  }
  mods  <- object("brma", mods = ~ g:x)
  yi    <- suppressMessages(brma(yi = yi ~ g:x, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
                                 only_priors = TRUE))
  scale <- object("brma", mods = ~ x, scale = ~ g:x)
  named <- object("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g:x))

  expect_identical(note(mods, "original_scale_not_representable", "mu", "g:x"),
                   .fp_fallback_note("the term 'g:x' of 'mods' lacks lower-order terms"))
  expect_identical(note(mods, "original_scale_not_representable", "mu", c("g:x", "h:x")),
                   .fp_fallback_note("the terms 'g:x', 'h:x' of 'mods' lack lower-order terms"))
  expect_identical(note(yi, "original_scale_not_representable", "mu", "g:x"),
                   .fp_fallback_note("the term 'g:x' of the 'yi' formula lacks lower-order terms"))
  expect_identical(note(scale, "original_scale_not_representable", "log_tau", "g:x"),
                   .fp_fallback_note("the term 'g:x' of 'scale' lacks lower-order terms"))
  expect_identical(note(named, "original_scale_not_representable", "log_tau_id", "g:x"),
                   .fp_fallback_note("the term 'g:x' of the 'id' formula of 'scale' lacks lower-order terms"))
  expect_identical(note(mods, "original_scale_not_representable", "mu"),
                   .fp_fallback_note("'mods' lacks lower-order terms of its standardized predictors"))
  expect_identical(note(mods, "original_scale_not_identified", "mu"),
                   .fp_fallback_note("the original-scale coefficients of 'mods' are not identified"))
  expect_identical(note(scale, "original_scale_not_identified", "log_tau", shown = "DFBETAS are shown"),
                   .fp_fallback_note("the original-scale coefficients of 'scale' are not identified", "DFBETAS are shown"))
  # every standardized part is named with its cause; the random-effect blocks
  # of the location formula by the blocks BayesTools names (their terms are
  # not those of 'mods') or by 'random', and "'mods' or 'random'" when the
  # cause is not located
  expect_identical(
    .original_scale_note(scale, list(part("original_scale_not_representable", "mu", "g:x"),
                                     part("original_scale_not_identified", "log_tau"))),
    .fp_fallback_note(paste("the term 'g:x' of 'mods' lacks lower-order terms;",
                            "the original-scale coefficients of 'scale' are not identified"))
  )
  block <- object("brma.mv", mods = ~ x, random = ~ diag(1 + g:x | id))
  expect_identical(.original_scale_note(block, list(part("original_scale_not_identified", "mu", random = TRUE))),
                   .fp_fallback_note("the original-scale coefficients of 'random' are not identified"))
  expect_identical(.original_scale_note(block, list(part("original_scale_not_identified", "mu", random = NA))),
                   .fp_fallback_note("the original-scale coefficients of 'mods' or 'random' are not identified"))
  expect_identical(
    .original_scale_note(block, list(part("original_scale_not_identified", "mu", terms = c("intercept", "g:x"),
                                          random = TRUE, blocks = "id"))),
    .fp_fallback_note("the original-scale coefficients of the 'id' block of 'random' are not identified")
  )
  expect_identical(
    .original_scale_note(block, list(part("original_scale_not_identified", "mu", random = TRUE, blocks = c("a", "b")))),
    .fp_fallback_note("the original-scale coefficients of the 'a', 'b' blocks of 'random' are not identified")
  )
  expect_identical(.original_scale_part_labels(named, list(part("original_scale_not_identified", "mu"),
                                                           part("original_scale_not_identified", "log_tau_id"))),
                   "'mods' and the 'id' formula of 'scale'")

  # only these reasons fall back; other conditions propagate
  expect_identical(.original_scale_unavailable_reasons,
                   c("original_scale_not_representable", "original_scale_not_identified"))
  condition <- function(message, reason) structure(
    class = c("BayesTools_formula_transform_unavailable", "error", "condition"),
    list(message = message, call = NULL, reason = reason)
  )
  other <- condition("other", "nonfinite_transform")
  expect_error(.with_original_scale_fallback(list(), function(object, transform_scaled) stop(other)),
               class = "BayesTools_formula_transform_unavailable")
  unavailable <- condition("unavailable", "original_scale_not_identified")
  fallback <- .with_original_scale_fallback(list(), function(object, transform_scaled) {
    if (transform_scaled) stop(unavailable) else "fitted"
  })
  # (an object without formula parameters: the condition is the part)
  expect_identical(fallback, list(
    value = "fitted",
    parts = list(list(parameter = NA_character_, random = NA, condition = unavailable)),
    whole = FALSE
  ))
  expect_identical(.with_original_scale_fallback(list(), function(object, transform_scaled) transform_scaled,
                                                 original = FALSE),
                   list(value = FALSE, parts = NULL, whole = FALSE))
})


test_that("fitted models whose original-scale coefficients are unavailable keep their fit, and the methods fall back", {

  skip_on_cran()
  dat      <- .fp_scale_data()
  settings <- list(chains = 2, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE,
                   autofit = FALSE, parallel = FALSE)
  missing_gx <- function(shown) .fp_fallback_note("the term 'g:x' of 'mods' lacks lower-order terms", shown)
  warned <- function(expr) {
    warnings <- list()
    value <- withCallingHandlers(expr, RoBMA_original_scale_unavailable = function(condition) {
      warnings[[length(warnings) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
  }

  # the constructor returns the fit (it stopped after fitting before)
  fit <- suppressMessages(classes = "RoBMA_formula_reference_zero", do.call(brma, c(list(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN", prior_unit_information_sd = 1,
    mods = ~ g:x
  ), settings)))
  expect_s3_class(fit, "brma")
  expect_identical(attr(fit[["summary"]], "warnings"),
                   missing_gx("coefficients are reported for the standardized predictors"))
  expect_false(is.null(fit[["print_summary"]]))
  # interpret() describes the coefficients of the summary, with its note
  expect_output(print(interpret(fit, scope = "all")),
                missing_gx("coefficients are reported for the standardized predictors"), fixed = TRUE)
  expect_false(any(grepl("Original-scale", capture.output(print(interpret(fit))), fixed = TRUE)))

  # hypotheses fall back with the note, also on a coefficient of the formula
  tau <- hypothesis(fit, "tau > 0.1")
  expect_identical(attr(tau, "warnings"), missing_gx("the hypotheses are evaluated for the standardized predictors"))
  # the export lists the note as a row of its own (BayesTools' global warnings)
  frame <- as.data.frame(tau)
  expect_identical(frame[frame[["component"]] == "hypothesis", ],
                   as.data.frame(hypothesis(fit, "tau > 0.1", standardized_coefficients = TRUE)))
  expect_identical(frame[["warning"]][frame[["component"]] == "hypothesis/warnings"],
                   missing_gx("the hypotheses are evaluated for the standardized predictors"))
  intercept <- hypothesis(fit, "intercept > 0", seed = 1)
  expect_identical(attr(intercept, "warnings"),
                   missing_gx("the hypotheses are evaluated for the standardized predictors"))
  intercept_fitted <- hypothesis(fit, "intercept > 0", seed = 1, standardized_coefficients = TRUE)
  expect_null(attr(intercept_fitted, "warnings"))
  frame <- as.data.frame(intercept)
  expect_identical(frame[frame[["component"]] == "hypothesis", ], as.data.frame(intercept_fitted))
  # marginal means do not depend on the scale of the coefficients
  expect_s3_class(marginal_means(fit), "marginal_means.brma")

  # plots: a warning of class RoBMA_original_scale_unavailable
  plot <- warned(plot(fit, "tau", plot_type = "ggplot"))
  expect_s3_class(plot[["value"]], "ggplot")
  expect_length(plot[["warnings"]], 1L)
  expect_identical(conditionMessage(plot[["warnings"]][[1L]]),
                   missing_gx("the posterior is plotted for the standardized predictors"))
  expect_identical(plot[["warnings"]][[1L]][["reason"]], "original_scale_not_representable")
  expect_length(warned(plot(fit, "tau", plot_type = "ggplot", standardized_coefficients = TRUE))[["warnings"]], 0L)

  # diagnostics of the coefficients
  vif <- vif(fit)
  expect_identical(attr(vif[["posterior_correlation"]], "note"), missing_gx(
    "the posterior correlations are those of the coefficients of the standardized predictors"
  ))
  expect_output(print(vif), "the posterior correlations are those of the coefficients", fixed = TRUE)
  weights <- matrix(1 / 200, 200, nrow(dat))
  dfbetas_note <- missing_gx("DFBETAS are reported for the coefficients of the standardized predictors")
  expect_identical(attr(dfbetas(fit, .weights = weights), "note"), dfbetas_note)
  expect_null(attr(dfbetas(fit, .weights = weights, standardized_coefficients = TRUE), "note"))
  # the leave-one-out estimates are a plain data frame, which does not print
  # the note: it is signalled
  loo_note <- missing_gx("the leave-one-out estimates are reported for the coefficients of the standardized predictors")
  loo      <- warned(dfbetas(fit, .weights = weights, return_loo_estimates = TRUE))
  expect_length(loo[["warnings"]], 1L)
  expect_identical(conditionMessage(loo[["warnings"]][[1L]]), loo_note)
  expect_identical(loo[["warnings"]][[1L]][["reason"]], "original_scale_not_representable")
  expect_identical(attr(loo[["value"]], "note"), loo_note)
  loo_fitted <- warned(dfbetas(fit, .weights = weights, return_loo_estimates = TRUE, standardized_coefficients = TRUE))
  expect_length(loo_fitted[["warnings"]], 0L)
  expect_equal(as.matrix(loo[["value"]]), as.matrix(loo_fitted[["value"]]))

  # data-frame exports keep the note in an attribute and signal it once
  exports <- list(
    dfbetas = list(value = dfbetas(fit, .weights = weights), note = c(dfbetas = dfbetas_note)),
    vif     = list(value = vif, note = c("posterior correlation" = missing_gx(
      "the posterior correlations are those of the coefficients of the standardized predictors"
    )))
  )
  fit_loo <- suppressWarnings(add_loo(fit))
  inf     <- suppressWarnings(influence(fit_loo))
  exports[["influence"]] <- list(value = inf, note = c(dfbetas = dfbetas_note))
  for (name in names(exports)) {
    exported <- warned(as.data.frame(exports[[name]][["value"]]))
    expect_length(exported[["warnings"]], 1L)
    expect_identical(attr(exported[["value"]], "original_scale_unavailable"), exports[[name]][["note"]], info = name)
  }
  expect_false(identical(as.data.frame(dfbetas(fit, .weights = weights, standardized_coefficients = TRUE)),
                         warned(as.data.frame(exports[["dfbetas"]][["value"]]))[["value"]]))
  expect_equal(as.data.frame(dfbetas(fit, .weights = weights, standardized_coefficients = TRUE)),
               .fp_unnoted(warned(as.data.frame(exports[["dfbetas"]][["value"]]))[["value"]]))
  # print(influence()) prints the note once
  printed <- capture.output(print(inf))
  expect_identical(sum(grepl("Original-scale summary unavailable", printed, fixed = TRUE)), 1L)

  # a random-effect block that BayesTools cannot map: heterogeneity summary,
  # draws, quantities and hypotheses fall back. The expectations are notes and
  # structure only, so a prior replay finalized as a fit (.fp_scale_replay)
  # stands in for the fitted model.
  block <- .fp_scale_replay("brma.mv", mods = ~ x, random = ~ diag(1 + g:h + g:x | id), parsing = "R")
  class(block) <- setdiff(class(block), "only_priors.brma")
  random <- function(shown) {
    .fp_fallback_note("the original-scale coefficients of the 'id' block of 'random' are not identified", shown)
  }
  expect_null(attr(block[["summary"]], "warnings"))
  heterogeneity <- summary_heterogeneity(block)
  heterogeneity_note <- random("random-effect quantities are reported for the standardized predictors")
  expect_identical(attr(heterogeneity[["estimates"]], "warnings"), heterogeneity_note)
  exported <- warned(as.data.frame(heterogeneity))
  expect_length(exported[["warnings"]], 1L)
  expect_identical(unname(attr(exported[["value"]], "original_scale_unavailable")), heterogeneity_note)
  draws <- warned(as_draws(block))
  expect_identical(conditionMessage(draws[["warnings"]][[1L]]),
                   random("random-effect quantities are exported for the standardized predictors"))
  quantities <- warned(hypothesis_quantities(block))
  expect_identical(conditionMessage(quantities[["warnings"]][[1L]]),
                   random("the quantities are listed for the standardized predictors"))
  expect_identical(quantities[["value"]], hypothesis_quantities(block, transform_scaled = FALSE))
  expect_identical(attr(hypothesis(block, "intercept > 0"), "warnings"),
                   random("the hypotheses are evaluated for the standardized predictors"))

  # a working random-effect block stays on the original scale when the
  # transformation of a scale component is unavailable: its correlation
  # equals the fitted draws transformed by hand
  mixed <- do.call(brma.mv, c(list(
    yi = dat[["yi"]], V = diag(dat[["sei"]]^2), data = dat, measure = "GEN", prior_unit_information_sd = 1,
    mods = ~ x, random = list(a = ~ 1 | id, b = ~ us(1 + x | h)), scale = list(a = ~ g:x), formula_parsing = "R"
  ), settings))
  draws <- .fp_fitted_draws(mixed)
  shift <- mean(dat[["x"]]) / stats::sd(dat[["x"]])
  si    <- draws[, "mu__xREx__b_intercept"]
  sx    <- draws[, "mu__xREx__b_x"]
  r     <- draws[, "mu__xREx__b_xRE_CORx_R[2,1]"]
  # (intercept, slope) on the original scale: (u_0 - shift * u_x, u_x / sd(x))
  correlation <- (r * si * sx - shift * sx^2) / sqrt((si^2 - 2 * shift * r * si * sx + shift^2 * sx^2) * sx^2)
  mixed_summary <- summary(mixed)
  random_table  <- mixed_summary[["estimates_random"]]
  row <- grep("(cor|rho)\\(intercept,x\\)", rownames(random_table))
  expect_length(row, 1L)
  expect_equal(random_table[row, "Mean"], mean(correlation), tolerance = 1e-8)
  expect_null(attr(random_table, "warnings"))
  expect_null(attr(mixed_summary[["estimates_mods"]], "warnings"))
  expect_identical(attr(mixed_summary[["estimates_scale"]], "warnings"), .fp_fallback_note(
    "the term 'g:x' of the 'a' formula of 'scale' lacks lower-order terms"
  ))
  mixed_heterogeneity <- summary_heterogeneity(mixed)
  expect_equal(mixed_heterogeneity[["b"]][["estimates"]]["b: rho(intercept,x)", "Mean"], mean(correlation),
               tolerance = 1e-8)
  for (component in names(mixed_heterogeneity)) {
    expect_null(attr(mixed_heterogeneity[[component]][["estimates"]], "warnings"), info = component)
  }
  expect_length(warned(as_draws(mixed))[["warnings"]], 0L)

  # a block whose SDs come from a scale formula: its correlation is on the
  # original scale too (the SDs enter through their ratio only, which the
  # allocation weights give)
  scaled <- do.call(brma.mv, c(list(
    yi = dat[["yi"]], V = diag(dat[["sei"]]^2), data = dat, measure = "GEN", prior_unit_information_sd = 1,
    mods = ~ x, random = ~ us(1 + x | id), scale = list(id = ~ h)
  ), settings))
  draws <- .fp_fitted_draws(scaled)
  si    <- sqrt(draws[, "mu__xRE_ALLOCx_id_components__weight[1]"])
  sx    <- sqrt(draws[, "mu__xRE_ALLOCx_id_components__weight[2]"])
  r     <- draws[, "mu__xREx__id_xRE_CORx_R[2,1]"]
  correlation  <- (r * si * sx - shift * sx^2) / sqrt((si^2 - 2 * shift * r * si * sx + shift^2 * sx^2) * sx^2)
  scaled_table <- summary(scaled)[["estimates_random"]]
  row <- grep("(cor|rho)\\(intercept,x\\)", rownames(scaled_table))
  expect_length(row, 1L)
  expect_equal(scaled_table[row, "Mean"], mean(correlation), tolerance = 1e-8)
  expect_gt(abs(mean(correlation) - mean(r)), 0.01)
  expect_null(attr(scaled_table, "warnings"))
})


test_that("the coding depends on the order of the factors of a formula without an intercept, as in R", {

  for (formula in list(~ 0 + g + h, ~ 0 + h + g, ~ 0 + x + g)) {
    info   <- deparse(formula)
    object <- .fp_build("brma", mods = formula, formula_parsing = "R")[["value"]]
    .fp_expect_design(.fp_design(object), .fp_model_matrix(formula), info)
  }
})


test_that("coding attributes are refused, also the declared attribute with formula_parsing = \"R\"", {

  coded <- function(formula, coding = "R") {
    attr(formula, "coding") <- coding
    formula
  }
  refusal <- function(constructor, ...) {
    tryCatch(.fp_build(constructor, ...), RoBMA_formula_coding = identity)
  }
  expect_refusal <- function(condition, argument, info) {
    expect_identical(
      class(condition), c("RoBMA_formula_coding", "RoBMA_data_error", "error", "condition"),
      info = info
    )
    expect_identical(condition[["argument"]], argument, info = info)
  }
  contradiction <- function(argument) {
    paste0(
      "The '", argument, "' formula has the attribute \"coding\" = \"declared\". ",
      "It contradicts formula_parsing = \"R\", which sets R's coding of all ",
      "formulas of the call: remove the attribute, or use formula_parsing = \"declared\"."
    )
  }
  other_coding <- function(argument, value) {
    paste0(
      "The '", argument, "' formula has the attribute \"coding\" = ", value,
      ". RoBMA sets the coding of every formula of a call with the argument ",
      "'formula_parsing': remove the attribute and use formula_parsing = \"R\" ",
      "for R's coding (the design of stats::model.matrix()) of all formulas of ",
      "the call."
    )
  }

  for (constructor in names(.fp_families)) {
    info  <- constructor
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)
    mods  <- do.call(refusal, c(list(constructor, mods = coded(~ g, "declared"), formula_parsing = "R"), extra))
    expect_s3_class(mods, "RoBMA_formula_coding")
    expect_identical(mods[["argument"]], "mods", info = info)
    expect_identical(conditionMessage(mods), contradiction("mods"), info = info)
    # the attribute "R" is refused with formula_parsing = "R" too
    expect_s3_class(do.call(refusal, c(list(constructor, mods = coded(~ g, "R"), formula_parsing = "R"), extra)),
                    "RoBMA_formula_coding")
    if (mv) {
      random <- refusal(constructor, mods = ~ x, random = list(id = coded(~ 1 | id, "declared")), formula_parsing = "R")
      expect_identical(conditionMessage(random), contradiction("random$id"), info = info)
    }

    # an attribute other than "declared" is refused under the default
    # formula_parsing, in every formula argument, with the remedy
    other <- if (mv) {
      extra
    } else if (constructor %in% c("BMA", "RoBMA", "BMA.glmm")) {
      list(prior_heterogeneity_null = NULL)
    }
    mods <- do.call(refusal, c(list(constructor, mods = coded(~ g + g:x)), other))
    expect_refusal(mods, "mods", info)
    expect_identical(conditionMessage(mods), other_coding("mods", "\"R\""), info = info)
    if (mv) {
      scale <- refusal(constructor, mods = ~ x, random = ~ 1 | id, scale = list(id = coded(~ g + g:x)))
      expect_refusal(scale, "scale$id", info)
      expect_identical(conditionMessage(scale), other_coding("scale$id", "\"R\""), info = info)
      expect_refusal(refusal(constructor, mods = ~ x, random = coded(~ us(1 + g:x | id))), "random", info)
      random <- refusal(constructor, mods = ~ x, random = list(id = coded(~ us(1 + g:x | id))))
      expect_refusal(random, "random$id", info)
      expect_identical(conditionMessage(random), other_coding("random$id", "\"R\""), info = info)
    } else {
      expect_refusal(do.call(refusal, c(list(constructor, mods = ~ x, scale = coded(~ g + g:x)), other)), "scale", info)
    }
  }
  scale <- refusal("brma", mods = ~ x, scale = coded(~ g, "declared"), formula_parsing = "R")
  expect_identical(conditionMessage(scale), contradiction("scale"))
  dat <- .fp_data()
  yi  <- tryCatch(brma(
    yi = coded(yi ~ g, "declared"), sei = sei, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, formula_parsing = "R", only_priors = TRUE
  ), RoBMA_formula_coding = identity)
  expect_identical(conditionMessage(yi), contradiction("yi"))

  # the other forms of the formula arguments, with an attribute other than
  # "declared" under the default formula_parsing
  yi <- tryCatch(brma(
    yi = coded(yi ~ g + g:x), sei = sei, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE
  ), RoBMA_formula_coding = identity)
  expect_refusal(yi, "yi", "yi formula")
  expect_refusal(refusal("brma.mv", mods = ~ x, random = list(coded(~ us(1 + g:x | id)))), "random[[1]]", "unnamed list")
  expect_refusal(refusal(
    "brma.mv", mods = ~ x, random = structure(list(id = ~ us(1 + g:x | id)), coding = "R")
  ), "random", "attribute of the list")
  expect_refusal(refusal(
    "brma.mv", mods = ~ x, random = BayesTools::random_effects_formula(coded(~ us(1 + g:x | id)))
  ), "random", "random_effects_formula() object")
  invalid <- refusal("brma", mods = coded(~ g + g:x, TRUE))
  expect_refusal(invalid, "mods", "logical attribute")
  expect_identical(conditionMessage(invalid), other_coding("mods", "TRUE"))

  # a named value selects R's coding and takes part in the contradiction check
  named <- .fp_build("brma", mods = ~ 0 + g, formula_parsing = c(selected = "R"))[["value"]]
  expect_identical(attr(named[["data"]], "formula_parsing"), "R")
  .fp_expect_design(.fp_design(named), .fp_model_matrix(~ 0 + g), "named \"R\"")
  expect_identical(
    conditionMessage(refusal("brma", mods = coded(~ g, "declared"), formula_parsing = c(selected = "R"))),
    contradiction("mods")
  )
  expect_null(attr(.fp_build("brma", mods = ~ 0 + g, formula_parsing = c(selected = "declared"))[["value"]][["data"]],
                   "formula_parsing"))

  expect_error(.fp_build("brma", mods = ~ g, formula_parsing = "r"),
               "The 'r' values are not recognized by the 'formula_parsing' argument.", fixed = TRUE)
  expect_error(.fp_build("brma", mods = ~ g, formula_parsing = c("R", "declared")))
})


test_that("formula_parsing = \"declared\" (the default) gives the priors and designs of RoBMA before the argument", {

  # built from RoBMA 74931b0cb, which has no formula_parsing argument
  # (helper-formula-parsing-declared.R)
  reference <- readRDS(testthat::test_path("fixtures", "formula-parsing-declared-reference.rds"))
  # the reference was built when prior_random() stored "noncentered" for a
  # parameterization the call does not declare; BayesTools stores NULL since
  # 0.5.0.9032 (the block is sampled noncentered as before)
  reference <- lapply(reference, function(case) {
    random <- case[["priors"]][["random"]]
    if (!is.null(random)) {
      expect_identical(random[["parameterization"]], "noncentered")
      case[["priors"]][["random"]]["parameterization"] <- list(NULL)
    }
    case
  })
  expect_identical(names(reference), names(.fp_declared_reference_calls()))
  # (formula_parsing = "declared" is the default of every constructor, so a call
  # that names it is this call; the loop below names it)
  expect_equal(.fp_declared_reference(), reference)

  # the default is stored as no setting; objects without it are declared
  for (constructor in c("brma", "BMA", "brma.glmm", "brma.mv")) {
    extra   <- if (.fp_families[[constructor]] == "mv") list(random = ~ us(1 + g:x | id))
    default <- do.call(.fp_build, c(list(constructor, mods = ~ g + g:x, formula_parsing = "declared"), extra))
    expect_null(attr(default[["value"]][["data"]], "formula_parsing"))
    expect_identical(.data_formula_parsing(default[["value"]][["data"]]), "declared")
  }
  expect_identical(.data_formula_parsing(structure(list(), formula_parsing = "R")), "R")
})


test_that("a refused summary label suggests only a selector that hypothesis() tests as that coefficient", {

  # prior-only replays (helper-review-replay.R), unstandardized
  refusal <- function(object, statement) tryCatch(hypothesis(object, statement), RoBMA_hypothesis_label = identity)
  dat <- .fp_data()
  dat[["study"]] <- factor(rep(c("t1", "t2"), each = 6))

  # 'g:x' of the location and of two scale components: the term selector
  # 'g:x[a]' names the slope of all three formulas, the selector by the
  # formula parameter names one
  object <- .fp_build("brma.mv", mods = ~ g + g:x, random = list(study = ~ 1 | study, id = ~ 1 | id),
                      scale = list(study = ~ g + g:x, id = ~ g + g:x), formula_parsing = "R", data = dat)[["value"]]
  replay <- review_prior_replay(object, n = 100L)
  label  <- refusal(replay, "(log_tau_id) g[a]:x > 0")
  expect_identical(class(label), c("RoBMA_hypothesis_label", "BayesTools_hypothesis_statement", "error", "condition"))
  expect_identical(label[["selectors"]], "log_tau_id_g__xXx__x[a]")
  expect_identical(conditionMessage(label), paste0(
    "Hypothesis names '(log_tau_id) g[a]:x', the summary label of one coefficient of the term 'g:x', ",
    "which hypothesis() selects by the term and its level: use 'log_tau_id_g__xXx__x[a]'."
  ))
  expect_error(hypothesis(replay, "g:x[a] > 0"), class = "BayesTools_hypothesis_ambiguous")
  # the suggestion tests that slope (symmetric priors: the prior odds are one)
  slope <- unclass(as.matrix(.get_posterior_samples(replay[["fit"]])))[, "log_tau_id_g__xXx__x[1]"]
  expect_equal(as.data.frame(hypothesis(replay, "log_tau_id_g__xXx__x[a] > 0"))[["BF10"]],
               mean(slope > 0) / mean(slope <= 0), tolerance = 1e-10)
  # without the formula prefix, the label names the slope of each formula
  label <- refusal(replay, "g[a]:x > 0")
  expect_setequal(label[["selectors"]], c("mu_g__xXx__x[a]", "log_tau_study_g__xXx__x[a]", "log_tau_id_g__xXx__x[a]"))
  for (stem in c("mu", "log_tau_study", "log_tau_id")) {
    expect_match(conditionMessage(label), paste0("'", stem, "_g__xXx__x[a]' for '(", stem, ") g[a]:x'"), fixed = TRUE)
  }

  # a level with punctuation: no selector of its cells resolves through
  # hypothesis(), so none is suggested; a plain level keeps its selector
  levels(dat[["g"]]) <- c("a,b", "c", "e")
  object <- .fp_build("brma", mods = ~ g + g:h + g:h:x, formula_parsing = "R", data = dat)[["value"]]
  replay <- review_prior_replay(object, n = 100L)
  for (statement in c("g[a,b]:h[v] > 0", "g[a,b]:h[v]:x > 0")) {
    label <- refusal(replay, statement)
    term  <- if (grepl(":x", statement, fixed = TRUE)) "g:h:x" else "g:h"
    expect_identical(label[["selectors"]], character(), info = statement)
    expect_identical(conditionMessage(label), paste0(
      "Hypothesis names '", sub(" > 0", "", statement, fixed = TRUE), "', the summary label of one ",
      "coefficient of the term '", term, "', which hypothesis() selects by the term and its level; no ",
      "selector of it could be verified to select it alone: hypothesis_quantities() lists the ",
      "quantities that hypothesis() tests."
    ), info = statement)
  }
  expect_identical(refusal(replay, "g[e]:h[v] > 0")[["selectors"]], "g:h[g=e, h=v]")
})
