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

  for (constructor in names(.fp_families)) {
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)

    for (formula in c(list(~ 0 + h, ~ 0 + g, ~ g / x), .fp_cases)) {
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

  for (constructor in .fp_model_averaging) {
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)
    for (formula in .fp_cases) {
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
    for (block in list(~ us(1 + g:x | id), ~ us(0 + g | id), ~ diag(1 + g + g:x | id))) {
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
  # standardized, 'flag' is numeric, as in the fit
  object <- build(~ flag, TRUE)
  expect_identical(.fp_design(object)[["raw_column_names"]], c("(Intercept)", "flag"))
  expect_identical(names(object[["priors"]][["mods"]]), c("intercept", "flag"))
  # without the intercept, prior assignment accepts the standardized 'flag'
  # (no logical refusal), and the original-scale refusal stops the call before
  # fitting: centering 'flag' shifts the omitted intercept
  for (formula in list(~ 0 + flag, ~ 0 + flag + g)) {
    refusal <- tryCatch(build(formula, TRUE), error = identity)
    expect_s3_class(refusal, "RoBMA_formula_parsing_scale")
    expect_identical(refusal[c("reason", "terms", "predictors")],
                     list(reason = "original_scale_intercept", terms = "flag", predictors = "flag"),
                     info = deparse(formula))
  }
  # unstandardized, R codes 'flag' by one indicator per level (FALSE and TRUE):
  # BayesTools' refusal, restated with RoBMA's arguments; standardizing is no
  # remedy (above)
  expected <- paste0(
    "With formula_parsing = \"R\", R's coding codes the logical predictor 'flag' of 'mods' ",
    "by one indicator per level (FALSE and TRUE) in 'flag', whose lower-order term or ",
    "intercept the formula omits, which is unavailable. Add the omitted term or the ",
    "intercept, convert it to a factor with a factor prior or to numeric 0/1 in the data, ",
    "or use formula_parsing = \"declared\"."
  )
  for (formula in list(~ 0 + flag, ~ 0 + flag + g)) {
    refusal <- tryCatch(build(formula, FALSE), RoBMA_formula_parsing_logical = identity)
    expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
    expect_identical(refusal[["reason"]], "logical_indicator_coding")
    expect_identical(conditionMessage(refusal), expected, info = deparse(formula))
  }
})


# Formulas whose standardized coefficients BayesTools' transformation cannot
# return to the original predictor scale, or returns with an intercept that a
# formula without one does not have (.formula_parsing_scale_offence()), and
# their neighbours that it returns.
.fp_scale_data <- function() {

  dat <- .fp_data()
  dat[["flag"]] <- rep(c(TRUE, FALSE), 6)
  # a predictor whose mean is exactly zero: centering does not shift
  dat[["xc"]]   <- rep(c(-1.5, -0.5, 0.5, 1.5), 3)
  dat
}
.fp_scale_offence <- function(reason, terms = character(), predictors = "x", missing = character()) {
  list(reason = reason, terms = terms, predictors = predictors, missing = missing)
}
.fp_scale_refused <- list(
  "~0 + x"           = .fp_scale_offence("original_scale_intercept", "x"),
  "~0 + g + x"       = .fp_scale_offence("original_scale_intercept", "x"),
  "~0 + x + g"       = .fp_scale_offence("original_scale_intercept", "x"),
  "~0 + g:h + x"     = .fp_scale_offence("original_scale_intercept", "x"),
  "~0 + flag + g"    = .fp_scale_offence("original_scale_intercept", "flag", "flag"),
  "~0 + g * x"       = .fp_scale_offence("original_scale_not_identified"),
  "~0 + g + h + h:x" = .fp_scale_offence("original_scale_not_identified"),
  "~g:h + g:x"       = .fp_scale_offence("original_scale_not_identified", missing = "g"),
  "~0 + g + h:x"     = .fp_scale_offence("original_scale_not_identified", missing = "h"),
  "~0 + g:x"         = .fp_scale_offence("original_scale_not_representable", "g:x", missing = "g"),
  "~g:x"             = .fp_scale_offence("original_scale_not_representable", "g:x", missing = "g")
)
# default treatment priors on these terms overspecify R's coding (a warning)
.fp_scale_overspecified <- "~g:h + g:x"


test_that("standardized predictors refuse R-coded formulas whose original-scale coefficients are unavailable", {

  dat     <- .fp_scale_data()
  refusal <- function(...) tryCatch(.fp_build(..., data = dat), error = identity)

  # every constructor, through the check of .fit_and_finalize_object()
  expected <- list(
    list(formula = ~ 0 + g + x, offence = list(argument = "mods", reason = "original_scale_intercept", terms = "x")),
    list(formula = ~ 0 + g * x, offence = list(argument = "mods", reason = "original_scale_not_identified",
                                               terms = character()))
  )
  for (constructor in names(.fp_families)) {
    extra <- if (.fp_families[[constructor]] == "mv") list(random = ~ 1 | id)
    for (case in expected) {
      info      <- paste(constructor, deparse(case[["formula"]]))
      condition <- do.call(refusal, c(list(constructor, mods = case[["formula"]], formula_parsing = "R",
        set_contrast_factor_predictors = "treatment", standardize_continuous_predictors = TRUE), extra))
      expect_identical(class(condition), c("RoBMA_formula_parsing_scale", "RoBMA_data_error", "error", "condition"),
                       info = info)
      expect_identical(condition[c("argument", "reason", "terms", "predictors")],
                       c(case[["offence"]], list(predictors = "x")), info = info)
    }
  }

  # each refused formula; declared, or unstandardized, the same call is built
  for (key in names(.fp_scale_refused)) {
    formula   <- stats::as.formula(key)
    build     <- function(...) .fp_build("brma", mods = formula, ..., data = dat)[["value"]]
    if (key %in% .fp_scale_overspecified) {
      condition <- expect_warning(refusal("brma", mods = formula, formula_parsing = "R",
                                          standardize_continuous_predictors = TRUE),
                                  "overspecified by R's coding", fixed = TRUE)
    } else {
      condition <- refusal("brma", mods = formula, formula_parsing = "R", standardize_continuous_predictors = TRUE)
    }
    expect_s3_class(condition, "RoBMA_formula_parsing_scale")
    expect_identical(condition[c("reason", "terms", "predictors", "missing")], .fp_scale_refused[[key]], info = key)
    expect_s3_class(build(standardize_continuous_predictors = TRUE), "brma")
    if (key %in% .fp_scale_overspecified) {
      expect_s3_class(expect_warning(build(formula_parsing = "R"), "overspecified by R's coding", fixed = TRUE), "brma")
    } else if (key != "~0 + flag + g") {
      expect_s3_class(build(formula_parsing = "R"), "brma")
    }
  }

  # the messages of the formula arguments
  intercept <- function(formula) paste0(
    "With formula_parsing = \"R\" and standardized continuous predictors, the original-scale ",
    "coefficients of ", formula, " are unavailable: ", formula, " has no intercept, but centering ",
    "the standardized predictor 'x' in the term 'x' shifts the intercept, which the coefficients of ",
    formula, " cannot hold (the summary would report an intercept that ", formula, " does not have). ",
    "Use standardize_continuous_predictors = FALSE, or add the intercept to ", formula, "."
  )
  expect_identical(conditionMessage(refusal("brma", mods = ~ 0 + g + x, formula_parsing = "R",
                                            standardize_continuous_predictors = TRUE)), intercept("'mods'"))
  yi <- tryCatch(brma(yi = yi ~ 0 + g + x, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
                      formula_parsing = "R", only_priors = TRUE), error = identity)
  expect_s3_class(yi, "RoBMA_formula_parsing_scale")
  expect_identical(yi[["argument"]], "yi")
  expect_identical(conditionMessage(yi), intercept("the 'yi' formula"))
  expect_identical(conditionMessage(refusal("brma.mv", mods = ~ 0 + g:x, random = ~ 1 | id, formula_parsing = "R",
                                            standardize_continuous_predictors = TRUE)), paste0(
    "With formula_parsing = \"R\" and standardized continuous predictors, the original-scale ",
    "coefficients of 'mods' are unavailable: BayesTools' transformation stops (reason ",
    "'original_scale_not_representable'): centering the standardized predictor 'x' in the term ",
    "'g:x' induces lower-order effects that 'mods' does not contain. Use ",
    "standardize_continuous_predictors = FALSE, or add the intercept and the lower-order term 'g' to 'mods'."
  ))

  # scale formulas and components keep their intercept
  scale <- expect_warning(refusal("brma", mods = ~ x, scale = ~ g:h + g:x, formula_parsing = "R",
                                  standardize_continuous_predictors = TRUE),
                          "overspecified by R's coding", fixed = TRUE)
  expect_s3_class(scale, "RoBMA_formula_parsing_scale")
  expect_identical(scale[c("argument", "component", "reason", "terms", "predictors", "missing")], list(
    argument = "scale", component = NULL, reason = "original_scale_not_identified", terms = character(),
    predictors = "x", missing = "g"
  ))
  expect_identical(conditionMessage(scale), paste0(
    "With formula_parsing = \"R\" and standardized continuous predictors, the original-scale ",
    "coefficients of 'scale' are unavailable: BayesTools' transformation stops (reason ",
    "'original_scale_not_identified'): after centering the standardized predictor 'x', the columns ",
    "that R's coding gives 'scale' are linearly dependent, so the original-scale coefficients are not ",
    "uniquely determined. Use standardize_continuous_predictors = FALSE, or add the lower-order term 'g' ",
    "to 'scale'."
  ))
  component <- refusal("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g:x), formula_parsing = "R",
                       standardize_continuous_predictors = TRUE)
  expect_s3_class(component, "RoBMA_formula_parsing_scale")
  expect_identical(component[c("argument", "component", "reason", "terms", "predictors", "missing")], list(
    argument = "scale", component = "id", reason = "original_scale_not_representable", terms = "g:x",
    predictors = "x", missing = "g"
  ))
  expect_identical(conditionMessage(component), paste0(
    "With formula_parsing = \"R\" and standardized continuous predictors, the original-scale ",
    "coefficients of the 'id' formula of 'scale' are unavailable: BayesTools' transformation stops ",
    "(reason 'original_scale_not_representable'): centering the standardized predictor 'x' in the ",
    "term 'g:x' induces lower-order effects that the 'id' formula of 'scale' does not contain. Use ",
    "standardize_continuous_predictors = FALSE, or add the lower-order term 'g' to the 'id' formula of 'scale'."
  ))
  # declared, the scale component is built
  expect_s3_class(.fp_build("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g:x),
                            standardize_continuous_predictors = TRUE, data = dat)[["value"]], "brma")
})


test_that("the neighbouring R-coded formulas keep their original-scale summaries and predictions", {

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

  # unstandardized, a refused formula is built and not transformed
  object <- .fp_build("brma", mods = ~ 0 + g * x, formula_parsing = "R", data = dat)[["value"]]
  works(review_prior_replay(object, n = 50L), "~ 0 + g * x unstandardized")

  # a scale formula keeps its intercept, a scale component with the
  # lower-order term returns its shifts, and random-coefficient blocks map
  # their shifts to their own level coefficients: none is refused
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


test_that("the coding depends on the order of the factors of a formula without an intercept, as in R", {

  for (formula in list(~ 0 + g + h, ~ 0 + h + g, ~ 0 + x + g)) {
    info   <- deparse(formula)
    object <- .fp_build("brma", mods = formula, formula_parsing = "R")[["value"]]
    .fp_expect_design(.fp_design(object), .fp_model_matrix(formula), info)
  }
})


test_that("coding attributes are refused, also the declared attribute with formula_parsing = \"R\"", {

  coded <- function(formula, coding) {
    attr(formula, "coding") <- coding
    formula
  }
  refusal <- function(constructor, ...) {
    tryCatch(.fp_build(constructor, ...), RoBMA_formula_coding = identity)
  }
  contradiction <- function(argument) {
    paste0(
      "The '", argument, "' formula has the attribute \"coding\" = \"declared\". ",
      "It contradicts formula_parsing = \"R\", which sets R's coding of all ",
      "formulas of the call: remove the attribute, or use formula_parsing = \"declared\"."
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
  }
  scale <- refusal("brma", mods = ~ x, scale = coded(~ g, "declared"), formula_parsing = "R")
  expect_identical(conditionMessage(scale), contradiction("scale"))
  dat <- .fp_data()
  yi  <- tryCatch(brma(
    yi = coded(yi ~ g, "declared"), sei = sei, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, formula_parsing = "R", only_priors = TRUE
  ), RoBMA_formula_coding = identity)
  expect_identical(conditionMessage(yi), contradiction("yi"))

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
  expect_identical(names(reference), names(.fp_declared_reference_calls()))
  expect_equal(.fp_declared_reference(), reference)
  expect_equal(.fp_declared_reference(formula_parsing = "declared"), reference)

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
