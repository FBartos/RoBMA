context("formula_parsing = \"R\": R's coding of every formula of a call")

# With formula_parsing = "R", every formula of a call (mods or a 'yi'
# formula, scale, random) has the design stats::model.matrix() gives for it,
# the default priors of factor terms follow that coding, and the stored priors
# have the dimensions of the fitted design. Only prior-only objects are built
# (no fitting); the fitted objects are checked in test-02-formula-parsing.R.

.fp_families <- c(
  brma      = "norm", bPET      = "norm", bPEESE    = "norm", bselmodel    = "norm",
  BMA       = "norm", RoBMA     = "norm", brma.glmm = "glmm", BMA.glmm     = "glmm",
  brma.mv   = "mv",   bPET.mv   = "mv",   bPEESE.mv = "mv",   bselmodel.mv = "mv",
  BMA.mv    = "mv",   RoBMA.mv  = "mv"
)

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

# The prior-only object of 'constructor' (unstandardized continuous
# predictors, so that designs compare with stats::model.matrix()), and the
# reference-zero notes its call signalled (muffled).
.fp_build <- function(constructor, ...) {

  dat  <- .fp_data()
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
    ),
    list(...)
  )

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
  if (attr(stats::terms(formula), "intercept") == 0L) {
    design <- cbind("(Intercept)" = 1, design)
  }
  attr(design, "assign")    <- NULL
  attr(design, "contrasts") <- NULL

  design
}

# The fixed design of a compiled formula design equals the model matrix
# 'expected' (columns and values; the intercept column of a formula without
# an intercept is not compared, as its coefficient is the structural zero).
.fp_expect_design <- function(design, expected, info) {

  actual <- design[["model_matrix"]]
  expect_identical(design[["raw_column_names"]], colnames(expected), info = info)
  expect_equal(unname(as.matrix(actual))[, -1L, drop = FALSE],
               unname(expected)[, -1L, drop = FALSE], info = info)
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
    for (component in components) {
      expect_identical(ncol(attr(component, "factor_design")), as.integer(columns[[term]]),
                       info = paste(info, term))
    }
  }
}

.fp_independent <- function(sd = 1) {

  prior_factor("normal", list(0, sd), contrast = "independent")
}

.fp_contrast <- function(prior) {

  component <- if (BayesTools::is.prior.mixture(prior)) prior[[length(prior)]] else prior
  c("treatment", "meandif", "orthonormal", "independent")[c(
    BayesTools::is.prior.treatment(component), BayesTools::is.prior.meandif(component),
    BayesTools::is.prior.orthonormal(component), BayesTools::is.prior.independent(component)
  )]
}


test_that("every constructor gives the model matrix of the fixed formula, priors of its dimensions and no note", {

  for (constructor in names(.fp_families)) {
    mv    <- .fp_families[[constructor]] == "mv"
    extra <- if (mv) list(random = ~ 1 | id)

    for (formula in list(~ 0 + h, ~ 0 + g, ~ g + g:x, ~ g / x)) {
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
    }

    # the default contrast of the constructor codes the terms that keep their
    # lower-order terms; the term R codes by level indicators gets the
    # independent default
    result <- do.call(.fp_build, c(list(constructor, mods = ~ g + g:x, formula_parsing = "R"), extra))
    object <- result[["value"]]
    default_contrast <- if (constructor %in% c("BMA", "RoBMA", "BMA.glmm", "BMA.mv", "RoBMA.mv")) "meandif" else "treatment"
    .fp_expect_design(.fp_design(object), .fp_model_matrix(
      ~ g + g:x, list(g = paste0("contr.", if (default_contrast == "meandif") "meandif" else "treatment"))
    ), constructor)
    expect_identical(.fp_contrast(object[["priors"]][["mods"]][["g"]]), default_contrast, info = constructor)
    expect_identical(.fp_contrast(object[["priors"]][["mods"]][["g:x"]]), "independent", info = constructor)
    expect_identical(names(object[["priors"]][["mods"]]), c("intercept", "g", "g:x"), info = constructor)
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


test_that("default priors follow the coding and explicit priors of level-coded terms must be independent", {

  # the default treatment prior of 'g:x', with the scale of the default of 'g'
  priors <- .fp_build("brma", mods = ~ g + g:x, formula_parsing = "R")[["value"]][["priors"]][["mods"]]
  expect_true(BayesTools::is.prior.independent(priors[["g:x"]]))
  expect_identical(priors[["g:x"]][["parameters"]], priors[["g"]][["parameters"]])
  # the default mean-difference prior and its null, with the scale of the default
  declared <- .fp_build("BMA", mods = ~ 0 + g)[["value"]][["priors"]][["mods"]][["g"]]
  priors   <- .fp_build("BMA", mods = ~ 0 + g, formula_parsing = "R")[["value"]][["priors"]][["mods"]][["g"]]
  expect_identical(attr(priors, "components"), c("null", "alternative"))
  expect_true(all(vapply(priors, BayesTools::is.prior.independent, logical(1))))
  expect_true(BayesTools::is.prior.point(priors[[1L]]))
  expect_identical(priors[[2L]][["parameters"]][["sd"]], declared[[2L]][["parameters"]][["sd"]])
  # a prior for all terms, a zero null for all terms, and the informed default
  priors <- .fp_build("brma", mods = ~ 0 + g, formula_parsing = "R",
                      prior_mods = prior("normal", list(0, 0.3)))[["value"]][["priors"]][["mods"]]
  expect_true(BayesTools::is.prior.independent(priors[["g"]]))
  expect_identical(priors[["g"]][["parameters"]][["sd"]], 0.3)
  priors <- .fp_build("BMA", mods = ~ 0 + g, formula_parsing = "R",
                      prior_mods_null = prior_factor("spike", list(0), contrast = "meandif"))[["value"]][["priors"]][["mods"]]
  expect_true(all(vapply(priors[["g"]], BayesTools::is.prior.independent, logical(1))))
  dat <- .fp_data()
  informed <- suppressWarnings(BMA(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "SMD", mods = ~ 0 + g,
    prior_informed_field = "medicine", formula_parsing = "R", only_priors = TRUE
  ))[["priors"]][["mods"]][["g"]]
  expect_true(BayesTools::is.prior.independent(informed[[2L]]))
  expect_identical(informed[[2L]][["distribution"]], "t")

  # explicit independent priors and zero points are kept
  priors <- .fp_build("BMA", mods = ~ g + g:x, formula_parsing = "R",
                      prior_mods = list("g:x" = .fp_independent(0.5)),
                      prior_mods_null = list("g:x" = prior("point", list(0))))[["value"]][["priors"]][["mods"]]
  expect_identical(priors[["g:x"]][[2L]][["parameters"]][["sd"]], 0.5)
  expect_true(all(vapply(priors[["g:x"]], BayesTools::is.prior.independent, logical(1))))
  expect_true(BayesTools::is.prior.meandif(priors[["g"]][[2L]]))

  # the refusals name the term, its level-coded factors and the argument
  refusal <- function(constructor, ...) {
    tryCatch(.fp_build(constructor, formula_parsing = "R", ...), RoBMA_formula_parsing_prior = identity)
  }
  treatment <- refusal("brma", mods = ~ g + g:x,
                       prior_mods = list("g:x" = prior_factor("normal", list(0, 1), contrast = "treatment")))
  expect_identical(class(treatment), c("RoBMA_formula_parsing_prior", "RoBMA_prior_error", "error", "condition"))
  expect_identical(treatment[c("term", "predictors", "argument")],
                   list(term = "g:x", predictors = "g", argument = "prior_mods"))
  expect_identical(conditionMessage(treatment), paste0(
    "With formula_parsing = \"R\", the term 'g:x' of 'mods' codes 'g' by level ",
    "indicators (one coefficient per level), so the 'treatment' prior in ",
    "'prior_mods' is unavailable for it. Give 'g:x' an independent prior in ",
    "'prior_mods' (prior_factor(..., contrast = \"independent\")), or use ",
    "formula_parsing = \"declared\", which codes 'g' by the contrast."
  ))
  meandif <- refusal("BMA", mods = ~ 0 + g, prior_mods = list(g = prior_factor("mnormal", list(0, 1), contrast = "meandif")))
  expect_identical(meandif[c("term", "argument")], list(term = "g", argument = "prior_mods"))
  expect_match(conditionMessage(meandif), "so the 'meandif' prior in 'prior_mods' is unavailable", fixed = TRUE)
  orthonormal <- refusal("brma", mods = ~ g:h, prior_mods = list("g:h" = prior_factor("mnormal", list(0, 1), contrast = "orthonormal")))
  expect_identical(orthonormal[["predictors"]], c("g", "h"))
  expect_match(conditionMessage(orthonormal), "codes 'g' and 'h' by level indicators", fixed = TRUE)
  global <- refusal("BMA", mods = ~ 0 + g, prior_mods = prior_factor("mnormal", list(0, 1), contrast = "meandif"))
  expect_match(conditionMessage(global), paste0(
    "so the 'meandif' prior given in 'prior_mods' for all terms is unavailable ",
    "for it. Give 'g' an independent prior of its own in 'prior_mods'"
  ), fixed = TRUE)
  # a null of another contrast than its independent alternative stops first
  expect_error(
    .fp_build("BMA", mods = ~ g + g:x, formula_parsing = "R", prior_mods = list("g:x" = .fp_independent()),
              prior_mods_null = list("g:x" = prior_factor("normal", list(0, 0.1), contrast = "treatment"))),
    class = "RoBMA_prior_contrast_conflict"
  )
  scale <- refusal("brma", mods = ~ x, scale = ~ g + g:x,
                   prior_scale = list("g:x" = prior_factor("normal", list(0, 1), contrast = "treatment")))
  expect_identical(scale[["argument"]], "prior_scale")
  expect_match(conditionMessage(scale), "the term 'g:x' of 'scale' codes 'g'", fixed = TRUE)
  component <- refusal("brma.mv", mods = ~ x, random = ~ 1 | id, scale = list(id = ~ g + g:x),
                       prior_scale = list(id = list("g:x" = prior_factor("normal", list(0, 1), contrast = "treatment"))))
  expect_match(conditionMessage(component), paste0(
    "the term 'g:x' of the 'id' formula of 'scale' codes 'g' by level indicators ",
    "(one coefficient per level), so the 'treatment' prior in the 'id' component ",
    "of 'prior_scale' is unavailable"
  ), fixed = TRUE)
  dat <- .fp_data()
  yi <- tryCatch(brma(
    yi = yi ~ 0 + g, sei = sei, data = dat, measure = "GEN", prior_unit_information_sd = 1,
    formula_parsing = "R", prior_mods = list(g = prior_factor("normal", list(0, 1), contrast = "treatment")),
    only_priors = TRUE
  ), RoBMA_formula_parsing_prior = identity)
  expect_match(conditionMessage(yi), "the term 'g' of the 'yi' formula", fixed = TRUE)
  # a mean-difference regularization group (BayesTools' refusal, restated)
  regularized <- refusal("brma", mods = ~ 0 + g, set_contrast_factor_predictors = "meandif",
                         prior_mods = prior_regularized("ridge", scale = prior("normal", list(0, 1), truncation = list(0, Inf))))
  expect_s3_class(regularized, "RoBMA_formula_parsing_prior")
  expect_identical(regularized[c("term", "predictors")], list(term = "g", predictors = "g"))

  # R's own overparameterized design is reported
  expect_warning(
    .fp_build("brma", mods = ~ g:h, formula_parsing = "R"),
    paste0(
      "The 'mods' formula is overspecified by R's coding (formula_parsing = \"R\"): ",
      "the terms that it codes by level indicators and the intercept have 7 design ",
      "columns but rank 6. Add the lower-order terms that the formula omits, or use ",
      "formula_parsing = \"declared\"."
    ),
    fixed = TRUE
  )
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


test_that("formula_parsing = \"declared\" is the default and objects without the setting are declared", {

  for (constructor in c("brma", "BMA", "brma.glmm", "brma.mv")) {
    extra <- if (.fp_families[[constructor]] == "mv") list(random = ~ us(1 + g:x | id))
    default  <- do.call(.fp_build, c(list(constructor, mods = ~ g + g:x), extra))
    declared <- do.call(.fp_build, c(list(constructor, mods = ~ g + g:x, formula_parsing = "declared"), extra))
    expect_identical(serialize(declared[["value"]], NULL), serialize(default[["value"]], NULL), info = constructor)
    expect_null(attr(default[["value"]][["data"]], "formula_parsing"))
    expect_identical(.data_formula_parsing(default[["value"]][["data"]]), "declared")
  }
  expect_identical(.data_formula_parsing(structure(list(), formula_parsing = "R")), "R")
})
