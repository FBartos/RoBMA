context("One note per constructor call for treatment-coded terms without their lower-order term")

# BayesTools signals a note each time it compiles a formula whose
# treatment-coded term fixes a reference-level coefficient at zero (`~ g + g:x`,
# `us(1 + g:x | id)`), and a constructor compiles its formulas several times.
# Every constructor signals one RoBMA note per call with the distinct cases and
# the remedies that work through its arguments; each remedy is applied here and
# removes its cases. Only prior-only objects are built (no fitting).

.refzero_families <- c(
  brma      = "norm", bPET      = "norm", bPEESE    = "norm", bselmodel    = "norm",
  BMA       = "norm", RoBMA     = "norm", brma.glmm = "glmm", BMA.glmm     = "glmm",
  brma.mv   = "mv",   bPET.mv   = "mv",   bPEESE.mv = "mv",   bselmodel.mv = "mv",
  BMA.mv    = "mv",   RoBMA.mv  = "mv"
)

.refzero_data <- function() {

  data.frame(
    yi  = c(-0.2, 0.1, 0.4, 0.5, 0.3, 0.0, 0.2, 0.6, -0.1),
    sei = rep(0.2, 9),
    ai  = c(4, 6, 3, 62, 33, 180, 8, 505, 29),
    bi  = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470),
    ci  = c(11, 29, 11, 248, 47, 372, 10, 499, 45),
    di  = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232),
    g   = factor(rep(c("a", "b", "c"), 3)),
    h   = factor(rep(c("u", "v", "w"), c(4, 3, 2))),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5),
    id  = factor(rep(c("s1", "s2", "s3"), each = 3))
  )
}

# The prior-only object of 'constructor' with treatment contrasts and the
# reference-zero notes its call signalled (muffled).
.refzero_build <- function(constructor, ...) {

  dat  <- .refzero_data()
  type <- .refzero_families[[constructor]]
  args <- c(
    switch(
      type,
      norm = list(yi = dat[["yi"]], sei = dat[["sei"]], prior_unit_information_sd = 1),
      glmm = list(ai = dat[["ai"]], bi = dat[["bi"]], ci = dat[["ci"]], di = dat[["di"]]),
      mv   = list(yi = dat[["yi"]], V = dat[["sei"]]^2, prior_unit_information_sd = 1)
    ),
    list(
      data = dat, measure = if (type == "glmm") "OR" else "GEN",
      set_contrast_factor_predictors = "treatment", only_priors = TRUE
    ),
    list(...)
  )

  .refzero_catch(do.call(constructor, args))
}

# The value of 'expr' and the reference-zero notes it signalled (muffled).
.refzero_catch <- function(expr) {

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

# The raw design columns of a formula parameter of a prior-only object: the
# fixed columns and those of the first random-effect block.
.refzero_columns <- function(object, parameter = "mu") {

  design <- .object_bayestools_formula(
    object, parameter, .fitted_formula_source(parameter, object[["data"]])
  )[["formula_design"]]

  list(
    fixed = design[["raw_column_names"]],
    block = if (length(design[["random_effects"]]) > 0L) {
      design[["random_effects"]][[1L]][["raw_column_names"]]
    }
  )
}

.refzero_cases <- function(parameter, block = NA_character_) {

  data.frame(
    parameter      = parameter,
    term           = "g:x",
    factor         = "g",
    reference      = "a",
    block          = block,
    omitted        = "x",
    omitted_factor = FALSE,
    stringsAsFactors = FALSE
  )
}

.refzero_with_coding <- function(formula, coding = "R") {

  attr(formula, "coding") <- coding
  formula
}

.refzero_independent <- function() {

  prior_factor("normal", list(0, 1), contrast = "independent")
}

.refzero_text <- list(
  mods = paste0(
    "In 'mods', 'g:x' codes 'g' by treatment contrasts and the formula has no ",
    "term 'x', so the 'x' coefficient of the reference level 'a' is fixed at ",
    "zero. Add 'x' to 'mods' or give 'g:x' an independent prior in ",
    "'prior_mods' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference level is fixed at zero."
  ),
  scale = paste0(
    "In 'scale', 'g:x' codes 'g' by treatment contrasts and the formula has no ",
    "term 'x', so the 'x' coefficient of the reference level 'a' is fixed at ",
    "zero. Add 'x' to 'scale' or give 'g:x' an independent prior in ",
    "'prior_scale' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference level is fixed at zero."
  ),
  scale_component = paste0(
    "In the 'id' formula of 'scale', 'g:x' codes 'g' by treatment contrasts and ",
    "the formula has no term 'x', so the 'x' coefficient of the reference level ",
    "'a' is fixed at zero. Add 'x' to the 'id' formula of 'scale' or give 'g:x' ",
    "an independent prior in 'prior_scale' for 'id' (prior_factor(..., contrast ",
    "= \"independent\")), so that no coefficient of the reference level is ",
    "fixed at zero."
  ),
  random = paste0(
    "In random-effect block 'id', 'g:x' codes 'g' by treatment contrasts and the ",
    "block has no term 'x', so the 'x' coefficient of the reference level 'a' ",
    "has no random effect. Add 'x' to the block, or use prior_heterogeneity = ",
    "prior_random(id = random_block(contrasts = c(g = \"independent\"))), so ",
    "that the reference level has a random effect."
  )
)

# The last paragraph of every note: the remedy for the whole call.
.refzero_parsing_remedy <- paste0(
  "Alternatively, formula_parsing = \"R\" codes these terms by level indicators, ",
  "as stats::model.matrix() does; it applies R's coding to every formula of the call."
)

# One note with the RoBMA class (and BayesTools' classes), the expected cases,
# their pooled fields, and the paragraphs 'texts' in order, followed by the
# formula_parsing remedy.
.expect_refzero_note <- function(result, cases, texts, info) {

  expect_length(result[["notes"]], 1L)
  note  <- result[["notes"]][[1L]]
  fixed <- is.na(cases[["block"]])
  expect_identical(
    class(note),
    c("RoBMA_formula_reference_zero", "BayesTools_formula_reference_zero",
      "BayesTools_formula_message", "message", "condition"),
    info = info
  )
  expect_identical(note[["cases"]], cases, info = info)
  expect_identical(note[["terms"]], unique(cases[["term"]][fixed]), info = info)
  expect_identical(note[["predictors"]], unique(cases[["factor"]]), info = info)
  expect_identical(note[["blocks"]], unique(cases[["block"]][!fixed]), info = info)
  expect_identical(
    conditionMessage(note),
    paste0(paste0(c(texts, .refzero_parsing_remedy), collapse = "\n"), "\n"),
    info = info
  )
}

.refzero_fixed_columns <- list(
  added = c("(Intercept)", "gb", "gc", "x", "gb:x", "gc:x"),
  level = c("(Intercept)", "gb", "gc", "ga:x", "gb:x", "gc:x")
)


test_that("each constructor gives one note for a fixed-effect term and its remedies remove it", {

  for (constructor in names(.refzero_families)) {
    info   <- constructor
    mv     <- .refzero_families[[constructor]] == "mv"
    # the multivariate constructors are checked with a random intercept
    random <- if (mv) list(random = ~ 1 | id)

    note <- do.call(.refzero_build, c(list(constructor, mods = ~ g + g:x), random))
    .expect_refzero_note(note, .refzero_cases("mu"), .refzero_text[["mods"]], info)

    added <- do.call(.refzero_build, c(list(constructor, mods = ~ g + x + g:x), random))
    expect_length(added[["notes"]], 0L)
    expect_identical(.refzero_columns(added[["value"]])[["fixed"]], .refzero_fixed_columns[["added"]], info = info)

    independent <- do.call(.refzero_build, c(list(
      constructor, mods = ~ g + g:x, prior_mods = list("g:x" = .refzero_independent())
    ), random))
    expect_length(independent[["notes"]], 0L)
    expect_identical(.refzero_columns(independent[["value"]])[["fixed"]], .refzero_fixed_columns[["level"]], info = info)

    none <- do.call(.refzero_build, c(list(constructor, mods = ~ g * x), random))
    expect_length(none[["notes"]], 0L)

    # formula_parsing = "R": one slope per level, no note
    parsed <- do.call(.refzero_build, c(list(constructor, mods = ~ g + g:x, formula_parsing = "R"), random))
    expect_length(parsed[["notes"]], 0L)
    expect_identical(.refzero_columns(parsed[["value"]])[["fixed"]], .refzero_fixed_columns[["level"]], info = info)
  }

  note <- .refzero_build("brma.mv", mods = ~ g + g:x)
  .expect_refzero_note(note, .refzero_cases("mu"), .refzero_text[["mods"]], "brma.mv without random")
})


test_that("the formula_parsing remedy names the priors that R's coding would also refuse, or is withheld", {

  dat       <- .refzero_data()
  dat[["z"]] <- c(1, 2, 3, 1, 2, 3, 2, 1, 3)
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")
  build     <- function(...) {
    .refzero_catch(BMA(
      yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN", prior_unit_information_sd = 1,
      mods = ~ g + h + g:x + h:z, only_priors = TRUE, ...
    ))
  }
  # 'g:x' is the case of the note; R's coding also codes 'h' by level
  # indicators in 'h:z', whose mean-difference default it refuses
  note <- build(prior_mods = list(g = treatment, "g:x" = treatment))
  expect_length(note[["notes"]], 1L)
  expect_match(conditionMessage(note[["notes"]][[1L]]), paste0(
    "Alternatively, formula_parsing = \"R\" codes these terms by level indicators, ",
    "as stats::model.matrix() does; it applies R's coding to every formula of the call, ",
    "which then also needs a treatment or independent prior in place of the ",
    "mean-difference, orthonormal or ordered prior of each further term that it codes ",
    "by level indicators: 'h:z' in 'prior_mods'.\n"
  ), fixed = TRUE)
  expect_error(build(prior_mods = list(g = treatment, "g:x" = treatment), formula_parsing = "R"),
               class = "RoBMA_formula_parsing_prior")
  parsed <- build(prior_mods = list(g = treatment, "g:x" = treatment, "h:z" = treatment), formula_parsing = "R")
  expect_length(parsed[["notes"]], 0L)
  expect_identical(.refzero_columns(parsed[["value"]])[["fixed"]], c(
    "(Intercept)", "gb", "gc", "h1", "h2", "ga:x", "gb:x", "gc:x", "hu:z", "hv:z", "hw:z"
  ))

  # R's coding of '~ 0 + flag + g' codes the unstandardized logical 'flag' by
  # one indicator per level, which is unavailable: no formula_parsing remedy
  dat[["flag"]] <- rep(c(TRUE, FALSE), length.out = nrow(dat))
  withheld <- .refzero_catch(brma(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN", prior_unit_information_sd = 1,
    mods = ~ 0 + flag + g, standardize_continuous_predictors = FALSE, only_priors = TRUE
  ))
  expect_length(withheld[["notes"]], 1L)
  expect_false(grepl("formula_parsing", conditionMessage(withheld[["notes"]][[1L]]), fixed = TRUE))

  # with standardized predictors, R's coding of '~ 0 + g + x' leaves the
  # original-scale coefficients of 'x' unavailable: the remedy also names
  # unstandardized predictors, which remove the note
  scale <- "Here it also needs standardize_continuous_predictors = FALSE"
  note  <- .refzero_build("brma", mods = ~ 0 + g + x)
  expect_length(note[["notes"]], 1L)
  expect_match(conditionMessage(note[["notes"]][[1L]]), paste0(
    "it applies R's coding to every formula of the call. Here it also needs ",
    "standardize_continuous_predictors = FALSE, since R's coding of 'mods' without an intercept ",
    "leaves the original-scale coefficients of the term 'x' unavailable.\n"
  ), fixed = TRUE)
  expect_error(.refzero_build("brma", mods = ~ 0 + g + x, formula_parsing = "R"), class = "RoBMA_formula_parsing_scale")
  expect_length(.refzero_build("brma", mods = ~ 0 + g + x, formula_parsing = "R",
                               standardize_continuous_predictors = FALSE)[["notes"]], 0L)
  # one slope per level keeps the original-scale coefficients
  note <- .refzero_build("brma", mods = ~ 0 + g + g:x)
  expect_length(note[["notes"]], 1L)
  expect_match(conditionMessage(note[["notes"]][[1L]]), "formula_parsing = \"R\"", fixed = TRUE)
  expect_false(grepl(scale, conditionMessage(note[["notes"]][[1L]]), fixed = TRUE))
})


test_that("each constructor gives one note for a scale formula, also next to a moderator case", {

  for (constructor in names(.refzero_families)) {
    info <- constructor
    mv   <- .refzero_families[[constructor]] == "mv"
    if (mv) {
      # a scale formula of the random-effect component 'id'
      parameter <- "log_tau_id"
      text      <- .refzero_text[["scale_component"]]
      scale     <- function(formula) list(id = formula)
      prior     <- function(prior) list(id = list("g:x" = prior))
      extra     <- list(random = ~ 1 | id)
    } else {
      parameter <- "log_tau"
      text      <- .refzero_text[["scale"]]
      scale     <- function(formula) formula
      prior     <- function(prior) list("g:x" = prior)
      # a scale regression needs heterogeneity: without this, the univariate
      # model-averaging constructors drop their spike(0) null with a warning
      extra     <- if (constructor %in% c("BMA", "RoBMA", "BMA.glmm")) {
        list(prior_heterogeneity_null = NULL)
      }
    }

    note <- do.call(.refzero_build, c(list(constructor, mods = ~ x, scale = scale(~ g + g:x)), extra))
    .expect_refzero_note(note, .refzero_cases(parameter), text, info)

    # the moderator and the scale cases stay distinguishable
    both <- do.call(.refzero_build, c(list(constructor, mods = ~ g + g:x, scale = scale(~ g + g:x)), extra))
    .expect_refzero_note(
      both, rbind(.refzero_cases("mu"), .refzero_cases(parameter)),
      c(.refzero_text[["mods"]], text), info
    )

    added <- do.call(.refzero_build, c(list(constructor, mods = ~ x, scale = scale(~ g + x + g:x)), extra))
    expect_length(added[["notes"]], 0L)
    expect_identical(.refzero_columns(added[["value"]], parameter)[["fixed"]], .refzero_fixed_columns[["added"]], info = info)

    independent <- do.call(.refzero_build, c(list(
      constructor, mods = ~ x, scale = scale(~ g + g:x), prior_scale = prior(.refzero_independent())
    ), extra))
    expect_length(independent[["notes"]], 0L)
    expect_identical(.refzero_columns(independent[["value"]], parameter)[["fixed"]], .refzero_fixed_columns[["level"]], info = info)

    parsed <- do.call(.refzero_build, c(list(
      constructor, mods = ~ g + g:x, scale = scale(~ g + g:x), formula_parsing = "R"
    ), extra))
    expect_length(parsed[["notes"]], 0L)
    expect_identical(.refzero_columns(parsed[["value"]], parameter)[["fixed"]], .refzero_fixed_columns[["level"]], info = info)
  }
})


test_that("each multivariate constructor gives one note for random-effect and mixed cases and their remedies remove them", {

  independent_block <- prior_random(id = random_block(contrasts = c(g = "independent")))
  block_columns     <- list(
    note        = c("(Intercept)", "gb:x", "gc:x"),
    added       = c("(Intercept)", "x", "x:gb", "x:gc"),
    independent = c("(Intercept)", "ga:x", "gb:x", "gc:x")
  )

  for (constructor in names(.refzero_families)[.refzero_families == "mv"]) {
    info <- constructor

    note <- .refzero_build(constructor, mods = ~ x, random = ~ us(1 + g:x | id))
    .expect_refzero_note(note, .refzero_cases("mu", block = "id"), .refzero_text[["random"]], info)
    expect_identical(.refzero_columns(note[["value"]])[["block"]], block_columns[["note"]], info = info)

    added <- .refzero_build(constructor, mods = ~ x, random = ~ us(1 + x + g:x | id))
    expect_length(added[["notes"]], 0L)
    expect_identical(.refzero_columns(added[["value"]])[["block"]], block_columns[["added"]], info = info)

    independent <- .refzero_build(
      constructor, mods = ~ x, random = ~ us(1 + g:x | id), prior_heterogeneity = independent_block
    )
    expect_length(independent[["notes"]], 0L)
    expect_identical(.refzero_columns(independent[["value"]])[["block"]], block_columns[["independent"]], info = info)

    # mixed: one note with a paragraph for the formula and one for the block;
    # each remedy removes only its cases
    mixed <- .refzero_build(constructor, mods = ~ g + g:x, random = ~ us(1 + g:x | id))
    .expect_refzero_note(
      mixed, rbind(.refzero_cases("mu"), .refzero_cases("mu", block = "id")),
      c(.refzero_text[["mods"]], .refzero_text[["random"]]), info
    )
    fixed_remedies <- list(
      list(mods = ~ g + x + g:x),
      list(mods = ~ g + g:x, prior_mods = list("g:x" = .refzero_independent()))
    )
    random_remedies <- list(
      list(random = ~ us(1 + x + g:x | id)),
      list(random = ~ us(1 + g:x | id), prior_heterogeneity = independent_block)
    )
    for (fixed_remedy in fixed_remedies) {
      left <- do.call(.refzero_build, c(list(constructor, random = ~ us(1 + g:x | id)), fixed_remedy))
      .expect_refzero_note(left, .refzero_cases("mu", block = "id"), .refzero_text[["random"]], info)
    }
    for (random_remedy in random_remedies) {
      left <- do.call(.refzero_build, c(list(constructor, mods = ~ g + g:x), random_remedy))
      .expect_refzero_note(left, .refzero_cases("mu"), .refzero_text[["mods"]], info)
    }
    both <- do.call(.refzero_build, c(list(constructor), fixed_remedies[[2L]], random_remedies[[2L]]))
    expect_length(both[["notes"]], 0L)
    expect_identical(.refzero_columns(both[["value"]]), list(
      fixed = .refzero_fixed_columns[["level"]], block = block_columns[["independent"]]
    ), info = info)

    # formula_parsing = "R" removes the cases of the formula and of the block
    parsed <- .refzero_build(constructor, mods = ~ g + g:x, random = ~ us(1 + g:x | id), formula_parsing = "R")
    expect_length(parsed[["notes"]], 0L)
    expect_identical(.refzero_columns(parsed[["value"]]), list(
      fixed = .refzero_fixed_columns[["level"]], block = block_columns[["independent"]]
    ), info = info)
  }
})


test_that("an intercept omitted next to a treatment-coded factor is named with its remedies", {

  # `~ 0 + g` fixes the reference level of 'g' at zero; `us(0 + g | id)` gives
  # it no random effect
  intercept <- function(block = NA_character_) {
    cases <- .refzero_cases("mu", block = block)
    cases[["term"]]    <- "g"
    cases[["omitted"]] <- "1"
    cases
  }

  note <- .refzero_build("brma", mods = ~ 0 + g)
  .expect_refzero_note(note, intercept(), paste0(
    "In 'mods', 'g' is coded by treatment contrasts and the formula has no ",
    "intercept, so the reference level 'a' is fixed at zero. Add the intercept ",
    "to 'mods' or give 'g' an independent prior in 'prior_mods' ",
    "(prior_factor(..., contrast = \"independent\")), so that no coefficient of ",
    "the reference level is fixed at zero."
  ), "fixed")
  expect_length(.refzero_build("brma", mods = ~ 1 + g)[["notes"]], 0L)
  expect_length(.refzero_build("brma", mods = ~ 0 + g, prior_mods = list(g = .refzero_independent()))[["notes"]], 0L)

  note <- .refzero_build("brma.mv", mods = ~ x, random = ~ us(0 + g | id))
  .expect_refzero_note(note, intercept("id"), paste0(
    "In random-effect block 'id', 'g' is coded by treatment contrasts and the ",
    "block has no intercept, so the reference level 'a' has no random effect. ",
    "Add the intercept to the block, or use prior_heterogeneity = ",
    "prior_random(id = random_block(contrasts = c(g = \"independent\"))), so ",
    "that the reference level has a random effect."
  ), "random")
  expect_length(.refzero_build("brma.mv", mods = ~ x, random = ~ us(1 + g | id))[["notes"]], 0L)
  independent <- .refzero_build(
    "brma.mv", mods = ~ x, random = ~ us(0 + g | id),
    prior_heterogeneity = prior_random(id = random_block(contrasts = c(g = "independent")))
  )
  expect_length(independent[["notes"]], 0L)
  expect_identical(.refzero_columns(independent[["value"]])[["block"]], c("g1", "g2", "g3"))
})


test_that("several cases of one formula share a paragraph and its remedies", {

  # 'g:h' omits the factor 'h': the reference level of 'g' has several
  # coefficients fixed at zero
  cases <- rbind(.refzero_cases("mu"), .refzero_cases("mu"))
  cases[2L, c("term", "omitted", "omitted_factor")] <- list("g:h", "h", TRUE)

  note <- .refzero_build("brma", mods = ~ g + g:x + g:h)
  .expect_refzero_note(note, cases, paste0(
    "In 'mods', 'g:x' codes 'g' by treatment contrasts and the formula has no ",
    "term 'x', so the 'x' coefficient of the reference level 'a' is fixed at ",
    "zero; 'g:h' codes 'g' by treatment contrasts and the formula has no term ",
    "'h', so the 'h' coefficients of the reference level 'a' are fixed at zero. ",
    "Add 'x' and 'h' to 'mods' or give 'g:x' and 'g:h' independent priors in ",
    "'prior_mods' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference level is fixed at zero."
  ), "two cases")
  expect_length(.refzero_build("brma", mods = ~ g + x + h + g:x + g:h)[["notes"]], 0L)
  expect_length(.refzero_build("brma", mods = ~ g + g:x + g:h, prior_mods = list(
    "g:x" = .refzero_independent(), "g:h" = .refzero_independent()
  ))[["notes"]], 0L)
})


test_that("the terms to add are every lower-order term needed, so that applying them leaves no case", {

  # 'g:h:x' without 'h:x' and 'g:x': adding those two alone leaves 'h:x' and
  # 'g:x' without 'x', so the note names 'x' as well
  three_way <- function(block = NA_character_) {
    cases <- rbind(.refzero_cases("mu", block), .refzero_cases("mu", block))
    cases[["term"]]           <- "g:h:x"
    cases[["factor"]]         <- c("g", "h")
    cases[["reference"]]      <- c("a", "u")
    cases[["omitted"]]        <- c("h:x", "g:x")
    cases[["omitted_factor"]] <- TRUE
    cases
  }
  sentences <- function(holder, zero) {
    paste0(
      "'g:h:x' codes 'g' by treatment contrasts and ", holder, " has no term ",
      "'h:x', so the 'h:x' coefficients of the reference level 'a' ", zero, "; ",
      "'g:h:x' codes 'h' by treatment contrasts and ", holder, " has no term ",
      "'g:x', so the 'g:x' coefficients of the reference level 'u' ", zero, ". "
    )
  }
  levels_x <- c("ga:hu:x", "gb:hu:x", "gc:hu:x", "ga:hv:x", "gb:hv:x", "gc:hv:x", "ga:hw:x", "gb:hw:x", "gc:hw:x")
  added_columns <- c(
    "(Intercept)", "gb", "gc", "hv", "hw", "x", "gb:hv", "gc:hv", "gb:hw", "gc:hw",
    "hv:x", "hw:x", "gb:x", "gc:x", "gb:hv:x", "gc:hv:x", "gb:hw:x", "gc:hw:x"
  )

  fixed <- .refzero_build("brma", mods = ~ g + h + g:h + g:h:x)
  .expect_refzero_note(fixed, three_way(), paste0(
    "In 'mods', ", sentences("the formula", "are fixed at zero"),
    "Add 'h:x', 'g:x' and 'x' to 'mods' or give 'g:h:x' an independent prior ",
    "in 'prior_mods' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference levels is fixed at zero."
  ), "three-way fixed")
  added <- .refzero_build("brma", mods = ~ g + h + g:h + g:h:x + h:x + g:x + x)
  expect_length(added[["notes"]], 0L)
  expect_identical(.refzero_columns(added[["value"]])[["fixed"]], added_columns)
  independent <- .refzero_build("brma", mods = ~ g + h + g:h + g:h:x, prior_mods = list("g:h:x" = .refzero_independent()))
  expect_length(independent[["notes"]], 0L)
  expect_identical(
    .refzero_columns(independent[["value"]])[["fixed"]],
    c("(Intercept)", "gb", "gc", "hv", "hw", "gb:hv", "gc:hv", "gb:hw", "gc:hw", levels_x)
  )

  random <- .refzero_build("brma.mv", mods = ~ x, random = ~ us(1 + g + h + g:h + g:h:x | id))
  .expect_refzero_note(random, three_way("id"), paste0(
    "In random-effect block 'id', ", sentences("the block", "have no random effect"),
    "Add 'h:x', 'g:x' and 'x' to the block, or use prior_heterogeneity = ",
    "prior_random(id = random_block(contrasts = c(g = \"independent\", h = ",
    "\"independent\"))), so that the reference levels have random effects."
  ), "three-way block")
  added <- .refzero_build("brma.mv", mods = ~ x, random = ~ us(1 + g + h + g:h + g:h:x + h:x + g:x + x | id))
  expect_length(added[["notes"]], 0L)
  expect_identical(.refzero_columns(added[["value"]])[["block"]], added_columns)

  # 'h:x' is in the formula, so 'g' has no case; adding 'g:x' still needs 'x'
  partial <- .refzero_build("brma", mods = ~ g + h + g:h + h:x + g:h:x)
  cases   <- three_way()[c(2L, 2L), ]
  cases[1L, c("term", "omitted", "omitted_factor")] <- list("h:x", "x", FALSE)
  rownames(cases) <- NULL
  .expect_refzero_note(partial, cases, paste0(
    "In 'mods', 'h:x' codes 'h' by treatment contrasts and the formula has no ",
    "term 'x', so the 'x' coefficient of the reference level 'u' is fixed at ",
    "zero; 'g:h:x' codes 'h' by treatment contrasts and the formula has no term ",
    "'g:x', so the 'g:x' coefficients of the reference level 'u' are fixed at ",
    "zero. Add 'x' and 'g:x' to 'mods' or give 'h:x' and 'g:h:x' independent ",
    "priors in 'prior_mods' (prior_factor(..., contrast = \"independent\")), so ",
    "that no coefficient of the reference level is fixed at zero."
  ), "partial")
  expect_length(.refzero_build("brma", mods = ~ g + h + g:h + h:x + g:h:x + g:x + x)[["notes"]], 0L)

  # moderators of a 'yi' formula are named as such
  dat <- .refzero_data()
  yi  <- .refzero_catch(brma(
    yi = yi ~ g + g:x, sei = sei, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE
  ))
  .expect_refzero_note(yi, .refzero_cases("mu"), paste0(
    "In the 'yi' formula, 'g:x' codes 'g' by treatment contrasts and the formula ",
    "has no term 'x', so the 'x' coefficient of the reference level 'a' is fixed ",
    "at zero. Add 'x' to the 'yi' formula or give 'g:x' an independent prior in ",
    "'prior_mods' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference level is fixed at zero."
  ), "yi formula")
  expect_length(.refzero_catch(brma(
    yi = yi ~ g + x + g:x, sei = sei, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE
  ))[["notes"]], 0L)
})


test_that("the printed prior_random() call parses and removes the note, also for a block named 'if'", {

  note <- .refzero_build("brma.mv", mods = ~ x, random = list("if" = ~ us(1 + g:x | id)))
  .expect_refzero_note(note, .refzero_cases("mu", block = "if"), paste0(
    "In random-effect block 'if', 'g:x' codes 'g' by treatment contrasts and the ",
    "block has no term 'x', so the 'x' coefficient of the reference level 'a' ",
    "has no random effect. Add 'x' to the block, or use prior_heterogeneity = ",
    "prior_random(`if` = random_block(contrasts = c(g = \"independent\"))), so ",
    "that the reference level has a random effect."
  ), "block 'if'")

  # the printed call, evaluated as the remedy
  printed <- sub(
    ", so that .*$", "",
    sub("^.*or use prior_heterogeneity = ", "", conditionMessage(note[["notes"]][[1L]]))
  )
  remedy <- eval(parse(text = printed)[[1L]])
  fixed  <- .refzero_build(
    "brma.mv", mods = ~ x, random = list("if" = ~ us(1 + g:x | id)), prior_heterogeneity = remedy
  )
  expect_length(fixed[["notes"]], 0L)
  expect_identical(.refzero_columns(fixed[["value"]])[["block"]], c("(Intercept)", "ga:x", "gb:x", "gc:x"))
})


test_that("a paragraph with several reference levels names them in the plural", {

  # 'g:h' without 'g' and 'h' fixes (gives no random effect to) the
  # coefficients of the reference levels of both factors
  cases <- function(block = NA_character_) {
    cases <- rbind(.refzero_cases("mu", block), .refzero_cases("mu", block))
    cases[["term"]]           <- "g:h"
    cases[["factor"]]         <- c("g", "h")
    cases[["reference"]]      <- c("a", "u")
    cases[["omitted"]]        <- c("h", "g")
    cases[["omitted_factor"]] <- TRUE
    cases
  }
  sentences <- function(holder, zero) {
    paste0(
      "'g:h' codes 'g' by treatment contrasts and ", holder, " has no term 'h', ",
      "so the 'h' coefficients of the reference level 'a' ", zero, "; 'g:h' ",
      "codes 'h' by treatment contrasts and ", holder, " has no term 'g', so the ",
      "'g' coefficients of the reference level 'u' ", zero, ". "
    )
  }

  fixed <- .refzero_build("brma", mods = ~ g:h)
  .expect_refzero_note(fixed, cases(), paste0(
    "In 'mods', ", sentences("the formula", "are fixed at zero"),
    "Add 'h' and 'g' to 'mods' or give 'g:h' an independent prior in ",
    "'prior_mods' (prior_factor(..., contrast = \"independent\")), so that no ",
    "coefficient of the reference levels is fixed at zero."
  ), "fixed")
  expect_length(.refzero_build("brma", mods = ~ g:h + h + g)[["notes"]], 0L)

  random <- .refzero_build("brma.mv", mods = ~ x, random = ~ us(1 + g:h | id))
  .expect_refzero_note(random, cases("id"), paste0(
    "In random-effect block 'id', ", sentences("the block", "have no random effect"),
    "Add 'h' and 'g' to the block, or use prior_heterogeneity = ",
    "prior_random(id = random_block(contrasts = c(g = \"independent\", h = ",
    "\"independent\"))), so that the reference levels have random effects."
  ), "block")
  expect_length(.refzero_build("brma.mv", mods = ~ x, random = ~ us(1 + g:h + h + g | id))[["notes"]], 0L)
})


test_that("a formula argument with a coding attribute other than \"declared\" is refused in every constructor family", {

  coded   <- .refzero_with_coding
  refusal <- function(constructor, ...) {
    tryCatch(.refzero_build(constructor, ...), RoBMA_formula_coding = identity)
  }
  expect_refusal <- function(condition, argument, info) {
    expect_identical(
      class(condition), c("RoBMA_formula_coding", "RoBMA_data_error", "error", "condition"),
      info = info
    )
    expect_identical(condition[["argument"]], argument, info = info)
  }
  message_of <- function(argument, value) {
    paste0(
      "The '", argument, "' formula has the attribute \"coding\" = ", value,
      ". RoBMA sets the coding of every formula of a call with the argument ",
      "'formula_parsing': remove the attribute and use formula_parsing = \"R\" ",
      "for R's coding (the design of stats::model.matrix()) of all formulas of ",
      "the call."
    )
  }

  for (constructor in names(.refzero_families)) {
    info  <- constructor
    mv    <- .refzero_families[[constructor]] == "mv"
    extra <- if (mv) {
      list(random = ~ 1 | id)
    } else if (constructor %in% c("BMA", "RoBMA", "BMA.glmm")) {
      list(prior_heterogeneity_null = NULL)
    }

    mods <- do.call(refusal, c(list(constructor, mods = coded(~ g + g:x)), extra))
    expect_refusal(mods, "mods", info)
    expect_identical(conditionMessage(mods), message_of("mods", "\"R\""), info = info)

    if (mv) {
      scale <- refusal(constructor, mods = ~ x, random = ~ 1 | id, scale = list(id = coded(~ g + g:x)))
      expect_refusal(scale, "scale$id", info)
      expect_identical(conditionMessage(scale), message_of("scale$id", "\"R\""), info = info)
      expect_refusal(refusal(constructor, mods = ~ x, random = coded(~ us(1 + g:x | id))), "random", info)
      random <- refusal(constructor, mods = ~ x, random = list(id = coded(~ us(1 + g:x | id))))
      expect_refusal(random, "random$id", info)
      expect_identical(conditionMessage(random), message_of("random$id", "\"R\""), info = info)
    } else {
      expect_refusal(do.call(refusal, c(list(constructor, mods = ~ x, scale = coded(~ g + g:x)), extra)), "scale", info)
    }

    # the attribute "declared" changes nothing
    declared <- do.call(.refzero_build, c(list(constructor, mods = coded(~ g + g:x, "declared")), extra))
    .expect_refzero_note(declared, .refzero_cases("mu"), .refzero_text[["mods"]], info)
    expect_identical(.refzero_columns(declared[["value"]])[["fixed"]], c("(Intercept)", "gb", "gc", "gb:x", "gc:x"), info = info)
  }

  # the other forms of the formula arguments
  dat <- .refzero_data()
  yi  <- tryCatch(brma(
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
  expect_identical(conditionMessage(invalid), message_of("mods", "TRUE"))

  declared <- .refzero_build(
    "brma.mv", mods = ~ x, random = list(id = coded(~ us(1 + g:x | id), "declared")),
    scale = list(id = coded(~ g + g:x, "declared"))
  )
  .expect_refzero_note(
    declared, rbind(.refzero_cases("log_tau_id"), .refzero_cases("mu", block = "id")),
    c(.refzero_text[["scale_component"]], .refzero_text[["random"]]), "declared random and scale"
  )
})


test_that("a construction collects only its own cases, whatever runs inside it", {

  # prior arguments are evaluated lazily inside the construction, and calling
  # handlers run where a condition is signalled: another construction there
  # gives its own note, and recompiling an existing object stays quiet
  dat   <- .refzero_data()
  cases <- function(parameter, term, factor, reference) {
    case <- .refzero_cases(parameter)
    case[c("term", "factor", "reference")] <- list(term, factor, reference)
    case
  }
  h_x   <- function(parameter) cases(parameter, "h:x", "h", "u")
  inner <- function(...) {
    brma(
      yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
      prior_unit_information_sd = 1, only_priors = TRUE, ...
    )
  }
  expect_notes <- function(result, expected, info) {
    expect_s3_class(result[["value"]], "brma")
    expect_length(result[["notes"]], length(expected))
    for (i in seq_along(expected)) {
      expect_s3_class(result[["notes"]][[i]], "RoBMA_formula_reference_zero")
      expect_identical(result[["notes"]][[i]][["cases"]], expected[[i]], info = info)
    }
  }

  # a constructor in another constructor's prior expression: one note each,
  # the inner one first, each with its own cases
  nested <- .refzero_catch(brma(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, mods = ~ g + g:x,
    prior_effect = {
      inner(mods = ~ h + h:x)
      prior("normal", list(0, 1))
    }
  ))
  expect_notes(nested, list(h_x("mu"), .refzero_cases("mu")), "nested, both with cases")
  expect_identical(
    conditionMessage(nested[["notes"]][[2L]]),
    paste0(.refzero_text[["mods"]], "\n", .refzero_parsing_remedy, "\n")
  )
  nested <- .refzero_catch(brma(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, mods = ~ g * x,
    prior_effect = {
      inner(scale = ~ h + h:x)
      prior("normal", list(0, 1))
    }
  ))
  expect_notes(nested, list(h_x("log_tau")), "nested, inner scale case only")
  nested <- .refzero_catch(brma(
    yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, mods = ~ g + g:x,
    prior_effect = {
      suppressMessages(inner(scale = ~ h + h:x))
      prior("normal", list(0, 1))
    }
  ))
  expect_notes(nested, list(.refzero_cases("mu")), "nested, inner suppressed")

  # an existing object recompiled in a prior expression, with a case of a
  # parameter that the outer model shares ('mu') or does not have ('log_tau')
  on_mods  <- suppressMessages(inner(mods = ~ h + h:x))
  on_scale <- suppressMessages(inner(mods = ~ x, scale = ~ h + h:x))
  existing_objects <- list(mods = on_mods, scale = on_scale)
  for (existing_case in names(existing_objects)) {
    existing <- existing_objects[[existing_case]]
    for (outer_mods in list(~ g * x, ~ g + g:x)) {
      info     <- paste(existing_case, deparse(outer_mods))
      expected <- if (identical(outer_mods, ~ g + g:x)) list(.refzero_cases("mu")) else list()
      recompiled <- .refzero_catch(brma(
        yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
        prior_unit_information_sd = 1, only_priors = TRUE, mods = outer_mods,
        prior_effect = {
          utils::capture.output(print_prior(existing))
          plot_prior(existing, plot_type = "ggplot")
          prior("normal", list(0, 1))
        }
      ))
      expect_notes(recompiled, expected, info)
    }
  }

  # an existing object recompiled by a calling handler that runs during the
  # construction (here on the warning about the dropped spike(0) null of the
  # heterogeneity under a scale formula)
  inside  <- FALSE
  handled <- .refzero_catch(withCallingHandlers(
    BMA(
      yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
      prior_unit_information_sd = 1, only_priors = TRUE,
      set_contrast_factor_predictors = "treatment", mods = ~ x, scale = ~ g + g:x
    ),
    warning = function(condition) {
      # the prior stage runs while the construction's collection is open
      inside <<- inside || any(vapply(sys.calls(), function(call) {
        identical(call[[1L]], quote(.check_and_list_priors.RoBMA))
      }, logical(1)))
      utils::capture.output(print_prior(on_mods))
      invokeRestart("muffleWarning")
    }
  ))
  expect_true(inside)
  expect_s3_class(handled[["value"]], "BMA.norm")
  expect_length(handled[["notes"]], 1L)
  expect_identical(handled[["notes"]][[1L]][["cases"]], .refzero_cases("log_tau"))

  # the built object carries no collection, and an open collection does not
  # change the identity of a marginal likelihood stored during the construction
  object <- nested[["value"]]
  expect_null(attr(object[["data"]], "formula_reference_zero_collection", exact = TRUE))
  expect_identical(.marglik_identity(.open_formula_reference_zero_note(object)), .marglik_identity(object))
})


test_that("the note is suppressed by its classes, not by 'silent', and later calls on the object are quiet", {

  dat  <- .refzero_data()
  call <- function(...) {
    brma.mv(
      yi = dat[["yi"]], V = dat[["sei"]]^2, data = dat, measure = "GEN",
      mods = ~ g + g:x, random = ~ us(1 + g:x | id),
      prior_unit_information_sd = 1, only_priors = TRUE, ...
    )
  }
  messages <- function(expr) {
    caught <- list()
    withCallingHandlers(expr, message = function(condition) {
      caught[[length(caught) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    })
    caught
  }

  expect_length(messages(suppressMessages(call(), classes = "BayesTools_formula_reference_zero")), 0L)
  expect_length(messages(suppressMessages(call(), classes = "RoBMA_formula_reference_zero")), 0L)
  # 'silent' governs fitting output, not construction messages
  silent <- messages(call(silent = TRUE))
  expect_length(silent, 1L)
  expect_s3_class(silent[[1L]], "RoBMA_formula_reference_zero")

  object <- suppressMessages(call(), classes = "RoBMA_formula_reference_zero")
  expect_length(messages(utils::capture.output(print(object))), 0L)
  expect_length(messages(utils::capture.output(print(summary(object)))), 0L)
  expect_length(messages(utils::capture.output(print_prior(object))), 0L)
  expect_length(messages(plot_prior(object, plot_type = "ggplot")), 0L)
})
