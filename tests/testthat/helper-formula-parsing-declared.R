# Prior-only objects of the declared coding (the default formula_parsing)
# whose priors and compiled designs are compared with a reference built
# before formula_parsing existed (fixtures/formula-parsing-declared-reference.rds,
# test-00-formula-parsing.R). The reference was built from RoBMA 74931b0cb with
# BayesTools 0.5.0.9015 by loading that tree and sourcing this file:
#   pkgload::load_all(<74931b0cb tree>, compile = FALSE, helpers = FALSE)
#   source("tests/testthat/helper-formula-parsing-declared.R")
#   saveRDS(.fp_declared_reference(), "tests/testthat/fixtures/formula-parsing-declared-reference.rds")
# The calls use no argument that tree lacks. Rebuild it only when a change of
# the declared coding is intended.

.fp_declared_reference_data <- function() {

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

# The calls: a constructor and its formula and prior arguments.
.fp_declared_reference_calls <- function() {

  independent <- list("g:x" = BayesTools::prior_factor("normal", list(0, 1), contrast = "independent"))
  treatment   <- list("g:x" = BayesTools::prior_factor("normal", list(0, 1), contrast = "treatment"))
  calls <- list()
  for (constructor in c("brma", "bselmodel", "BMA", "RoBMA", "brma.glmm", "BMA.glmm", "brma.mv", "RoBMA.mv")) {
    mv <- constructor %in% c("brma.mv", "RoBMA.mv")
    random <- if (mv) list(random = ~ 1 | id)
    calls[[paste(constructor, "g + g:x")]]  <- list(constructor, c(list(mods = ~ g + g:x), random))
    calls[[paste(constructor, "0 + g")]]    <- list(constructor, c(list(mods = ~ 0 + g), random))
    calls[[paste(constructor, "g:h")]]      <- list(constructor, c(list(mods = ~ g:h), random))
    calls[[paste(constructor, "0 + g * x")]] <- list(constructor, c(list(mods = ~ 0 + g * x), random))
    calls[[paste(constructor, "independent g:x")]] <- list(
      constructor, c(list(mods = ~ g + g:x, prior_mods = independent), random))
  }
  calls[["brma treatment g:x"]] <- list("brma", list(mods = ~ g + g:x, prior_mods = treatment))
  calls[["brma scale g + g:x"]] <- list("brma", list(mods = ~ x, scale = ~ g + g:x))
  calls[["brma.mv scale list"]] <- list("brma.mv", list(mods = ~ x, random = ~ 1 | id, scale = list(id = ~ h + h:x)))
  calls[["brma.mv us block"]]   <- list("brma.mv", list(mods = ~ x, random = ~ us(1 + g:x | id)))
  calls[["brma.mv diag block"]] <- list("brma.mv", list(mods = ~ g, random = ~ diag(0 + g | id)))

  calls
}

# The prior-only object of a call, without its reference-zero note.
.fp_declared_reference_object <- function(call, ...) {

  dat  <- .fp_declared_reference_data()
  glmm <- call[[1L]] %in% c("brma.glmm", "BMA.glmm")
  mv   <- call[[1L]] %in% c("brma.mv", "RoBMA.mv")
  args <- c(
    if (glmm) {
      list(ai = dat[["ai"]], bi = dat[["bi"]], ci = dat[["ci"]], di = dat[["di"]])
    } else if (mv) {
      list(yi = dat[["yi"]], V = dat[["sei"]]^2, prior_unit_information_sd = 1)
    } else {
      list(yi = dat[["yi"]], sei = dat[["sei"]], prior_unit_information_sd = 1)
    },
    list(data = dat, measure = if (glmm) "OR" else "GEN", only_priors = TRUE),
    call[[2L]],
    list(...)
  )

  suppressMessages(
    do.call(call[[1L]], args),
    classes = "BayesTools_formula_reference_zero"
  )
}

# The priors and the compiled fixed, scale and random designs of an object.
.fp_declared_reference_summary <- function(object) {

  parameters <- c(
    if (isTRUE(attr(object[["data"]], "mods")) || isTRUE(attr(object[["data"]], "random"))) "mu",
    vapply(.data_scale_component_specs(object[["data"]]), `[[`, character(1), "parameter")
  )
  designs <- lapply(stats::setNames(nm = parameters), function(parameter) {
    design <- .object_bayestools_formula(
      object, parameter, .fitted_formula_source(parameter, object[["data"]])
    )[["formula_design"]]
    list(
      raw_column_names = design[["raw_column_names"]],
      model_matrix     = unname(as.matrix(design[["model_matrix"]])),
      assign           = design[["assign"]],
      factor_codes     = design[["factor_codes"]],
      random_effects   = lapply(design[["random_effects"]], function(term) {
        list(raw_column_names = term[["raw_column_names"]],
             model_matrix     = unname(as.matrix(term[["model_matrix"]])))
      })
    )
  })

  list(priors = object[["priors"]], designs = designs)
}

# The summaries of all calls ('...' is added to every call).
.fp_declared_reference <- function(...) {

  lapply(.fp_declared_reference_calls(), function(call) {
    .fp_declared_reference_summary(.fp_declared_reference_object(call, ...))
  })
}
