# Resolve the six public constructors to a common request. Only data arguments
# are evaluated with columns visible. No caller environment is saved in a fit.
.invalid <- function(message) stop(errorCondition(message, class = "RoBMA_input_error", call = NULL))
.unsupported <- function(operation) {
  stop(errorCondition(paste0(operation, " is unavailable in this rewrite build."),
                      class = "RoBMA_unavailable", call = NULL))
}
.no_dots <- function(...) {
  if (...length()) .unsupported(paste("Additional arguments", paste(names(list(...)), collapse = ", ")))
}
.positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
.flag <- function(x, name) {
  if (!isTRUE(x) && !isFALSE(x)) .invalid(paste("Supply TRUE or FALSE for", name))
  x
}
set_convergence_checks <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL,
                                   max_SD_error = NULL, check_indicators = FALSE, monitor = NULL,
                                   allow_not_assessable = FALSE) {
  for (value in list(max_Rhat, min_ESS, max_error, max_SD_error)) {
    if (!is.null(value) && !.positive(value)) .invalid("Use a positive convergence threshold or NULL.")
  }
  list(max_Rhat = max_Rhat, min_ESS = min_ESS, max_error = max_error, max_SD_error = max_SD_error,
       check_indicators = .flag(check_indicators, "check_indicators"), monitor = monitor,
       allow_not_assessable = .flag(allow_not_assessable, "allow_not_assessable"))
}

.unit_sd <- function(measure, supplied, se, ni) {
  if (!is.null(supplied)) {
    if (!.positive(supplied)) .invalid("Supply a finite positive unit information SD.")
    return(supplied)
  }
  if (measure == "SMD") return(sqrt(2))
  if (measure == "ZCOR") return(1)
  if (measure %in% c("OR", "RR", "IRR", "HR")) return(2)
  if (is.null(ni)) return(NULL)
  sqrt(sum(ni) / sum(se^-2))
}

.resolve <- function(kind, call, env) {
  args <- as.list(call)[-1L]
  if (anyDuplicated(names(args)) || any(!nzchar(names(args)))) .invalid("Name each additional argument once.")
  get_arg <- function(key, default = NULL) if (key %in% names(args)) eval(args[[key]], env) else default
  data <- get_arg("data", data.frame())
  if (is.null(data)) data <- data.frame()
  if (!is.data.frame(data)) .invalid("Supply a data frame.")
  column <- function(key, default = NULL) {
    if (key %in% names(args)) eval(args[[key]], data, env) else default
  }
  disabled <- c("scale", "cluster", "weights", "prior_scale", "prior_scale_null",
                "prior_heterogeneity_allocation", "prior_heterogeneity_allocation_null",
                "prior_informed_field", "prior_informed_subfield", "autofit_control")
  if ("selection" %in% names(args) && !identical(get_arg("selection"), selection_model())) {
    .unsupported("A dependent selection model")
  }
  if ("selection_control" %in% names(args) &&
      !identical(get_arg("selection_control"), set_selection_likelihood_control())) {
    .unsupported("Custom grouped integration controls")
  }
  keys <- setdiff(names(formals(get(kind, mode = "function"))), "...")
  unavailable <- union(intersect(names(args), disabled), setdiff(names(args), keys))
  if (length(unavailable)) .unsupported(paste(unavailable, collapse = ", "))
  for (key in c("parallel", "autofit")) if (.flag(get_arg(key, FALSE), key)) .unsupported(key)
  if (!identical(get_arg("formula_parsing", "declared"), "declared")) .unsupported("Alternate formula parsing")
  measure <- get_arg("measure")
  if (!is.character(measure) || length(measure) != 1L ||
      !measure %in% c("GEN","SMD","ZCOR","RR","OR","IRR","HR","RD")) {
    .invalid("Supply a supported effect measure.")
  }
  y <- column("yi")
  if (!is.numeric(y) || !is.null(dim(y)) || !length(y)) .invalid("Supply numeric effect sizes.")
  n <- length(y)
  if (!ncol(data)) data <- data.frame(row.names = seq_len(n))
  if (nrow(data) != n) .invalid("The data and response lengths differ.")
  if (sum(c("sei", "vi") %in% names(args)) != 1L) .invalid("Supply exactly one of sei and vi.")
  variance <- "vi" %in% names(args)
  se <- column(if (variance) "vi" else "sei")
  ni <- column("ni")
  exempt <- column("bias_exempt", rep(FALSE, n))
  slab <- column("slab", as.character(seq_len(n)))
  for (x in list(se, ni, exempt, slab)) {
    if (!is.null(x) && (!is.null(dim(x)) || length(x) != n)) .invalid("Each data column needs one value per study.")
  }
  use <- column("subset", rep(TRUE, n))
  if (!is.logical(use) || anyNA(use) || length(use) != n || !any(use)) .invalid("Supply a nonempty logical subset.")
  y <- as.numeric(y[use])
  data <- droplevels(data[use, , drop = FALSE])
  se <- se[use]
  if (!is.numeric(se) || any(!is.finite(y) | !is.finite(se) | se <= 0)) .invalid("Use finite effects and positive sampling errors.")
  if (variance) se <- sqrt(se)
  if (!is.null(ni)) {
    ni <- ni[use]
    if (!is.numeric(ni) || any(!is.finite(ni) | ni <= 0)) .invalid("Use positive sample sizes.")
  }
  unit <- .unit_sd(measure, get_arg("prior_unit_information_sd"), se, ni)
  multiplier <- get_arg("rescale_priors", 1)
  if (!.positive(multiplier)) .invalid("Use a positive rescale_priors.")
  averaged <- kind %in% c("BMA", "RoBMA")
  contrast <- get_arg("set_contrast_factor_predictors", if (averaged) "meandif" else "treatment")
  formula <- get_arg("mods", ~ 1)
  if (!inherits(formula, "formula")) .invalid("Supply mods as a one-sided formula.")
  variables <- all.vars(formula)
  for (nm in setdiff(variables, names(data))) {
    value <- get0(nm, envir = env, inherits = TRUE)
    if (is.null(value) || length(value) != n) .invalid(paste("Unknown moderator", nm))
    data[[nm]] <- value[use]
  }
  design <- bt_design(formula, data, scale = get_arg("standardize_continuous_predictors", TRUE),
                      contrast = contrast)
  if (!"intercept" %in% design$terms) .unsupported("A location model without an intercept")
  reserved <- intersect(design$variables, c("bias", "effect", "mu", "mu_intercept", "heterogeneity",
                                           "tau", "PET", "PEESE", "omega", "bias_indicator"))
  if (length(reserved)) .invalid(paste("Rename reserved moderator names:", paste(reserved, collapse = ", ")))
  group <- c(design$terms, "tau")
  ids <- c(design$ids, "tau")
  moderator <- get_arg("prior_mods")
  mod_null <- get_arg("prior_mods_null")
  resolve_term <- function(x, key, default) {
    if (is.null(x)) return(default)
    if (inherits(x, "bt_law")) return(x)
    if (!is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% setdiff(group, c("intercept","tau")))) .invalid("Unknown moderator prior name.")
    if (key %in% names(x)) x[[key]] else default
  }
  default <- function(term) {
    if (is.null(unit)) .invalid("Supply ni or prior_unit_information_sd to set default priors.")
    sd <- unit * if (term == "intercept") .5 else .25
    if (term == "tau") prior("normal", list(0, sd), list(0, Inf)) else prior("normal", list(0, sd))
  }
  choose <- function(key, null = FALSE) {
    suffix <- if (null) "_null" else ""
    natural <- function() if (null) prior("point", list(0)) else default(key)
    law <- if (key == "tau") get_arg(paste0("prior_heterogeneity", suffix), natural()) else
      if (key == "intercept") get_arg(paste0("prior_effect", suffix), natural()) else
        resolve_term(if (null) mod_null else moderator, key, natural())
    if (is.null(law) && null) return(NULL)
    if (!inherits(law, "bt_law")) .invalid(paste("Expected a prior for", key))
    if (key == "tau" && law$lower < 0) .invalid("Heterogeneity needs a nonnegative prior.")
    if (!is.null(attr(law, "multiply_by"))) .unsupported("Stochastic prior modifiers")
    if (multiplier != 1 && law$distribution != "point") {
      field <- switch(law$distribution, normal = "sd", t = , cauchy = , invgamma = "scale",
                      .unsupported(paste("Rescaling", law$distribution)))
      law$parameters[[field]] <- law$parameters[[field]] * multiplier
    }
    law
  }
  priors <- setNames(lapply(group, choose), ids)
  nulls <- if (averaged) Filter(Negate(is.null), setNames(lapply(group, choose, null = TRUE), ids)) else list()
  if (is.null(unit) && kind %in% c("bPEESE", "RoBMA") && !"prior_bias" %in% names(args)) {
    .invalid("Supply ni or prior_unit_information_sd to set the default PEESE scale.")
  }
  bias_null <- if (kind == "RoBMA") .branches(get_arg("prior_bias_null", prior_none())) else list()
  branches <- switch(kind,
    bPET = .branches(get_arg("prior_bias", prior_PET("cauchy", list(0, 1)))),
    bPEESE = .branches(get_arg("prior_bias", prior_PEESE("cauchy", list(0, 5 * sqrt(2) / unit)))),
    bselmodel = .branches(get_arg("prior_bias", prior_weightfunction(steps = get_arg("steps", .025)))),
    RoBMA = c(bias_null,
              .branches(get_arg("prior_bias", .psma(unit, get_arg("model_type", "PSMA"))))),
    list()
  )
  if (kind %in% c("bPET","bPEESE","bselmodel") &&
      (length(branches) != 1L || branches[[1L]]$kind != switch(kind, bPET = "PET", bPEESE = "PEESE", bselmodel = "selection"))) {
    .invalid("The prior must match the specified bias model.")
  }
  if (kind == "RoBMA" && !length(branches)) .invalid("RoBMA needs at least one declared branch.")
  bias <- .bias_plan(branches, y, se, get_arg("effect_direction", "detect"), exempt[use],
                     alternative = seq_along(branches) > length(bias_null))
  controls <- list(chains = get_arg("chains", 3L), sample = get_arg("sample", 5000L),
                   burnin = get_arg("burnin", 2000L), adapt = get_arg("adapt", 500L),
                   thin = get_arg("thin", 1L), seed = get_arg("seed"), silent = get_arg("silent", TRUE))
  list(y = y, se = as.numeric(se), measure = measure, slab = slab[use], design = design,
       group = group, priors = priors, nulls = nulls, bias = bias, kind = kind,
       averaged = averaged, has_mods = length(variables) > 0L,
       checks = get_arg("convergence_checks", set_convergence_checks()), controls = controls)
}
