# Resolve the public constructors to a common request. Only data arguments
# are evaluated with columns visible. No caller environment is saved in a fit.
.invalid <- function(message) stop(errorCondition(message, class = c("RoBMA_input_error", "RoBMA_error"), call = NULL))
.unsupported <- function(operation, remedy = NULL) {
  stop(errorCondition(paste(c(paste0(operation, " is not supported."), remedy), collapse = " "),
                      class = c("RoBMA_unavailable", "RoBMA_error"), call = NULL))
}
# The column named by `study`, `data$study`, `data[["study"]]` or `data[, "study"]`.
.column_name <- function(expr) {
  if (is.name(expr)) return(as.character(expr))
  if (!is.call(expr) || !is.name(expr[[1L]]) || !as.character(expr[[1L]]) %in% c("$", "[[", "[")) return(NULL)
  column <- expr[[length(expr)]]
  if (is.character(column) || identical(expr[[1L]], as.name("$"))) as.character(column)
}
.numeric_error <- function(message, class = "RoBMA_numeric_error") {
  stop(errorCondition(message, class = unique(c(class, "RoBMA_numeric_error", "RoBMA_error")), call = NULL))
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
  c(.limits(BayesTools::bt_convergence_checks(max_Rhat, min_ESS, max_error, max_SD_error)),
    list(check_indicators = .flag(check_indicators, "check_indicators"), monitor = monitor,
         allow_not_assessable = .flag(allow_not_assessable, "allow_not_assessable")))
}

.limits <- function(settings) tryCatch(settings, bt_engine_control_error = function(e) .invalid(conditionMessage(e)))

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Unit information for prior scales
#'
#' Chooses the scale used to calibrate default effect and heterogeneity priors.
#'
#' @section Model and estimand of the unit information SD:
#' Use the reference SD \eqn{U} of one information unit on the fitted
#' effect scale. A supplied positive value takes precedence. The declared
#' reference values are \eqn{\sqrt{2}} for SMD, one for Fisher Z and
#' two for log OR, RR, IRR and HR.
#'
#' @section Derivation:
#' 1. For a common unit variance \eqn{U^2}, row variance
#'    \eqn{U^2/n_i} supplies precision \eqn{n_i/U^2}. Equating total
#'    marginal precisions gives the calibration of Röver et al. (2021,
#'    equation 6) for measures without a fixed reference.
#' \deqn{U=\sqrt{\frac{\sum_i n_i}{\sum_i \mathrm{se}_i^{-2}}}.}
#' 2. Pass retained `se` and complete `ni` to `estimate_unit_information_sd()`.
#'    Without complete sizes leave the scale unspecified.
#'
#' @section What must not change:
#' This prior calibration uses marginal standard errors even with known
#' dependence. The likelihood still uses the full sampling covariance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.unit_sd <- function(measure, supplied, se, ni) {
  if (!is.null(supplied)) {
    if (!.positive(supplied)) .invalid("Supply a finite positive unit information SD.")
    return(supplied)
  }
  if (measure == "SMD") return(sqrt(2))
  if (measure == "ZCOR") return(1)
  if (measure %in% c("OR", "RR", "IRR", "HR")) return(2)
  if (is.null(ni) || anyNA(ni)) return(NULL)
  estimate_unit_information_sd(se,ni)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Analysis model and default priors
#'
#' Resolves the priors and sampling model on the rows retained for analysis.
#'
#' @section Model and estimand of the resolved prior specification:
#' For retained rows the unadjusted location is \eqn{\mu_i=x_i^\top\beta}.
#' Before selection, normal estimates have law \eqn{N(X\beta,V+T)}
#' without bias terms. Sampling errors and random effects are independent
#' with covariances \eqn{V,T}. For paired counts the location is a log odds or log rate
#' contrast. The target is the joint prior specification on the fitted
#' design, including SD intercepts, term inclusion and bias branches.
#'
#' @section Derivation:
#' 1. `.training_frame()` fixes `use` for outcome, design, both axes of
#'    `V` and auxiliary columns. `.fixed_design()` determines coefficient
#'    units. With default options, `unit` \eqn{U} from `.unit_sd()` and
#'    `multiplier` \eqn{c}, the ordinary continuous defaults are
#' \deqn{\beta_0\sim N(0,(cU/2)^2),\quad \beta_j\sim N(0,(cU/4)^2),\quad t\sim N^+(0,(cU/4)^2),\quad b_j\sim N(0,(c/2)^2).}
#' Here \eqn{t} is the heterogeneity SD, \eqn{b_j} a log-SD slope
#' from `.scale_plan()` and \eqn{N^+} doubles the positive normal density.
#' `default` reads the corresponding fractions from `RoBMA.get_option()`.
#' 2. For medicine, pass the subfield (default Cochrane), parameter
#'    and measure to `BayesTools::prior_informed()`. Refuse the psychology
#'    priors of this lookup, van Erp and Oosterwijk, which have the same law
#'    for both parameters. Medical subgroups use the calibrated
#'    centered Student law for effects and inverse gamma for SDs
#'    (half-normal for risk differences). Moderator scales use half
#'    the effect scale by default. For several centered contrasts
#'    of one term, with adjusted Student scale \eqn{s} and degrees
#'    of freedom \eqn{\nu}, pass a shared inverse-chi scale to
#'    `BayesTools::prior_regularized()` for ridge coefficients.
#' \deqn{A=cs\sqrt{\nu/Q},\quad Q\sim\chi^2_\nu,\quad \beta_{\rm term}\mid A\sim N(0,A^2 I).}
#' This gives Student marginals and a rotation-invariant joint law.
#' 3. `choose` resolves explicit priors before defaults. `.scalar_mixture()`
#'    handles lists and `.split_spike()` separates a single-model gate.
#'    Averaging uses separate null laws, ordinarily points at zero.
#'    Disabling the alternative leaves its null in every model.
#' 4. `.mv_plan()` fixes random-effect ownership. A shared coefficient
#'    supplies one prior. Explicit random SD priors keep their units.
#'    Use `.attach_variance()` for a common scale, `.explicit_scale_plan()`
#'    for complete separate declarations and `.component_scale_plan()`
#'    for named scale predictors. `.component_switches()` and `.bind_allocation_gates()`
#'    apply exclusions after allocation.
#' 5. The PET and PEESE offsets use \eqn{\mathrm{se}_i} and
#'    \eqn{\mathrm{se}_i^2}. A change of outcome units cancels in
#'    the PET slope and inverts in the PEESE slope. Relative to SMD,
#'    the default positive Cauchy scales are one and \eqn{5\sqrt{2}/U}.
#'    `.psma()` supplies ensemble alternatives and `.bias_plan()`
#'    normalizes their masses with the null. `.selection_plan()`
#'    assigns the sources retained during selection.
#'
#' @section What must not change:
#' Rescale a prior once. The general multiplier does not change bias
#' mechanisms, point masses or SDs declared in `prior_random()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-model-resolution.R`.
#' @noRd
.resolve <- function(kind, call, env) {
  constructor <- kind
  glmm <- endsWith(kind, ".glmm")
  mv <- endsWith(kind, ".mv")
  kind <- sub("[.](glmm|mv|norm)$", "", kind)
  args <- as.list(call)[-1L]
  if (anyDuplicated(names(args)) || any(!nzchar(names(args)))) .invalid("Name each additional argument once.")
  # Force each supplied argument once, as an ordinary R promise would.
  resolved <- new.env(parent = emptyenv())
  get_arg <- function(key, default = NULL) {
    if (!key %in% names(args)) return(default)
    if (!exists(key, resolved, inherits = FALSE)) assign(key, eval(args[[key]], env), resolved)
    resolved[[key]]
  }
  data <- get_arg("data", data.frame())
  if (is.null(data)) data <- data.frame()
  if (!is.data.frame(data)) .invalid("Supply a data frame.")
  columns <- new.env(parent = emptyenv())
  column <- function(key, default = NULL) {
    if (!key %in% names(args)) return(default)
    if (!exists(key, columns, inherits = FALSE)) assign(key, eval(args[[key]], data, env), columns)
    columns[[key]]
  }
  for (key in c("only_data", "only_priors")) {
    if (key %in% names(args)) .flag(get_arg(key), key)
  }
  selection_model_input <- get_arg("selection", selection_model())
  if (!inherits(selection_model_input, "bt_selection")) .invalid("Supply a selection_model declaration.")
  selection_control <- get_arg("selection_control", set_selection_likelihood_control())
  if (!is.list(selection_control) || !all(names(selection_control) %in% names(formals(set_selection_likelihood_control)))) {
    .invalid("Use set_selection_likelihood_control for integration settings.")
  }
  selection_control <- do.call(set_selection_likelihood_control, selection_control)
  keys <- setdiff(c(names(formals(get(constructor, mode = "function"))), "only_data", "only_priors", "cores"), "...")
  if (mv) keys <- c(keys,"vi","sei")
  unavailable <- setdiff(names(args), keys)
  if (length(unavailable)) .unsupported(paste(unavailable, collapse = ", "))
  parallel <- .flag(get_arg("parallel", FALSE), "parallel")
  autofit <- .flag(get_arg("autofit", FALSE), "autofit")
  parsing <- .formula_choice(get_arg("formula_parsing", "declared"))
  predictor <- function(key) {
    tryCatch(column(key), error = function(e) {
      .invalid(sprintf("Cannot evaluate '%s'. %s", key, conditionMessage(e)))
    })
  }
  mods <- predictor("mods")
  outcome_formula <- NULL
  if (!glmm && "yi" %in% names(args)) {
    outcome <- column("yi")
    if (inherits(outcome, "formula")) {
      .check_formula_source(outcome, "yi", parsing)
      if (length(outcome) != 3L || !is.symbol(outcome[[2L]]) || !is.null(mods)) {
        .invalid("Use a named response in a yi formula and omit mods.")
      }
      outcome_formula <- stats::as.formula(call("~", outcome[[3L]]), env = environment(outcome))
      outcome <- eval(outcome[[2L]], data, env)
    }
    columns$yi <- outcome
  }
  if (mv) .check_formula_source(get_arg("random"), "random", parsing)
  measure <- get_arg("measure", if (glmm) "OR" else if (get_arg("only_data", FALSE)) "GEN")
  if (!is.character(measure) || length(measure) != 1L ||
      !measure %in% c("GEN","SMD","ZCOR","RR","OR","IRR","HR","RD")) {
    .invalid("Supply a supported effect measure.")
  }
  if (glmm) {
    extra <- if (measure == "OR") c("x1i","x2i","t1i","t2i","prior_lograte") else
      c("ai","bi","ci","di","n1i","n2i","prior_baserate")
    if (length(intersect(names(args), extra))) .invalid("Incompatible arm data or prior for the requested measure.")
  }
  response <- if (glmm) column(if (measure=="OR") "ai" else "x1i") else column("yi")
  n <- length(response)
  if (!n || !is.numeric(response) || !is.null(dim(response))) .invalid("Supply a numeric response vector.")
  if (!is.null(outcome_formula)) mods <- outcome_formula
  predictors <- .predictor_inputs(mods, predictor("scale"), n, mv, parsing)
  formula <- predictors$location$formula
  separate <- predictors$separate
  scale_formula <- if (separate) lapply(predictors$scales, "[[", "formula") else
    if (length(predictors$scales)) predictors$scales[[1L]]$formula
  if (is.null(scale_formula) && length(intersect(names(args), c("prior_scale","prior_scale_null")))) {
    .invalid("Specify a scale predictor before assigning scale priors.")
  }
  variables <- all.vars(formula)
  inputs <- if (glmm) .count_inputs(column,n,measure) else .gaussian_inputs(column,n)
  frame <- .training_frame(data, n, .row_selection(column("subset"), n),
                           inputs$missing | is.na(response), predictors,
                           if (mv) get_arg("random"), env)
  scale_data <- if (!separate && length(frame$scales)) frame$scales[[1L]]
  use <- frame$use
  outcome <- if (glmm) .count_data(function(key) inputs$values[[key]][use], measure) else
    .retained_gaussian_rows(response, inputs, use, measure, mv)
  y <- outcome$y
  se <- outcome$se
  counts <- outcome$counts
  V <- outcome$V
  cluster <- column("cluster")
  weights <- column("weights")
  ni <- column("ni")
  exempt <- column("bias_exempt")
  slab <- column("slab")
  for (x in list(ni, exempt, slab, cluster, weights)) {
    if (!is.null(x) && (!is.atomic(x) || !is.null(dim(x)) || length(x) != n)) {
      .invalid("Each data column needs one value per study.")
    }
  }
  if (is.null(exempt)) exempt <- rep(FALSE, n)
  if (!is.logical(exempt) || anyNA(exempt[use])) .invalid("Supply one bias exemption flag per retained row.")
  slab <- if (is.null(slab)) paste("Study", seq_along(y)) else as.character(slab[use])
  if (!is.null(weights)) {
    weights <- .numeric_rows(weights, n, "likelihood powers", positive = TRUE)[use]
    if (any(weights > 1 / .Machine$double.eps)) .invalid("Likelihood powers exceed numeric limits.")
    if (all(weights == 1)) weights <- NULL
  }
  cluster_label <- NULL
  raw_cluster <- cluster[use]
  if (!is.null(cluster)) {
    if (anyNA(cluster)) .invalid("Missing cluster membership.")
    cluster_label <- as.character(raw_cluster)
    .check_labels(unique(raw_cluster), "cluster")
    cluster <- match(raw_cluster, unique(raw_cluster))
  }
  if (!is.null(ni)) {
    if (!is.numeric(ni) || any(!is.na(ni) & ni <= 0)) .invalid("Use positive sample sizes.")
    ni <- ni[use]
    if (any(!is.na(ni) & !is.finite(ni))) .invalid("Use finite sample sizes.")
  }
  data <- frame$data
  averaged <- kind %in% c("BMA", "RoBMA")
  contrast <- get_arg("set_contrast_factor_predictors", if (averaged) "meandif" else "treatment")
  disabled <- function(key) key %in% names(args) && (is.null(get_arg(key)) || identical(get_arg(key), FALSE))
  if (mv && disabled("prior_heterogeneity")) assign("prior_heterogeneity", NULL, resolved)
  unit <- .unit_sd(measure, get_arg("prior_unit_information_sd"), se, ni)
  multiplier <- get_arg("rescale_priors", 1)
  if (!.positive(multiplier)) .invalid("Use a positive rescale_priors.")
  if (!length(variables) && "prior_mods_null" %in% names(args)) {
    .invalid("Specify moderators before assigning their null priors.")
  }
  # The priors of the base rate have no null and are checked with the counts.
  if (averaged) .refuse_spikes(setdiff(names(args)[startsWith(names(args), "prior_")], c("prior_bias", "prior_baserate", "prior_lograte")), get_arg)
  moderator <- get_arg("prior_mods")
  # An R-squared prior of the moderators divides the total heterogeneity.
  division <- if (inherits(moderator, "bt_r2")) moderator
  if (!is.null(division)) {
    .check_division(names(args), length(variables) > 0L)
    moderator <- NULL
  }
  if (!length(variables) && !is.null(moderator) && !"intercept" %in% names(moderator)) {
    .invalid("Specify moderators before assigning their priors.")
  }
  if (is.list(moderator) && !inherits(moderator, "bt_law") && "intercept" %in% names(moderator)) {
    fixed <- moderator$intercept
    if ("prior_effect" %in% names(args) || !inherits(fixed, c("bt_law", "bt_gate")) ||
        (!attr(stats::terms(formula), "intercept") && !(identical(fixed$distribution, "point") && fixed$lower == 0))) {
      .invalid("Specify the location intercept once and consistently with the formula.")
    }
    if (attr(stats::terms(formula), "intercept") == 1L) {
      if ("prior_effect_null" %in% names(args)) .invalid("A named intercept already supplies its complete law.")
      args["prior_effect_null"] <- list(NULL)
      assign("prior_effect_null", NULL, resolved)
      args$prior_effect <- fixed
      assign("prior_effect", fixed, resolved)
    }
    moderator$intercept <- NULL
    if (!length(moderator)) moderator <- NULL
  }
  moderator <- .mark_spikes(moderator)
  design <- .fixed_design(formula, frame$location, "mu", get_arg("standardize_continuous_predictors", TRUE),
                          contrast, moderator, get_arg("prior_mods_null"), parsing,
                          if (is.null(outcome_formula)) "'mods'" else "the 'yi' formula",
                          validate = !get_arg("only_data", FALSE))
  # A variable absent from the fixed design has no inherited contrast.
  # Use treatment coding unless its block provides a local override.
  random_coding <- if (!is.null(names(contrast))) contrast else "treatment"
  if (mv && length(design$contrast)) {
    random_vars <- unique(unlist(lapply(if (inherits(get_arg("random"), "formula")) list(get_arg("random")) else get_arg("random"),
                                        all.vars)))
    categorical <- intersect(random_vars, names(data)[vapply(data, .categorical, logical(1))])
    if (length(categorical)) {
      if (is.null(names(random_coding))) {
        random_coding <- setNames(rep(random_coding, length(categorical)), categorical)
      }
      inherit <- intersect(categorical, names(design$contrast))
      random_coding[inherit] <- design$contrast[inherit]
    }
  }
  if (mv) .validate_random_ownership(get_arg("prior_heterogeneity"), averaged)
  random <- if (mv) .mv_plan(get_arg("random"), data, get_arg("R"), get_arg("Rscale", "cor"),
                            V, get_arg("known_v_parameterization", "auto"), get_arg("prior_heterogeneity"),
                            get_arg("standardize_continuous_predictors", TRUE), random_coding, parsing)
  if (mv) {
    source <- random$allocation_source
    if (!is.null(source)) {
      if (!is.null(random$root) || random$complete) .invalid("An SD source already supplies the scale.")
      if (source$shape == "row") {
        if (is.null(scale_formula) || separate || source$source != "tau") {
          .invalid("A row allocation source requires the matching common scale predictor tau.")
        }
      } else {
        if (!is.null(scale_formula) || !source$source %in% design$ids) {
          .invalid("Use a nonnegative location coefficient as a scalar allocation SD.")
        }
        random$shared_sd <- source$source
      }
    }
    if (isTRUE(random$complete)) {
      if (averaged) .invalid("Model averaging owns the heterogeneity scale. Supply a scalar slab or a partial random prior.")
      if (!is.null(scale_formula)) .invalid("A complete SD declaration already controls the scale.")
      if (length(random$blocks) > 1L || .heterogeneous_axes(random$structure)) separate <- TRUE
    }
    kernels <- .mv_kernel(list(mv=random))
    random$rank_one <- .rank_one_plan(V, kernels$kernel, outcome$factor, use)
    if (!is.null(outcome$factor)) {
      random$factor <- list(diagonal = outcome$factor$diagonal[use],
                            loading = outcome$factor$loading[use, , drop = FALSE])
    }
    random$backend <- if (random$mode != "auto") random$mode else
      if (!is.null(random$rank_one)) "rank_one" else "block_mvn"
    random$kernel <- kernels$kernel
    random$expr <- kernels$expr
    random$partition <- .dependency_blocks(Reduce("+",lapply(kernels$kernel,abs),init=abs(V)))
  }
  if (get_arg("only_data", FALSE)) {
    if (get_arg("only_priors", FALSE)) .invalid("Choose either data or priors.")
    if (separate && !is.null(scale_formula)) {
      .component_scale_components(random, scale_formula, averaged)
      for (name in names(scale_formula)) {
        form <- scale_formula[[name]]
        coding <- .resolve_contrasts(form, frame$scales[[name]], contrast, NULL, NULL)
        .fixed_design(form, frame$scales[[name]], "log_tau", get_arg("standardize_continuous_predictors", TRUE),
                      coding, NULL, NULL, parsing, "'scale'", validate = FALSE)
      }
    } else if (!is.null(scale_formula)) {
      coding <- .resolve_contrasts(scale_formula, scale_data, contrast, NULL, NULL)
      .fixed_design(scale_formula, scale_data, "log_tau", get_arg("standardize_continuous_predictors", TRUE),
                    coding, NULL, NULL, parsing, "'scale'", validate = FALSE)
    }
    for (id in names(frame$plot_data$values)) data[[id]] <- frame$plot_data$values[[id]]
    data$yi <- y
    data$sei <- as.numeric(se)
    data$vi <- as.numeric(se)^2
    data$slab <- slab
    if (!is.null(ni)) data$ni <- ni
    if (!is.null(weights)) data$weights <- weights
    if (!is.null(cluster)) data$cluster <- raw_cluster
    if (!is.null(counts)) data[names(counts)] <- counts
    if (!is.null(V)) attr(data, "V") <- V
    if (parsing == "R") attr(data, "formula_parsing") <- parsing
    return(list(only_data = TRUE, raw_data = .inspect_predictors(data, frame, predictors)))
  }
  midpoint <- .midpoint(counts, outcome$family, get_arg)
  moderator <- .take_spikes(.group_priors(design, moderator))
  spikes <- moderator$nulls
  moderator <- moderator$laws
  if (!"intercept" %in% design$terms && !is.null(get_arg("prior_effect"))) {
    .invalid("A location model without an intercept cannot use an effect prior.")
  }
  # A predictor cannot share its name with an estimate, which tests and plots select
  estimates <- c("bias", "effect", "mu", "mu_intercept", "heterogeneity", "tau", "tau2", "log_tau_intercept",
                 if (!is.null(division)) c("total_heterogeneity", "R2"), "PET", "PEESE", "omega", "bias_indicator")
  refuse_reserved <- function(variables, what, names = estimates) {
    reserved <- intersect(variables, names)
    if (length(reserved)) .invalid(paste0("Rename reserved ", what, " names: ", paste(reserved, collapse = ", ")))
  }
  refuse_reserved(design$variables, "moderator")
  scale <- if (!separate) .scale_plan(scale_formula, scale_data, multiplier, get_arg, get_arg("standardize_continuous_predictors", TRUE),
                       contrast, averaged)
  refuse_reserved(scale$design$variables, "scale predictor")
  group <- c(design$terms, if (!separate) "tau")
  ids <- c(design$ids, if (!separate) "tau")
  mod_null <- .group_priors(design, get_arg("prior_mods_null"))
  resolve_term <- function(x, key, default) {
    if (is.null(x)) return(default)
    if (inherits(x, "bt_law")) return(x)
    if (!is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% setdiff(group, c("intercept","tau")))) .invalid("Unknown moderator prior name.")
    if (key %in% names(x)) x[[key]] else default
  }
  field <- get_arg("prior_informed_field")
  if (!is.null(field) && !is.null(get_arg("prior_unit_information_sd"))) {
    .invalid("Choose either 'prior_informed_field' or 'prior_unit_information_sd'.")
  }
  if (is.null(field) && "prior_informed_subfield" %in% names(args)) .invalid("Supply prior_informed_field.")
  if (!is.null(field) && !identical(tolower(field),"medicine")) .unsupported("This informed field")
  default <- function(term) {
    if (!is.null(field)) {
      type <- switch(measure,SMD="smd",OR="logor",RR="logrr",RD="rd",HR="loghr",.unsupported("Medical priors for this measure"))
      law <- prior_informed(get_arg("prior_informed_subfield","Cochrane"),
                            if (term=="tau") "heterogeneity" else "effect",type)
      if (!identical(attr(law, "provenance")$field, "medicine")) {
        .invalid("Use a subfield of medicine from 'BayesTools::prior_informed_medicine_names' in 'prior_informed_subfield'.")
      }
      if (!term %in% c("tau", "intercept")) {
        law$parameters$scale <- law$parameters$scale * RoBMA.get_option("default_informed_priors.mods")
      }
      if (sum(design$terms == term) > 1L &&
          any(design$term_contrast[[term]] %in% c("meandif", "orthonormal"))) {
        # The radial scale is shared, so the prior is invariant under
        # rotations of a centered factor contrast basis.
        s <- prior("invchi", list(law$parameters$scale * multiplier, law$parameters$df))
        group_law <- prior_regularized("ridge", s, terms = term)
        attr(group_law, "provenance") <- attr(law, "provenance")
        return(group_law)
      }
      return(law)
    }
    if (is.null(unit)) .invalid("Supply ni or prior_unit_information_sd to set default priors.")
    option <- switch(term, intercept = "effect", tau = "heterogeneity", "mods")
    sd <- unit * RoBMA.get_option(paste0("default_UISD.", option))
    if (term == "tau") prior("normal", list(0, sd), list(0, Inf)) else prior("normal", list(0, sd))
  }
  # A spike in the only prior of brma() is the null of that prior.
  declared <- function(key) {
    if (key == "tau" && mv && length(random$blocks) && !is.null(random$root)) return(random$root)
    argument <- switch(key, tau = "prior_heterogeneity", intercept = "prior_effect")
    if (!is.null(argument)) get_arg(argument)
  }
  choose <- function(key, null = FALSE) {
    # The division below states the priors of the moderators.
    if (!is.null(division) && !key %in% c("tau", "intercept")) return(if (!null) prior("point", list(0)))
    # An SD prior stated in prior_random() keeps its scale.
    by <- if (key == "tau" && !null && isTRUE(random$stated)) 1 else multiplier
    if (null && !averaged) {
      if (key == "tau" && isTRUE(random$complete)) return(if (!separate) .explicit_sd_laws(random)$nulls[[names(random$blocks)[1L]]])
      if (key == "tau" && !is.null(scale$intercept)) return(scale$intercept_null)
      return(if (key %in% c("tau", "intercept")) .split_spike(declared(key))$null else spikes[[key]])
    }
    if (key == "tau" && isTRUE(random$complete) && !null) return(.explicit_sd_laws(random)$laws[[1L]])
    if (key == "tau" && !is.null(scale$intercept)) return(if (!null) scale$intercept)
    if (key == "tau" && disabled("prior_heterogeneity")) {
      if (null) return(NULL)
      if (averaged) {
        fixed <- get_arg("prior_heterogeneity_null", prior("point", list(0)))
        if (!inherits(fixed, "bt_law") || fixed$lower < 0 ||
            (mv && (fixed$distribution != "point" || fixed$lower != 0))) {
          .invalid("Specify a valid heterogeneity null if the alternative is disabled.")
        }
        return(.rescale_law(fixed, multiplier))
      }
      return(prior("point", list(0)))
    }
    if (key == "intercept" && averaged && disabled("prior_effect")) {
      if (null) return(NULL)
      fixed <- get_arg("prior_effect_null", prior("point", list(0)))
      if (!inherits(fixed, "bt_law")) .invalid("Specify an effect prior or its null.")
      return(.rescale_law(fixed, multiplier))
    }
    suffix <- if (null) "_null" else ""
    natural <- function() if (null) prior("point", list(0)) else default(key)
    term <- !key %in% c("tau", "intercept")
    # Without an alternative, the null is the prior of every model.
    if (averaged && term && is.null(resolve_term(moderator, key, natural()))) {
      if (null) return(NULL)
      law <- resolve_term(mod_null, key, prior("point", list(0)))
      if (is.null(law)) .invalid(paste("Specify a prior or its null for", key))
    } else law <- if (key=="tau" && mv && !length(random$blocks)) {
      if (null) NULL else prior("point", list(0))
    } else if (key=="tau" && mv && !null) {
      if (is.null(random$root)) natural() else random$root
    } else if (key == "tau") get_arg(paste0("prior_heterogeneity", suffix), natural()) else
      if (key == "intercept") get_arg(paste0("prior_effect", suffix), natural()) else
        resolve_term(if (null) mod_null else moderator, key, natural())
    if ((is.null(law) || identical(law,FALSE)) && null) return(NULL)
    if ((is.null(law) || identical(law, FALSE)) && !averaged) law <- prior("point", list(0))
    # The spikes of moderators are split before their terms are resolved.
    if (!averaged && key %in% c("tau", "intercept")) law <- .split_spike(law)$law
    if (averaged && key %in% c("tau","intercept") && is.list(law) && !inherits(law,"bt_law")) {
      law <- .scalar_mixture(law, key, by)
      return(law)
    }
    if (!inherits(law, "bt_law")) .invalid(paste("Expected a prior for", key))
    if (key == "tau" && !identical(law$distribution, "flat")) law <- .nonnegative_law(law, "The heterogeneity prior was truncated at zero.")
    if (inherits(law, "structured_law") && !is.null(attr(law, "provenance"))) return(law)
    .rescale_law(law, by)
  }
  priors <- setNames(lapply(group, function(term) {
    if (term=="tau" && !is.null(random$shared_sd)) return(NULL)
    choose(term)
  }), ids)
  if (!is.null(random$shared_sd)) {
    owner <- priors[[random$shared_sd]]
    if (!inherits(owner,"bt_law") || inherits(owner,"structured_law") ||
        owner$lower < 0 || !is.null(attr(owner,"multiply_by",exact=TRUE))) {
      .invalid("The shared SD coefficient must have a nonnegative scalar prior.")
    }
    priors$tau <- owner
  }
  nulls <- Filter(Negate(is.null), setNames(lapply(group, choose, null = TRUE), ids))
  if (!is.null(random$shared_sd) && !is.null(nulls[[random$shared_sd]])) {
    .unsupported("An inclusion probability of a moderator that supplies the SD of the random effects")
  }
  if (!is.null(division) && (separate || isTRUE(random$complete) || !is.null(random$shared_sd) || (mv && !length(random$blocks)))) {
    .unsupported("prior_R2() for moderators without one common heterogeneity of the random effects")
  }
  model_averaged <- averaged
  component_scale <- NULL
  if (separate) {
    base <- if (!is.null(unit) || !is.null(field) || !is.null(random$root)) choose("tau")
    base_null <- choose("tau", TRUE)
    component_scale <- if (isTRUE(random$complete)) {
      .explicit_scale_plan(random, data, get_arg, get_arg("standardize_continuous_predictors", TRUE),
                           contrast, averaged)
    } else .component_scale_plan(random, scale_formula, data, get_arg,
      get_arg("standardize_continuous_predictors", TRUE), contrast, averaged, multiplier, base, base_null, frame$scales)
    random <- component_scale$mv
    component_scale$mv <- NULL
    for (root in component_scale$roots) refuse_reserved(root$design$variables, "scale predictor")
    random$rank_one <- NULL
    variance <- list(priors = c(priors,component_scale$priors), nulls = c(nulls,component_scale$nulls),
                     group = c(group, unname(component_scale$group)))
  } else variance <- .attach_variance(priors, nulls, group, random, cluster, scale, get_arg, averaged, args)
  has_rand_rho <- "rho" %in% names(variance$priors) || !is.null(random$structure$cor_id)
  # The names that this model gives to the quantities of its random effects
  sds <- vapply(component_scale$roots, function(root) root$id, "")
  derived <- c("total", "common", if (averaged) "slab")
  taken <- c(intersect("total", c(names(random$blocks), .canonical_parent_names(random))), intersect(c("total", "common"), sub("^tau_", "", sds)))
  if (length(taken)) .invalid(paste0("Choose another name for the random effect '", taken[1L], "'. 'tau_", taken[1L], "' is an SD of the whole model."))
  own <- c(if (has_rand_rho) "rho", if (!is.null(random$structure$cor_id)) "correlation",
           if (length(random$blocks)) paste0(c("tau_", "tau2_"), rep(derived, each = 2L)), sds, sub("^tau", "tau2", sds))
  refuse_reserved(design$variables, "moderator", own)
  refuse_reserved(scale$design$variables, "scale predictor", own)
  for (root in component_scale$roots) {
    # 'study: rho' is the correlation of study, and not its scale coefficient
    plans <- random$components[match(root$blocks, names(random$blocks))]
    correlated <- any(vapply(plans, function(plan) !is.null(plan$cor_id), NA))
    refuse_reserved(root$design$variables, "scale predictor", c(own, if (correlated) "rho"))
  }
  if (any(startsWith(design$terms, "scale:"))) {
    .invalid("Rename moderator 'scale' when used in an interaction (it collides with the 'scale:' component prefix).")
  }
  .validate_scale_sources(random, scale, component_scale)
  if (isTRUE(random$singular)) {
    # every SD of a block with separate SDs of its coefficients
    roots <- unlist(lapply(component_scale$roots, function(x) if (length(x$axis_ids)) x$axis_ids else x$id), use.names = FALSE)
    if (length(roots)) {
      if (all(vapply(roots, function(key) 0 %in% c(.atoms(variance$priors[[key]]), .atoms(variance$nulls[[key]])), logical(1)))) {
        .invalid("A joint zero-heterogeneity state requires nonsingular sampling covariance.")
      }
    }
    for (law in list(variance$priors[["tau"]], variance$nulls[["tau"]])) {
      if (0 %in% .atoms(law)) {
        .invalid("Zero heterogeneity requires nonsingular sampling covariance.")
      }
    }
  }
  if (length(random$component_plan$gates)) {
    if (averaged) .invalid("Model averaging already supplies the component inclusion gates.")
    # Results average over the spike of a prior but condition on the inclusion
    # of components.
    if (length(variance$nulls)) .unsupported("A spike in a prior of a model whose variance allocation has inclusion probabilities")
    plan <- .bind_allocation_gates(random, variance)
    random <- plan$mv
    variance <- plan$variance
    averaged <- TRUE
  } else if (averaged && !separate && isTRUE(random$independent)) {
    plan <- .component_switches(random, variance)
    random <- plan$mv
    variance <- plan$variance
  }
  budget <- NULL
  if (!is.null(division)) {
    budget <- .total_division(design, division, variance$priors$tau, variance$nulls$tau, model_averaged, .unit_variance(random, scale$design, length(y)))
    variance$priors[budget$ids] <- budget$priors[budget$ids]
    nulls <- c(variance$nulls[setdiff(names(variance$nulls), budget$ids)], budget$nulls)
    variance$nulls <- nulls[intersect(names(variance$priors), names(nulls))]
  }
  if (kind %in% c("bPET","bPEESE","bselmodel") && is.null(get_arg("prior_bias"))) args$prior_bias <- NULL
  if (kind == "RoBMA") .check_bias_type(get_arg("model_type","PSMA"))
  peese <- kind == "bPEESE" || (kind == "RoBMA" && get_arg("model_type", "PSMA") %in% c("PSMA", "PP"))
  if (is.null(unit) && peese && !"prior_bias" %in% names(args)) {
    .invalid("Supply ni or prior_unit_information_sd to set the default PEESE scale.")
  }
  bias_null <- if (kind == "RoBMA") .branches(get_arg("prior_bias_null", prior_none())) else list()
  branches <- switch(kind,
    bPET = .branches(get_arg("prior_bias", prior_PET("cauchy", list(0, RoBMA.get_option("default_bias_PET.scale"))))),
    bPEESE = .branches(get_arg("prior_bias", prior_PEESE("cauchy", list(0, RoBMA.get_option("default_bias_PEESE.scale") * sqrt(2) / unit)))),
    bselmodel = .branches(get_arg("prior_bias", prior_weightfunction(steps = get_arg("steps", .025), model = selection_model_input))),
    RoBMA = c(bias_null,
              .branches(get_arg("prior_bias", .psma(unit, get_arg("model_type", "PSMA"), selection_model_input)))),
    list()
  )
  if (kind == "bselmodel" && all(c("prior_bias","steps") %in% names(args)) &&
      !identical(as.numeric(get_arg("steps")), as.numeric(branches[[1L]]$steps))) {
    .invalid("The specified steps disagree with the weight function prior.")
  }
  if (!.same_selection(selection_model_input, selection_model()) &&
      any(vapply(branches, function(b) b$kind == "selection" && !.same_selection(b$model, selection_model_input), logical(1L)))) {
    .invalid("The specified selection disagrees with the weight function prior. Supply it as the model argument of prior_weightfunction.")
  }
  if (kind %in% c("bPET","bPEESE","bselmodel") &&
      (length(branches) != 1L || branches[[1L]]$kind != switch(kind, bPET = "PET", bPEESE = "PEESE", bselmodel = "selection"))) {
    .invalid("The prior must match the specified bias model.")
  }
  if (kind == "RoBMA" && !length(branches)) .invalid("RoBMA needs at least one declared branch.")
  bias <- .bias_plan(branches, y, se, get_arg("effect_direction", "detect"), exempt[use],
                     alternative = seq_along(branches) > length(bias_null))
  selection <- NULL
  if (length(bias$cuts) > 2L) {
    selection <- .selection_plan(bias, data, V, se, random, cluster, selection_control, weights, force = separate,
                                 scale = scale$design, component_scale = component_scale,
                                 priors = variance$priors, nulls = variance$nulls)
    if (is.null(selection) && !is.null(V)) {
      random <- .selection_sources(random)
      if (!is.null(random$between)) cluster <- as.integer(random$terms[[random$between]])
    }
  }
  latent <- if (is.null(selection)) .latent_plan(outcome$family, cluster, counts, midpoint) else
    .selection_latent(selection)
  .reference_zero_note(design, scale$design, random, component_scale, variance$priors, variance$nulls)
  controls <- list(chains = get_arg("chains", 3L), sample = get_arg("sample", 5000L),
                   burnin = get_arg("burnin", 2000L), adapt = get_arg("adapt", 500L),
                   thin = get_arg("thin", 1L), seed = get_arg("seed"), silent = get_arg("silent", RoBMA.get_option("silent")))
  if (parsing == "R") attr(data, "formula_parsing") <- parsing
  spec <- list(y = y, se = as.numeric(se), measure = measure, slab = slab, design = design, formula_parsing = parsing,
       group = variance$group, priors = variance$priors, nulls = variance$nulls, bias = bias, kind = kind,
       selection = selection, selection_control = selection_control,
       constructor = constructor, family = outcome$family, raw_data = data, weights = weights,
       plot_data = frame$plot_data,
       cluster = cluster, multilevel = !is.null(cluster), V = V, mv = random, counts = counts,
       cluster_label = cluster_label,
       cluster_key = if (!is.null(raw_cluster)) BayesTools::bt_group_text(raw_cluster),
       cluster_variable = .column_name(args$cluster),
       midpoint = midpoint, latent = latent, scale = scale$design, unit = unit, ni = ni,
       component_scale = component_scale, budget = budget,
       parallel = parallel, cores = get_arg("cores"), autofit = autofit,
       autofit_control = if (autofit) get_arg("autofit_control", set_autofit_control()),
       only_priors = get_arg("only_priors", FALSE), only_data = get_arg("only_data", FALSE),
       averaged = averaged, has_mods = length(variables) > 0L,
       checks = get_arg("convergence_checks", set_convergence_checks()), controls = controls)
  .check_improper(spec)
  if (isTRUE(spec$mv$singular)) .check_redundant(spec)
  if (.jeffreys_tau(spec) && !is.null(spec$V)) spec$mv$jeffreys_rank <- .jeffreys_rank(spec)
  if (spec$family != "normal" && any(weights != 1)) spec$profiles <- lapply(which(weights != 1), .pair_profile, a = spec)
  spec
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Redundant estimates at zero heterogeneity
#'
#' Screens the fitted model or a point null for a nonintegrable SD density.
#'
#' @section Model and estimand of the singular sampling limit:
#' For \eqn{y\sim N(X\beta,V+t^2 S)} and singular `V`, determine
#' whether any prior state forces a divergent posterior integral as
#' \eqn{t\downarrow 0}, optionally under a linear point restriction.
#' Write \eqn{N} for an orthonormal basis of the null space of `V`.
#'
#' @section Derivation:
#' 1. `.sampling_constraints()` gives `N`. Form the equations
#'    \eqn{N^\top(y-X\beta)=0}. Check the location model and each
#'    applicable bias regression with its signed SE or variance column
#'    zeroed on exempt rows.
#' 2. `.effect_values()` distinguishes atoms from varying coefficients.
#'    A coefficient equal to, or multiplied by, `sd` tends to zero
#'    at fixed primitive parameters. `.joint_states()` enumerates
#'    choices by term. `.improper_state()` removes the constraints
#'    explained by varying coefficients.
#' 3. If \eqn{k} remaining independent constraints have zero residual
#'    and SD proportional to \eqn{t}, their density supplies
#'    \eqn{t^{-k}}. For prior order \eqn{a} from `.zero_order()`
#'    the local integral is proportional to
#' \deqn{\int_0^\epsilon t^{a-k-1}\,dt.}
#' This diverges for \eqn{a\le k}, including logarithmically at equality.
#'
#' @section What must not change:
#' A negative screen does not prove propriety. Separate component
#' scales and state counts beyond `limit` bypass this calculation.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-redundant-estimates.R` and `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.improper_redundancy <- function(spec, null = NULL, limit = 1024) {
  N <- .sampling_constraints(spec$V)
  if (!ncol(N) || !is.null(spec$component_scale)) return(FALSE)
  sd <- if (is.null(spec$mv$shared_sd)) "tau" else spec$mv$shared_sd
  constraints <- list(N = N, random = .random_constraints(spec, N, .scale_states(spec, rows = .constrained_rows(N))[[1L]]), se = mean(sqrt(diag(spec$V))),
                      sd = sd, order = min(.zero_order(spec$priors[[sd]]), .zero_order(spec$nulls[[sd]])))
  kinds <- spec$bias$kind
  slopes <- which(kinds %in% c("PET", "PEESE"))
  any(unlist(lapply(c(if (!length(kinds) || length(slopes) < length(kinds)) 0L, slopes), function(branch) {
    X <- spec$design$matrix
    ids <- spec$design$ids
    terms <- unname(spec$design$terms)
    laws <- lapply(ids, function(id) Filter(Negate(is.null), list(on = spec$priors[[id]], off = spec$nulls[[id]])))
    if (branch) {
      ids <- c(ids, kinds[branch])
      terms <- c(terms, "bias regression")
      X <- cbind(X, spec$bias$sign * (!spec$bias$exempt) * diag(spec$V)^(if (kinds[branch] == "PET") .5 else 1))
      laws <- c(laws, list(list(on = spec$bias$branches[[branch]]$law)))
    }
    if (!is.null(null)) {
      if (!all(names(null$weights) %in% ids)) return(FALSE)
      null$weights <- vapply(ids, function(id) sum(null$weights[names(null$weights) == id]), 0)
    }
    states <- .joint_states(terms, laws, function(law, j) .effect_values(law, ids[j], sd), limit)
    if (is.null(states)) return(FALSE)
    vapply(seq_len(nrow(states)), function(i) .improper_state(constraints, X, spec$y, laws, states[i, ], null), NA)
  })))
}

# The eigenvectors of the sampling covariance of each study, or other block of V.
# A variance below 1e-10 of the largest one of the block is zero: arm variances
# do not differ that much, and it leaves room for the rounding of V.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Sampling constraints by covariance block
#'
#' @section Model and estimand of the sampling null space:
#' For sampling error \eqn{e\sim N(0,V)}, a contrast \eqn{n^\top e}
#' vanishes almost surely exactly when \eqn{n^\top Vn=0}.
#'
#' @section Derivation:
#' Diagonalize each `.dependency_blocks()` submatrix separately.
#' For a unit eigenvector the variance is its eigenvalue. Classify
#' values at most \eqn{10^{-10}} times the block maximum as zero.
#' `.sampling_constraints()` selects the matching columns, and
#' `.constrained_rows()` selects rows with squared norm above \eqn{10^{-16}}.
#'
#' @section What must not change:
#' The threshold applies within each block. `.rotated_graph()` uses
#' these thresholded eigenvalues when the plan flags singularity.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-redundant-estimates.R` and `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.sampling_eigen <- function(V) {
  vectors <- matrix(0, nrow(V), nrow(V))
  values <- numeric(nrow(V))
  for (block in .dependency_blocks(V)) {
    part <- eigen(V[block, block, drop = FALSE], symmetric = TRUE)
    vectors[block, block] <- part$vectors
    values[block] <- ifelse(part$values <= 1e-10 * max(part$values), 0, part$values)
  }
  list(values = values, vectors = vectors)
}

# The linear combinations of the estimates without a sampling error
.sampling_constraints <- function(V) {
  decomposition <- .sampling_eigen(V)
  decomposition$vectors[, decomposition$values == 0, drop = FALSE]
}

# The estimates in the constraints
.constrained_rows <- function(N) which(rowSums(N^2) > 1e-16)

# Columns that span the constraints varied by the random effects without
# correlations, for these slopes of the scale and a largest effect of one
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random variation in sampling constraints
#'
#' Supplies the rank tests in `.check_redundant()` and `.improper_state()`.
#'
#' @section Model and estimand of the projected random span:
#' For a basis `N` of sampling constraints and random effect
#' \eqn{u\sim N(0,t^2 S)}, find columns spanning the variation in
#' \eqn{N^\top u} at positive SD and the supplied scale slopes.
#'
#' @section Derivation:
#' 1. Use the covariance kernels at zero coefficient correlation,
#'    retaining active components at the first representative share
#'    from `.jeffreys_shares()`. On constrained rows with positive
#'    diagonal write each kernel \eqn{K=DCD}, with SDs `sd`.
#' 2. Split the correlation `C` into connected blocks after dropping
#'    entries below \eqn{10^{-12}} in magnitude. Retain eigenvectors
#'    `U` above \eqn{10^{-12}} of the largest eigenvalue. Positive
#'    eigenvalue square roots do not affect the span.
#' 3. For \eqn{r_i=\log D_{ii}+z_i^\top b} (`relative`), concatenate
#'    the block projections, rescaling each by a common positive number.
#' \deqn{N_{\rm block}^\top\mathrm{diag}(\exp(r_i-\max r))U.}
#' `.constraint_rank()` counts singular values above \eqn{10^{-11}}.
#'
#' @section What must not change:
#' These are columns for rank testing only. Their products do not
#' reconstruct the covariance after rescaling.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-redundant-estimates.R`.
#' @noRd
.random_constraints <- function(spec, N, slopes) {
  kernel <- spec$mv$kernel
  covariance <- !grepl("correlation\\^|cpc[0-9]+x[0-9]+", spec$mv$expr) & vapply(kernel, function(K) {
    all(diag(K) >= 0) && min(eigen(K, symmetric = TRUE, only.values = TRUE)$values) > -1e-10 * max(abs(K))
  }, NA)
  kernel <- kernel[covariance]
  share <- .jeffreys_shares(spec)[1L]
  if (length(kernel) == 2L && !is.null(spec$priors[["rho"]])) kernel <- kernel[c(share < 1, share > 0)]
  scale <- if (length(slopes)) drop(spec$scale$matrix[, -1L, drop = FALSE] %*% slopes) else rep(0, nrow(N))
  used <- .constrained_rows(N)
  varied <- lapply(kernel, function(K) {
    sd <- sqrt(diag(K))
    rows <- used[sd[used] > 0]
    correlation <- K[rows, rows, drop = FALSE] / tcrossprod(sd[rows])
    correlation[abs(correlation) < 1e-12] <- 0
    do.call(cbind, lapply(if (length(rows)) .dependency_blocks(correlation), function(block) {
      part <- eigen(correlation[block, block, drop = FALSE], symmetric = TRUE)
      kept <- part$values > 1e-12 * part$values[1L]
      block <- rows[block]
      relative <- log(sd[block]) + scale[block]
      crossprod(N[block, , drop = FALSE], exp(relative - max(relative)) * part$vectors[, kept, drop = FALSE])
    }))
  })
  do.call(cbind, c(list(matrix(0, ncol(N), 0L)), varied))
}

# The rank of the columns of .random_constraints(). Smaller values than the
# limit are rounding errors.
.constraint_rank <- function(M) if (length(M)) sum(svd(M, 0L, 0L)$d > 1e-11) else 0L

# One state of the effects, with missing values for the effects that vary
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Constraints remaining after integration over effects
#'
#' Separates equations that fix coefficients from those that give inverse powers of the SD.
#'
#' @section Model and estimand of the residual constraint rank:
#' In one prior state, subtract fixed effects from the outcome to
#' obtain \eqn{y_0}. For varying design \eqn{X_f} and random span
#' `random`, count independent sampling constraints that still have
#' zero residual after fitting \eqn{N^\top X_f\beta_f=N^\top y_0}.
#'
#' @section Derivation:
#' 1. Divide columns by their lengths `size` to form `A`. Append
#'    any linear null in these coordinates, dividing the equation
#'    by its normal length and appending a zero random row.
#' 2. Write \eqn{A=U_r D_r V_r^\top} for singular values above
#'    \eqn{10^{-8}}. The remaining left vectors `free` annihilate
#'    `A`. A residual in this space larger than \eqn{10^{-9}} times
#'    the mean sampling SD rules out exact agreement in this screen.
#' 3. Integrating a varying coefficient across a constrained direction
#'    contributes a width of order \eqn{t}, cancelling its inverse
#'    SD. Thus count only \eqn{k=\mathrm{rank}(\mathrm{free}^\top
#'    \mathrm{random})} and compare with `constraints$order`.
#' 4. Map \eqn{V_r D_r^{-1}U_r^\top y} back through `size`, where
#'    `y` is the projected, augmented right side. A coordinate is
#'    determined if the matching diagonal of \eqn{V_r V_r^\top}
#'    is one. Check support under one joint prior state. The code
#'    tests `.positive_density()` against any law
#'    per coordinate, so it can combine incompatible choices for one term.
#'
#' @section What must not change:
#' Unknown support and unresolved multipliers can prevent a conclusion.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-redundant-estimates.R`.
#' @noRd
.improper_state <- function(constraints, X, y, laws, values, null) {
  N <- constraints$N
  random <- constraints$random
  varying <- is.na(values)
  y <- drop(crossprod(N, y - X[, !varying, drop = FALSE] %*% values[!varying]))
  size <- sqrt(colSums(X[, varying, drop = FALSE]^2))
  size[size == 0] <- 1
  A <- crossprod(N, X[, varying, drop = FALSE]) / rep(size, each = ncol(N))
  if (!is.null(null)) {
    weights <- null$weights[varying] / size
    norm <- sqrt(sum(weights^2))
    if (norm == 0) return(FALSE)
    A <- rbind(A, weights / norm)
    y <- c(y, (null$value - sum(null$weights[!varying] * values[!varying])) / norm)
    random <- rbind(random, 0)
  }
  # constraints 'free' of the effects, and the ones that determine effects
  rank <- 0L
  free <- diag(nrow(A))
  if (ncol(A)) {
    parts <- svd(A, nu = nrow(A))
    rank <- sum(parts$d > 1e-8)
    free <- parts$u[, seq_len(nrow(A)) > rank, drop = FALSE]
  }
  k <- 0L
  if (ncol(free)) {
    if (max(abs(crossprod(free, y))) > 1e-9 * constraints$se) return(FALSE)
    k <- .constraint_rank(crossprod(free, random))
  }
  if (constraints$order > k) return(FALSE)
  laws <- laws[varying]
  # a multiplier other than the heterogeneity can differ from zero
  multipliers <- lapply(unlist(laws, recursive = FALSE), attr, "multiply_by", exact = TRUE)
  if (!all(vapply(multipliers, function(by) !is.character(by) || by == constraints$sd, NA))) return(FALSE)
  if (rank) {
    right <- parts$v[, seq_len(rank), drop = FALSE]
    solution <- drop(right %*% (crossprod(parts$u[, seq_len(rank), drop = FALSE], y) / parts$d[seq_len(rank)])) / size
    solution[abs(rowSums(right^2) - 1) > 1e-8] <- NA
    used <- which(rowSums(abs(right)) > 1e-8)
    positive <- vapply(used, function(j) any(vapply(laws[[j]], .positive_density, NA, value = solution[j])), NA)
    if (!all(positive)) return(FALSE)
  }
  TRUE
}

# The values of an effect next to a heterogeneity of zero for every component of
# its prior: missing if it varies, zero if it is the heterogeneity 'sd' or is
# multiplied by it
.effect_values <- function(law, id, sd) {
  by <- attr(law, "multiply_by", exact = TRUE)
  if (id == sd || identical(by, sd)) return(0)
  if (is.character(by)) return(c(0, NA))
  parts <- if (inherits(law, "bt_mixture")) law$laws else list(law)
  values <- vapply(parts, function(part) if (identical(part$distribution, "point")) part$lower else NA_real_, 0)
  if (is.null(by)) values else values * by
}

# Is the density of a law positive and finite at a value? The value is missing
# if it is not determined.
.positive_density <- function(law, value) {
  if (inherits(law, "bt_mixture")) return(any(vapply(law$laws, .positive_density, NA, value = value)))
  if (inherits(law, "structured_law")) return(.light_tails(law) && law$distribution == "regularized")
  if (!law$distribution %in% c("flat", "normal", "t", "cauchy", "laplace", "uniform")) return(FALSE)
  if (law$lower == -Inf && law$upper == Inf) return(TRUE)
  if (!is.null(attr(law, "multiply_by", exact = TRUE))) return(FALSE)
  !is.na(value) && value >= law$lower - 1e-9 && value <= law$upper + 1e-9
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Support with singular sampling covariance
#'
#' Distinguishes a singular likelihood at positive SD from divergence at zero.
#'
#' @section Model and estimand of the joint covariance support:
#' For positive semidefinite \eqn{V,S} and \eqn{t>0}, a full-dimensional
#' normal likelihood requires \eqn{V+t^2 S} positive definite.
#'
#' @section Derivation:
#' 1. A zero quadratic form of the sum requires both forms to vanish.
#'    Hence `.random_constraints()` must span all `ncol(N)` directions
#'    of `.sampling_constraints()`.
#' 2. For each enumerated common-scale slope state, refuse if the
#'    maximum rank over three probes is deficient. Then test the SD
#'    integral at zero with `.improper_redundancy()` and warn if the
#'    model passes both screens.
#' 3. Singular states can pass because the rank screen uses the first
#'    representative share without testing closed allocation gates,
#'    and separate component scales skip both screens here.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-redundant-estimates.R`.
#' @noRd
.check_redundant <- function(spec) {
  N <- .sampling_constraints(spec$V)
  if (!ncol(N)) return(invisible(NULL))
  if (is.null(spec$component_scale)) {
    # the random effects need to vary every constraint. A continuous slope of the
    # scale can cancel them out by chance, so that three values are used.
    rank <- do.call(pmax, lapply(1:3, function(set) vapply(.scale_states(spec, rows = .constrained_rows(N), set = set), function(slopes) {
      .constraint_rank(.random_constraints(spec, N, slopes))
    }, 0L)))
    singular <- rank < ncol(N)
    if (any(singular)) {
      null <- any(names(spec$nulls) %in% spec$scale$ids[-1L])
      .invalid(paste0("The covariance of the estimates is singular for any heterogeneity",
                      if (!all(singular)) if (null) " if a slope of the scale is excluded" else " for a value of the slopes of the scale",
                      ". Remove redundant estimates", if (!all(singular)) if (null) ", remove the null prior of the scale" else ", use continuous priors of the scale",
                      " or add a random effect of each estimate."))
    }
  }
  advice <- "The sampling covariance is singular and the estimates contain redundant ones, such as all pairwise contrasts of a study with several arms."
  if (.improper_redundancy(spec)) {
    if (.jeffreys_tau(spec)) .improper_prior("The posterior is improper, because the sampling covariance is singular. Use a proper prior of the heterogeneity.")
    .invalid(paste("The posterior is improper.", advice, "Remove the redundant estimates."))
  }
  warning(warningCondition(paste(advice, "The heterogeneity can collapse to zero. Remove the redundant estimates."),
                           class = c("RoBMA_redundant_warning", "simpleWarning"), call = NULL))
}

# The order of the prior probability of an SD below a small value
# See bt_zero_order() of BayesTools for the model and derivation. With a singular
# sampling covariance and full joint support, a sampling-null direction has the
# generalized eigenvalue one for the Jeffreys trace, which leaves dt/t and order zero.
# .resolve() excludes a common SD of zero before this calculation.
.zero_order <- function(law) if (is.null(law)) Inf else BayesTools::bt_zero_order(law)

# With a prior_R2() for the moderators, the heterogeneity prior is that of the
# total heterogeneity, which the moderators and the random effects divide.
.check_division <- function(args, moderators) {
  if (!moderators) .invalid("prior_R2() in 'prior_mods' needs moderators.")
  if ("prior_mods_null" %in% args) .invalid("State the inclusion of the moderators by 'inclusion' of prior_R2(), not by 'prior_mods_null'.")
}

# Is the variance of the random effects tau^2 for every study?
# Model and estimand in .unit_variance().
.unit_loadings <- function(random) {
  if (!all(vapply(random$blocks, function(K) all(abs(diag(K) - 1) < 1e-8), NA))) return(FALSE)
  steps <- unlist(unname(random$component_plan$paths), recursive = FALSE)
  if (!all(vapply(steps, function(step) step$multiplier == 1, NA))) return(FALSE)
  plans <- Filter(function(plan) !is.null(plan$Z), c(list(random$structure), random$components))
  one_sd <- c("id", "cs", "ar", "car")
  all(vapply(plans, function(plan) (ncol(plan$Z) == 1L || plan$type %in% one_sd) && all(abs(rowSums(plan$Z^2) - 1) < 1e-8), NA))
}

# The mean marginal variance of the random effects over the estimates if tau is
# one. The variance of an estimate is that of its random effects, all included,
# times the square of its relative SD. NULL if it is one in every model.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Mean marginal variance of the random effects for a unit SD
#'
#' @section Model and estimand of the unit variance:
#' For estimate \eqn{i} the random effects have the marginal variance
#' \eqn{\tau^2r_i^2\sum_ks_kK_{k,ii}}, with the relative SD \eqn{r_i=\exp(z_i^\top\gamma)} of a
#' scale regression, the variance \eqn{s_k} of block \eqn{k} relative to \eqn{\tau^2} and its
#' matrix \eqn{K_k}, which contains the rows of its design. Return
#' \deqn{c(\psi)=\frac1n\sum_{i=1}^nr_i^2\sum_ks_kK_{k,ii}.}
#'
#' @section Derivation:
#' 1. `expr` states \eqn{s_k} in terms of the fitted shares. Replace every gate by one, so
#'    that all random effects count as included.
#' 2. The diagonal of \eqn{K_k} is that of \eqn{ZGZ^\top}, with the full covariance matrix
#'    of the effects of a block.
#' 3. Without a scale regression \eqn{c=\sum_ks_k\bar K_k} with the mean diagonal
#'    \eqn{\bar K_k}. If every diagonal, multiplier and row length is one, the shares
#'    add up to one and \eqn{c=1} (`.unit_loadings()`).
#' 4. `.log_unit_variance()` evaluates \eqn{\log c} for draws, taking out the largest
#'    \eqn{r_i^2} first.
#'
#' @section What must not change:
#' The prior of the total must not depend on the gates of random effects.
#' The code of the sampler and `log_value` state the same function.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param random Declared random effects.
#' @param scale Design of the scale regression.
#' @param n Number of estimates.
#' @return Parameters, JAGS code, data and a function of draws, or NULL for one.
#' @noRd
.unit_variance <- function(random, scale, n) {
  slopes <- scale$ids[scale$terms != "intercept"]
  constant <- .unit_loadings(random)
  if (constant && !length(slopes)) return(NULL)
  code <- if (constant) "1" else random$expr
  for (gate in unique(c(names(random$component_plan$gates), unname(random$switches)))) {
    code <- gsub(paste0("\\b", gate, "\\b"), "1", code)
  }
  diagonal <- if (constant) matrix(1, n, 1L) else vapply(random$kernel, diag, numeric(n))
  X <- if (length(slopes)) scale$matrix[, slopes, drop = FALSE]
  terms <- if (is.null(X)) sprintf("(%s) * %.17g", code, colMeans(diagonal)) else {
    sprintf("(%s) * inprod(relativeVariance[], unitDiagonal[,%d])", code, seq_along(code))
  }
  ids <- unique(c(all.vars(str2expression(code)), slopes))
  list(ids = ids, node = "unitVariance",
       code = c(if (!is.null(X)) sprintf("for(i in 1:%d){ relativeVariance[i] <- pow(relative[i], 2) }", n),
                paste("unitVariance <-", paste(terms, collapse = " + "))),
       data = if (!is.null(X)) list(unitDiagonal = unname(diagonal) / n),
       log_value = .log_unit_variance(str2expression(code), diagonal, X))
}

# Model and estimand in .unit_variance().
.log_unit_variance <- function(shares, diagonal, X) {
  force(shares)
  function(draws) {
    scope <- as.list(as.data.frame(draws[, intersect(all.vars(shares), colnames(draws)), drop = FALSE], optional = TRUE))
    shares <- vapply(shares, function(share) rep_len(as.numeric(eval(share, scope, baseenv())), nrow(draws)), numeric(nrow(draws)))
    shares <- matrix(shares, nrow(draws))
    if (is.null(X)) return(log(drop(shares %*% colMeans(diagonal))))
    log_ratio <- 2 * draws[, colnames(X), drop = FALSE] %*% t(X)
    largest <- log_ratio[cbind(seq_len(nrow(log_ratio)), max.col(log_ratio, "first"))]
    largest + log(rowMeans(exp(log_ratio - largest) * tcrossprod(shares, diagonal)))
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Division of the total heterogeneity by `prior_R2()`
#'
#' Binds `prior_heterogeneity` and `prior_mods = prior_R2()` to the design and the random effects.
#'
#' @section Model and estimand of the divided total heterogeneity:
#' Let \eqn{\beta} be the slopes of the moderators, centered over the estimates, and
#' \eqn{c(\psi)\tau^2} the mean marginal variance of the random effects over the
#' estimates, all of them included. The total heterogeneity is
#' \deqn{T^2=\sum_j\mathrm{Var}_i(x_{ij}^\top\beta_j)+c(\psi)\tau^2.}
#' \eqn{T} has the prior `prior_heterogeneity`, and `prior_R2()` is the prior of the share
#' of the first part and of its division between the moderators
#' (`BayesTools::bt_total_budget()`). Estimates have equal weights. By default the
#' random effects absorb the variance of an excluded moderator. If it leaves the model instead
#' (`gate_action = "remove"`), \eqn{\tau} and the included moderators keep their priors, and
#' \eqn{T} is the total before this exclusion, which is larger than the one in the model. Zero total
#' heterogeneity leaves neither moderators nor random effects.
#'
#' @section Derivation:
#' 1. \eqn{T}, the share, its division and the directions of the slopes are independent.
#'    They give \eqn{\beta} and then \eqn{\tau=\sqrt{(T^2-\sum_jV_j)/c(\psi)}}. Under
#'    removal the sum contains the excluded moderators as well.
#' 2. The null of \eqn{T} is a point at zero. `total_inclusion` is the prior probability
#'    of a positive total, `weight` of the alternative divided by the sum of both weights.
#' 3. `.unit_variance()` gives \eqn{c(\psi)}, which is one with one SD for all estimates.
#' 4. \eqn{\mathrm{Var}_i} counts the levels of factors with meandif or orthonormal contrasts
#'    equally, as in a balanced design (`BayesTools::bt_r2_budget()`), so that their prior does not depend on
#'    the number of estimates per level.
#' 5. The columns of a factor without an intercept contain the mean of the estimates, whose
#'    variance over them is zero. The division has no prior for it and refuses this coding.
#'
#' @section What must not change:
#' The prior of the total does not depend on the moderators in the model, except under removal. Likelihood weights do not weight
#' the variance over the estimates.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param design Design of the moderators.
#' @param division A `prior_R2()`.
#' @param total,null Priors of the total heterogeneity.
#' @param averaged Use inclusion probabilities of one half by default.
#' @param unit Value of `.unit_variance()`.
#' @return A `BayesTools::bt_total_budget()` with the code of the unit variance.
#' @noRd
.total_division <- function(design, division, total, null, averaged, unit = NULL) {
  if (.improper_law(total)) .improper_prior("prior_R2() in 'prior_mods' divides the total heterogeneity, which needs a proper prior.")
  if (total$distribution == "point") .invalid("prior_R2() in 'prior_mods' divides the total heterogeneity, which needs a continuous 'prior_heterogeneity'.")
  if (!is.null(null) && !(null$distribution == "point" && null$lower == 0)) {
    .invalid("prior_R2() in 'prior_mods' needs a null of zero total heterogeneity.")
  }
  # The levels of a factor without an intercept contain their average, which has no variance.
  if (!"intercept" %in% design$terms) for (term in unique(design$terms)) {
    X <- design$matrix[, design$terms == term, drop = FALSE]
    if (ncol(X) > 1L && qr(cbind(1, X))$rank <= ncol(X)) {
      .invalid(paste0("prior_R2() in 'prior_mods' is a prior of the differences between the levels of '", term,
                      "', and their average needs a prior of its own. Keep the intercept in 'mods', whose prior is 'prior_effect'. ",
                      "marginal_means() then gives the mean of every level."))
    }
  }
  weight <- total$weight
  total$weight <- 1
  invalid <- function(e) .invalid(paste("prior_R2() in 'prior_mods':", conditionMessage(e)))
  unavailable <- function(e) {
    stop(errorCondition(paste("prior_R2() in 'prior_mods':", conditionMessage(e)), class = c("RoBMA_unavailable", "RoBMA_error"), call = NULL))
  }
  tryCatch(
    {
      budget <- BayesTools::bt_total_budget(design, division, total, if (averaged) .5 else 1, if (is.null(null)) 1 else weight / (weight + null$weight),
                                            unit_variance = unit[c("ids", "node", "log_value")])
      budget$likelihood <- unit[c("code", "data")]
      budget
    },
    BayesTools_total_budget_unavailable = unavailable, BayesTools_gate_prior_unavailable = unavailable,
    BayesTools_total_budget_error = invalid, BayesTools_gate_prior_error = invalid, BayesTools_r2_error = invalid
  )
}

# Model-averaged analyses need separate null and alternative priors, which
# define their inclusion Bayes factors and conditional estimates.
.refuse_spike <- function(name, random = FALSE) {
  if (random) .invalid("Model-averaged analyses do not accept mixture or spike-and-slab priors in prior_random().")
  null <- if (endsWith(name, "_null")) name else paste0(name, "_null")
  several <- if (name %in% c("prior_effect", "prior_heterogeneity")) " Several alternatives are a list of priors."
  .invalid(paste0("Model-averaged analyses do not accept mixture or spike-and-slab priors in '", name,
                  "'. Specify the alternative in '", sub("_null$", "", name), "' and the null in '", null, "'.", several))
}

.refuse_spikes <- function(names, get_arg) {
  spike <- function(x) {
    if (inherits(x, c("bt_gate", "bt_mixture"))) return(TRUE)
    is.list(x) && !inherits(x, "bt_law") && any(vapply(x, spike, NA))
  }
  for (name in names) if (spike(get_arg(name))) .refuse_spike(name, inherits(get_arg(name), "bt_random"))
}

# A spike-and-slab prior, or a mixture with a point at zero, is its active prior
# with the inclusion probability attached. The probability therefore reaches
# exactly the terms that .group_priors() assigns to the prior.
.mark_spike <- function(law) {
  gate <- BayesTools::bt_spike_gate(law)
  if (!inherits(gate, "bt_gate")) return(law)
  structure(gate$law, inclusion = BayesTools::bt_gate_mean(gate$probability))
}

.mark_spikes <- function(laws) {
  if (is.list(laws) && !inherits(laws, c("bt_law", "bt_gate"))) lapply(laws, .mark_spike) else .mark_spike(laws)
}

# The active priors by term, and the nulls of the marked ones. The weights keep
# the stated inclusion probability.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Term inclusion from a spike prior
#'
#' @section Model and estimand of the term spike:
#' For one term use \eqn{(1-p)\delta_0+pF} with the same inclusion
#' indicator for all its coefficients. Single-model results average
#' over this indicator.
#'
#' @section Derivation:
#' 1. `.mark_spike()` passes the law to `BayesTools::bt_spike_gate()`
#'    and its inclusion probability to `BayesTools::bt_gate_mean()`
#'    for the marginal `p`. `.mark_spikes()` applies this by declaration.
#' 2. After term assignment give the active law weight `p` and the
#'    zero null weight `1-p`. At either endpoint retain only the
#'    certain law. `.split_spike()` applies the same steps to a scalar.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-restored-behaviour.R`.
#' @noRd
.take_spikes <- function(laws) {
  nulls <- list()
  for (term in names(laws)) {
    law <- laws[[term]]
    p <- attr(law, "inclusion", exact = TRUE)
    if (is.null(p)) next
    attr(law, "inclusion") <- NULL
    if (p == 0) law <- prior("point", list(0))
    if (p > 0 && p < 1) {
      if (length(law$terms) > 1L && is.null(law$factor_law)) .unsupported("A spike in a prior shared by several terms")
      law$weight <- p
      nulls[[term]] <- prior("point", list(0), prior_weights = 1 - p)
    }
    laws[[term]] <- law
  }
  list(laws = laws, nulls = nulls)
}

.split_spike <- function(law) {
  split <- .take_spikes(list(law = .mark_spike(law)))
  list(law = split$laws$law, null = split$nulls$law)
}

# A single model averages over the spikes of its priors in every result.
.averages_spikes <- function(a) isFALSE(a$averaged) && length(a$nulls) > 0L

# A mixture has the truncation in each of its components.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Restriction of an SD prior
#'
#' @section Model and estimand of nonnegative heterogeneity:
#' Each proper continuous component with density \eqn{f} restricted to
#' nonnegative SDs has density \eqn{1_{\{t\ge0\}} f(t)/P_f(t\ge0)}.
#'
#' @section Derivation:
#' Set each eligible unbounded lower limit to zero for normalization
#' by BayesTools, retaining the original mixture probabilities and
#' any admissible atoms.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-restored-behaviour.R`.
#' @noRd
.nonnegative_law <- function(law, note) {
  truncate <- function(x) {
    if (x$lower >= 0) return(x)
    if (is.finite(x$lower) || x$upper <= 0) .invalid("Heterogeneity needs a nonnegative prior.")
    x$lower <- 0
    x
  }
  if (law$lower >= 0) return(law)
  if (inherits(law, "bt_mixture")) {
    law$laws <- lapply(law$laws, truncate)
    law$lower <- min(vapply(law$laws, `[[`, 0, "lower"))
  } else law <- truncate(law)
  warning(note, call. = FALSE)
  law
}

.rescale_law <- function(law, multiplier) {
  tryCatch(BayesTools::bt_rescale(law, multiplier),
           BayesTools_invalid_law = function(e) .invalid(paste("'rescale_priors' does not apply to a prior.", conditionMessage(e))))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scalar prior alternatives
#'
#' @section Model and estimand of the prior mixture:
#' For positive weights \eqn{a_j} and component laws \eqn{F_j}, use
#' \eqn{P(X\in A)=\sum_j a_j F_j(A)/\sum_j a_j} on the fitted scale.
#'
#' @section Derivation:
#' 1. For `tau` apply `.nonnegative_law()` first. `.rescale_law()`
#'    delegates to `BayesTools::bt_rescale()`. A multiplier \eqn{c}
#'    scales normal SDs and Student scales at fixed location, multiplies
#'    uniform endpoints, divides gamma and exponential rates and adds
#'    \eqn{\log c} to lognormal `meanlog`. Point values stay fixed.
#' 2. Keep a single law directly. Otherwise pass the component list
#'    with its relative weights to `BayesTools::bt_mixture()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-mixture-membership.R`.
#' @noRd
.scalar_mixture <- function(laws, key, multiplier) {
  if (!length(laws) || !all(vapply(laws,inherits,logical(1),"bt_law"))) {
    .invalid("Specify one or more scalar prior laws.")
  }
  laws <- lapply(laws,function(law) {
    if (key=="tau") law <- .nonnegative_law(law, "The heterogeneity prior was truncated at zero.")
    .rescale_law(law,multiplier)
  })
  if (length(laws)==1L) laws[[1L]] else BayesTools::bt_mixture(laws)
}
