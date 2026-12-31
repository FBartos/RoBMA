# Resolve the public constructors to a common request. Only data arguments
# are evaluated with columns visible. No caller environment is saved in a fit.
.invalid <- function(message) stop(errorCondition(message, class = c("RoBMA_input_error", "RoBMA_error"), call = NULL))
.unsupported <- function(operation) {
  stop(errorCondition(paste0(operation, " is not supported."),
                      class = c("RoBMA_unavailable", "RoBMA_error"), call = NULL))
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
  reserved <- intersect(design$variables, c("bias", "effect", "mu", "mu_intercept", "heterogeneity",
                                           "tau", if (!is.null(division)) c("total_heterogeneity", "R2"), "PET", "PEESE", "omega", "bias_indicator"))
  if (length(reserved)) .invalid(paste("Rename reserved moderator names:", paste(reserved, collapse = ", ")))
  scale <- if (!separate) .scale_plan(scale_formula, scale_data, multiplier, get_arg, get_arg("standardize_continuous_predictors", TRUE),
                       contrast, averaged)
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
    random$rank_one <- NULL
    variance <- list(priors = c(priors,component_scale$priors), nulls = c(nulls,component_scale$nulls),
                     group = c(group, unname(component_scale$group)))
  } else variance <- .attach_variance(priors, nulls, group, random, cluster, scale, get_arg, averaged, args)
  has_rand_rho <- ("rho" %in% names(variance$priors)) || !is.null(random$structure$cor_id) ||
    any(vapply(random$blocks, function(b) is.list(b) && (!is.null(b$cor_id) || isTRUE(b$structure %in% c("cs", "us"))), logical(1)))
  if (has_rand_rho && "rho" %in% design$variables) {
    .invalid("Rename moderator 'rho' in a model with a random-effect 'rho' parameter.")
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
       cluster_variable = if (is.name(args$cluster)) as.character(args$cluster),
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
  spec
}

# A singular sampling covariance fixes linear combinations of the estimates
# without a sampling error. If the estimates satisfy k of these constraints for
# any effects, as all pairwise contrasts of a study with several arms do, the
# likelihood grows as tau^-k next to zero. Is the posterior certainly improper,
# because the density of tau does not decrease as fast? FALSE includes the models
# in which this is unknown. The check covers every state of the effects and the
# publication bias with a prior probability, also for the null hypothesis
# sum(null$weights * effects) = null$value.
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

# Redundant estimates are refused if no value of the parameters has a density or
# if the posterior is improper. All others give a warning.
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
.zero_order <- function(law) if (is.null(law)) Inf else BayesTools::bt_zero_order(law)

# With a prior_R2() for the moderators, the heterogeneity prior is that of the
# total heterogeneity, which the moderators and the random effects divide.
.check_division <- function(args, moderators) {
  if (!moderators) .invalid("prior_R2() in 'prior_mods' needs moderators.")
  if ("prior_mods_null" %in% args) .invalid("State the inclusion of the moderators by 'inclusion' of prior_R2(), not by 'prior_mods_null'.")
}

# Is the variance of the random effects tau^2 for every study?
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
