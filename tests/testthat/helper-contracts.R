expect_finite_vector <- function(x, n = NULL, info = NULL) {

  testthat::expect_type(x, "double")
  if (!is.null(n)) {
    testthat::expect_equal(length(x), n, info = info)
  }
  testthat::expect_true(all(is.finite(x)), info = info)
}

expect_finite_table <- function(x, cols = NULL, n = NULL, min_cols = NULL,
                                info = NULL) {

  testthat::expect_s3_class(x, "data.frame")
  if (!is.null(cols)) {
    testthat::expect_true(all(cols %in% names(x)), info = info)
  }
  if (!is.null(n)) {
    testthat::expect_equal(nrow(x), n, info = info)
  }
  if (!is.null(min_cols)) {
    testthat::expect_true(ncol(x) >= min_cols, info = info)
  }
  numeric_cols <- vapply(x, is.numeric, TRUE)
  if (any(numeric_cols)) {
    testthat::expect_true(all(is.finite(as.matrix(x[, numeric_cols, drop = FALSE]))),
                          info = info)
  }
}

expect_positive <- function(x, strict = TRUE, info = NULL) {

  testthat::expect_true(all(is.finite(x)), info = info)
  if (strict) {
    testthat::expect_true(all(x > 0), info = info)
  } else {
    testthat::expect_true(all(x >= 0), info = info)
  }
}

expect_probability <- function(x, open = FALSE, info = NULL) {

  testthat::expect_true(all(is.finite(x)), info = info)
  if (open) {
    testthat::expect_true(all(x > 0 & x < 1), info = info)
  } else {
    testthat::expect_true(all(x >= 0 & x <= 1), info = info)
  }
}

expect_monotone <- function(x, direction = "increasing", strict = FALSE,
                            info = NULL) {

  delta <- diff(x)
  if (direction == "decreasing") {
    delta <- -delta
  }
  if (strict) {
    testthat::expect_true(all(delta > 0), info = info)
  } else {
    testthat::expect_true(all(delta >= 0), info = info)
  }
}

expect_valid_indicator <- function(x, values, info = NULL) {

  testthat::expect_true(all(is.finite(x)), info = info)
  testthat::expect_true(all(x == as.integer(x)), info = info)
  testthat::expect_true(all(x %in% values), info = info)
}

expect_error_cases <- function(cases, envir = parent.frame()) {

  for (case in cases) {
    testthat::expect_error(
      eval(case[["expr"]], envir = envir),
      regexp = case[["regexp"]],
      info   = case[["label"]]
    )
  }

  invisible(NULL)
}

expect_residual_vector <- function(x, n, info = NULL) {

  expect_finite_vector(x, n = n, info = info)
}

expect_residual_table <- function(x, n, check_se = TRUE, info = NULL) {

  expect_finite_table(x, cols = c("resid", "se", "z"), n = n, info = info)
  if (check_se) {
    expect_positive(x[["se"]], info = info)
  }
}

expect_hatvalues_vector <- function(x, n, info = NULL) {

  expect_finite_vector(x, n = n, info = info)
  testthat::expect_true(all(x >= 0 & x <= 1 + sqrt(.Machine$double.eps)),
                        info = info)
}

expect_dfbetas_table <- function(x, n, min_cols = 1, info = NULL) {

  testthat::expect_s3_class(x, "data.frame")
  testthat::expect_equal(nrow(x), n, info = info)
  testthat::expect_true(ncol(x) >= min_cols, info = info)

  numeric_cols <- vapply(x, is.numeric, TRUE)
  if (any(numeric_cols)) {
    values <- as.matrix(x[, numeric_cols, drop = FALSE])
    testthat::expect_true(all(is.finite(values) | is.nan(values)), info = info)
    if (any(is.nan(values))) {
      testthat::expect_true(!is.null(attr(x, "note")), info = info)
      testthat::expect_true(nzchar(attr(x, "note")), info = info)
    }
  }
}

expect_vif_table <- function(x, n_terms = NULL, info = NULL) {

  cols <- c("term", "df", "GVIF", "GVIF^(1/(2*df))")
  expect_finite_table(x, cols = cols, n = n_terms, info = info)
  testthat::expect_true(all(nzchar(x[["term"]])), info = info)
  testthat::expect_true(all(x[["df"]] >= 1), info = info)
  testthat::expect_true(all(x[["GVIF"]] >= 1 - sqrt(.Machine$double.eps)),
                        info = info)
  testthat::expect_true(
    all(x[["GVIF^(1/(2*df))"]] >= 1 - sqrt(.Machine$double.eps)),
    info = info
  )
}

expect_influence_object <- function(x, n, inf_cols, min_dfbs_cols = 1,
                                    info = NULL) {

  testthat::expect_s3_class(x, "infl.brma")
  testthat::expect_true(all(inf_cols %in% names(x[["inf"]])), info = info)
  testthat::expect_equal(nrow(x[["inf"]]), n, info = info)
  inf_values <- as.matrix(x[["inf"]][, inf_cols, drop = FALSE])
  testthat::expect_true(all(is.finite(inf_values) | is.nan(inf_values)),
                        info = info)
  if (any(is.nan(inf_values))) {
    testthat::expect_true(!is.null(attr(x, "note")), info = info)
    testthat::expect_true(nzchar(attr(x, "note")), info = info)
  }
  expect_dfbetas_table(x[["dfbs"]], n = n, min_cols = min_dfbs_cols,
                       info = info)
}

expect_brma_samples_matrix <- function(x, n_col, info = NULL) {

  testthat::expect_s3_class(x, "brma_samples")
  testthat::expect_true(is.matrix(x), info = info)
  testthat::expect_equal(ncol(x), n_col, info = info)
  testthat::expect_true(all(is.finite(unclass(x))), info = info)
}

expect_summary_heterogeneity_structure <- function(heterogeneity, expected_rows,
                                                   name) {

  columns <- c("Mean", "Median", "0.025", "0.975")

  testthat::expect_true(
    inherits(heterogeneity, "summary_heterogeneity.brma"),
    info = paste0("summary_heterogeneity class for '", name, "'")
  )
  testthat::expect_equal(
    sort(rownames(heterogeneity$estimates)),
    sort(expected_rows),
    info = paste0("summary_heterogeneity rows for '", name, "'")
  )

  estimates <- heterogeneity$estimates[expected_rows, columns, drop = FALSE]
  values    <- as.matrix(estimates)

  testthat::expect_true(
    all(is.finite(values)),
    info = paste0("summary_heterogeneity finite estimates for '", name, "'")
  )
  testthat::expect_true(
    all(values >= 0),
    info = paste0("summary_heterogeneity non-negative estimates for '", name, "'")
  )

  i2_rows <- grep("^I2", expected_rows, value = TRUE)
  if (length(i2_rows) > 0) {
    i2_values <- as.matrix(heterogeneity$estimates[i2_rows, columns, drop = FALSE])
    testthat::expect_true(
      all(i2_values >= 0 & i2_values <= 100),
      info = paste0("summary_heterogeneity I2 bounds for '", name, "'")
    )
  }

  if ("rho" %in% expected_rows) {
    rho_values <- as.matrix(heterogeneity$estimates["rho", columns, drop = FALSE])
    testthat::expect_true(
      all(rho_values >= 0 & rho_values <= 1),
      info = paste0("summary_heterogeneity rho bounds for '", name, "'")
    )
  }

  testthat::expect_true(
    all(heterogeneity$estimates["H2", columns] >= 1),
    info = paste0("summary_heterogeneity H2 bounds for '", name, "'")
  )
}

# Posterior draws carrying BayesTools draw metadata. 'x' gets the class
# 'class' (when given) and each field of '...' through
# BayesTools::posterior_metadata(); conditioning fields go into the 'condition'
# list.
with_draw_metadata <- function(x, ..., class = NULL) {

  if (!is.null(class)) {
    class(x) <- class
  }
  fields <- list(...)
  field_names <- names(fields)
  if (length(fields) > 0L &&
      (is.null(field_names) || anyNA(field_names) ||
       any(!nzchar(field_names)) || anyDuplicated(field_names))) {
    stop("Draw metadata fields must have nonempty unique names.", call. = FALSE)
  }
  for (field in field_names) {
    BayesTools::posterior_metadata(x, field) <- fields[[field]]
  }
  x
}

# A hand-built fit ('fit' holds its draws and carries its 'prior_list'
# attribute) with the BayesTools fit contract: its parameter map, draw
# geometry and contract, as JAGS_fit() attaches them.
as_bayestools_fit <- function(fit, end_state = NULL) {

  if (inherits(fit, "mcmc.list")) {
    metadata <- attributes(fit)
    metadata <- metadata[setdiff(names(metadata), c("class", "names"))]
    fit <- list(mcmc = coda::mcmc.list(lapply(fit, identity)), sample = nrow(fit[[1L]]))
    for (name in names(metadata)) attr(fit, name) <- metadata[[name]]
  }
  if (!setequal(names(fit), c("mcmc", "sample")) ||
      !is.null(attr(fit, "fit_contract", exact = TRUE))) {
    stop("Supply only synthetic chains and their sample count.")
  }
  class(fit) <- "BayesTools_fit"
  fit$monitor <- colnames(fit$mcmc[[1L]])
  designs <- attr(fit, "formula_design", exact = TRUE)
  scales <- attr(fit, "formula_scale", exact = TRUE)
  for(parameter in names(designs)){
    design <- designs[[parameter]]
    specification <- attr(design$formula_scale, "unscale_design", exact = TRUE)
    if(!identical(specification$schema_version, 2L) ||
       !identical(specification$owner_scope, "compiler") || !isFALSE(specification$complete)) next
    scale <- scales[[parameter]]
    if(is.null(scale)) scale <- design$formula_scale
    scale <- BayesTools::JAGS_formula_scale_finalize(scale, design,
      attr(fit, "prior_list", exact = TRUE), owner_scope = "fit")
    designs[[parameter]]$formula_scale <- scale
    scales[[parameter]] <- scale
  }
  if(length(designs)){
    attr(fit, "formula_design") <- designs
    attr(fit, "formula_scale") <- scales
  }
  fit <- BayesTools:::.bt_attach_parameter_map(fit)
  fit <- BayesTools:::.bt_attach_draw_geometry(fit)
  # These rows have no JAGS continuation state or version.
  fit$backend <- list(kind = "synthetic_projection")
  fit$end_state <- if (is.null(end_state)) vector("list", length(fit$mcmc)) else end_state
  BayesTools:::.bt_seal_source(BayesTools:::.bt_attach_fit_contract(fit))
}

# Synthetic controls with mocked posterior results need only a source identity.
.synthetic_constant_fit <- function() {

  as_bayestools_fit(coda::mcmc.list(coda::mcmc(matrix(numeric(), 1L, 0L))))
}

.test_bind_synthetic_fit <- function(object, fit) {

  stopifnot(is.null(object[["fit"]]), !is.null(object[["priors"]]),
            identical(BayesTools::bt_execution(fit)$backend$kind, "synthetic_projection"))
  class(object) <- setdiff(class(object), "only_priors.brma")
  object[["fit"]] <- fit
  .bind_analysis(object, "fitted")
}

# Recompute the map, geometry and source for changed synthetic coordinates.
# Validate the old source first. A cached object cannot acquire a current
# format by being passed through a replay.
.test_replay_chains <- function(fit, chains) {

  BayesTools::bt_source_id(fit)
  for (field in c("prior_list", "formula_design", "formula_scale")) {
    attr(chains, field) <- attr(fit, field, exact = TRUE)
  }
  as_bayestools_fit(chains)
}

.test_replay_rows <- function(object, draws) {

  stopifnot(length(BayesTools::bt_execution(object[["fit"]])$mcmc) == 1L)
  chains <- coda::mcmc.list(coda::mcmc(draws))
  object[["fit"]] <- .test_replay_chains(object[["fit"]], chains)
  if (inherits(object, "brma")) object <- .bind_analysis(object, "fitted")
  object
}

# The random-effect fixtures declare compiler priors on the synthetic fit.
# They have no additional outcome or scale priors at the RoBMA level.
.synthetic_random_analysis <- function(fit, averaged = TRUE) {

  object <- structure(
    list(fit = as_bayestools_fit(fit), priors = list(), data = structure(list(), random = TRUE)),
    class = c(if (averaged) "RoBMA", "brma.mv", "brma")
  )
  .bind_analysis(object, "fitted")
}

# Exercise the compiler on a declared predictor without fitting JAGS.
.compile_test_predictor <- function(predictors, parameter) {

  spec <- predictors[[parameter]]
  stopifnot(inherits(spec, "bt_predictor"))
  BayesTools::JAGS_formula(
    formula = spec$formula, parameter = parameter, data = spec$data,
    prior_list = spec$priors, formula_scale = spec$scale,
    prior_random = spec$random, random_effects_compile = spec$compile
  )
}

.compile_test_predictors <- function(data, priors) {

  predictors <- .model_predictors(data, priors)
  compiled <- lapply(names(predictors), function(parameter) {
    .compile_test_predictor(predictors, parameter)
  })
  names(compiled) <- names(predictors)
  compiled
}

# The pointwise log-likelihood that known-V fits with an estimate-level random
# intercept target: the log score of each estimate conditional on the other
# estimate of its 2 x 2 known-V dependency block,
#   y_i | y_j ~ N(mu + S_ij / S_jj (y_j - mu), S_ii - S_ij^2 / S_jj)
# with S = V + tau^2 I, evaluated analytically at every draw of 'fit' (draws
# x estimates; 'tau' is the estimate-level SD 'sd_name').
known_v_pair_conditional_log_lik <- function(fit, yi, V,
                                             sd_name = "mu__xREx__estimate_intercept") {

  partners <- lapply(seq_len(nrow(V)), function(i) setdiff(which(V[i, ] != 0), i))
  if (any(lengths(partners) != 1L)) {
    stop("A pair-conditional reference requires exactly one partner per row.",
         call. = FALSE)
  }
  draws <- as.matrix(coda::as.mcmc.list(fit[["fit"]]))
  vapply(seq_len(nrow(V)), function(i) {
    j <- partners[[i]]
    vapply(seq_len(nrow(draws)), function(s) {
      mu    <- draws[s, "mu_intercept"]
      Sigma <- V + diag(draws[s, sd_name]^2, nrow(V))
      stats::dnorm(
        yi[[i]],
        mean = mu + Sigma[i, j] / Sigma[j, j] * (yi[[j]] - mu),
        sd   = sqrt(Sigma[i, i] - Sigma[i, j]^2 / Sigma[j, j]),
        log  = TRUE
      )
    }, numeric(1))
  }, numeric(nrow(draws)))
}

# A fitted-object stand-in with the BayesTools fit contract: a root allocation
# of a gamma SD to one gated component (inclusion gate with prior probability
# 0.5), split by a child allocation over the blocks 'study' and 'esid' with
# Dirichlet(1, 1) shares, and synthetic draws: SD 1:4, root gate
# 'root_gate', and shares (.25, .75). With 'study_gate' the child allocation
# also has an inclusion gate on 'study' with these draws.
shared_gate_random_object <- function(root_gate = c(0, 1, 0, 1),
                                      study_gate = NULL) {

  mods <- data.frame(study = factor(c("a", "a", "b", "b")),
                     esid = factor(1:4))
  result <- BayesTools::JAGS_formula(
    formula = ~ 1 + random(1 | study, name = "study", covariance = "diag") +
      random(1 | esid, name = "esid", covariance = "diag"),
    parameter = "mu",
    data = mods,
    prior_list = list(intercept = BayesTools::prior("normal", list(0, 1))),
    prior_random = BayesTools::prior_random(allocation = list(
      BayesTools::random_variance_allocation(
        name = "root", terms = c(component = "component_gated"),
        sd = BayesTools::prior("gamma", list(2, 2)),
        inclusion = list(component = BayesTools::prior("spike", list(location = .5)))
      ),
      BayesTools::random_variance_allocation(
        name = "split", terms = c(study = "study", esid = "esid"),
        parent = BayesTools::allocation_ref("root", "component"),
        weights = BayesTools::prior("dirichlet", list(alpha = c(1, 1))),
        inclusion = if (!is.null(study_gate)) {
          list(study = BayesTools::prior("spike", list(location = .5)))
        }
      )
    ))
  )
  design <- result[["formula_design"]]
  root   <- design[["random_allocations"]][["root"]]
  split  <- design[["random_allocations"]][["split"]]
  weight <- split[["weight_name"]]
  samples <- cbind(
    mu_intercept = c(.1, .2, .3, .4),
    tau          = 1:4,
    gate         = root_gate,
    w1           = .25,
    w2           = .75,
    eta1         = 1,
    eta2         = 3
  )
  colnames(samples) <- c(
    "mu_intercept", root[["source_node"]],
    root[["inclusion"]][["component"]][["indicator_name"]],
    paste0(weight, "[", 1:2, "]"),
    paste0("prior_par_eta_", weight, "[", 1:2, "]")
  )
  if (!is.null(study_gate)) {
    samples <- cbind(samples, study_gate)
    colnames(samples)[ncol(samples)] <-
      split[["inclusion"]][["study"]][["indicator_name"]]
  }
  fit <- coda::mcmc.list(coda::mcmc(samples))
  attr(fit, "prior_list")     <- result[["prior_list"]]
  attr(fit, "formula_design") <- list(mu = design)

  .synthetic_random_analysis(fit)
}

# A fitted-object stand-in with the BayesTools fit contract whose 'mu'
# formula has a diag block 'g' (intercept and slope of 'x') with an
# SD-component allocation 'gc': a half-normal SD split by Dirichlet(1, 2)
# weights on the mean-variance scale, so each component SD is the source SD
# times sqrt(2 * weight). 'draws' maps the roles "source", "weight" (two
# columns) and "eta" (two columns; optional) to their values.
sd_component_allocation_object <- function(draws,
    source_prior = BayesTools::prior("normal", list(0, 1), list(0, Inf))) {

  result <- BayesTools::JAGS_formula(
    formula      = ~ 1 + random(1 + x | g, name = "g", covariance = "diag"),
    parameter    = "mu",
    data         = data.frame(g = factor(c("a", "a", "b", "b")),
                              x = c(-1, 0, 1, 2)),
    prior_list   = list(intercept = BayesTools::prior("normal", list(0, 1))),
    prior_random = BayesTools::prior_random(allocation = list(
      BayesTools::random_variance_allocation(
        name = "gc", terms = "g", target = "sd_component",
        scale = "mean_variance",
        sd = source_prior,
        weights = BayesTools::prior("dirichlet", list(alpha = c(1, 2)))
      )
    ))
  )
  design     <- result[["formula_design"]]
  allocation <- design[["random_effects"]][[1L]][["sd_binding"]][["allocations"]][[1L]]
  weight     <- allocation[["weight_name"]]
  samples    <- cbind(
    mu_intercept = 0,
    draws[["source"]],
    draws[["weight"]],
    draws[["eta"]]
  )
  colnames(samples) <- c(
    "mu_intercept", allocation[["source"]][["name"]],
    paste0(weight, "[", 1:2, "]"),
    if (!is.null(draws[["eta"]])) paste0("prior_par_eta_", weight, "[", 1:2, "]")
  )
  fit <- coda::mcmc.list(coda::mcmc(samples))
  attr(fit, "prior_list")     <- result[["prior_list"]]
  attr(fit, "formula_design") <- list(mu = design)

  .synthetic_random_analysis(fit)
}

# BayesTools posterior density and ordinate metadata built from the fields
# of a hand-written fixture list through the BayesTools constructors (the
# only accepted form); a 'status' field is the constructors' own.
as_posterior_density <- function(fields) {

  fields[["status"]] <- NULL
  do.call(BayesTools::posterior_density_attribute, fields)
}

as_posterior_ordinate <- function(fields) {

  fields[["status"]] <- NULL
  do.call(BayesTools::posterior_ordinate_attribute, fields)
}

# BayesTools label parts of a hand-built catalog quantity: the structured
# parts from which BayesTools renders the quantity's labels, with the
# quantity's canonical name as their selector.
catalog_label_parts <- function(selector, components, formula_parameter = "",
                                levels = character(), random = NULL) {

  BayesTools:::.bt_label_parts(
    components        = components,
    formula_parameter = formula_parameter,
    levels            = levels,
    random            = random,
    selector          = selector
  )
}

# The BayesTools::prior_ordinate_status() table of values whose prior
# ordinates are regular and exactly classified (eligible point hypotheses).
eligible_ordinate_status <- function(values) {

  data.frame(
    value               = values,
    eligible            = TRUE,
    condition           = NA_character_,
    reason              = NA_character_,
    continuous_behavior = "regular",
    stringsAsFactors    = FALSE
  )
}

# The 'targets' table (schema version 2) of a
# BayesTools_formula_coefficient_transform fixture: each target's map type,
# and the support of its map (positive for maps with an exp output).
formula_transform_targets <- function(map_types, output_transforms) {

  targets <- names(map_types)
  out <- data.frame(
    target            = targets,
    structural_status = "dependent",
    fixed_value       = NA_real_,
    reason            = "",
    map_type          = unname(map_types),
    stringsAsFactors  = FALSE
  )
  out[["support"]] <- lapply(targets, function(target) {
    if (identical(unname(output_transforms[target]), "exp")) {
      c(0, Inf)
    } else {
      c(-Inf, Inf)
    }
  })
  out
}

# A fitted-object stand-in with a gated total-variance allocation of a
# half-normal SD over 'study' (inclusion gate with prior probability 0.5) and
# 'esid' (ungated), Dirichlet(1, 1) shares, and synthetic draws.
gated_random_object <- function(n = 200L) {

  result <- BayesTools::JAGS_formula(
    formula = ~ 1 + random(1 | study, name = "study", covariance = "diag") +
      random(1 | esid, name = "esid", covariance = "diag"),
    parameter = "mu",
    data = data.frame(study = factor(c("a", "a", "b", "b")), esid = factor(1:4)),
    prior_list = list(intercept = BayesTools::prior("normal", list(0, 1))),
    prior_random = BayesTools::prior_random(
      sd = BayesTools::prior("gamma", list(2, 2)),
      allocation = list(BayesTools::random_variance_allocation(
        name = "split", terms = c(study = "study", esid = "esid"),
        sd = BayesTools::prior("normal", list(0, 1), list(0, Inf)),
        inclusion = list(study = BayesTools::prior("spike", list(location = .5)))
      ))
    )
  )
  share <- seq(0.02, 0.98, length.out = n)
  samples <- cbind(
    mu_intercept = rep(c(-0.1, 0.1), length.out = n),
    mu__xRE_ALLOCx_split__allocation_sd = 0.3 + 0.4 * share,
    "mu__xRE_ALLOCx_split__weight[1]" = share,
    "mu__xRE_ALLOCx_split__weight[2]" = 1 - share,
    mu__xRE_ALLOCx_split__include_study_indicator = rep(c(0, 1), length.out = n)
  )
  fit <- coda::mcmc.list(coda::mcmc(samples))
  attr(fit, "prior_list") <- result[["prior_list"]]
  attr(fit, "formula_design") <- list(mu = result[["formula_design"]])

  .synthetic_random_analysis(fit)
}

# A fitted-object stand-in with one ungated random-intercept SD with prior
# 'prior' and constant draws 0.2 (a sampled quantity whose retained draws
# happen to be constant, or a structural one for a spike prior). The explicit
# varying control preserves those declarations and supplies spread for KDE.
single_sd_random_object <- function(prior, varying_draws = FALSE) {

  result <- BayesTools::JAGS_formula(
    formula = ~ 1 + random(1 | study, name = "study", covariance = "diag"),
    parameter = "mu",
    data = data.frame(study = factor(c("a", "a", "b", "b"))),
    prior_list = list(intercept = BayesTools::prior("normal", list(0, 1))),
    prior_random = BayesTools::prior_random(sd = prior)
  )
  sd_name <- result[["formula_design"]][["random_effects"]][[1L]][["sd_parameter_names"]]
  samples <- cbind(mu_intercept = seq(-.2, .2, length.out = 20L), sd = .2)
  colnames(samples)[2L] <- sd_name
  if (varying_draws) {
    samples[, sd_name] <- seq(.1, .7, length.out = 20L)
  }
  fit <- coda::mcmc.list(coda::mcmc(samples))
  attr(fit, "prior_list") <- result[["prior_list"]]
  attr(fit, "formula_design") <- list(mu = result[["formula_design"]])

  .synthetic_random_analysis(fit, averaged = FALSE)
}

# A fitted-object stand-in with a nested variance allocation: a gamma SD
# allocated over the blocks 'study' and 'drug', and the study share split
# over the intercept and slope SD components of 'study'. The study
# components multiply two Dirichlet shares, which have an exact prior
# density. With 'levels = 3L', the root allocates over 'site' and a branch
# that 'middle' allocates over 'study' and 'drug': the study components
# multiply three shares, which BayesTools gives a plotting density whose
# ordinates are not structurally exact. All draws are 0.5 unless the
# explicit continuous KDE control is requested (two levels only).
nested_allocation_random_object <- function(varying_draws = FALSE, levels = 2L) {

  stopifnot(levels %in% c(2L, 3L), !(varying_draws && levels == 3L))
  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug  = factor(c("a", "b", "a", "b")),
    site  = factor(c("u", "v", "v", "u")),
    x     = c(-1, 0, 1, 2)
  )
  scale_prior <- BayesTools::prior("gamma", list(2, 2))
  if (levels == 2L) {
    formula <- ~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag")
    upper <- list(root = BayesTools::random_variance_allocation(
      name = "root", terms = c(study = "study", drug = "drug"), sd = scale_prior
    ))
    parent <- BayesTools::allocation_ref("root", "study")
  } else {
    formula <- ~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag") +
      random(1 | site, name = "site", covariance = "diag")
    upper <- list(
      root = BayesTools::random_variance_allocation(
        name = "root", terms = c(branch = "branch", site = "site"), sd = scale_prior
      ),
      middle = BayesTools::random_variance_allocation(
        name = "middle", terms = c(study = "study", drug = "drug"),
        parent = BayesTools::allocation_ref("root", "branch")
      )
    )
    parent <- BayesTools::allocation_ref("middle", "study")
  }
  result <- BayesTools::JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = BayesTools::prior("normal", list(0, 1))),
    prior_random = do.call(BayesTools::prior_random, c(upper, list(
      split = BayesTools::random_variance_allocation(
        name = "split", terms = "study", target = "sd_component", parent = parent
      )
    )))
  )
  prior_list <- result[["prior_list"]]
  columns <- unique(unlist(lapply(names(prior_list), function(parameter) {
    BayesTools:::.prior_linear_prior_columns(parameter, prior_list[[parameter]])
  })))
  samples <- matrix(.5, 4L, length(columns), dimnames = list(NULL, columns))
  if (varying_draws) {
    # Synthetic continuous controls for KDE consumer tests. The compiler
    # declares every source/share column; this is not complete sampler replay.
    design <- result[["formula_design"]]
    root <- design[["random_allocations"]][["root"]]
    split <- design[["random_allocations"]][["split"]]
    name_map <- design[["name_map"]]
    intercept <- name_map[["jags_name"]][name_map[["kind"]] == "fixed" &
      name_map[["term"]] == "intercept"]
    root_weights <- BayesTools:::.prior_linear_prior_columns(
      root[["weight_name"]], prior_list[[root[["weight_name"]]]]
    )
    split_weights <- BayesTools:::.prior_linear_prior_columns(
      split[["weight_name"]], prior_list[[split[["weight_name"]]]]
    )
    stopifnot(length(intercept) == 1L, length(root_weights) == 2L,
      length(split_weights) == 2L, all(c(intercept, root[["source_node"]],
        root_weights, split_weights) %in% columns))
    samples <- matrix(.5, 20L, length(columns), dimnames = list(NULL, columns))
    share <- seq(.1, .9, length.out = 20L)
    samples[, intercept] <- seq(-.2, .2, length.out = 20L)
    samples[, root[["source_node"]]] <- seq(.1, .7, length.out = 20L)
    samples[, root_weights] <- cbind(share, 1 - share)
    samples[, split_weights] <- cbind(1 - share, share)
  }
  # A BayesTools fit whose draws can be replaced with prior draws.
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = if (varying_draws) 20L else 4L),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_design") <- list(mu = result[["formula_design"]])

  .synthetic_random_analysis(fit, averaged = FALSE)
}

# Independent Savage-Dickey ingredients of the original-scale heterogeneity
# intercept of a log-intercept scale regression on one standardized
# continuous predictor 'slope': tau_0 = b0 exp(-c b1), with the fitted
# intercept b0 ~ Normal(m0, s0) truncated to [0, Inf), the fitted slope
# b1 ~ Normal(m1, s1), and c = mean / sd of the predictor. The prior ordinate
# at 'value' is the scale-product integral over the slope,
#   f(y) = int f_b0(y exp(c t)) exp(c t) phi(t; m1, s1) dt,
# by numerical integration over m1 +- 40 s1 in log space (relative tolerance
# 1e-12); the posterior ordinate is the Gaussian kernel sum of the draws of
# tau_0 (from the fitted MCMC columns) reflected at the support bound 0, with
# bandwidth bw.nrd0.
exp_affine_scale_intercept_reference <- function(fit, slope, value) {

  priors  <- fit[["priors"]][["scale"]]
  scaling <- attr(fit[["fit"]], "formula_scale")[["log_tau"]][[paste0("log_tau_", slope)]]
  shift   <- scaling[["mean"]] / scaling[["sd"]]
  b0 <- priors[["intercept"]]
  b1 <- priors[[slope]]
  stopifnot(
    identical(b0[["distribution"]], "normal"),
    identical(b0[["truncation"]][["lower"]], 0),
    identical(b0[["truncation"]][["upper"]], Inf),
    identical(b1[["distribution"]], "normal")
  )
  log_f_b0 <- function(u) {
    stats::dnorm(u, b0[["parameters"]][["mean"]], b0[["parameters"]][["sd"]], log = TRUE) -
      stats::pnorm(0, b0[["parameters"]][["mean"]], b0[["parameters"]][["sd"]],
                   lower.tail = FALSE, log.p = TRUE)
  }
  limits <- b1[["parameters"]][["mean"]] + c(-40, 40) * b1[["parameters"]][["sd"]]
  prior  <- stats::integrate(function(t) {
    exp(log_f_b0(value * exp(shift * t)) + shift * t +
          stats::dnorm(t, b1[["parameters"]][["mean"]], b1[["parameters"]][["sd"]], log = TRUE))
  }, limits[[1L]], limits[[2L]], rel.tol = 1e-12, subdivisions = 1000L)[["value"]]
  mcmc  <- as.matrix(BayesTools::bt_execution(fit[["fit"]])[["mcmc"]])
  draws <- unname(mcmc[, "log_tau_intercept"] * exp(-shift * mcmc[, paste0("log_tau_", slope)]))
  bandwidth <- stats::bw.nrd0(draws)

  list(
    shift     = shift,
    draws     = draws,
    prior     = prior,
    posterior = mean(stats::dnorm(value, draws, bandwidth) +
                       stats::dnorm(value, -draws, bandwidth))
  )
}

# hypothesis() is a thin entry over the BayesTools hypothesis engine
# (BayesTools::hypothesis_BF_model()); the plans, their statuses, and the
# session cache live in BayesTools. These helpers read them through the RoBMA
# providers (hypothesis_provider() of a fit or of marginal means): the plans of
# the statements of a hypothesis (RoBMA's 'standardized' is the opposite of the
# engine's 'transform_scaled'), the cache of an object's plans, the plan of a
# marginal-means statement, and the status of a density method for a plan with
# the default settings of the method (NULL when the method evaluates the
# statement, otherwise the refusal). The engine functions are BayesTools
# internals, so a change of the engine shows in these helpers first.
engine_provider <- function(object) {

  BayesTools::hypothesis_provider(object)
}


# The provider fields that the selection of a parameter and the fitted formula
# metadata read, for a stand-in object that is no fitted brma object: the
# component vocabulary of the brma objects, the wording of a request to refit,
# and the catalog metadata of 'object' (when given).
engine_selection_provider <- function(object = NULL) {

  list(
    object      = object,
    fit         = if (is.null(object)) list() else object[["fit"]],
    build       = "RoBMA/BayesTools",
    refit_class = "RoBMA_refit_required",
    components  = list(
      values   = c("auto", "mods", "location", "scale", "bias", "random"),
      synonyms = c(location = "mods"),
      default  = "auto",
      refused  = c(bias = "Hypothesis tests for publication-bias parameters are not supported."),
      random   = "random",
      advice   = "Set 'component' to 'mods'/'location', 'scale', or 'random'."
    ),
    metadata    = function() .brma_parameter_catalog_metadata(object)
  )
}


engine_plan_cache <- function(object = NULL) {

  BayesTools:::.hypothesis_model_plan_cache(
    if (!is.null(object)) engine_provider(object)
  )
}


engine_plans <- function(object, hypothesis, component = "auto",
                         standardized = FALSE, conditional = FALSE,
                         metadata = NULL, n_samples = 10000L,
                         provider = engine_provider(object),
                         cache = BayesTools:::.hypothesis_model_plan_cache(provider)) {

  BayesTools:::.hypothesis_model_plans(
    provider         = provider,
    hypothesis       = hypothesis,
    component        = component,
    transform_scaled = !standardized,
    conditional      = conditional,
    metadata         = metadata,
    n_samples        = n_samples,
    cache            = cache
  )
}


engine_plan_marginal_means <- function(means, statement, parameter = NULL,
                                       conditional = TRUE, cache = NULL) {

  BayesTools:::.hypothesis_model_plan_marginal_means(
    provider    = engine_provider(means),
    statement   = statement,
    parameter   = parameter,
    conditional = conditional,
    cache       = cache
  )
}


engine_plan_status <- function(plan, object, method,
                               provider = engine_provider(object)) {

  BayesTools:::.hypothesis_model_quantities_status(plan, provider, method)
}


# The ordinates of scalar point values, computed by the qCMDE/IWMDE backend of
# the hypothesis engine for the request the engine makes: 'posterior' are the
# draws of the evaluated quantity, which carry its prior density (taken from
# 'raw_posterior' when that has one), 'value' the requested values (on the
# displayed scale when a 'display_transform' maps the evaluated quantity), and
# 'parameter_spec' the target the provider declares (NULL: the primitive
# target of the draws).
engine_attach_scalar <- function(posterior, raw_posterior = posterior, context,
                                 estimate_cache, parameter, parameter_label,
                                 value, conditional = NULL, n_points, samples,
                                 target_relative_mcse, normalization_points,
                                 normalization_prob, density_method,
                                 integration_control = NULL,
                                 parameter_spec = NULL,
                                 display_transform = NULL) {

  prior_density <- BayesTools::posterior_metadata(raw_posterior, "prior_density")
  if (!is.null(prior_density)) {
    BayesTools::posterior_metadata(posterior, "prior_density") <- prior_density
  }

  .hypothesis_density_attach_scalar(
    posterior      = posterior,
    request        = list(
      parameter         = parameter,
      label             = parameter_label,
      values            = value,
      conditional       = conditional,
      density_method    = density_method,
      spec              = parameter_spec,
      display_transform = display_transform
    ),
    control        = list(
      n_points             = n_points,
      samples              = samples,
      target_relative_mcse = target_relative_mcse,
      normalization_points = normalization_points,
      normalization_prob   = normalization_prob,
      integration_control  = integration_control
    ),
    context        = context,
    estimate_cache = estimate_cache
  )
}


# The table with the warnings and diagnostics of the ordinates stored on
# 'posterior' lifted to its rows, as the engine does after a qCMDE/IWMDE group
# is evaluated.
engine_append_warnings <- function(table, posterior, density_method = "qCMDE") {

  BayesTools:::.hypothesis_model_append_ordinate_warnings(
    table     = table,
    posterior = posterior,
    backend   = .hypothesis_density_backend(density_method),
    request   = list()
  )
}


# The marginal means of a marginal-means object with the ordinates that the
# qCMDE/IWMDE backend of the hypothesis engine attaches (or keeps) for the point
# values of 'hypothesis' on the 'inference_type' marginal means of 'parameter'.
# 'density_control' are the normalized settings of the method.
engine_marginal_attach <- function(object, parameter, hypothesis,
                                   density_method, density_control,
                                   inference_type = "conditional") {

  BayesTools:::.hypothesis_model_marginal_attach(
    provider        = engine_provider(object),
    backend         = .hypothesis_density_backend(density_method),
    plan            = list(kind = "marginal_mean", inference_type = inference_type),
    parameter       = parameter,
    hypothesis      = hypothesis,
    inference_type  = inference_type,
    density_control = density_control
  )[["provider"]]
}


# The original-scale route of a fitted formula coefficient (its map type,
# support, weights, and the refusal of an unsupported map), as hypothesis()
# words it. 'fit' is a brma object or its BayesTools fit.
engine_formula_route <- function(fit, parameter, target) {

  BayesTools::JAGS_formula_coefficient_route(
    fit         = if (inherits(fit, "BayesTools_fit")) fit else fit[["fit"]],
    parameter   = parameter,
    target      = target,
    caller      = "hypothesis()",
    refit_class = "RoBMA_refit_required"
  )
}


# Every alias hypothesis_quantities() lists names its row's quantity: the
# plan of '<alias> = 0' with the row's component, which hypothesis()
# executes, is the plan of that quantity. The alias of a factor term (a row
# with a 'bracket') also names each of its levels: the plan of
# '<alias>[<level>] = 0' with the row's component resolves the level of the
# row's quantity.
.expect_aliases_resolve <- function(object, quantities, info,
                                    metadata = .brma_parameter_catalog_metadata(object),
                                    cache = engine_plan_cache(object)) {

  plan_of <- function(reference, component) {
    tryCatch(
      engine_plans(
        object     = object,
        hypothesis = paste0("`", reference, "` = 0"),
        component  = component,
        metadata   = metadata,
        cache      = cache
      )[[1L]],
      error = function(error) error
    )
  }
  expect_plan <- function(plan, row, case) {
    expect_false(inherits(plan, "error"), info = paste(
      case, if (inherits(plan, "error")) conditionMessage(plan)
    ))
    if (!inherits(plan, "error")) {
      expect_identical(
        c(plan[["parameter"]], plan[["component"]]),
        c(row[["parameter"]], row[["component"]]),
        info = case
      )
    }
    !inherits(plan, "error")
  }
  entries <- metadata[["entries"]]

  for (i in seq_len(nrow(quantities))) {
    row  <- quantities[i, , drop = FALSE]
    case <- paste(info, row[["component"]], row[["alias"]])
    expect_plan(plan_of(row[["alias"]], row[["component"]]), row, case)
    if (is.na(row[["bracket"]])) {
      next
    }
    entry <- entries[entries[["parameter"]] == row[["parameter"]] &
                       entries[["component"]] == row[["component"]], ,
                     drop = FALSE]
    levels <- BayesTools:::.hypothesis_model_plan_term_levels(
      metadata,
      as.list(entry[1L, setdiff(names(entry), "aliases"), drop = FALSE])
    )
    expect_gt(nrow(levels), 0L)
    for (j in seq_len(nrow(levels))) {
      level      <- levels[["level"]][[j]]
      level_case <- paste0(case, "[", level, "]")
      plan <- plan_of(paste0(row[["alias"]], "[", level, "]"), row[["component"]])
      if (expect_plan(plan, row, level_case)) {
        expect_identical(
          unique(plan[["selected"]][["resolution"]][["occurrences"]][["quantity_id"]]),
          levels[["quantity_id"]][[j]],
          info = level_case
        )
      }
    }
  }

  invisible(quantities)
}


# An admitted qCMDE/IWMDE statement may still be refused by the numerical
# diagnostics of its ordinate; a construction error (other than a chain
# coverage refusal) or any other error is not such a refusal.
.is_permitted_plan_refusal <- function(out, precomputed) {

  precomputed && inherits(out, "RoBMA_density_ordinate_error") &&
    (!inherits(out, "iwmde_construction_error") ||
       inherits(out, "RoBMA_density_chain_coverage"))
}


# hypothesis() evaluates a statement exactly when its plan admits the method,
# and otherwise stops with the plan's refusal (its first class and message).
# hypothesis_quantities() renders the same plans, and lists aliases that name
# their rows' quantities. qCMDE/IWMDE statements the plans admit are
# evaluated for the first point and contrast statement of each object
# ('run_precomputed'), with a small density budget.
# The statement as its plan was written. Refusal messages name the statement
# in this notation, which its rendered rewrite does not keep ("a = b" renders
# as "a - b = 0").
.plan_statement_text <- function(plan) {

  statement <- plan[["statement"]][["statements"]][[1L]]
  if (isTRUE(statement[["explicit"]])) {
    return(paste(statement[["left"]][["label"]], "vs", statement[["right"]][["label"]]))
  }
  statement[["left"]][["label"]]
}

# Whether the refusal of a plan is raised before the density method is
# consulted: .hypothesis_model_plan_status() returns the refusal of the whole
# plan (fixed quantities, unsupported statements) and then the refusal of a
# point target (its prior ordinate) for every method, and hypothesis() checks
# every plan before it evaluates one. The refusals that follow (of the source
# draws, the capability of the backend, and the quantity's own refusal of the
# method) depend on the method.
.plan_refusal_precedes_method <- function(plan) {

  if (!is.null(plan[["refusal"]])) {
    return(TRUE)
  }
  isTRUE(plan[["point"]]) && any(vapply(plan[["targets"]], function(target) {
    !is.null(BayesTools:::.hypothesis_model_plan_target_refusal(target))
  }, logical(1)))
}

.expect_plans_consistent <- function(object, info, run_precomputed = TRUE) {

  metadata   <- .brma_parameter_catalog_metadata(object)
  quantities <- hypothesis_quantities(object)
  provider   <- engine_provider(object)
  cache      <- BayesTools:::.hypothesis_model_plan_cache(provider)
  .expect_aliases_resolve(object, quantities, info, metadata, cache)
  control    <- list(n_points = 20, samples = 50)
  run <- function(statement, component, method) {
    tryCatch(
      suppressWarnings(hypothesis(
        object, statement, component = component, density_method = method,
        density_control = if (method %in% c("qCMDE", "IWMDE")) control,
        seed = 1, n_samples = 500
      )),
      error = function(error) error
    )
  }
  ran_precomputed <- character()
  successful_precomputed <- character()
  refused_precomputed <- character()
  entries <- metadata[["entries"]]
  entries <- entries[entries[["component"]] != "bias", , drop = FALSE]
  for (i in seq_len(nrow(entries))) {
    entry <- as.list(entries[i, setdiff(names(entries), "aliases"), drop = FALSE])
    rows  <- quantities[quantities[["parameter"]] == entry[["parameter"]] &
                          quantities[["component"]] == entry[["component"]], ,
                        drop = FALSE]
    plans <- BayesTools:::.hypothesis_model_quantities_plans(
      provider, entry, metadata, cache, transform_scaled = TRUE
    )
    rendered <- BayesTools:::.hypothesis_model_quantities_render_plans(
      plans    = plans,
      bracket  = identical(entry[["role"]], "formula_coefficient_group"),
      provider = provider
    )
    row_info <- paste(info, entry[["parameter"]])
    expect_gt(nrow(rows), 0L)
    for (column in c("point_test", "direction_test", "contrast_test",
                     "point_test_methods", "contrast_test_methods", "reason")) {
      expect_identical(
        unique(rows[[column]]), rendered[[column]],
        info = paste(row_info, column)
      )
    }
    for (type in c("point", "region", "contrast")) {
      for (plan in plans[[type]]) {
        statement <- .plan_statement_text(plan)
        methods   <- BayesTools:::.hypothesis_model_quantities_methods(provider)
        # Certification runs every refusal with every method. The standard
        # profile runs a refusal that precedes the density method (the plan's
        # own and its point targets', .plan_refusal_precedes_method()) with the
        # first method, KDE, and compares the plan status of the other methods
        # with it: hypothesis() raises that refusal before it reaches the
        # method, so the qCMDE/IWMDE runs would repeat the KDE one. Refusals
        # that depend on the method, and every comparison of an admitted
        # statement, keep every method.
        first_refusal  <- engine_plan_status(plan, object, methods[[1L]], provider)
        shared_refusal <- !is_certification_profile() && !is.null(first_refusal) &&
          .plan_refusal_precedes_method(plan)
        for (method in methods) {
          refusal <- engine_plan_status(plan, object, method, provider)
          case    <- paste(row_info, statement, method)
          if (shared_refusal && !identical(method, methods[[1L]])) {
            expect_identical(
              refusal[c("class", "reason")], first_refusal[c("class", "reason")],
              info = case
            )
            next
          }
          precomputed <- method %in% c("qCMDE", "IWMDE")
          if (is.null(refusal) && precomputed &&
              (!run_precomputed || paste(type, method) %in% ran_precomputed ||
                 identical(type, "region"))) {
            next
          }
          out <- run(statement, entry[["component"]], method)
          if (is.null(refusal)) {
            # An admitted statement runs; qCMDE/IWMDE ordinates may still be
            # rejected by their numerical diagnostics.
            permitted_refusal <- .is_permitted_plan_refusal(out, precomputed)
            expect_false(
              inherits(out, "error") && !permitted_refusal,
              info = paste(case, if (inherits(out, "error")) conditionMessage(out))
            )
            if (precomputed) {
              ran_precomputed <- c(ran_precomputed, paste(type, method))
              if (!inherits(out, "error")) {
                successful_precomputed <- c(successful_precomputed, paste(type, method))
              } else if (permitted_refusal) {
                refused_precomputed <- c(refused_precomputed, paste(type, method))
              }
            }
          } else {
            expect_s3_class(out, refusal[["class"]][[1L]])
            expect_identical(conditionMessage(out), refusal[["reason"]], info = case)
          }
        }
      }
    }
  }

  if (run_precomputed) {
    message("Admitted precomputed checks (", info, "): attempted=", length(ran_precomputed),
      " [", paste(ran_precomputed, collapse = ", "), "], successful=", length(successful_precomputed),
      " [", paste(successful_precomputed, collapse = ", "), "], permitted_refusal=", length(refused_precomputed),
      " [", paste(refused_precomputed, collapse = ", "), "].")
  }
  invisible(quantities)
}
