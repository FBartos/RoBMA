# The replays are built once per file, by the first test that asks for them.
# The tests only read them: none modifies one, mocks a function it is built
# with, or depends on a session cache.
.draw_summary_replays <- new.env(parent = emptyenv())
.draw_summary_shared <- function(key, build) {

  if (is.null(.draw_summary_replays[[key]])) {
    .draw_summary_replays[[key]] <- build()
  }

  .draw_summary_replays[[key]]
}
.draw_summary_har <- function(scaled = FALSE, time = c(1, 2, 1, 2)) {

  .draw_summary_shared(paste("har", scaled, toString(time)),
    function() review_heterogeneity_har_replay(scaled = scaled, time = time))
}
.draw_summary_parent <- function(role) {

  .draw_summary_shared(paste("parent", role),
    function() review_heterogeneity_parent_replay(role))
}

test_that("finite component SDs reject an overflowing total variance", {

  component <- matrix(sqrt(.75 * .Machine$double.xmax), 2L, 1L)
  expect_true(all(is.finite(component)))
  expect_error(.total_brma_mv_heterogeneity_samples(list(component, component)),
    "Total heterogeneity requires finite nonnegative variance.", fixed = TRUE)
  expect_identical(.total_brma_mv_heterogeneity_samples(list(matrix(0, 2L), matrix(0, 2L))), matrix(0, 2L))
  expect_equal(.total_brma_mv_heterogeneity_samples(list(matrix(3, 2L), matrix(4, 2L))), matrix(5, 2L))
})

test_that("completed allocations resolve to the authoritative prepared binding", {

  x <- .draw_summary_har(scaled = TRUE)
  original <- .fitted_formula_design(x$object, "mu", required = TRUE)
  complete <- .brma_mv_resolve_sd_component_allocation(
    original$random_allocations[[1L]], original)
  expect_gt(length(complete$leaf_terms), 1L)
  prepared <- .brma_mv_pooled_formula_design(x$object)
  allocation <- .brma_mv_resolve_sd_component_allocation(complete, prepared)
  # The pooled design reads the batched pooled row SD columns, not values functions.
  expect_null(allocation$source$source$values)
  expect_identical(allocation$source,
    prepared$random_effects[[1L]]$sd_binding$allocations[[1L]]$source)
})

test_that("RoBMA formula groups honor supplied source rows and current recipes", {

  object <- review_factor_replay(c("a", "b", "c"), "treatment",
    distribution = "normal", n = 24L)
  catalog <- .brma_parameter_catalog_metadata(object)[["catalog"]]
  group <- catalog[["quantities"]]
  group <- group[group[["provider"]] == "RoBMA" &
    group[["role"]] == "formula_coefficient_group", , drop = FALSE]
  expect_equal(nrow(group), 1L)
  selection <- BayesTools::parameter_catalog_resolve(
    catalog, alias = group[["canonical_name"]], namespace = group[["namespace"]],
    component = group[["component"]]
  )
  dependencies <- group[["extraction_key"]][[1L]][["dependencies"]]
  supplied <- matrix(seq_len(14L) / 10, nrow = 7L,
    dimnames = list(NULL, dependencies))
  original <- serialize(object[["fit"]], NULL)
  for (source in list(supplied, coda::mcmc(supplied, start = 101, thin = 3))) {
    draws <- BayesTools::parameter_draws(object, selection, model_samples = source)
    expect_identical(as.matrix(draws), supplied)
    expect_identical(attr(draws[[1L]], "mcpar"),
      if (inherits(source, "mcmc")) c(101, 119, 3) else c(1, 7, 1))
  }
  reordered <- cbind(extra = 1:7, supplied[7:1, rev(dependencies), drop = FALSE])
  draws <- BayesTools::parameter_draws(object, selection,
    model_samples = coda::mcmc(reordered, start = 201, thin = 2))
  expect_identical(as.matrix(draws), supplied[7:1, , drop = FALSE])
  expect_identical(attr(draws[[1L]], "mcpar"), c(201, 213, 2))
  expect_equal(nrow(as.matrix(BayesTools::parameter_draws(object, selection))), 24L)
  normalized <- selection
  rownames(normalized[["quantities"]]) <- "unimportant_row_name"
  expect_identical(as.matrix(BayesTools::parameter_draws(object, normalized,
    model_samples = supplied)), supplied)
  corruptions <- list()
  for (field in c("schema_version", "parameter_map_version", "predictor_scale", "quantity_id")) {
    wrong <- selection
    wrong[[field]] <- if (identical(field, "quantity_id")) "RoBMA::foreign" else 999L
    corruptions[[paste0(field, "_wrong")]] <- wrong
    for (value in list(NULL, logical(), NA, list(1L), c(1L, 2L))) {
      malformed <- selection
      malformed[field] <- list(value)
      if (is.null(value)) malformed[[field]] <- NULL
      corruptions[[length(corruptions) + 1L]] <- malformed
    }
  }
  extra <- selection
  wrong_scale <- selection
  wrong_scale[["predictor_scale"]] <- "fitted"
  corruptions[["foreign_catalog_scale"]] <- wrong_scale
  extra[["extra"]] <- TRUE
  corruptions[["extra_field"]] <- extra
  reordered_selection <- selection[rev(names(selection))]
  class(reordered_selection) <- class(selection)
  corruptions[["reordered_fields"]] <- reordered_selection
  for (invalid in corruptions) {
    expect_error(BayesTools::parameter_draws(object, invalid, model_samples = supplied),
      "'selection' does not identify a current RoBMA parameter quantity.", fixed = TRUE)
  }
  expect_error(BayesTools::parameter_draws(object, selection, unexpected = TRUE),
    "Unused argument in parameter_draws.brma(): 'unexpected'", fixed = TRUE)
  for (source in list(as.data.frame(supplied),
      `colnames<-`(supplied, rep(dependencies[1L], 2L)))) {
    expect_error(BayesTools::parameter_draws(object, selection, model_samples = source),
      "'model_samples' must be a numeric matrix with unique column names.", fixed = TRUE)
  }
  expect_error(BayesTools::parameter_draws(object, selection,
    model_samples = supplied[, 1L, drop = FALSE]),
    paste0("The supplied 'model_samples' are missing declared source coordinates: ",
      dependencies[2L], "."), fixed = TRUE)
  stale <- selection
  stale[["quantities"]][["quantity_id"]] <- "RoBMA::not_current"
  forged <- selection
  forged[["quantities"]][["extraction_key"]][[1L]][["dependencies"]] <- "tau"
  for (invalid in list(stale, forged)) {
    expect_error(BayesTools::parameter_draws(object, invalid, model_samples = supplied),
      "'selection' does not identify a current RoBMA parameter quantity.", fixed = TRUE)
  }
  scalar <- BayesTools::parameter_catalog_resolve(
    catalog, alias = "g[b]", namespace = "mu"
  )
  draws <- BayesTools::parameter_draws(object, scalar,
    model_samples = coda::mcmc(supplied, start = 101, thin = 3))
  expect_identical(as.numeric(draws[[1L]][, 1L]), supplied[, 1L])
  expect_identical(attr(draws[[1L]], "mcpar"), c(101, 119, 3))
  expect_identical(serialize(object[["fit"]], NULL), original)
})

test_that("pooled totals and prediction intervals use full allocation covariance", {

  x <- .draw_summary_har()
  anchor <- pooled_heterogeneity(x$object)
  total <- pooled_heterogeneity(x$object, component = "total")
  expect_identical(colnames(anchor), "tau_common")
  expect_equal(as.numeric(anchor), rep(2, 120L), tolerance = 0)
  expect_identical(colnames(total), "tau_total")
  expect_equal(as.numeric(total), rep(sqrt(2), 120L), tolerance = 1e-14)
  withr::local_seed(2401)
  seed <- .Random.seed
  kind <- RNGkind()
  effect <- pooled_effect(x$object)
  mixture <- attr(effect, "prediction_mixture", exact = TRUE)
  expect_equal(as.numeric(mixture[["location"]]), rep(0, 120L), tolerance = 0)
  expect_equal(as.numeric(mixture[["scale"]]), rep(sqrt(2), 120L), tolerance = 1e-14)
  expect_lt(max(abs(unlist(summary(effect)[1L, c("PI 0.025", "PI 0.975")]) -
                    stats::qnorm(c(0.025, 0.975), 0, sqrt(2)))), 1e-9)
  expect_identical(.Random.seed, seed)
  expect_identical(RNGkind(), kind)
  unequal <- review_heterogeneity_har_replay(weights = c(.2, .8), rho = .4,
    time = c(1, 1, 1, 2))
  qbar <- c(.75, .25)
  sd <- 2 * sqrt(2 * c(.2, .8))
  G <- diag(sd) %*% matrix(c(1, .4, .4, 1), 2L) %*% diag(sd)
  expected <- sqrt(drop(t(qbar) %*% G %*% qbar))
  expect_equal(as.numeric(pooled_heterogeneity(unequal$object, component = "total")),
    rep(expected, 120L), tolerance = 1e-13)
  direct <- review_heterogeneity_har_replay(weights = c(.2, .8), rho = .4,
    time = c(1, 1, 1, 2), direct = TRUE)
  expect_equal(as.numeric(pooled_heterogeneity(direct$object, component = "total")),
    rep(expected, 120L), tolerance = 1e-13)
  # The row SDs of the scale source are 2 * 2^time = 4, 8, 4, 8. The pooled
  # anchor is their arithmetic mean, 6 (maintainer decision of 2026-10-25), not
  # their geometric mean sqrt(32) of the earlier pooled rule, and the equal-weight
  # total is anchor / sqrt(2).
  row <- .draw_summary_har(scaled = TRUE)
  expect_equal(as.numeric(pooled_heterogeneity(row$object, component = "total")),
    rep(6 / sqrt(2), 120L), tolerance = 1e-13)
})

test_that("row-source allocation anchors use prepared pooled source values", {

  x <- .draw_summary_har(scaled = TRUE)
  for (object in list(x$object, x$setup$object)) {
    for (component in c("all", "study")) {
      anchor <- pooled_heterogeneity(object, component = component,
        .posterior_samples = x$samples)
      expect_identical(colnames(anchor), "tau_common")
      # arithmetic mean of the row SDs 4, 8, 4, 8 (the geometric mean was sqrt(32))
      expect_equal(as.numeric(anchor), rep(6, 120L), tolerance = 1e-13)
    }
    expect_equal(as.numeric(pooled_heterogeneity(object, component = "total",
      .posterior_samples = x$samples)), rep(6 / sqrt(2), 120L), tolerance = 1e-13)
    missing <- x$samples[, colnames(x$samples) != "log_tau_time", drop = FALSE]
    expect_error(pooled_heterogeneity(object, .posterior_samples = missing),
      "Pooled heterogeneity is unavailable; missing row SD source coordinates: log_tau_time.",
      fixed = TRUE)
  }
  observed <- summary_heterogeneity(x$object, component = "total")
  expect_equal(observed$estimates["tau", "Mean"], sqrt(40), tolerance = 1e-13)
})

test_that("row-source anchors retain admitted parent weights and gates once", {

  for (role in c("mean_variance", "total_variance")) {
    x <- .draw_summary_parent(role)
    # the anchor is the arithmetic mean 6 of the row SDs 4, 8, 4, 8 (the
    # geometric mean sqrt(32) of the earlier pooled rule)
    expected <- 6 * sqrt(.25) * c(0, 1, 0, 1)
    for (object in list(x$object, x$setup$object)) {
      anchor <- pooled_heterogeneity(object, component = x$blocks[1L],
        .posterior_samples = x$samples)
      expect_equal(as.numeric(anchor), expected, tolerance = 1e-13)
      expect_identical(colnames(anchor), if (role == "mean_variance") "tau_common" else "tau_total")
      missing <- x$samples[, colnames(x$samples) != x$gate, drop = FALSE]
      expect_error(pooled_heterogeneity(object, component = x$blocks[1L], .posterior_samples = missing),
        paste0("Cannot evaluate marginalized random-effect allocation; missing posterior column: ", x$gate), fixed = TRUE)
      weight <- paste0(x$root$weight_name, "[1]")
      missing <- x$samples[, colnames(x$samples) != weight, drop = FALSE]
      expect_error(pooled_heterogeneity(object, component = x$blocks[1L], .posterior_samples = missing),
        paste0("Cannot evaluate marginalized random-effect allocation; missing posterior column: ", weight), fixed = TRUE)
      multiplier <- if (role == "mean_variance") 2 else 1
      study_variance <- 36 * .25 * multiplier * sum(c(.5, .5)^2 * c(.2, .8)) * c(0, 1, 0, 1)
      total <- sqrt(study_variance + 36 * .75)
      expect_equal(as.numeric(pooled_heterogeneity(object, component = "total", .posterior_samples = x$samples)),
        total, tolerance = 1e-13)
    }
  }
})

test_that("scale regression summaries identify the root of a heterogeneous allocation", {

  object <- .draw_summary_har(scaled = TRUE)$object
  result <- summary(object, include_mcmc_diagnostics = FALSE)
  expect_true(all(c("(tau_common) exp(intercept)", "(tau_common) time") %in%
    rownames(result$estimates_scale)))
  expect_equal(result$estimates_scale["(tau_common) time", "Mean"], log(2))
  expect_true(all(c("tau2_mult(time[1])", "tau2_mult(time[2])") %in%
    rownames(result$estimates_random)))
  draws <- posterior::as_draws_matrix(object)
  aux <- posterior::as_draws_matrix(object, include_auxiliary = TRUE)
  expect_true("tau2_mult(time[1])" %in% colnames(draws))
  expect_false("tau2_prop(time[1])" %in% colnames(draws))
  expect_equal(as.numeric(aux[, "tau2_prop(time[1])"]), as.numeric(draws[, "tau2_mult(time[1])"]) / 2)

  # A nested SD-component allocation inherits the root's scale formula,
  # while the coefficient table describes the root itself.
  nested <- .draw_summary_parent("mean_variance")$object
  result <- summary(nested, include_mcmc_diagnostics = FALSE)
  expect_true(all(c("(root: tau_total) exp(intercept)", "(root: tau_total) time") %in%
    rownames(result$estimates_scale)))
  expect_equal(result$estimates_scale["(root: tau_total) time", "Mean"], log(2))
})

test_that("fitted row-source summaries merge absolute quantities with catalog rows", {

  for (time in list(c(1, 2, 1, 2), c(2, 1, 1, 1))) {
    x <- .draw_summary_har(scaled = TRUE, time = time)
    expected <- c(tau_common = sqrt(mean((2 * 2^time)^2)),
      tau2_common = mean((2 * 2^time)^2),
      `tau(time[1])` = 4, `tau(time[2])` = 8,
      `tau2(time[1])` = 16, `tau2(time[2])` = 64, rho = 0,
      `tau_mult(time[1])` = 1, `tau_mult(time[2])` = 1,
      `tau2_mult(time[1])` = 1, `tau2_mult(time[2])` = 1)
    for (component in c("all", "study")) {
      result <- summary_heterogeneity(x$object, component = component)
      expect_identical(rownames(result$estimates), names(expected))
      expect_equal(as.numeric(result$estimates[, "Mean"]), unname(expected), tolerance = 1e-13)
      frame <- as.data.frame(result)
      expect_identical(frame, data.frame(result))
      expect_type(frame$Mean, "double")
      expect_equal(frame$Mean, unname(expected), tolerance = 1e-13)
      expect_true(all(frame$component == "study"))
    }
    # The normalized weights are optional monitors when their fitted Gamma
    # primitives are present. Absolute quantities and both multipliers agree.
    columns <- paste0(x$allocation$weight_name, "[", 1:2, "]")
    gamma_only <- x$samples[, !colnames(x$samples) %in% columns, drop = FALSE]
    fit_gamma <- review_attach_replay(x$setup, gamma_only)
    expect_equal(.brma_mv_allocation_sample_lists(fit_gamma, gamma_only),
      .brma_mv_allocation_sample_lists(x$object, x$samples), tolerance = 1e-13)
    expect_equal(.brma_mv_allocation_sample_lists(x$setup$object, gamma_only),
      .brma_mv_allocation_sample_lists(x$setup$object, x$samples), tolerance = 1e-13)
    total <- summary_heterogeneity(x$object, component = "total")
    expect_equal(total$estimates["tau", "Mean"], expected[["tau_common"]], tolerance = 1e-13)
  }
  scalar <- .draw_summary_har()
  expect_equal(nrow(summary_heterogeneity(scalar$object)$estimates), 11L)
  for (role in c("mean_variance", "total_variance")) {
    x <- .draw_summary_parent(role)
    samples <- .brma_mv_allocation_sample_lists(x$object, x$samples)[[x$blocks[1L]]]
    gate <- c(0, 1, 0, 1)
    multiplier <- if (role == "mean_variance") 2 else 1
    for (i in 1:2) {
      sd <- c(4, 8)[i] * sqrt(.25) * sqrt(multiplier * c(.2, .8)[i]) * gate
      sd_name <- paste0(x$blocks[1L], ": tau(time[", i, "])")
      var_name <- paste0(x$blocks[1L], ": tau2(time[", i, "])")
      expect_equal(samples[[sd_name]], sd, tolerance = 1e-13)
      expect_equal(samples[[var_name]], sd^2, tolerance = 1e-13)
    }
    aggregate <- paste0("child: ", if (role == "mean_variance") "tau_common" else "tau_total")
    expect_equal(samples[[aggregate]], sqrt(40) * sqrt(.25) * gate, tolerance = 1e-13)
    expect_equal(sum(grepl("tau_mult(time[1])", names(samples), fixed = TRUE)), 1L)
    if (role == "mean_variance") {
      expect_equal(as.numeric(samples[["child: tau2_mult(time[1])"]]), rep(.4, 4))
    }
    expect_equal(sum(grepl("rho", names(samples), fixed = TRUE)), 1L)
    for (index in list(seq_len(4L), which(gate == 0), which(gate == 1))) {
      out <- summary_heterogeneity(x$object, component = x$blocks[1L],
        .posterior_samples = x$samples[index, , drop = FALSE])
      expect_identical(as.data.frame(out), data.frame(out))
      expect_equal(out$estimates[aggregate, "Mean"],
        mean(sqrt(40) * sqrt(.25) * gate[index]), tolerance = 1e-13)
    }
  }
})

test_that("index levels and independent outcome cells report the same multiplier family", {

  dat <- data.frame(yi = seq(.1, .4, .1), group = factor(rep(c("sens", "spec"), 2L)),
    study = rep(1:2, each = 2L))
  cases <- list(hcs = ~ hcs(group | study), us = ~ us(0 + group | study), diag = ~ diag(0 + group | study))
  for (family in names(cases)) {
    prior <- if (family == "hcs") BayesTools::prior_random() else
      BayesTools::prior_random(study = BayesTools::random_block(contrasts = c(group = "independent")))
    object <- brma.mv(yi = yi, V = diag(.04, 4), mods = ~ 0 + group,
      random = cases[[family]], prior_heterogeneity = prior, data = dat,
      prior_unit_information_sd = 1, measure = "GEN", set_contrast_factor_predictors = "independent",
      only_priors = TRUE, silent = TRUE)
    setup <- review_compile_object(object)
    design <- setup$compiled$mu$formula_design
    allocation <- design$random_effects[[1L]]$sd_binding$allocations[[1L]]
    samples <- cbind(.8, .25, .75)
    colnames(samples) <- c(allocation$source$name, paste0(allocation$weight_name, "[", 1:2, "]"))
    values <- .brma_mv_allocation_sample_lists(setup$object, samples)[[1L]]
    expected_sd <- paste0("tau_mult(group[", levels(dat$group), "])")
    expected_var <- paste0("tau2_mult(group[", levels(dat$group), "])")
    expect_identical(tail(names(values), 4L), c(expected_sd, expected_var))
    expect_equal(unname(unlist(values[expected_sd])), sqrt(c(.5, 1.5)))
    expect_equal(unname(unlist(values[expected_var])), c(.5, 1.5))
    expect_false(any(startsWith(names(values), "tau2_prop(")))
  }
})
