test_that("a joint array preserves chain-major rows in all public posterior formats", {
  x <- matrix(c(1, 2, 10, 20, 3, 4, 30, 40, 5, 6, 50, 60), nrow = 4L,
              dimnames = list(NULL, c("alpha", "beta[1]", "beta[2]")))
  sample <- .new_brma_samples(x, rep(1:2, each = 2L))
  expect_identical(attr(sample, "nchains"), 2L)
  expect_identical(attr(sample, "niter"), 2L)
  expect_identical(as.matrix(sample), x)
  expect_identical(as.data.frame(sample), as.data.frame(x))
  expect_s3_class(as_draws(sample), "draws_matrix")
  formats <- c("as_draws", "as_draws_array", "as_draws_df", "as_draws_list", "as_draws_matrix", "as_draws_rvars")
  for (format in formats) {
    convert <- getExportedValue("posterior", format)
    draws <- convert(sample)
    expect_identical(posterior::nchains(draws), 2L)
    expect_equal(posterior::niterations(draws), 2L)
    array <- posterior::as_draws_array(draws)
    expect_identical(as.numeric(array), as.numeric(x))
    expect_equal(as.numeric(array[, 2L, "beta[1]"]), c(30, 40))
    expect_identical(getExportedValue("RoBMA", format), convert)
    forward <- getExportedValue("RoBMA", format)(x)
    expect_identical(posterior::as_draws_array(forward), posterior::as_draws_array(convert(x)))
  }
  df <- posterior::as_draws_df(sample)
  expect_equal(df$.chain, c(1L, 1L, 2L, 2L))
  expect_equal(df$.iteration, c(1L, 2L, 1L, 2L))
  expect_identical(posterior::variables(as_draws_rvars(sample)), c("alpha", "beta"))
})

test_that("conditional predictions keep their selected rows in one chain", {
  fit <- BMA(yi = c(.2, -.2, .4, .1, -.1, .2), sei = rep(.25, 6), measure = "SMD",
             sample = 400L, chains = 2L, burnin = 150L, adapt = 500L,
             silent = TRUE, seed = 35L, convergence_checks = NULL)
  observed <- posterior::as_draws_matrix(fit)
  expect_s3_class(as_draws(fit), "draws_array")
  expect_equal(dim(as_draws_array(fit))[1:2], c(400L, 2L))
  expect_error(as_draws(fit, include_auxiliary = 1), class = "RoBMA_input_error")
  for (convert in list(as_draws_array, as_draws_matrix, as_draws_rvars, as_draws_df, as_draws_list)) {
    expect_identical(as.numeric(posterior::as_draws_matrix(convert(fit))), as.numeric(observed))
  }
  on <- as.numeric(observed[, "mu_indicator"]) == 2
  expect_true(any(on) && any(!on))
  full <- predict(fit, quiet = TRUE)
  selected <- predict(fit, quiet = TRUE, conditional = TRUE)
  expect_equal(nrow(selected), sum(on))
  expect_equal(dim(as_draws_array(selected))[1:2], c(sum(on), 1L))
  expect_identical(as.numeric(as_draws_matrix(selected)), as.numeric(as.matrix(full)[on, ]))
  restored <- unserialize(serialize(full, NULL))
  expect_identical(as_draws_array(restored), as_draws_array(full))
})

test_that("invalid chain shapes and ambiguous variable names fail before conversion", {
  x <- cbind(one = 1:4, two = 5:8)
  for (chain in list(c(1, 2, 1, 2), 1:3, c(1, 1, 1, 2), c(1, NA, 2, 2))) {
    expect_error(.new_brma_samples(x, chain), class = "RoBMA_input_error")
  }
  s <- .new_brma_samples(x, c(1, 1, 2, 2))
  attr(s, "nchains") <- 1L
  expect_error(as_draws_df(s), class = "RoBMA_input_error")
  colnames(x) <- c("a", "a[1]")
  expect_error(as_draws_rvars(.new_brma_samples(x, rep(1, 4))), class = "RoBMA_input_error")
  colnames(x) <- c("a", "a")
  expect_error(.new_brma_samples(x, rep(1, 4)), class = "RoBMA_input_error")
})

test_that("summary export preserves singleton and heterogeneous intervals", {
  x <- matrix(1:8, ncol = 2L, dimnames = list(NULL, c("a", "b")))
  sample <- .new_brma_samples(x, rep(1L, 4L), component = "location")
  pred <- .new_brma_samples(x, rep(1L, 4L), predictive_draws = x * 2)
  fixed <- .new_brma_samples(x, rep(1L, 4L), probs = c(.025, .975),
                             prediction_intervals = cbind("PI_0.025" = c(1, 5), "PI_0.975" = c(4, 8)))
  expect_equal(summary(fixed)$PI_0.025, c(1, 5))
  expect_error(summary(fixed, probs = .5), class = "RoBMA_input_error")
  expect_equal(summary(pred, probs = .5)$PI_0.5, c(5, 13))
  expect_equal(summary(sample, probs = .5)$CI_0.5, c(2.5, 6.5))
  expect_identical(as.data.frame(summary(sample))$component, rep("location", 2L))
  expect_identical(class(as.data.frame(summary(sample))), "data.frame")
  expect_identical(as.data.frame(sample), data.frame(sample))
  both <- .new_brma_samples_list(list(location = list(group = sample), prediction = pred))
  tab <- as.data.frame(both)
  expect_identical(names(tab), c("component", "parameter", "Mean", "SD",
                                 "CI_0.025", "CI_0.5", "CI_0.975",
                                 "PI_0.025", "PI_0.5", "PI_0.975"))
  expect_true(all(is.na(tab$PI_0.025[1:2])))
  expect_identical(tab$component, rep(c("location/group", "prediction"), each = 2L))
  expect_identical(as.data.frame(both, format = "list")$location$group$parameter, c("a", "b"))
  expect_identical(data.frame(both), tab)
  expect_error(as.data.frame(both, format = "list", row.names = letters[1:4]), class = "RoBMA_input_error")
  for (v in list(both, sample, summary(pred))) {
    txt <- capture.output(printed <- withVisible(print(v)))
    expect_true(length(txt) > 0L)
    expect_false(printed$visible)
    expect_identical(printed$value, v)
  }
})

test_that("paired binomial quantities are retained only on explicit auxiliary requests", {
  fit <- brma.glmm(ai = c(3,5,8,7,9,2), bi = c(10,21,14,9,11,8),
                   ci = c(1,6,6,4,7,3), di = c(14,18,16,14,9,7), measure = "OR",
                   chains = 2L, sample = 150L, burnin = 150L, adapt = 500L,
                   convergence_checks = NULL, seed = 5L, silent = TRUE)
  ordinary <- as_draws_matrix(fit)
  raw <- as_draws_matrix(fit, include_auxiliary = TRUE)
  expect_identical(colnames(ordinary), c("mu", "tau"))
  expect_identical(as.numeric(ordinary), as.numeric(raw[, colnames(ordinary)]))
  expect_true(all(c("pi[1]", "pi[6]", "theta[1]", "theta[6]") %in% colnames(raw)))
  expect_setequal(posterior::variables(as_draws_rvars(fit, include_auxiliary = TRUE)),
                  c("mu", "tau", "pi", "theta"))
})

test_that("raw exports of ordered factors have labeled shares and exact totals even in closed components", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), se = .25,
                  g = ordered(rep(c("a", "b [middle]", "c"), 3)))
  law <- prior_ordered(prior("normal", list(0, .3)))
  fit <- BMA(yi = y, sei = se, data = d, mods = ~g, prior_mods = list(g = law), measure = "SMD",
             chains = 2L, sample = 200L, burnin = 100L, adapt = 2000L, silent = TRUE,
             seed = 35L, convergence_checks = NULL)
  full <- as_draws_matrix(fit, include_auxiliary = TRUE, coefficient_coding = "raw")
  out <- as_draws_matrix(fit, coefficient_coding = "raw")
  labels <- c("mu_g[share: \"b [middle]\"]", "mu_g[share: c]")
  expect_true(all(c("mu_g{total}", labels, "mu_g_indicator") %in% colnames(out)))
  expect_false(any(c("mu_g[1]", "mu_g[2]", "ordered_share_1[1]", "ordered_total[1]") %in% colnames(out)))
  off <- as.numeric(out[, "mu_g_indicator"]) == 1
  expect_true(any(off) && any(!off))
  expect_true(all(out[off, "mu_g{total}"] == 0))
  expect_gt(sd(out[off, labels[1]]), .05)
  expect_equal(as.numeric(out[, labels[1]]), as.numeric(full[, "ordered_share_1[1]"]))
  raw <- .analysis(fit)$draws
  expect_equal(as.numeric(out[, "mu_g{total}"]), unname(rowSums(raw[, c("mu_g[1]", "mu_g[2]")])))
  levels <- as_draws_matrix(fit)
  expect_equal(as.numeric(levels[, "mu_g[\"b [middle]\"]"]), unname(raw[, "mu_g[1]"]))
  expect_equal(as.numeric(levels[, "mu_g[c]"]), as.numeric(out[, "mu_g{total}"]))
  for (convert in list(as_draws_array, as_draws_df, as_draws_list, as_draws_rvars)) {
    recovered <- posterior::as_draws_matrix(convert(fit, coefficient_coding = "raw"))
    expect_identical(colnames(out), colnames(recovered))
    expect_identical(as.numeric(out), as.numeric(recovered))
  }
})

test_that("a gated correlation is undefined precisely when its variance is absent", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), id = rep(1:3, each = 3),
                  g = ordered(rep(letters[1:3], 3)))
  fit <- BMA.mv(yi = y, V = diag(.25^2, 9L), data = d, random = ~cs(g | id),
                prior_heterogeneity = prior("point", list(.3)), measure = "SMD",
                chains = 2L, sample = 300L, burnin = 100L, adapt = 500L,
                silent = TRUE, seed = 35L, convergence_checks = NULL)
  on <- fit$analysis$events[, "tau"]
  expect_true(any(on) && any(!on))
  for (aux in c(FALSE, TRUE)) {
    result <- as_draws_matrix(fit, include_auxiliary = aux)
    for (name in if (aux) c("correlation", "rho") else "rho") {
      expect_identical(is.na(as.numeric(result[, name])), !on)
      expect_equal(as.numeric(result[on, name]), fit$analysis$draws[on, "correlation"])
    }
  }
})

test_that("no-intercept summaries include the offset induced by slope centering", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = 1:9)
  fit <- brma(yi = y, sei = rep(.25, 9L), data = d, mods = ~0 + x, measure = "SMD",
              chains = 2L, sample = 200L, burnin = 100L, adapt = 500L,
              silent = TRUE, seed = 35L, convergence_checks = NULL)
  raw <- summary(fit, include_mcmc_diagnostics = FALSE)$estimates_mods
  standardized <- summary(fit, standardized_coefficients = TRUE, include_mcmc_diagnostics = FALSE)$estimates_mods
  expect_identical(rownames(standardized), "x")
  expect_equal(raw["x", "Mean"], standardized["x", "Mean"] / sd(d$x))
  expect_equal(raw["intercept", "Mean"], -mean(d$x) * raw["x", "Mean"])
})

test_that("posterior draws have the scale and the conditioning of the summary", {
  set.seed(6)
  d <- data.frame(study = rep(1:10, each = 3), row = 1:30, x = runif(30, 1, 4), f = factor(rep(letters[1:3], 10)), vi = .03)
  d$yi <- .15 * d$x + rnorm(30, 0, .25)
  settings <- list(yi = quote(yi), data = d, measure = "SMD", sample = 300L, chains = 2L, adapt = 500L, burnin = 100L,
                   seed = 3L, silent = TRUE, convergence_checks = NULL)
  univariate <- function(fun, ...) do.call(fun, c(list(...), list(vi = quote(vi)), settings))
  multivariate <- function(...) do.call(BMA.mv, c(list(...), list(V = quote(vi)), settings))
  ordered <- list(f = prior_ordered(prior("normal", list(0, .5))))
  fits <- list(
    location = univariate(BMA, mods = ~ f * x), scale = suppressWarnings(univariate(BMA, mods = ~ x, scale = ~ x)),
    cluster = univariate(BMA, cluster = quote(study)), bias = univariate(RoBMA, mods = ~ x),
    ordered = suppressWarnings(univariate(brma, mods = ~ f * x, prior_mods = ordered)),
    component = multivariate(random = list(study = ~ 1 | study, row = ~ 1 | row), scale = list(study = ~ x), mods = ~ x))
  for (name in names(fits)) {
    fit <- fits[[name]]
    a <- .analysis(fit)
    for (standardized in c(FALSE, TRUE)) for (conditional in if (a$averaged) c(FALSE, TRUE) else FALSE) {
      draws <- unclass(as_draws_matrix(fit, standardized_coefficients = standardized, conditional = conditional))
      matched <- 0L
      for (block in .summary_blocks(fit, a, standardized)) {
        columns <- match(block$labels, colnames(draws))
        # the coefficients of continuous predictors have longer names
        continuous <- match(paste0(if (identical(block$section, "scale")) "log_tau_" else "mu_", block$labels), colnames(draws))
        columns[is.na(columns)] <- continuous[is.na(columns)]
        weights <- startsWith(block$labels, "omega[")
        columns[weights] <- match(sprintf("omega[%d]", seq_len(sum(weights))), colnames(draws))
        for (j in which(!is.na(columns))) {
          expected <- as.numeric(block$values[, j])
          if (conditional) expected[!block$event] <- NA
          expect_equal(as.numeric(draws[, columns[j]]), expected, info = paste(name, standardized, conditional, block$labels[j]))
          matched <- matched + 1L
        }
      }
      expect_gt(matched, 1L)
    }
  }

  # the total of an ordered predictor is the difference of its extreme levels
  for (standardized in c(FALSE, TRUE)) {
    draws <- unclass(as_draws_matrix(fits$ordered, standardized_coefficients = standardized))
    block <- Filter(function(block) "f[c]" %in% block$labels, .summary_blocks(fits$ordered, .analysis(fits$ordered), standardized))[[1L]]
    raw <- unclass(as_draws_matrix(fits$ordered, standardized_coefficients = standardized, coefficient_coding = "raw"))
    expect_equal(unname(draws[, "mu_f[c]"]), unname(block$values[, match("f[c]", block$labels)]))
    # the effect of the levels at x = 0 has no shares of a total in original units
    expect_identical("mu_f{total}" %in% colnames(raw), standardized)
    if (standardized) expect_equal(raw[, "mu_f{total}"], draws[, "mu_f[c]"]) else expect_equal(raw[, "mu_f{1}"] + raw[, "mu_f{2}"], draws[, "mu_f[c]"])
  }

  # conditioning keeps the chains, the indicators and the values
  every <- as_draws_array(fits$location)
  conditional <- as_draws_array(fits$location, conditional = TRUE)
  expect_identical(dimnames(conditional), dimnames(every))
  expect_identical(conditional[, , "mu_x_indicator"], every[, , "mu_x_indicator"])
  expect_identical(is.na(as.numeric(conditional[, , "mu_x"])), as.numeric(every[, , "mu_x_indicator"]) != 2)
  bias <- as_draws_matrix(fits$bias, conditional = TRUE)
  expect_identical(is.na(as.numeric(bias[, "PET"])), .analysis(fits$bias)$bias$kind[as.numeric(bias[, "bias_indicator"])] != "PET")
  for (format in list(as_draws, as_draws_matrix, as_draws_df, as_draws_list, as_draws_rvars)) {
    converted <- format(fits$location, conditional = TRUE, standardized_coefficients = TRUE)
    expect_equal(as.numeric(posterior::as_draws_array(converted)),
                 as.numeric(as_draws_array(fits$location, conditional = TRUE, standardized_coefficients = TRUE)))
  }
  expect_error(as_draws(fits$ordered, conditional = TRUE), "model-averaged", class = "RoBMA_input_error")
  expect_error(as_draws(fits$location, conditional = NA), class = "RoBMA_input_error")
  expect_error(as_draws(fits$location, standardized_coefficients = "x"), class = "RoBMA_input_error")

  # the slopes that an interaction of scaled predictors leaves out have a value in original units
  crossed <- univariate(brma, mods = ~ x:row)
  draws <- unclass(as_draws_matrix(crossed))
  fitted <- unclass(as_draws_matrix(crossed, standardized_coefficients = TRUE))
  expect_setequal(setdiff(colnames(draws), colnames(fitted)), c("mu_x", "mu_row"))
  slope <- fitted[, "mu_x:row"] / (sd(d$x) * sd(d$row))
  expect_equal(draws[, "mu_x"], -mean(d$row) * slope, ignore_attr = TRUE)
  expect_equal(draws[, "mu_intercept"], fitted[, "mu_intercept"] + mean(d$x) * mean(d$row) * slope, ignore_attr = TRUE)
})

test_that("the conditional allocation of clusters needs heterogeneity in tables, tests and plots", {
  set.seed(2)
  d <- data.frame(study = rep(1:10, each = 3), yi = rnorm(30, .2, .2), vi = .04)
  settings <- list(yi = quote(yi), vi = quote(vi), data = d, cluster = quote(study), measure = "SMD", sample = 500L, chains = 2L,
                   adapt = 300L, burnin = 100L, seed = 3L, silent = TRUE, convergence_checks = NULL)
  fit <- do.call(BMA, settings)
  draws <- as_draws_matrix(fit)
  on <- as.numeric(draws[, "tau_indicator"]) == 2
  rho <- as.numeric(draws[, "rho"])
  expect_true(any(on) && any(!on))
  # Without heterogeneity there is nothing to divide.
  expect_identical(is.na(rho), !on)
  expect_equal(coef(fit)[["rho"]], mean(rho[on]))
  heterogeneity <- as.data.frame(summary_heterogeneity(fit))
  expect_equal(heterogeneity$Mean[heterogeneity$parameter == "rho"], mean(rho[on]))
  expect_match(paste(capture.output(print(summary(fit))), collapse = " "), "draws with positive heterogeneity", fixed = TRUE)
  table <- as.data.frame(summary(fit))
  expect_equal(table$Mean[table$parameter == "rho"], mean(rho[on]))
  table <- as.data.frame(summary(fit, conditional = TRUE)$estimates_conditional)
  expect_equal(table$Mean[table$parameter == "rho"], mean(rho[on]))
  expect_equal(mean(as_draws_matrix(fit, conditional = TRUE)[, "rho"], na.rm = TRUE), mean(rho[on]))
  region <- hypothesis(fit, "rho > 0.6", include_probabilities = TRUE, conditional = TRUE)
  expect_equal(region$posterior_prob_alt, mean(rho[on] > .6))
  expect_match(capture.output(print(region)), "rho: conditional on inclusion of tau (posterior probability", fixed = TRUE, all = FALSE)
  expect_equal(prepare_plot(fit, "posterior", "rho", conditional = TRUE)$payload$retained, sum(on))
  expect_equal(prepare_plot(fit, "posterior", "rho")$payload$retained, sum(on))
  expect_equal(hypothesis(fit, "rho > 0.6", include_probabilities = TRUE, conditional = FALSE)$posterior_prob_alt, mean(rho[on] > .6))

  # without a model of zero heterogeneity, every draw has an allocation
  always <- do.call(BMA, c(settings, list(prior_heterogeneity_null = NULL)))
  region <- hypothesis(always, "rho > 0.6", include_probabilities = TRUE, conditional = TRUE)
  expect_equal(region$posterior_prob_alt, mean(as_draws_matrix(always)[, "rho"] > .6))

  # two conditions, if the allocation has a null of its own
  both <- do.call(BMA, c(settings, list(prior_heterogeneity_allocation = prior("beta", list(1, 1)),
                                        prior_heterogeneity_allocation_null = prior("point", list(.5)))))
  draws <- as_draws_matrix(both)
  on <- as.numeric(draws[, "tau_indicator"]) == 2 & as.numeric(draws[, "rho_indicator"]) == 2
  region <- hypothesis(both, "rho > 0.6", include_probabilities = TRUE, conditional = TRUE)
  expect_equal(region$posterior_prob_alt, mean(as.numeric(draws[, "rho"])[on] > .6))
  expect_match(capture.output(print(region)), "inclusion of tau and inclusion of rho", fixed = TRUE, all = FALSE)
  # the inclusion of the allocation counts the models with heterogeneity
  expect_equal(coef(both)[["rho (inclusion)"]], mean(as.numeric(draws[, "rho_indicator"])[as.numeric(draws[, "tau_indicator"]) == 2] == 2))
})

test_that("conditional draws use the inclusion of their own component", {
  set.seed(6)
  d <- data.frame(study = rep(1:10, each = 3), row = 1:30, x = runif(30, 1, 4), f = factor(rep(letters[1:3], 10)),
                  g = factor(rep(c("u", "v", "w"), each = 10)), year = 2000 + rep(1:15, 2), vi = .03)
  d$yi <- .1 * d$x + rnorm(30, 0, .2)
  d$z <- runif(30, 1, 3)
  settings <- list(yi = quote(yi), data = d, measure = "SMD", sample = 300L, chains = 2L, adapt = 500L, burnin = 100L,
                   seed = 3L, silent = TRUE, convergence_checks = NULL)
  univariate <- function(fun, ...) do.call(fun, c(list(...), list(vi = quote(vi)), settings))
  multivariate <- function(...) do.call(BMA.mv, c(list(...), list(V = quote(vi)), settings))
  half <- prior("normal", list(0, .5))
  conditional <- function(fit, ...) unclass(as_draws_matrix(fit, conditional = TRUE, ...))
  kept <- function(x) unname(!is.na(x))

  # tests and plots of the same quantities use the same draws
  agree <- function(fit, draws, labels, standardized = FALSE) {
    for (label in labels) {
      x <- draws[!is.na(draws[, label]), label]
      at <- signif(median(x), 3) + 1e-4
      region <- suppressWarnings(hypothesis(fit, paste(label, ">", at), include_probabilities = TRUE, conditional = TRUE,
                                            standardized_coefficients = standardized))
      expect_equal(region$posterior_prob_alt, mean(x > at), info = label)
      expect_equal(prepare_plot(fit, "posterior", label, conditional = TRUE, prior = FALSE,
                                standardized_coefficients = standardized)$payload$retained, length(x), info = label)
    }
  }
  separate <- multivariate(random = list(study = ~ 1 | study, row = ~ 1 | row))
  every <- unclass(as_draws_matrix(separate))
  gates <- unname(every[, c("tau(study)_indicator", "tau(row)_indicator")] == 1)
  expect_true(any(gates[, 1] & !gates[, 2]) && any(gates[, 2] & !gates[, 1]) && any(gates[, 1] & gates[, 2]))
  draws <- conditional(separate, include_auxiliary = TRUE)
  for (name in c("tau(study)", "tau2(study)")) expect_identical(kept(draws[, name]), gates[, 1])
  for (name in c("tau(row)", "tau2(row)")) expect_identical(kept(draws[, name]), gates[, 2])
  for (name in c("tau2_prop(study)", "tau2_prop(row)")) expect_identical(kept(draws[, name]), gates[, 1] & gates[, 2])
  for (name in c("tau_total", "tau2_total")) expect_identical(kept(draws[, name]), gates[, 1] | gates[, 2])
  expect_false(anyNA(draws[, "tau_slab"]))
  agree(separate, draws, c("tau(study)", "tau(row)", "tau2(row)", "tau2_prop(study)"))

  component <- multivariate(random = list(study = ~ us(1 + x | study), row = ~ 1 | row), scale = list(study = ~ x))
  draws <- conditional(component, include_auxiliary = TRUE)
  gates <- unname(draws[, c("tau_study_indicator", "tau_row_indicator")] == 2)
  for (name in c("tau_study", "tau(study)", "study: tau(x)", "study: tau_mult(x)", "study: tau2_mult(x)")) expect_identical(kept(draws[, name]), gates[, 1])
  expect_identical(kept(draws[, "tau(row)"]), gates[, 2])
  expect_identical(kept(draws[, "tau2_prop(study)"]), gates[, 1] & gates[, 2])
  draws <- conditional(component, standardized_coefficients = TRUE, include_auxiliary = TRUE)
  agree(component, draws, c("tau(study)", "study: tau(x)"), standardized = TRUE)

  nested <- multivariate(random = list(nested = ~ 1 | study/row, site = ~ 1 | g))
  draws <- conditional(nested, include_auxiliary = TRUE)
  agree(nested, draws, c("tau(nested)", "tau(site)", "tau(nested: study)", "tau2_prop(nested: study)"))
  expect_identical(kept(draws[, "tau(nested: study)"]), kept(draws[, "tau(nested)"]))

  # the intercept that a centered predictor defines
  without <- univariate(BMA, mods = ~ 0 + x)
  draws <- conditional(without)
  expect_identical(kept(draws[, "mu_intercept"]), kept(draws[, "mu_x"]))
  table <- as.data.frame(summary(without, conditional = TRUE))
  expect_true(any(abs(table$Mean - mean(draws[, "mu_intercept"], na.rm = TRUE)) < 1e-12))

  # heterogeneity fixed at zero has no inclusion
  none <- univariate(BMA, mods = ~ x, prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL)
  expect_true(all(conditional(none)[, "tau"] == 0))
  none <- multivariate(random = ~ cs(f | study), prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL)
  expect_true(all(is.na(conditional(none, include_auxiliary = TRUE)[, c("tau", "tau2", "tau(f[a])")])))
  none <- multivariate(random = ~ 1 | study/row, prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL)
  expect_true(all(is.na(conditional(none, include_auxiliary = TRUE)[, c("tau", "tau_total")])) && all(as_draws_matrix(none, include_auxiliary = TRUE)[, "tau"] == 0))

  # multipliers of the columns of a basis, each with its own SD
  units <- multivariate(random = ~ diag(0 + poly(x, 2, raw = TRUE):f + poly(z, 2, raw = TRUE):f | study), mods = ~ f,
                        set_contrast_factor_predictors = "meandif")
  draws <- conditional(units, include_auxiliary = TRUE)
  names <- grep("_mult(", colnames(draws), fixed = TRUE, value = TRUE)
  expect_length(names, 8L)
  expect_true(all(sub("_mult", "", names) %in% colnames(draws)))
  for (name in names) expect_identical(kept(draws[, name]), unname(draws[, "tau_indicator"] == 2), info = name)

  # and of a component whose name has brackets
  named <- multivariate(random = list("trial (site)" = ~ diag(0 + poly(x, 2, raw = TRUE):f + poly(z, 2, raw = TRUE):f | study), row = ~ 1 | row),
                        mods = ~ f, set_contrast_factor_predictors = "meandif")
  draws <- conditional(named, include_auxiliary = TRUE)
  names <- colnames(draws)[startsWith(colnames(draws), "trial (site): tau") & grepl("_mult(", colnames(draws), fixed = TRUE)]
  expect_length(names, 8L)
  for (name in names) expect_identical(kept(draws[, name]), unname(draws[, "tau(trial (site))_indicator"] == 1), info = name)
  expect_false(any(names %in% colnames(conditional(named))))
  for (scale in list(NULL, list(site = ~ x))) {
    named <- multivariate(random = list("nested (site)" = ~ 1 | study/row, site = ~ 1 | g), scale = scale)
    expect_true("nested (site): tau2_total" %in% colnames(as_draws_matrix(named, include_auxiliary = TRUE)))
    expect_false(any(grepl("tau2_total", colnames(as_draws_matrix(named)), fixed = TRUE)))
  }

  # terms with one ordered allocation keep their own inclusion
  shared <- suppressWarnings(univariate(BMA, mods = ~ f * x, prior_mods = list(
    f = prior_ordered(half, id = "shared"), "f:x" = prior_ordered(half, id = "shared"))))
  events <- .analysis(shared)$events
  draws <- conditional(shared, include_auxiliary = TRUE, coefficient_coding = "raw", standardized_coefficients = TRUE)
  expect_false(identical(events[, "f"], events[, "f:x"]))
  for (name in c("mu_f{total}", "mu_f[share: b]")) expect_identical(kept(draws[, name]), unname(events[, "f"]))
  for (name in c("mu_f{total}:x", "mu_f[share: b]:x")) expect_identical(kept(draws[, name]), unname(events[, "f:x"]))
  expect_false(anyNA(draws[, grep("^ordered_", colnames(draws))]))

  # the logarithm of an SD whose intercept is far from the data
  years <- suppressWarnings(univariate(BMA, scale = ~ year))
  a <- .analysis(years)
  basis <- bt_basis(a$scale)
  expect_equal(unname(unclass(as_draws_matrix(years))[, "log_tau_intercept"]),
               unname(ifelse(a$draws[, "tau"] > 0, log(a$draws[, "tau"]) + a$draws[, a$scale$ids[2L]] * basis[1L, 2L], NA)))
  far <- multivariate(random = ~ 1 | study, scale = ~ year, prior_scale = list(year = prior("point", list(-4))), prior_heterogeneity_null = NULL)
  expect_error(summary(far), "Center the predictors of 'scale'", class = "RoBMA_input_error")
  # the SD stays at the mean of the predictor, and only the logarithm of the intercept moves
  for (standardized in c(FALSE, TRUE)) {
    expect_equal(unname(unclass(as_draws_matrix(far, standardized_coefficients = standardized, include_auxiliary = TRUE))[, "tau"]), unname(.analysis(far)$draws[, "tau"]))
  }
  far <- as.list.environment(a)
  far$draws[, a$scale$ids[2L]] <- -6
  expect_error(.scale_coordinates(far, FALSE), "Center the predictors of 'scale'", class = "RoBMA_input_error")
})
