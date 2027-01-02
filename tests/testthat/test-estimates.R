test_that("pooled intervals invert a predictive mixture with possible point masses", {
  loc <- cbind(foo = rep(0, 4), bar = c(-1, 0, 0, 1))
  sigma <- cbind(foo = rep(.5, 4), bar = rep(0, 4))
  probs <- c(.025, .25, .6, .975)
  q <- .mixture_intervals(loc, sigma, probs)
  expect_equal(unname(q[1L, ]), stats::qnorm(probs, sd = .5), tolerance = 1e-5)
  expect_equal(unname(q[2L, ]), c(-1, -1, 0, 1))
  z <- .mixture_intervals(matrix(c(0, 1), 2), matrix(c(0, .3), 2), c(.25, .75))
  expect_equal(as.numeric(z), c(0, 1), tolerance = 1e-5)
})

test_that("Gaussian BLUP, fitted and pooled views use the same draws", {
  d <- data.frame(y = c(.12, -.07, .3, .11, -.03, .15), se = c(.18, .2, .21, .22, .17, .15),
                  w = c(.7, 1, 2, .5, 1, 1), x = 1:6, study = letters[1:6])
  fit <- brma(yi = y, sei = se, weights = w, mods = ~ x, slab = study, data = d, measure = "SMD",
              prior_heterogeneity = prior("point", list(.2)), sample = 200L, chains = 2L,
              adapt = 500L, burnin = 150L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  mu <- as.matrix(predict(fit, quiet = TRUE))
  gain <- .2^2 / (.2^2 + d$se^2)
  deviation <- sweep(sweep(-mu, 2L, d$y, "+"), 2L, gain, "*")
  expect_equal(names(stats::fitted(fit)), d$study)
  expect_lt(max(abs(stats::fitted(fit) - colMeans(mu))), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, component = "scale") - .2)), 1e-5)
  expect_lt(max(abs(conditional_blup(fit) - (mu + deviation))), 1e-5)
  expect_equal(as.matrix(blup(fit)), as.matrix(true_effects(fit)))
  expect_lt(max(abs(conditional_ranef(fit)$estimate - deviation)), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, conditioning_depth = "estimate") - colMeans(mu + deviation))), 1e-5)
  pooled <- pooled_effect(fit)
  expect_lt(max(abs(as.numeric(pooled) - rowMeans(mu))), 1e-5)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(fit)) - .2)), 1e-5)
  probs <- c(.1,.9)
  frame <- as.data.frame(summary(pooled, probs = probs))
  interval <- as.numeric(frame[1L, paste0("PI_", probs)])
  mass <- vapply(interval, function(q) mean(stats::pnorm(q, rowMeans(mu), .2)), numeric(1L))
  expect_equal(mass, probs, tolerance = 1e-5)
  expect_false(any(startsWith(names(as.data.frame(summary(predict(fit, newdata = TRUE)))), "PI_")))
})

test_that("heterogeneity distinguishes the arithmetic SD from its RMS and uses unweighted sampling error", {
  d <- data.frame(y = c(.1, -.4, .2, .45, -.2, .13), se = c(.1, .2, .3, .1, .2, .3), x = 1:6)
  f <- brma(yi = y, sei = se, data = d, measure = "SMD", scale = ~x, sample = 300L, chains = 2L,
            burnin = 150L, adapt = 1000L, seed = 419L, convergence_checks = NULL, silent = TRUE)
  tau <- .tau_draws(.analysis(f))
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(f)) - rowMeans(tau))), 1e-5)
  table <- summary_heterogeneity(f)
  # the adjusted SD is the one at the mean of x, which has the prior
  tau0 <- .analysis(f)$draws[, "tau"]
  at_mean <- as.numeric(predict(f, newdata = data.frame(x = mean(d$x)), type = "terms.scale"))
  expect_equal(tau0, at_mean, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(table$estimates["tau", "Mean"], mean(tau0), tolerance = 1e-8)
  expect_equal(table$estimates["tau", "Mean"],
               summary(f, standardized_coefficients = TRUE)$estimates_scale["exp(intercept)", "Mean"], tolerance = 1e-8)
  expect_output(print(table), "with continuous predictors at their mean")
  w <- 1 / d$se^2
  typical <- (length(w) - 1) / (sum(w) - sum(w^2) / sum(w))
  expect_equal(table$estimates["I2", "Mean"], mean(100 * tau0^2 / (tau0^2 + typical)), tolerance = 1e-5)
  expect_equal(table$estimates["H2", "Mean"], mean(1 + tau0^2 / typical), tolerance = 1e-5)
  expect_equal(as.data.frame(table)$parameter, c("tau", "tau2", "I2", "H2"))
})

test_that("adjusted heterogeneity follows the scaling of the fitting call and not the coding of a predictor", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = 2001:2009, g = rep(1:3, each = 3),
                  f = factor(rep(c("a", "b", "c"), 3)))
  d$centered <- d$x - mean(d$x)
  means <- function(...) as.data.frame(summary_heterogeneity(...))$Mean
  univariate <- function(scale, ...) {
    brma(yi = y, sei = rep(.2, 9L), data = d, measure = "SMD", scale = scale, sample = 300L, chains = 1L,
         burnin = 150L, adapt = 500L, seed = 4L, convergence_checks = NULL, silent = TRUE, ...)
  }
  raw <- univariate(~ x)
  expect_equal(means(raw), means(univariate(~ centered)), tolerance = 1e-6)
  # without scaling the model has its parameters at zero
  unscaled <- univariate(~ centered, standardize_continuous_predictors = FALSE)
  shifted <- univariate(~ I(centered + 1), standardize_continuous_predictors = FALSE)
  expect_output(print(summary_heterogeneity(unscaled)), "with continuous predictors at zero")
  # a transformed predictor is not at zero itself
  expect_output(print(summary_heterogeneity(shifted)), "with continuous terms, such as I(centered + 1), at zero", fixed = TRUE)
  expect_output(print(summary_heterogeneity(univariate(~ poly(x, 2)))), "with continuous terms, such as poly(x, 2), at their mean", fixed = TRUE)
  for (fit in list(unscaled, shifted)) {
    expect_equal(means(fit)[1L], summary(fit)$estimates_scale["exp(intercept)", "Mean"], tolerance = 1e-8)
  }
  at_zero <- predict(shifted, newdata = data.frame(centered = -1), type = "terms.scale")
  expect_equal(means(shifted)[1L], mean(as.numeric(at_zero)), tolerance = 1e-8)
  # a factor has no mean to mention
  note <- capture.output(print(summary_heterogeneity(univariate(~ f))))
  expect_true(any(grepl("scale formula intercept. Use", note, fixed = TRUE)))

  slopes <- function(random, ...) {
    brma.mv(yi = y, V = diag(.2^2, 9L), random = random, data = d, measure = "SMD", sample = 300L, chains = 1L,
            burnin = 150L, adapt = 500L, seed = 4L, convergence_checks = NULL, silent = TRUE, ...)
  }
  year <- slopes(~ x | g)
  expect_equal(means(year), means(slopes(~ centered | g)), tolerance = 1e-6)
  expect_output(print(summary_heterogeneity(year)), "tau(intercept), rho(intercept,x) correspond to continuous predictors", fixed = TRUE)
  # with an interaction also the lower-order slopes depend on the origin
  d$z <- c(3, 5, 4, 8, 2, 6, 7, 5, 9)
  d$z_centered <- d$z - mean(d$z)
  interaction <- summary_heterogeneity(slopes(~ x * z | g))
  expect_equal(as.data.frame(interaction)$Mean, means(slopes(~ centered * z_centered | g)), tolerance = 1e-6)
  note <- grep("correspond", capture.output(print(interaction)), value = TRUE)
  for (name in c("tau(intercept)", "tau(x)", "tau(z)", "rho(x,z)", "rho(z,x:z)")) expect_match(note, name, fixed = TRUE)
  expect_no_match(note, "tau(x:z)", fixed = TRUE)
  for (scale in list(~ x, list(g = ~ x))) {
    expect_output(print(summary_heterogeneity(slopes(~ x | g, scale = scale))), "tau_common corresponds to the scale formula", fixed = TRUE)
  }
  expect_equal(as.numeric(prepare_plot(year, "diagnostic", "tau2")$payload$values$y), as.numeric(prepare_plot(year, "diagnostic", "tau")$payload$values$y)^2)
  fixed <- slopes(~ centered | g, standardize_continuous_predictors = FALSE)
  estimates <- summary(fixed)$estimates
  shown <- as.data.frame(summary_heterogeneity(fixed))
  expect_equal(shown$Mean[shown$parameter == "rho(intercept,centered)"], estimates["rho(intercept,centered)", "Mean"], tolerance = 1e-8)
  expect_false(any(grepl("at their mean", capture.output(print(summary_heterogeneity(fixed))))))
})

test_that("a name selects one quantity in every interface", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = c(1, 4, 2, 8, 5, 7, 9, 3, 6), g = rep(1:3, each = 3), o = 1:9)
  d$mu <- d$effect <- d$tau <- d$tau2 <- d$heterogeneity <- d$x
  settings <- list(data = d, measure = "SMD", sample = 300L, chains = 1L, burnin = 150L, adapt = 500L, seed = 4L,
                   convergence_checks = NULL, silent = TRUE)
  univariate <- function(fun = brma, ...) do.call(fun, c(list(yi = quote(y), sei = rep(.2, 9L), ...), settings))
  trace <- function(fit, ...) prepare_plot(fit, "diagnostic", ...)$payload$values$y
  above <- function(fit, name, ...) hypothesis(fit, paste(name, "> 0.1"), ..., conditional = FALSE, include_probabilities = TRUE)$posterior_prob_alt
  # a predictor cannot share its name with an estimate
  for (name in c("mu", "effect", "tau", "tau2", "heterogeneity")) {
    expect_error(univariate(mods = reformulate(name)), paste("reserved moderator names:", name), class = "RoBMA_input_error")
    expect_error(univariate(scale = reformulate(name)), paste("reserved scale predictor names:", name), class = "RoBMA_input_error")
  }
  expect_error(do.call(brma.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = list(g = ~ 1 | g), scale = list(g = ~ tau)), settings)),
               "reserved scale predictor names: tau", class = "RoBMA_input_error")
  # or with one that this model gives to its random effects
  d$rho <- d$correlation <- d$tau_total <- d$tau2_total <- d$tau_common <- d$tau_g <- d$x
  settings$data <- d
  multivariate <- function(..., fun = brma.mv) do.call(fun, c(list(yi = quote(y), V = diag(.2^2, 9L), ...), settings))
  refused <- function(name, ...) {
    expect_error(multivariate(mods = reformulate(name), ...), paste("reserved moderator names:", name), class = "RoBMA_input_error")
  }
  for (name in c("rho", "correlation")) {
    refused(name, random = ~ x | g)
    expect_error(multivariate(random = ~ x | g, scale = reformulate(name)), paste("reserved scale predictor names:", name), class = "RoBMA_input_error")
  }
  expect_error(multivariate(random = ~ 1 | g/o, scale = ~ rho), "reserved scale predictor names: rho", class = "RoBMA_input_error")
  expect_error(univariate(scale = ~ rho, cluster = quote(g)), "reserved scale predictor names: rho", class = "RoBMA_input_error")
  d$k <- factor(rep(c("a", "b", "c"), 3L))
  d$z <- rev(d$x) + d$o / 5
  settings$data <- d
  for (first in list(~ x | g, ~ cs(k | g))) {
    expect_error(multivariate(random = list(g = first, o = ~ 1 | o), scale = list(g = ~ rho, o = ~ 1)),
                 "reserved scale predictor names: rho", class = "RoBMA_input_error")
  }
  separate <- list(g = ~ 1 | g, o = ~ 1 | o)
  for (name in c("tau_total", "tau2_total", "tau_common", "tau_g")) {
    refused(name, random = separate, scale = list(g = ~ x, o = ~ 1))
    expect_error(multivariate(random = separate, scale = list(g = ~ x, o = reformulate(name))),
                 paste("reserved scale predictor names:", name), class = "RoBMA_input_error")
  }
  for (name in c("total", "common")) {
    expect_error(multivariate(random = setNames(list(~ 1 | g, ~ 1 | o), c(name, "o")), scale = setNames(list(~ x, ~ 1), c(name, "o"))),
                 paste0("another name for the random effect '", name, "'"), class = "RoBMA_input_error")
    expect_error(multivariate(random = setNames(list(~ x | g), name), scale = setNames(list(~ x), name)),
                 paste0("another name for the random effect '", name, "'"), class = "RoBMA_input_error")
  }
  for (random in list(list(total = ~ x | g), list(total = ~ 1 | g/o, other = ~ x | k))) for (fun in list(brma.mv, BMA.mv)) {
    expect_error(multivariate(random = random, fun = fun), "another name for the random effect 'total'", class = "RoBMA_input_error")
  }
  for (fun in list(brma.mv, BMA.mv)) {
    expect_error(multivariate(random = list(total. = ~ 1 | g, o = ~ 1 | o), scale = list(total. = ~ x, o = ~ 1), fun = fun),
                 "another name for the random effect 'total'", class = "RoBMA_input_error")
  }
  # without such a quantity the name is free
  free <- list(log_tau_rho = univariate(scale = ~ rho), log_tau_g_rho = multivariate(random = ~ 1 | g, scale = list(g = ~ rho)),
               log_tau_g_rho = multivariate(random = separate, scale = list(g = ~ rho, o = ~ 1)),
               log_tau_o_rho = multivariate(random = list(g = ~ x | g, o = ~ 1 | o), scale = list(g = ~ 1, o = ~ rho)),
               log_tau_g_rho = multivariate(random = list(g = ~ x + z | g, o = ~ 1 | o), scale = list(g = ~ rho, o = ~ 1)),
               log_tau_correlation = univariate(scale = ~ correlation, cluster = quote(g)))
  for (i in seq_along(free)) for (standardized in c(FALSE, TRUE)) {
    name <- sub(".*_", "", names(free)[i])
    draws <- unname(unclass(as_draws_matrix(free[[i]], standardized_coefficients = standardized))[, names(free)[i]])
    expect_equal(trace(free[[i]], name, standardized_coefficients = standardized), draws)
    for (component in c("auto", "scale")) expect_equal(above(free[[i]], name, component = component, standardized_coefficients = standardized), mean(draws > .1))
    curves <- function(...) prepare_plot(free[[i]], ..., standardized_coefficients = standardized)$payload$curves
    expect_equal(curves("prior", name)$y, curves("prior", name, component = "scale")$y)
  }
  # in both formulas it needs a component, as every other predictor
  both <- univariate(mods = ~ rho, scale = ~ rho)
  for (kind in c("diagnostic", "posterior", "prior")) expect_error(prepare_plot(both, kind, "rho"), "location and scale|Ambiguous", class = "RoBMA_error")
  d$rho <- d$k
  settings$data <- d
  for (name in c("tau", "tau2")) expect_equal(trace(both, name, component = "scale"), trace(both, name))
  for (contrast in c("treatment", "meandif", "orthonormal")) {
    levels <- multivariate(random = ~ 1 | g, scale = list(g = ~ rho), set_contrast_factor_predictors = contrast)
    printed <- if (contrast == "treatment") "g: rho[b]" else "g: rho[dif: b]"
    for (name in c("rho[b]", "g: rho[b]", printed)) {
      expect_equal(trace(levels, name), trace(levels, name, component = "scale"), info = name)
      expect_equal(mean(trace(levels, name) > .1), above(levels, name), info = name)
      expect_equal(prepare_plot(levels, "prior", name)$payload$curves, prepare_plot(levels, "prior", printed)$payload$curves, info = name)
    }
  }
  # tau is the SD of the only random effect, also with random slopes and its own scale formula
  for (fun in list(brma.mv, BMA.mv)) {
    slopes <- multivariate(random = ~ x | g, scale = list(g = ~ x), fun = fun)
    for (name in c("tau", "tau2", "tau_total", "heterogeneity")) {
      common <- if (name == "tau2") "tau2_common" else "tau_common"
      draws <- unname(unclass(as_draws_matrix(slopes, include_auxiliary = TRUE))[, common])
      expect_equal(trace(slopes, name), draws, info = name)
      for (component in c("auto", "scale")) expect_equal(above(slopes, name, component = component), mean(draws > .1), info = name)
      for (kind in c("prior", "posterior")) {
        expect_equal(prepare_plot(slopes, kind, name)$payload$curves$y, prepare_plot(slopes, kind, common)$payload$curves$y, info = name)
      }
    }
    expect_true(all(c("tau", "tau2") %in% hypothesis_quantities(slopes)$alias))
  }
  # also without predictors in the scale formula
  for (fun in list(brma.mv, BMA.mv)) for (block in c("g", "o")) {
    constant <- if (block == "g") multivariate(random = ~ x | g, scale = list(g = ~ 1), fun = fun) else
      multivariate(random = separate, scale = list(g = ~ x, o = ~ 1), fun = fun)
    for (name in paste0(c("tau(", "tau2("), block, ")")) {
      expect_equal(trace(constant, name, component = "scale"), trace(constant, name), info = name)
      expect_equal(above(constant, name, component = "scale"), mean(trace(constant, name) > .1), info = name)
      expect_equal(prepare_plot(constant, "posterior", name, component = "scale")$payload$curves$y, prepare_plot(constant, "posterior", name)$payload$curves$y, info = name)
    }
  }
  inclusion <- function(fit, name) trace(fit, name, statistic = "inclusion", batch_size = 1L)
  for (scale in list(~ x, ~ 1)) {
    gated <- multivariate(random = ~ x | g, scale = list(g = scale), fun = BMA.mv)
    for (name in c("tau", "tau2", "tau_total", "tau2_total", "tau_common", "tau2_common")) {
      expect_equal(inclusion(gated, name), inclusion(gated, "g: tau2"), info = name)
    }
  }
  nested <- multivariate(random = list(s = ~ 1 | g/o), scale = list(s = ~ x), fun = BMA.mv)
  for (name in c("tau", "tau2", "tau_total")) expect_equal(inclusion(nested, name), inclusion(nested, "tau(s)"), info = name)
  only <- multivariate(random = ~ 1 | g, fun = BMA.mv)
  for (name in c("tau(g)", "g: tau")) expect_equal(inclusion(only, name), inclusion(only, "tau"), info = name)
  # heterogeneity is tau, also for two random effects that can be absent
  switched <- multivariate(random = separate, fun = BMA.mv)
  expect_equal(above(switched, "heterogeneity"), above(switched, "tau"))
  expect_equal(above(switched, "heterogeneity"), mean(trace(switched, "heterogeneity") > .1))
  own <- random_block(sd = prior("normal", list(0, .3), list(0, Inf)))
  declared <- multivariate(random = separate, prior_heterogeneity = prior_random(g = own, o = own))
  expect_equal(trace(declared, "tau_g"), trace(declared, "tau(g)"))
  both <- multivariate(random = separate, scale = list(g = ~ x, o = ~ 1))
  expect_equal(trace(both, "tau2"), trace(both, "tau_total")^2)
  expect_error(above(both, "tau2"), class = "RoBMA_density_method_unavailable")
  # independent SDs of the coefficients have no joint test
  independent <- multivariate(random = ~ x | g, prior_heterogeneity = prior_random(sd = prior("normal", list(0, .3), list(0, Inf))))
  expect_equal(trace(independent, "tau"), trace(independent, "tau_common"))
  for (name in c("tau", "tau2", "tau_common", "tau2_common", "g: tau", "tau(g)")) {
    expect_error(above(independent, name), "independent SDs", class = "RoBMA_density_method_unavailable")
  }
  # the SD of a random effect with its own scale formula that can be absent
  averaged <- do.call(BMA.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = list(g = ~ 1 | g, o = ~ 1 | o), scale = list(g = ~ x, o = ~ 1),
                                     prior_heterogeneity_null = prior("point", list(0)),
                                     prior_scale = list(g = list(intercept = prior("point", list(.3)), x = prior("normal", list(0, .15))),
                                                        o = list(intercept = prior("point", list(.2))))), settings))
  for (standardized in c(FALSE, TRUE)) for (conditional in c(FALSE, TRUE)) {
    draws <- unclass(as_draws_matrix(averaged, include_auxiliary = TRUE, standardized_coefficients = standardized, conditional = conditional))
    expect_equal(unname(draws[, "tau_g"]), unname(draws[, "tau(g)"]))
    expect_setequal(stats::na.omit(draws[, "tau_g"]), if (conditional) .3 else c(0, .3))
  }
  # also for the only random effect, and for nested ones with one formula
  for (random in list(~ 1 | g, ~ 1 | g/o)) {
    one <- do.call(BMA.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = random, scale = if (length(all.vars(random)) == 1L) list(g = ~ x) else ~ x), settings))
    included <- .analysis(one)$events[, .scale_event(.analysis(one), names(.analysis(one)$mv$blocks)[1L])]
    for (standardized in c(FALSE, TRUE)) {
      all <- unclass(as_draws_matrix(one, include_auxiliary = TRUE, standardized_coefficients = standardized))
      given <- unclass(as_draws_matrix(one, include_auxiliary = TRUE, standardized_coefficients = standardized, conditional = TRUE))
      for (name in if (length(all.vars(random)) == 1L) c("tau", "tau2", "tau_g") else c("tau_total", "tau2_total", "tau(g)")) {
        expect_equal(given[included, name], all[included, name], info = name)
        expect_true(all(is.na(given[!included, name])), info = name)
      }
    }
    expect_equal(hypothesis(one, "tau > 0.1", conditional = TRUE, include_probabilities = TRUE)$posterior_prob_alt,
                 mean(all[included, intersect(c("tau_total", "tau"), colnames(all))[1L]] > .1))
  }
  # one scale formula for nested random effects
  nested <- do.call(brma.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = ~ 1 | g/o, scale = list("component 1" = ~ x)), settings))
  for (name in c("tau", "tau2")) {
    expect_equal(mean(trace(nested, name)), subset(as.data.frame(summary_heterogeneity(nested)), parameter == name)$Mean[1L])
    expect_equal(above(nested, name), mean(trace(nested, name) > .1))
  }
  expect_true(all(c("tau", "tau2", "tau_total", "tau2_total") %in% hypothesis_quantities(nested)$alias))
  expect_equal(above(nested, "tau2_prop(g:o)"), mean(trace(nested, "tau2_prop(g:o)") > .1))
  # coef() and influence use the SDs of the other functions
  separate <- do.call(brma.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = ~ 1 | g/o, scale = ~ x), settings))
  draws <- unclass(as_draws_matrix(separate))
  expect_equal(unname(coef(separate)["tau(g)"]), mean(draws[, "tau(g)"]))
  expect_equal(.influence_random(.analysis(separate), "tau_total", FALSE)[, 1L], .analysis(separate)$draws[, "tau"], ignore_attr = TRUE)
  # traces in both units
  for (standardized in c(FALSE, TRUE)) {
    draws <- unclass(as_draws_matrix(separate, include_auxiliary = TRUE, standardized_coefficients = standardized))
    for (name in c("log_tau_intercept", "log_tau_x", "tau_total", "tau2_prop(g)")) {
      expect_equal(trace(separate, name, standardized_coefficients = standardized), unname(draws[, name]), info = name)
    }
    expect_equal(trace(separate, "exp(intercept)", standardized_coefficients = standardized), unname(exp(draws[, "log_tau_intercept"])))
  }
  # the intercept that summary() prints for a formula without one
  fit <- univariate(BMA, mods = ~ 0 + x, scale = ~ x)
  draws <- unname(unclass(as_draws_matrix(fit))[, "mu_intercept"])
  expect_equal(trace(fit, "intercept"), draws)
  expect_equal(above(fit, "intercept"), mean(draws > .1))
  expect_error(hypothesis(fit, "mu > 0.1"), "no intercept", class = "RoBMA_input_error")
  for (name in c("mu", "effect")) for (kind in c("posterior", "diagnostic", "prior")) for (component in c("auto", "mods")) {
    expect_error(prepare_plot(fit, kind, name, component = component), "no intercept", class = "RoBMA_input_error")
  }
  expect_equal(above(fit, "intercept", component = "scale"), above(fit, "exp(intercept)"))
  note <- function(...) paste(capture.output(print(summary(fit, ...))), collapse = " ")
  expect_match(note(), "heterogeneity SD, with continuous predictors at zero,", fixed = TRUE)
  expect_match(note(standardized_coefficients = TRUE), "heterogeneity SD (tau),", fixed = TRUE)
  # each random effect has its own note
  d$k <- factor(rep(c("a", "b", "c"), 3L))
  settings$data <- d
  fit <- do.call(brma.mv, c(list(yi = quote(y), V = diag(.2^2, 9L), random = list(g = ~ 1 | g, o = ~ 1 | o), scale = list(g = ~ x, o = ~ k)), settings))
  expect_match(note(), "heterogeneity SD of the indicated target, with continuous predictors at zero,", fixed = TRUE)
  expect_match(note(), "heterogeneity SD (tau) of the indicated target, already", fixed = TRUE)
  expect_no_match(note(standardized_coefficients = TRUE), "at zero", fixed = TRUE)
})

test_that("mu and tau are the adjusted estimates in tests and plots, and the intercepts are the rows of summary()", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = c(1, 4, 2, 8, 5, 7, 9, 3, 6), g = rep(1:3, each = 3))
  own <- function(...) {
    brma(yi = y, sei = rep(.2, 9L), data = d, measure = "SMD", mods = ~ x, scale = ~ x, sample = 300L, chains = 1L,
         burnin = 150L, adapt = 500L, seed = 4L, convergence_checks = NULL, silent = TRUE, ...)
  }
  trace <- function(fit, name) prepare_plot(fit, "diagnostic", name)$payload$values$y
  curve <- function(fit, name, standardized, kind = "posterior") {
    prepare_plot(fit, kind, name, component = if (name == "intercept") "location" else "auto", standardized_coefficients = standardized)$payload$curves[c("x", "y")]
  }
  above <- function(fit, name, at, standardized) {
    hypothesis(fit, paste(name, ">", at), standardized_coefficients = standardized, include_probabilities = TRUE)$posterior_prob_alt
  }
  mean_of <- function(fit, name, standardized) {
    table <- as.data.frame(summary(fit, standardized_coefficients = standardized))
    table$Mean[table$parameter == name]
  }
  scaled <- own()
  clustered <- own(cluster = d$g)
  for (fit in list(scaled, clustered)) {
    draws <- .analysis(fit)$draws
    adjusted <- list(mu = draws[, "mu_intercept"], tau = draws[, "tau"])
    expect_equal(as.data.frame(summary_heterogeneity(fit))$Mean[1L], mean(adjusted$tau), tolerance = 1e-8)
    for (name in names(adjusted)) {
      intercept <- c(mu = "intercept", tau = "exp(intercept)")[[name]]
      original <- trace(fit, intercept)
      at <- stats::median(adjusted[[name]])
      expect_equal(trace(fit, name), unname(adjusted[[name]]), info = name)
      expect_equal(mean(adjusted[[name]]), mean_of(fit, intercept, TRUE), tolerance = 1e-8, info = name)
      expect_equal(mean(original), mean_of(fit, intercept, FALSE), tolerance = 1e-8, info = name)
      for (standardized in c(FALSE, TRUE)) expect_equal(above(fit, name, at, standardized), .5, info = name)
      expect_equal(above(fit, intercept, at, TRUE), .5, info = name)
      expect_equal(above(fit, intercept, at, FALSE), mean(original > at), info = name)
      # the plots of the posterior and of the prior show what the test uses
      for (kind in c("posterior", "prior")) {
        expect_equal(curve(fit, name, FALSE, kind), curve(fit, name, TRUE, kind), info = paste(kind, name))
        expect_equal(curve(fit, intercept, TRUE, kind), curve(fit, name, TRUE, kind), info = paste(kind, name))
        expect_false(isTRUE(all.equal(curve(fit, intercept, FALSE, kind), curve(fit, name, FALSE, kind))), info = paste(kind, name))
      }
    }
  }
  # nothing moves if the fitting call did not scale the predictors
  unscaled <- own(standardize_continuous_predictors = FALSE)
  for (name in c("mu", "tau")) {
    intercept <- c(mu = "intercept", tau = "exp(intercept)")[[name]]
    expect_equal(trace(unscaled, name), trace(unscaled, intercept), info = name)
    expect_equal(mean(trace(unscaled, name)), mean_of(unscaled, intercept, FALSE), tolerance = 1e-8, info = name)
    at <- stats::median(trace(unscaled, name))
    for (standardized in c(FALSE, TRUE)) {
      expect_equal(above(unscaled, name, at, standardized), .5, info = name)
      expect_equal(curve(unscaled, name, standardized), curve(unscaled, intercept, standardized), info = name)
    }
  }
})

test_that("a known covariance random intercept is projected jointly", {
  d <- data.frame(y = c(.1, .2, .35, -.14, .06, -.15), g = rep(1:3, each = 2))
  V <- diag(.04, nrow(d)) + .005
  G <- outer(d$g, d$g, "==") * .09
  fit <- brma.mv(yi = y, V = V, random = ~1 | g, data = d, measure = "SMD",
                 prior_heterogeneity = prior("point", list(.3)), sample = 200L, chains = 2L, adapt = 500L,
                 burnin = 100L, seed = 15L, convergence_checks = NULL, silent = TRUE)
  fixed <- as.matrix(predict(fit))
  deviation <- t(G %*% solve(G + V, t(sweep(-fixed, 2L, d$y, "+"))))
  expect_lt(max(abs(conditional_ranef(fit)[[1L]] - deviation)), 1e-5)
  expect_lt(max(abs(conditional_blup(fit) - (fixed + deviation))), 1e-5)
  expect_equal(ncol(ranef(fit)), 3L)
  expect_equal(ncol(ranef(fit, expand = FALSE)), 3L)
  expect_equal(summary_heterogeneity(fit)$component, "g")
})

test_that("a cluster uses its conditional mean before within-cluster shrinkage", {
  d <- data.frame(y = c(.11,.33,.2,-.12,-.2,.15), se = c(.1,.2,.3,.1,.2,.3), g = rep(1:3,each=2))
  f <- brma(yi = y, sei = se, data = d, cluster = g, measure = "SMD",
            prior_heterogeneity = prior("point", list(.3)),
            prior_heterogeneity_allocation = prior("point", list(.4)),
            sample = 150L, burnin = 150L, chains = 2L, adapt = 500L,
            seed = 41L, silent = TRUE, convergence_checks = NULL)
  fixed <- as.matrix(predict(f, quiet = TRUE))
  residual <- t(sweep(-fixed, 2L, d$y, "+"))
  B <- .3^2 * .4 * outer(d$g, d$g, "==")
  V <- B + diag(.3^2 * .6 + d$se^2)
  expected <- t(B %*% solve(V, residual))
  deviations <- ranef(f)
  expect_s3_class(deviations, "brma_samples_list")
  deviations <- conditional_ranef(f)
  expect_lt(max(abs(deviations$cluster - expected)), 1e-5)
  gain <- .3^2 * .6 / (.3^2 * .6 + d$se^2)
  within <- t(gain * (residual - t(expected)))
  expect_lt(max(abs(deviations$estimate - within)), 1e-5)
  expect_lt(max(abs(conditional_blup(f) - (fixed + expected + within))), 1e-5)
  expect_lt(max(abs(stats::fitted(f, conditioning_depth = "cluster") - colMeans(fixed + expected))), 1e-5)
})


test_that("a paired structure uses its coefficient covariance in BLUPs and predictive intervals", {
  d <- data.frame(y = c(.11, .33, .2, -.12, -.2, .15), group = rep(1:3, each = 2L),
                  arm = factor(rep(c("a", "b"), 3L)), v = c(.1, .2, .1, .15, .12, .17)^2)
  f <- brma.mv(yi = y, V = v, random = ~hcs(arm | group), data = d, measure = "SMD",
               sample = 150L, burnin = 150L, chains = 2L, adapt = 500L,
               seed = 41L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(f)
  draw <- a$draws
  fixed <- as.matrix(predict(f, quiet = TRUE))
  sd_a <- draw[, "tau"] * sqrt(2 * draw[, "share1"])
  sd_b <- draw[, "tau"] * sqrt(2 * (1 - draw[, "share1"]))
  cov_ab <- draw[, "correlation"] * sd_a * sd_b
  pooled <- sqrt((sd_a^2 + sd_b^2 + 2 * cov_ab) / 4)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(f, component = "total")) - pooled)), 1e-5)
  expect_lt(max(abs(attr(pooled_effect(f), "prediction_mixture")$scale[, 1L] - pooled)), 1e-5)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(f)) - draw[, "tau"])), 1e-5)
  quantities <- .random_quantities(a)
  expect_lt(max(abs(quantities[, "tau(arm[a])"] - sd_a)), 1e-5)
  expect_lt(max(abs(quantities[, "tau2_prop(arm[b])"] - (1 - draw[, "share1"]))), 1e-5)
  expect_lt(max(abs(quantities[, "rho"] - draw[, "correlation"])), 1e-5)
  table <- summary_heterogeneity(f)$estimates
  expect_equal(table["tau(arm[a])", "Mean"], mean(sd_a), tolerance = 1e-5)
  expect_equal(table["tau2(arm[b])", "Mean"], mean(sd_b^2), tolerance = 1e-5)
  estimates <- stats::fitted(f, component = "scale")
  expect_named(estimates, "group")
  scales <- estimates$group
  expect_equal(unname(scales), rep(c(mean(sd_a), mean(sd_b)), 3L), tolerance = 1e-5)
  deviation <- as.matrix(ranef(f, expand = TRUE))
  expect_lt(max(abs(as.matrix(blup(f)) - deviation - fixed)), 1e-5)
  deviation <- conditional_ranef(f)[[1L]]
  for (i in c(1L, 83L, 150L)) {
    block <- matrix(c(sd_a[i]^2, cov_ab[i], cov_ab[i], sd_b[i]^2), nrow = 2L)
    G <- kronecker(diag(3L), block)
    actual <- G %*% solve(G + diag(d$v), d$y - fixed[i, ])
    expect_lt(max(abs(deviation[i, ] - actual)), 1e-5)
  }
})

test_that("the two random intercept projections sum to the complete conditional mean", {
  d <- data.frame(y = c(.11, .33, .2, -.12, -.2, .15), group = rep(1:3, each = 2L),
                  obs = 1:6, v = rep(.05, 6L))
  f <- brma.mv(yi = y, V = v, random = list(study = ~1 | group, observation = ~1 | obs),
               data = d, measure = "SMD", sample = 150L, burnin = 150L, chains = 2L, adapt = 500L,
               seed = 401L, silent = TRUE, convergence_checks = NULL)
  u <- ranef(f, expand = TRUE)
  total <- as.matrix(blup(f)) - as.matrix(predict(f))
  expect_lt(max(abs(total - as.matrix(u$study) - as.matrix(u$observation))), 1e-5)
  expect_equal(ncol(ranef(f, component = "study")), 3L)
  expect_error(ranef(f, component = "total", expand = FALSE), class = "RoBMA_ranef_expand_required")
  summary <- as.data.frame(summary_heterogeneity(f))
  expect_true(all(c("tau_total", "tau2_total", "tau2_prop(study)") %in% summary$parameter))
})

test_that("a centered random slope has zero pooled variance and nonzero row uncertainty", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = 1:9, g = rep(1:3, each = 3))
  fit <- brma.mv(yi = y, V = diag(.25^2, 9L), random = ~id(0 + x | g), data = d, measure = "SMD",
                 prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
                 chains = 1L, sample = 300L, burnin = 100L, adapt = 500L,
                 silent = TRUE, seed = 35L, convergence_checks = NULL)
  z <- as.numeric(scale(d$x))
  G <- .3^2 * tcrossprod(z) * outer(d$g, d$g, "==")
  expected <- drop(G %*% solve(G + diag(.25^2, 9L), d$y - .1))
  expect_lt(max(abs(conditional_ranef(fit)[[1L]][1L, ] - expected)), 1e-5)
  expect_lt(max(abs(conditional_blup(fit)[1L, ] - .1 - expected)), 1e-5)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(fit, component = "total")))), 1e-5)
  expect_lt(max(abs(attr(pooled_effect(fit), "prediction_mixture")$scale)), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, component = "scale")$g - sqrt(diag(G)))), 1e-5)
  expect_error(ranef(fit, expand = FALSE), class = "RoBMA_ranef_expand_required")
})

test_that("summary transforms a random slope and its covariance to raw predictor units", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), x = 1:9, g = rep(1:3, each = 3))
  f <- brma.mv(yi = y, V = diag(.25^2, 9L), random = ~1 + x | g, data = d, measure = "SMD",
               prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
               chains = 1L, sample = 300L, burnin = 100L, adapt = 500L,
               silent = TRUE, seed = 35L, convergence_checks = NULL)
  draws <- .analysis(f)$draws
  x_sd <- stats::sd(d$x)
  intercept <- .3 * sqrt(2 * draws[, "share1"])
  slope <- .3 * sqrt(2 * (1 - draws[, "share1"]))
  cov <- draws[, "correlation"] * intercept * slope
  center <- mean(d$x) / x_sd
  raw_intercept <- sqrt(intercept^2 + slope^2 * center^2 - 2 * center * cov)
  rho <- (cov - center * slope^2) / (raw_intercept * slope)
  raw_est <- summary(f, standardized_coefficients = FALSE)$estimates
  raw_het <- summary_heterogeneity(f)$estimates
  z_cf <- stats::coef(f)
  expect_equal(raw_est["rho(intercept,x)", "Mean"], mean(rho), tolerance = 1e-5)
  expect_equal(raw_het["tau(x)", "Mean"], mean(slope) / x_sd, tolerance = 1e-5)
  # the heterogeneity summary keeps the intercept at the mean of x
  expect_equal(raw_het["tau(intercept)", "Mean"], mean(intercept), tolerance = 1e-5)
  expect_equal(raw_het["rho(intercept,x)", "Mean"], mean(draws[, "correlation"]), tolerance = 1e-5)
  expect_equal(unname(z_cf["tau(x)"]), mean(slope) / x_sd, tolerance = 1e-5)
  expect_equal(mean(.random_quantities(.analysis(f), standardized = TRUE)[, "tau(x)"]), mean(slope), tolerance = 1e-5)

  # The average variance over the estimates has its own name, next to the sum of the mean squared SDs.
  z <- (d$x - mean(d$x)) / x_sd
  average <- intercept^2 + slope^2 * mean(z^2) + 2 * cov * mean(z)
  total <- summary_heterogeneity(f, component = "total")
  expect_identical(rownames(total$estimates)[1:2], c("tau_average", "tau2_average"))
  expect_equal(total$estimates[1:2, "Mean"], c(mean(sqrt(average)), mean(average)), tolerance = 1e-5)
  expect_output(print(total), "average variance of the random effects over the estimates")
  two <- brma.mv(yi = y, V = diag(.25^2, 9L), random = list(~1 + x | g, ~1 | id), data = transform(d, id = rep(1:3, 3)), measure = "SMD",
                 chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE, seed = 35L, convergence_checks = NULL)
  expect_output(print(summary_heterogeneity(two)), "'tau2_total' adds the mean squared SD")
  parameters <- function(...) as.data.frame(summary_heterogeneity(two, ...))$parameter
  expect_true("tau2_total" %in% parameters() && !"tau2_average" %in% parameters())
  expect_identical(parameters(component = "total"), c("tau_average", "tau2_average"))
  expect_equal(as.data.frame(summary_heterogeneity(two, component = "total"))$Mean[1L],
               mean(sqrt(rowSums(.heterogeneity_split(.analysis(two))$random))), tolerance = 1e-8)

  # A known covariance matrix with other variances than one changes the average, too.
  K <- diag(c(1, 2, 6))
  dimnames(K) <- rep(list(as.character(1:3)), 2L)
  for (random in list(list(~1 | g), list(~1 | g, ~1 | id))) {
    known <- brma.mv(yi = y, V = diag(.25^2, 9L), random = random, R = list(g = K), Rscale = "none", data = transform(d, id = rep(1:3, 3)),
                     measure = "SMD", chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE, seed = 35L, convergence_checks = NULL)
    a <- .analysis(known)
    parts <- .block_variances(a, .prediction_scales(a))
    parts[, 1L] <- parts[, 1L] * mean(diag(K)[d$g])
    shown <- as.data.frame(summary_heterogeneity(known, component = "total"))
    expect_identical(shown$parameter, c("tau_average", "tau2_average"))
    expect_equal(shown$Mean, c(mean(sqrt(rowSums(parts))), mean(rowSums(parts))), tolerance = 1e-8)
  }
  none <- brma.mv(yi = y, V = diag(.25^2, 9L), mods = ~x, data = d, measure = "SMD",
                  chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE, seed = 35L, convergence_checks = NULL)
  shown <- as.data.frame(summary_heterogeneity(none, component = "total"))
  expect_identical(shown$parameter, c("tau", "tau2"))
  expect_equal(shown$Mean, c(0, 0))
})

test_that("correlations are reported only on their declared positive-variance branches", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22),
                  arm = factor(rep(letters[1:3], 3)), g = rep(1:3, each = 3))
  f <- BMA.mv(yi = y, V = diag(.25^2, 9L), random = ~cs(arm | g), data = d, measure = "SMD",
              prior_heterogeneity = prior("point", list(.3)), chains = 1L, sample = 300L,
              burnin = 100L, adapt = 500L, silent = TRUE, seed = 35L, convergence_checks = NULL)
  a <- .analysis(f)
  active <- a$events[, "tau"]
  expect_true(any(active) && any(!active))
  rho <- a$draws[active, "correlation"]
  tab <- summary(f)$estimates
  expect_equal(tab["rho", "Mean"], mean(rho), tolerance = 1e-5)
  expect_equal(stats::coef(f)[["rho"]], mean(rho), tolerance = 1e-5)
  expect_true(is.na(tab["rho", "ESS"]))
  expect_match(vapply(tab$warnings, `[[`, character(1L), "text"), "defined for")
  expect_equal(sum(is.na(.random_quantities(a)[, "rho"])), sum(!active))
  expect_error(.influence_random(a, "rho", FALSE), class = "RoBMA_influence_undefined_quantity")
})

test_that("shared sampling errors solve the complete covariance with heterogeneous kernels", {
  plan <- list(loading = c(.2, .2, .2), diagonal = numeric(3L), kernel = c(1, 2, .5))
  tau <- matrix(c(.4, .1, .2, .15, .16, .21), 3L)
  rhs <- matrix(c(.2, -.1, .4, .2, .3, -.5), 3L)
  dense <- function(t) tcrossprod(plan$loading) + diag(plan$diagonal + plan$kernel * t^2)
  expect_equal(.rank_one_solve(plan, tau[, 1L], rhs), solve(dense(tau[, 1L]), rhs), tolerance = 1e-5)
  plan$diagonal <- c(.01, .02, .03)
  plan$loading <- c(-.1, .2, 0)
  expected <- vapply(1:2, function(j) solve(dense(tau[, j]), rhs[, j]), numeric(3L))
  expect_equal(.rank_one_solve(plan, tau, rhs), expected, tolerance = 1e-5)
  plan$diagonal <- numeric(3L)
  expect_error(.rank_one_solve(plan, numeric(3L), rhs), class = "RoBMA_known_v_precision_unavailable")
})

test_that("nested random groups preserve parent-first order, avoid separator collisions, and track mixed / : columns", {
  # 1. Parent-first lexicographic ordering in ranef() for numeric nested study / esid
  d_ord <- data.frame(
    y = c(0.1, 0.2, 0.3, -0.1, 0.0, 0.4),
    vi = rep(0.04, 6L),
    study = c(1L, 1L, 1L, 2L, 2L, 10L),
    esid  = c(1L, 2L, 10L, 1L, 2L, 1L)
  )
  f_ord <- brma.mv(yi = y, V = diag(d_ord$vi), random = ~ 1 | study / esid, data = d_ord,
                   measure = "SMD", sample = 120L, burnin = 60L, adapt = 200L, chains = 1L,
                   seed = 81L, silent = TRUE, convergence_checks = NULL)
  re_ord <- ranef(f_ord)
  expect_identical(colnames(re_ord$study), c("u_study[1]", "u_study[2]", "u_study[10]"))
  expect_identical(
    colnames(re_ord[["study:esid"]]),
    c("u_study:esid[1:1]", "u_study:esid[1:2]", "u_study:esid[1:10]",
      "u_study:esid[2:1]", "u_study:esid[2:2]", "u_study:esid[10:1]")
  )

  # 2. Separator collision protection for '.' (identity) and ':' (ranef display)
  d_dot <- data.frame(
    y = c(0.1, 0.2, 0.3, -0.1, 0.0, 0.4),
    vi = rep(0.04, 6L),
    study = c("A", "A.B", "A", "A:B", "C", "C"),
    esid  = c("B.C", "C", "B:C", "C", "1", "2"),
    stringsAsFactors = FALSE
  )
  f_dot <- brma.mv(yi = y, V = diag(d_dot$vi), random = ~ 1 | study / esid, data = d_dot,
                   measure = "SMD", sample = 100L, burnin = 50L, adapt = 200L, chains = 1L,
                   seed = 82L, silent = TRUE, convergence_checks = NULL)
  a_dot <- .analysis(f_dot)
  expect_equal(nlevels(a_dot$mv$terms$esid_study), 6L)
  expect_equal(a_dot$mv$blocks$esid_study[1L, 2L], 0)
  re_dot <- ranef(f_dot)
  expect_equal(ncol(re_dot[["study:esid"]]), 6L)
  expect_false(anyDuplicated(colnames(re_dot[["study:esid"]])) > 0L)
  R_ambig <- diag(5L)
  rownames(R_ambig) <- colnames(R_ambig) <- c("A.B.C", "A.B:C", "A:B.C", "C.1", "C.2")
  expect_error(
    brma.mv(yi = y, V = diag(d_dot$vi), random = ~ 1 | study / esid, R = list(esid_study = R_ambig),
            data = d_dot, measure = "SMD", sample = 50L, burnin = 50L, adapt = 100L, chains = 1L,
            seed = 82L, silent = TRUE, convergence_checks = NULL),
    class = "RoBMA_input_error"
  )

  # 2b. Known-R prediction rejects an unseen single-row tuple impersonating a fitted '.' label
  d_r <- data.frame(
    y = c(0.1, 0.2, 0.3, -0.1),
    vi = rep(0.04, 4L),
    study = c("A", "X", "X", "Y"),
    esid  = c("B.C", "1", "2", "1"),
    stringsAsFactors = FALSE
  )
  R_known <- diag(c(16, 1, 1, 1))
  rownames(R_known) <- colnames(R_known) <- c("A.B.C", "X.1", "X.2", "Y.1")
  f_r <- brma.mv(yi = y, V = diag(d_r$vi), random = ~ 1 | study / esid,
                 R = list(esid_study = R_known), Rscale = "none", data = d_r,
                 measure = "SMD", sample = 100L, burnin = 50L, adapt = 200L, chains = 1L,
                 seed = 84L, silent = TRUE, convergence_checks = NULL)
  p_ok <- predict(f_r, newdata = data.frame(study = "A", esid = "B.C", stringsAsFactors = FALSE),
                  type = "scale")
  expect_true(all(is.finite(as.matrix(if (is.list(p_ok)) p_ok$esid_study else p_ok))))
  expect_error(
    predict(f_r, newdata = data.frame(study = "A.B", esid = "C", stringsAsFactors = FALSE),
            type = "scale"),
    class = "RoBMA_input_error"
  )

  # 3. Mixed nested expression study / esid:outcome persists exact columns per term
  d_mix <- data.frame(
    y = c(0.1, 0.2, 0.3, -0.1, 0.0, 0.4),
    vi = rep(0.04, 6L),
    study = c(1L, 1L, 1L, 2L, 2L, 2L),
    esid  = c(1L, 1L, 2L, 1L, 2L, 2L),
    outcome = c("a", "b", "a", "a", "a", "b"),
    stringsAsFactors = FALSE
  )
  f_mix <- brma.mv(yi = y, V = diag(d_mix$vi), random = ~ 1 | study / esid:outcome, data = d_mix,
                   measure = "SMD", sample = 100L, burnin = 50L, adapt = 200L, chains = 1L,
                   seed = 83L, silent = TRUE, convergence_checks = NULL)
  a_mix <- .analysis(f_mix)
  expect_identical(a_mix$mv$prediction_groups$study$columns, "study")
  expect_identical(a_mix$mv$prediction_groups$outcome_esid_study$columns, c("study", "esid", "outcome"))
  g_fit <- .prediction_geometry(a_mix, NULL)
  g_new <- .prediction_geometry(a_mix, d_mix)
  expect_equal(g_new$kernel[[1L]], g_fit$kernel[[1L]], tolerance = 1e-12)
  expect_equal(g_new$kernel[[2L]], g_fit$kernel[[2L]], tolerance = 1e-12)
  re_mix <- ranef(f_mix)
  expect_identical(colnames(re_mix$study), c("u_study[1]", "u_study[2]"))
})

test_that("a saturated model leaves I2 to the other models", {
  d <- data.frame(y = c(-.1, .4, .2, .3), se = c(.1, .15, .2, .12), a = c(0, 1, 0, 1), b = c(.3, -1, .8, .1))
  # PET and PEESE add a fourth coefficient
  f <- suppressWarnings(RoBMA(yi = y, sei = se, mods = ~ a + b, data = d, measure = "SMD", sample = 1000L, burnin = 50L,
                            adapt = 100L, chains = 1L, seed = 3L, convergence_checks = NULL, silent = TRUE))
  a <- .analysis(f)
  reference <- .reference_variance(a, seq_len(nrow(a$draws)))
  table <- summary_heterogeneity(f)
  expect_true(anyNA(reference) && !all(is.na(reference)))
  tau2 <- as.numeric(a$draws[, "tau"])^2
  expect_equal(table$estimates["I2", "Mean"], mean(100 * tau2 / (tau2 + reference), na.rm = TRUE), tolerance = 1e-6)
  expect_match(capture.output(print(table)), "of models with as many coefficients as estimates", all = FALSE)
})

test_that("random effects are conditioned on the stated components", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .4, 0, .5, .2), v = .04, study = rep(1:4, 2), obs = 1:8)
  f <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study, ~ 1 | obs), data = d, measure = "SMD", sample = 400L,
                               burnin = 50L, adapt = 100L, chains = 1L, seed = 1L, convergence_checks = NULL, silent = TRUE))
  a <- .analysis(f)
  every <- ranef(f)
  effect <- a$events[, "intercept"]
  study <- .block_active(a, "study")
  rows <- function(x) unclass(x)[, 1L]
  expect_equal(rows(ranef(f, conditional = list(effect = TRUE))$study), rows(every$study)[effect], ignore_attr = TRUE)
  expect_equal(rows(ranef(f, conditional = list(heterogeneity = TRUE))$study), rows(every$study)[study], ignore_attr = TRUE)
  expect_equal(rows(ranef(f, conditional = list(effect = TRUE, heterogeneity = TRUE))$study), rows(every$study)[effect & study],
               ignore_attr = TRUE)
  expect_equal(rows(ranef(f, component = "total", expand = TRUE, conditional = list(heterogeneity = TRUE))),
               rows(ranef(f, component = "total", expand = TRUE))[.heterogeneity_event(a)], ignore_attr = TRUE)
  expect_equal(ranef(f, conditional = list(effect = FALSE)), every)
  # Nested effects share an inclusion that differs from that of the other formula.
  n <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study/lab, ~ 1 | obs), data = cbind(d, lab = rep(1:2, each = 4)),
                               measure = "SMD", sample = 400L, burnin = 50L, adapt = 100L, chains = 1L, seed = 1L,
                               convergence_checks = NULL, silent = TRUE))
  b <- .analysis(n)
  on <- .block_active(b, names(b$mv$blocks)[1L])
  expect_false(all(on == .heterogeneity_event(b)))
  parts <- ranef(n, conditional = list(heterogeneity = TRUE))
  for (id in c("study:lab", "study")) expect_equal(rows(parts[[id]]), rows(ranef(n)[[id]])[on], ignore_attr = TRUE)
  for (wrong in list(TRUE, FALSE, list(), list(TRUE), list(scale = TRUE), NA)) {
    expect_error(ranef(f, conditional = wrong), "list(effect = TRUE, heterogeneity = TRUE)", fixed = TRUE, class = "RoBMA_input_error")
  }
})

test_that("a likelihood weight repeats an estimate with its own estimate-level effect", {
  d <- data.frame(y = c(.31, -.27, .1, .22, -.05), se = c(.17, .18, .21, .25, .15), g = c(1, 1, 2, 2, 2), w = c(3, 1, 1, 2, 1))
  fit <- function(data, ...) {
    brma(yi = y, sei = se, cluster = g, data = data, measure = "SMD", prior_effect = prior("point", list(.2)),
         prior_heterogeneity = prior("point", list(.3)), prior_heterogeneity_allocation = prior("point", list(.6)),
         chains = 1L, sample = 10L, burnin = 0L, adapt = 0L, silent = TRUE, seed = 1L, convergence_checks = NULL, ...)
  }
  copies <- rep(1:5, d$w)
  weighted <- fit(d, weights = d$w)
  repeated <- fit(d[copies, ])
  expect_equal(unname(conditional_blup(weighted)[1L, copies]), unname(conditional_blup(repeated)[1L, ]), tolerance = 1e-6)
  cluster <- function(x) unname(conditional_ranef(x)$cluster[1L, ])
  expect_equal(cluster(weighted)[copies], cluster(repeated), tolerance = 1e-6)
  expect_equal(unname(residuals(weighted, conditioning_depth = "cluster"))[copies],
               unname(residuals(repeated, conditioning_depth = "cluster")), tolerance = 1e-6)
})

test_that("weighted selection fits shrink an estimate with its original sampling variance", {
  d <- data.frame(y = c(.31, -.27, .1, .42), se = c(.17, .18, .21, .15), g = c(1, 1, 2, 2), w = c(3, .5, 1, 2))
  fit <- bselmodel(yi = y, sei = se, cluster = g, weights = w, data = d, measure = "SMD", effect_direction = "positive",
                   prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .6))),
                   prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.3)),
                   prior_heterogeneity_allocation = prior("point", list(.6)), chains = 1L, sample = 25L, burnin = 50L,
                   adapt = 500L, silent = TRUE, seed = 1L, convergence_checks = NULL)
  cluster <- .blup_draws(.analysis(fit), component = "cluster")
  within <- .4 * .3^2
  expected <- sweep(sweep(-cluster, 2L, d$y, "+"), 2L, within / (within + d$se^2), "*")
  expect_lt(max(abs(conditional_blup(fit) - cluster - expected)), 1e-6)
})

test_that("a saturated model leaves I2 to the other models", {
  d <- data.frame(y = c(-.1, .4, .2, .3), se = c(.1, .15, .2, .12), a = c(0, 1, 0, 1), b = c(.3, -1, .8, .1))
  # PET and PEESE add a fourth coefficient
  f <- suppressWarnings(RoBMA(yi = y, sei = se, mods = ~ a + b, data = d, measure = "SMD", sample = 1000L, burnin = 50L,
                            adapt = 100L, chains = 1L, seed = 3L, convergence_checks = NULL, silent = TRUE))
  a <- .analysis(f)
  reference <- .reference_variance(a, seq_len(nrow(a$draws)))
  table <- summary_heterogeneity(f)
  expect_true(anyNA(reference) && !all(is.na(reference)))
  tau2 <- as.numeric(a$draws[, "tau"])^2
  expect_equal(table$estimates["I2", "Mean"], mean(100 * tau2 / (tau2 + reference), na.rm = TRUE), tolerance = 1e-6)
  expect_match(capture.output(print(table)), "of models with as many coefficients as estimates", all = FALSE)
})

test_that("random effects are conditioned on the stated components", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .4, 0, .5, .2), v = .04, study = rep(1:4, 2), obs = 1:8)
  f <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study, ~ 1 | obs), data = d, measure = "SMD", sample = 400L,
                               burnin = 50L, adapt = 100L, chains = 1L, seed = 1L, convergence_checks = NULL, silent = TRUE))
  a <- .analysis(f)
  every <- ranef(f)
  effect <- a$events[, "intercept"]
  study <- .block_active(a, "study")
  rows <- function(x) unclass(x)[, 1L]
  expect_equal(rows(ranef(f, conditional = list(effect = TRUE))$study), rows(every$study)[effect], ignore_attr = TRUE)
  expect_equal(rows(ranef(f, conditional = list(heterogeneity = TRUE))$study), rows(every$study)[study], ignore_attr = TRUE)
  expect_equal(rows(ranef(f, conditional = list(effect = TRUE, heterogeneity = TRUE))$study), rows(every$study)[effect & study],
               ignore_attr = TRUE)
  expect_equal(rows(ranef(f, component = "total", expand = TRUE, conditional = list(heterogeneity = TRUE))),
               rows(ranef(f, component = "total", expand = TRUE))[.heterogeneity_event(a)], ignore_attr = TRUE)
  expect_equal(ranef(f, conditional = list(effect = FALSE)), every)
  # Nested effects share an inclusion that differs from that of the other formula.
  n <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study/lab, ~ 1 | obs), data = cbind(d, lab = rep(1:2, each = 4)),
                               measure = "SMD", sample = 400L, burnin = 50L, adapt = 100L, chains = 1L, seed = 1L,
                               convergence_checks = NULL, silent = TRUE))
  b <- .analysis(n)
  on <- .block_active(b, names(b$mv$blocks)[1L])
  expect_false(all(on == .heterogeneity_event(b)))
  parts <- ranef(n, conditional = list(heterogeneity = TRUE))
  for (id in c("study:lab", "study")) expect_equal(rows(parts[[id]]), rows(ranef(n)[[id]])[on], ignore_attr = TRUE)
  for (wrong in list(TRUE, FALSE, list(), list(TRUE), list(scale = TRUE), NA)) {
    expect_error(ranef(f, conditional = wrong), "list(effect = TRUE, heterogeneity = TRUE)", fixed = TRUE, class = "RoBMA_input_error")
  }
})
