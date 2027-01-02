# Every name that draws and tables print selects one coefficient

half_normal <- function(sd) prior("normal", list(0, sd), list(0, Inf))
converted_tests_data <- function() {
  set.seed(12)
  n <- 36L
  data.frame(y = rnorm(n, .1, .2), se = .2, x = rnorm(n, 2), z = rnorm(n, 1.3), f = factor(rep(letters[1:3], 12L)),
             h = factor(rep(c("u", "v", "w"), each = 4L, length.out = n)), g = rep(1:12, each = 3L), o = seq_len(n))
}
converted_tests_fit <- function(random, ..., model = brma.mv, data = converted_tests_data(), sample = 160L) {
  suppressMessages(suppressWarnings(model(yi = y, V = se^2, data = data, random = random, measure = "SMD", ..., chains = 1L, sample = sample,
    burnin = 100L, adapt = 300L, seed = 5L, silent = TRUE, convergence_checks = NULL)))
}
region <- function(fit, hypothesis, ...) hypothesis(fit, hypothesis, include_probabilities = TRUE, density_method = "KDE", ...)

test_that("every name of a draw selects one coefficient in tests and plots", {
  skip_on_cran()
  data <- converted_tests_data()
  data$s <- rep(1:9, 4L)
  check <- function(fit, pattern) {
    raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw"))
    names <- grep(pattern, colnames(raw), value = TRUE)
    expect_gt(length(names), 0L)
    for (name in names) {
      at <- signif(median(raw[, name]), 3) + 1e-4
      expect_equal(region(fit, paste0(name, " > ", at))$posterior_prob_alt, mean(raw[, name] > at), info = name)
      trace <- prepare_plot(fit, "diagnostic", name)$payload
      expect_equal(trace$values$y, unname(raw[, name]), info = name)
    }
    # one plot of each type of term
    for (name in names[!duplicated(gsub("[{[][^]}]*[]}]", "", names))]) {
      posterior <- prepare_plot(fit, "posterior", name, prior = TRUE)$payload
      prior <- prepare_plot(fit, "prior", name)$payload
      expect_length(posterior$labels, 1L)
      expect_identical(prior$labels, posterior$labels, info = name)
    }
  }
  fit <- converted_tests_fit(~ 1 | g, mods = ~ f * h + poly(x, 2) * f, scale = ~ f * h, set_contrast_factor_predictors = c(f = "meandif", h = "treatment"))
  check(fit, "^(mu|log_tau)_.*[[{]")
  raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw"))
  expect_equal(region(fit, "mu_h[v]:f{1} > 0")$posterior_prob_alt, mean(raw[, "mu_f{1}:h[v]"] > 0))
  expect_equal(region(fit, "f{1}:poly(x, 2)[1] > 0")$posterior_prob_alt, mean(raw[, "mu_f{1}:poly(x, 2)[1]"] > 0))
  expect_equal(region(fit, "f{1} > 0", component = "scale")$posterior_prob_alt, mean(raw[, "log_tau_f{1}"] > 0))
  expect_error(hypothesis(fit, "f{1} > 0"), "Write 'mu_f{1}' or 'log_tau_f{1}'", fixed = TRUE, class = "BayesTools_hypothesis_ambiguous")
  # columns of lm()
  for (name in c("poly(x, 2)1", "mu_poly(x, 2)1", "`poly(x, 2)1`", "poly(x, 2)[3]")) {
    expect_error(hypothesis(fit, paste(name, "= 0")), "The columns of poly(x, 2) are poly(x, 2)[1], poly(x, 2)[2].", fixed = TRUE, class = "RoBMA_input_error", info = name)
  }
  # a prefix that contradicts the component
  expect_error(prepare_plot(fit, "prior", "log_tau_f[dif: a]", component = "mods"), "belongs to the scale model", class = "RoBMA_input_error")
  expect_error(prepare_plot(fit, "prior", "mu_f[dif: a]", component = "scale"), "belongs to the location model", class = "RoBMA_input_error")
  expect_equal(max(prepare_plot(fit, "prior", "log_tau_f[dif: a]")$payload$curves$y), max(prepare_plot(fit, "prior", "f[dif: a]", component = "scale")$payload$curves$y))

  check(converted_tests_fit(list(~ 1 | g, ~ 1 | s), data = data, scale = list(g = ~ f, s = ~ x), set_contrast_factor_predictors = "meandif"), "[{]")
  check(converted_tests_fit(~ us(1 + f * x | g), set_contrast_factor_predictors = "meandif"), "^tau.*[{]")
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  steps <- converted_tests_fit(~ 1 | g, mods = ~ f, prior_mods = list(f = ordered))
  check(steps, "total")
  check(steps, "share")
  expect_error(hypothesis(steps, "f[share: a] > 0.5"), "The columns of f are f{total}, f[share: b], f[share: c]", fixed = TRUE, class = "RoBMA_input_error")

  # levels that differ only by a space, with a scale that distinguishes them
  data$f <- factor(rep(c("A, B", "A,B", "C"), 12L))
  check(converted_tests_fit(~ diag(0 + f + f:x | g), data = data, set_contrast_factor_predictors = "independent"), "^tau")
})

test_that("the prior of a middle level of ordered factors has a plot", {
  skip_on_cran()
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  fit <- converted_tests_fit(~ 1 | g, mods = ~ f * x, prior_mods = list(f = ordered, "f:x" = ordered))
  curve <- prepare_plot(fit, "prior", "f[b]", standardized_coefficients = FALSE)$payload$curves
  # the total is normal, the share of the first step uniform
  d <- converted_tests_data()
  shift <- mean(d$x) / sd(d$x)
  set.seed(1)
  n <- 1e6L
  value <- rnorm(n) * runif(n) - shift * rnorm(n) * runif(n)
  for (at in c(.5, 1, 2)) expect_lt(abs(approx(curve$x, curve$y, at)$y - mean(abs(value - at) < .05) / .1), .01)
})

test_that("a share of an ordered factor has its beta prior in tests and plots", {
  skip_on_cran()
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)), allocation = list(alpha = c(2, 3)))
  fit <- suppressMessages(suppressWarnings(BMA.norm(yi = y, sei = se, data = converted_tests_data(), measure = "SMD", mods = ~ f, scale = ~ f,
    prior_mods = list(f = ordered), prior_scale = list(f = ordered), chains = 1L, sample = 600L, burnin = 200L, adapt = 300L, seed = 5L, silent = TRUE, convergence_checks = NULL)))
  a <- .analysis(fit)
  raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw"))
  for (name in c("mu_f[share: b]", "log_tau_f[share: b]", "(mu) f[share: b]", "(log_tau) f[share: b]")) {
    draws <- raw[, sub("^[(](.*)[)] ", "\\1_", name)]
    scale <- grepl("log_tau", name)
    expect_identical(anyNA(draws), scale)
    test <- region(fit, paste(name, "> .3"), conditional = FALSE)
    expect_equal(test$prior_prob_alt, stats::pbeta(.3, 2, 3, lower.tail = FALSE), tolerance = 1e-8)
    expect_equal(test$posterior_prob_alt, mean(draws > .3, na.rm = TRUE))
    on <- a$events[, if (scale) a$model$groups[["log_tau_f[1]"]] else a$model$groups[["mu_f[1]"]]] & !is.na(draws)
    expect_true(any(on) && !all(on))
    test <- region(fit, paste(name, "> .3"), conditional = TRUE)
    expect_equal(test$prior_prob_alt, stats::pbeta(.3, 2, 3, lower.tail = FALSE), tolerance = 1e-8)
    expect_equal(test$posterior_prob_alt, mean(draws[on] > .3))
    point <- hypothesis(fit, paste(name, "= .3"), conditional = FALSE, density_method = "KDE", include_densities = TRUE)
    expect_equal(point$prior_density, stats::dbeta(.3, 2, 3), tolerance = 1e-8)
    curve <- prepare_plot(fit, "prior", name)$payload$curves
    expect_equal(curve$y, stats::dbeta(curve$x, 2, 3), tolerance = 1e-6)
    expect_equal(prepare_plot(fit, "diagnostic", name)$payload$values$y, unname(draws[!is.na(draws)]))
  }
})

test_that("a name with two meanings needs a prefix or a component", {
  skip_on_cran()
  data <- converted_tests_data()
  data$mu_f <- factor(rep(c("p", "q"), 18L))
  fit <- converted_tests_fit(~ 1 | g, data = data, mods = ~ f + mu_f, scale = ~ f, set_contrast_factor_predictors = "meandif")
  raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw"))
  expect_true(all(c("mu_f{1}", "mu_mu_f{1}") %in% colnames(raw)))
  expect_error(hypothesis(fit, "mu_f{1} = 0"), "Write 'mu_mu_f{1}'", fixed = TRUE, class = "BayesTools_hypothesis_ambiguous")
  for (type in c("prior", "posterior", "diagnostic")) {
    expect_error(prepare_plot(fit, type, "mu_f{1}"), class = "BayesTools_hypothesis_ambiguous")
  }
  expect_equal(region(fit, "mu_mu_f{1} > 0")$posterior_prob_alt, mean(raw[, "mu_mu_f{1}"] > 0))
  expect_equal(region(fit, "mu_f{1} > 0", component = "mods")$posterior_prob_alt, mean(raw[, "mu_mu_f{1}"] > 0))
  expect_equal(region(fit, "f{1} > 0", component = "mods")$posterior_prob_alt, mean(raw[, "mu_f{1}"] > 0))
  # Only the names of both are ambiguous
  expect_equal(region(fit, "mu_f{2} > 0")$posterior_prob_alt, mean(raw[, "mu_f{2}"] > 0))
  # The names that coef() prints
  for (name in names(coef(fit, coefficient_coding = "raw"))) if (grepl("{", name, fixed = TRUE)) {
    draws <- raw[, sub("^[(](.*)[)] ", "\\1_", name)]
    expect_equal(region(fit, paste(name, "> 0"))$posterior_prob_alt, mean(draws > 0), info = name)
    expect_equal(prepare_plot(fit, "diagnostic", name)$payload$values$y, unname(draws), info = name)
    expect_identical(prepare_plot(fit, "prior", name)$payload$labels, prepare_plot(fit, "posterior", name)$payload$labels, info = name)
  }
})

test_that("a point test of a share needs a kernel density, and different shares do not add up", {
  skip_on_cran()
  data <- converted_tests_data()
  data$y <- c(0, .68, 1)[data$f] + rep(c(-.1, .1), 18L)
  data$se <- .2
  fixed <- function(at) prior("point", list(at))
  ordered <- function(total, alpha) BayesTools::prior_ordered(total, allocation = list(alpha = alpha))
  settings <- list(quote(y), sei = quote(se), data = data, measure = "SMD", chains = 1L, burnin = 200L, adapt = 500L, seed = 5L, silent = TRUE, convergence_checks = NULL)
  fit <- suppressWarnings(do.call(brma, c(settings, list(mods = ~ f, prior_effect = fixed(0), prior_heterogeneity = fixed(0), sample = 4000L,
                                                         prior_mods = list(f = ordered(fixed(1), c(2, 3)))))))
  # With a total of one, the share is the middle level. Its posterior is a beta prior times a normal likelihood.
  middle <- mean(data$y[data$f == levels(data$f)[2L]])
  kernel <- function(u) stats::dbeta(u, 2, 3) * stats::dnorm(u, middle, .2 / sqrt(12))
  exact <- stats::integrate(kernel, 0, 1, rel.tol = 1e-10)$value / stats::dnorm(.65, middle, .2 / sqrt(12))
  for (method in list(NULL, "qCMDE", "IWMDE")) {
    expect_error(do.call(hypothesis, c(list(fit, "f[share: b] = .65"), density_method = method)), "density_method = \"KDE\"", fixed = TRUE, class = "BayesTools_hypothesis_unavailable")
  }
  expect_equal(as.data.frame(hypothesis(fit, "f[share: b] = .65", density_method = "KDE"))$BF10, exact, tolerance = .05)
  expect_equal(as.data.frame(hypothesis(fit, "f[b] = .65", density_method = "KDE"))$BF10, exact, tolerance = .05)

  total <- prior("normal", list(0, .5))
  both <- suppressWarnings(do.call(brma, c(settings, list(mods = ~ f, scale = ~ f, sample = 300L, prior_mods = list(f = ordered(total, c(2, 3))),
                                                          prior_scale = list(f = ordered(total, c(4, 1)))))))
  for (statement in c("mu_f[share: b] + log_tau_f[share: b] > 1", "log_tau_f[share: b] + mu_f[share: b] > 1", "mu_f[share: b] > log_tau_f[share: b]")) {
    expect_error(region(both, statement), "do not depend on the same parameters", class = "RoBMA_input_error")
  }
  for (name in c("prior_prob_alt", "posterior_prob_alt")) {
    expect_equal(region(both, "3 * mu_f[share: b] - mu_f[share: b] > 1")[[name]], region(both, "mu_f[share: b] > .5")[[name]])
  }
})

test_that("names with two meanings are found in the requested units and in short forms", {
  skip_on_cran()
  data <- converted_tests_data()
  data$mu_f <- factor(rep(c("a", "b"), 18L))
  ambiguous <- function(fit, name, ...) {
    expect_error(hypothesis(fit, paste(name, "> 0"), ...), class = "BayesTools_hypothesis_ambiguous", info = name)
    for (type in c("posterior", "diagnostic")) expect_error(prepare_plot(fit, type, name, ...), class = "BayesTools_hypothesis_ambiguous", info = name)
  }
  # f and mu_f have coefficients in original units only
  added <- suppressMessages(converted_tests_fit(~ 1 | g, data = data, mods = ~ x:f + x:mu_f, set_contrast_factor_predictors = "meandif"))
  raw <- unclass(as_draws_matrix(added, coefficient_coding = "raw"))
  for (name in c("mu_f{1}", "mu_f{1}:x", "mu_f[a]")) ambiguous(added, name)
  expect_equal(region(added, "mu_mu_f{1} > 0")$posterior_prob_alt, mean(raw[, "mu_mu_f{1}"] > 0))
  expect_equal(prepare_plot(added, "prior", "(mu) f{1}", standardized_coefficients = FALSE)$payload$labels, "f{1}")
  expect_error(prepare_plot(added, "prior", "(mu) f{1}", standardized_coefficients = TRUE), "original units, with standardized_coefficients = FALSE", class = "RoBMA_input_error")
  # Only f has a level c
  two <- converted_tests_fit(~ 1 | g, data = data, mods = ~ f + mu_f, set_contrast_factor_predictors = "meandif")
  draws <- unclass(as_draws_matrix(two))
  for (name in c("mu_f[a]", "mu_f[dif: a]")) ambiguous(two, name)
  for (name in c("mu_f[c]", "mu_f[dif: c]")) expect_equal(region(two, paste(name, "> 0"))$posterior_prob_alt, mean(draws[, "mu_f[dif: c]"] > 0))
  expect_equal(region(two, "mu_mu_f[a] > 0")$posterior_prob_alt, mean(draws[, "mu_mu_f[dif: a]"] > 0))
  # The share of f has this name in standardized units only
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  shares <- converted_tests_fit(~ 1 | g, data = data, mods = ~ f * x + mu_f * x, prior_mods = list(f = ordered, "f:x" = ordered, mu_f = ordered, "x:mu_f" = ordered))
  ambiguous(shares, "mu_f{total}", standardized_coefficients = TRUE)
})

test_that("tests and plots accept the raw names of both units and of several scale formulas", {
  skip_on_cran()
  data <- converted_tests_data()
  data$s <- gl(6L, 6L)
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  located <- converted_tests_fit(~ 1 | g, data = data, mods = ~ f * x, prior_mods = list(f = ordered, "f:x" = ordered))
  scaled <- converted_tests_fit(list(~ 1 | g, ~ 1 | s), data = data, scale = list(g = ~ f, s = ~ h), prior_scale = list(g = list(f = ordered), s = list()),
                                set_contrast_factor_predictors = "meandif")
  for (fit in list(located, scaled)) for (standardized in c(FALSE, TRUE)) {
    raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw", standardized_coefficients = standardized))
    printed <- grep("{|share: ", names(coef(fit, coefficient_coding = "raw", standardized_coefficients = standardized)), value = TRUE, perl = TRUE)
    drawn <- sub("^[(]log_tau[)] (.): ", "log_tau_\\1_", sub("^[(]mu[)] ", "mu_", printed))
    expect_gt(length(printed), 2L)
    expect_true(all(drawn %in% colnames(raw)))
    for (j in seq_along(printed)) for (name in c(printed[j], drawn[j])) {
      draws <- raw[, drawn[j]]
      expect_equal(region(fit, paste(name, "> .3"), standardized_coefficients = standardized)$posterior_prob_alt, mean(draws > .3, na.rm = TRUE), info = name)
      expect_equal(prepare_plot(fit, "diagnostic", name, standardized_coefficients = standardized)$payload$values$y, unname(draws[!is.na(draws)]), info = name)
      if (j %in% c(1L, length(printed))) for (type in c("prior", "posterior")) expect_s3_class(prepare_plot(fit, type, name, standardized_coefficients = standardized)$payload$curves, "data.frame")
    }
  }
})

test_that("numbers can be levels and ends of names", {
  skip_on_cran()
  data <- converted_tests_data()
  data$dose <- factor(rep(c(0, 1, 5), 12L))
  data$dose2 <- data$z
  fit <- converted_tests_fit(~ 1 | g, data = data, mods = ~ dose + dose2)
  draws <- unclass(as_draws_matrix(fit))
  for (name in c("dose[1]", "dose[5]", "dose2")) expect_equal(region(fit, paste(name, "> 0"))$posterior_prob_alt, mean(draws[, paste0("mu_", name)] > 0))
})

test_that("plots of priors need no fit for the design columns", {
  skip_on_cran()
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  priors <- suppressMessages(brma(yi = y, sei = se, data = converted_tests_data(), measure = "SMD", mods = ~ f + h, set_contrast_factor_predictors = "meandif",
                                  prior_mods = list(h = ordered), only_priors = TRUE))
  for (name in c("f{1}", "mu_f{2}", "h{total}", "h[share: v]")) expect_s3_class(prepare_plot(priors, "prior", name)$payload$curves, "data.frame")
  flat <- prepare_plot(priors, "prior", "h[share: v]")$payload$curves
  expect_equal(flat$y, rep(1, nrow(flat)), tolerance = 1e-8)
})

test_that("a test names the numerical error of a prior density", {
  skip_on_cran()
  # The density of the middle level is finite but has a narrow peak at zero.
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, .5)), allocation = list(alpha = c(.55, 1)))
  fit <- converted_tests_fit(~ 1 | g, mods = ~ f * x, prior_mods = list(f = ordered, "f:x" = ordered))
  expect_match(unlist(hypothesis(fit, "f[b] = 0", density_method = "KDE")$warnings), "numerical error", all = FALSE)
})

test_that("the allocation of clusters has no value without heterogeneity", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(y = rnorm(12L, .2, .15), se = .2, g = rep(1:4, each = 3L))
  fit <- suppressMessages(suppressWarnings(BMA.norm(yi = y, sei = se, data = d, cluster = g, measure = "SMD", chains = 1L, sample = 400L,
    burnin = 100L, adapt = 300L, seed = 4L, silent = TRUE, convergence_checks = NULL)))
  on <- .tau_positive_event(.analysis(fit))
  expect_true(any(on) && !all(on))
  expect_identical(!is.na(.random_quantities(.analysis(fit))[, "rho"]), on)
  trace <- prepare_plot(fit, "diagnostic", "rho")$payload$values
  expect_equal(nrow(trace), sum(on))
  expect_false(anyNA(prepare_plot(fit, "diagnostic", "rho", type = "density")$payload$values$y))
  fit <- suppressWarnings(add_loo(fit))
  effects <- suppressWarnings(dfbetas(fit, type = "random"))
  expect_false(any(grepl("rho", names(effects))))
  expect_match(attr(effects, "note"), "'(mu) rho'", fixed = TRUE)
  expect_error(suppressWarnings(dfbetas(fit, type = "random", parameter = "rho")), class = "RoBMA_influence_undefined_quantity")
})

test_that("a random intercept completes another term of its group", {
  skip_on_cran()
  note <- function(...) paste(capture.output(invisible(brma.mv(yi = y, V = se^2, data = converted_tests_data(), measure = "SMD", ..., only_priors = TRUE)), type = "message"), collapse = " ")
  expect_no_match(note(random = list(a = ~ 1 | g, b = ~ 0 + x | g)), "fixed at zero", fixed = TRUE)
  expect_match(note(random = list(a = ~ 1 | h, b = ~ 0 + x | g)), "fixed at zero", fixed = TRUE)
})
