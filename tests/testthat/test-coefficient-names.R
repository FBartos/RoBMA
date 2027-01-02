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
  expect_error(hypothesis(steps, "f[share: b] > 0.5"), "the differences between the levels of f", fixed = TRUE, class = "RoBMA_input_error")

  # levels that differ only by a space, with a scale that distinguishes them
  data$f <- factor(rep(c("A, B", "A,B", "C"), 12L))
  check(converted_tests_fit(~ diag(0 + f + f:x | g), data = data, set_contrast_factor_predictors = "independent"), "^tau")
})

test_that("the prior of a middle level of ordered factors has a plot", {
  skip_on_cran()
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, 1)))
  fit <- converted_tests_fit(~ 1 | g, mods = ~ f * x, prior_mods = list(f = ordered, "f:x" = ordered))
  time <- system.time(curve <- prepare_plot(fit, "prior", "f[b]", standardized_coefficients = FALSE)$payload$curves)[["user.self"]]
  expect_lt(time, 45)
  # the total is normal, the share of the first step uniform
  d <- converted_tests_data()
  shift <- mean(d$x) / sd(d$x)
  set.seed(1)
  n <- 1e6L
  value <- rnorm(n) * runif(n) - shift * rnorm(n) * runif(n)
  for (at in c(.5, 1, 2)) expect_lt(abs(approx(curve$x, curve$y, at)$y - mean(abs(value - at) < .05) / .1), .01)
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
