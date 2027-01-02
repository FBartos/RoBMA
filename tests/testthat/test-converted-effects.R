converted_data <- function() {
  set.seed(1)
  n <- 48L
  data.frame(y = rnorm(n, .2, .3), se = runif(n, .1, .3), x = rnorm(n, 3), z = rnorm(n, 2), f = factor(rep(c("a", "b", "c"), n / 3)),
             study = rep(1:12, each = 4L), obs = seq_len(n))
}

converted_fit <- function(random, ..., model = brma.mv, sample = 120L) {
  suppressMessages(suppressWarnings(model(yi = y, V = se^2, data = converted_data(), random = random, measure = "SMD", ..., chains = 1L,
    sample = sample, burnin = 100L, adapt = 300L, seed = 3L, silent = TRUE, convergence_checks = NULL)))
}

# The covariance of the fitted coefficients in each draw, and the map of the fitted columns to those of a raw design
fitted_covariance <- function(fit) {
  plan <- .analysis(fit)$mv$structure
  law <- BayesTools::bt_covariance_at(plan, .analysis(fit)$draws)
  size <- ncol(plan$design$matrix)
  tau <- .analysis(fit)$draws[, "tau"]
  lapply(seq_len(nrow(law$weights)), function(i) {
    G <- matrix(0, size, size)
    G[rbind(plan$pairs, plan$pairs[, 2:1])] <- law$weights[i, ]
    tau[i]^2 * G
  })
}
raw_map <- function(fit, raw) qr.solve(raw, .analysis(fit)$mv$structure$design$matrix)

test_that("random effects in original units have the covariance of the coefficients of the raw predictors", {
  d <- converted_data()
  effects <- getExportedValue("BayesTools", "contr.meandif")(3)
  levels <- paste0("f[dif: ", letters[1:3], "]")
  cases <- list(
    list(~ us(1 + x | study), stats::model.matrix(~ x, d), diag(2), c("intercept", "x")),
    # x:z without x and z gives both slopes
    list(~ us(1 + x:z | study), stats::model.matrix(~ x * z, d), diag(4), c("intercept", "x", "z", "x:z")),
    list(~ diag(1 + x | study), stats::model.matrix(~ x, d), diag(2), c("intercept", "x")),
    list(~ us(1 + f * x | study), stats::model.matrix(~ f * x, d, contrasts.arg = list(f = effects)),
         rbind(cbind(1, 0, 0, 0, 0, 0), cbind(0, effects, 0, 0, 0), c(0, 0, 0, 1, 0, 0), cbind(0, 0, 0, 0, effects)),
         c("intercept", levels, "x", paste0(levels, ":x"))))
  for (case in cases) {
    fit <- converted_fit(case[[1L]], set_contrast_factor_predictors = "meandif")
    draws <- unclass(as_draws_matrix(fit))
    map <- case[[3L]] %*% raw_map(fit, case[[2L]])
    sigma <- lapply(fitted_covariance(fit), function(G) map %*% G %*% t(map))
    names <- case[[4L]]
    sds <- t(vapply(sigma, function(S) sqrt(diag(S)), numeric(length(names))))
    colnames(sds) <- names
    shared <- startsWith(names, "f[")
    for (i in seq_along(names)) {
      label <- paste0("tau(", names[i], ")")
      # one SD if it is the same for all levels
      if (shared[i] && !label %in% colnames(draws)) label <- sub("f[^]]*]", "f", label)
      expect_equal(draws[, label], sds[, i], tolerance = 1e-8, ignore_attr = TRUE, info = label)
    }
    pairs <- grep("^rho[(]", colnames(draws), value = TRUE)
    expect_gt(length(pairs), 0L)
    for (label in pairs) {
      pair <- match(strsplit(sub("^rho[(](.*)[)]$", "\\1", label), ",")[[1L]], names)
      expect_equal(draws[, label], vapply(sigma, function(S) stats::cov2cor(S)[pair[1L], pair[2L]], 0), tolerance = 1e-7, ignore_attr = TRUE, info = label)
    }
  }
})

test_that("levels have their own SD in original units if the units mix them", {
  fit <- converted_fit(~ us(1 + f * x | study), set_contrast_factor_predictors = "meandif")
  names <- colnames(as_draws_matrix(fit))
  expect_true(all(paste0("tau(f[dif: ", letters[1:3], "])") %in% names))
  expect_false("tau(f)" %in% names)
  expect_true("tau(f)" %in% colnames(as_draws_matrix(fit, standardized_coefficients = TRUE)))
  expect_error(hypothesis(fit, "tau(f) > 0.1"), "standardized_coefficients = TRUE", fixed = TRUE, class = "RoBMA_density_method_unavailable")
  test <- hypothesis(fit, "tau(f[dif: a]) > 0.1", include_probabilities = TRUE)
  expect_equal(test$posterior_prob_alt, mean(as_draws_matrix(fit)[, "tau(f[dif: a])"] > .1))
})

test_that("converted SDs and correlations have the prior of their definition", {
  set.seed(2)
  n <- 2e5
  d <- converted_data()
  k <- mean(d$x) / stats::sd(d$x)
  r <- stats::runif(n, -1, 1)
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  check <- function(fit, label, simulated) {
    for (q in c(.2, .5, .8)) {
      at <- signif(stats::quantile(simulated, q), 3)
      test <- hypothesis(fit, paste(label, ">", at), include_probabilities = TRUE)
      expect_lt(abs(test$prior_prob_alt - mean(simulated > at)), .006, label = paste(label, at))
    }
    at <- signif(stats::median(simulated), 3)
    test <- suppressWarnings(hypothesis(fit, paste(label, "=", at), density_method = "KDE", include_densities = TRUE))
    h <- diff(stats::quantile(simulated, c(.25, .75))) / 15
    expect_lt(abs(test$prior_density / (mean(abs(simulated - at) < h) / (2 * h)) - 1), .05, label = label)
  }
  # the total SD split between two random effects and between the coefficients of the first
  fit <- converted_fit(list(~ 1 + x | study, ~ 1 | obs), prior_heterogeneity = half(.35))
  total <- abs(stats::rnorm(n, 0, .35))
  share <- stats::runif(n)
  u <- stats::runif(n)
  a <- sqrt(share * u)
  b <- sqrt(share * (1 - u))
  check(fit, "study: tau(x)", total * sqrt(2) * b / stats::sd(d$x))
  check(fit, "study: tau(intercept)", total * sqrt(2 * (a^2 + k^2 * b^2 - 2 * k * r * a * b)))
  check(fit, "study: rho(intercept,x)", (r * a - k * b) / sqrt(a^2 + k^2 * b^2 - 2 * k * r * a * b))
  # independent SDs
  fit <- converted_fit(~ us(1 + x | study), prior_heterogeneity = prior_random(sd = half(.3)))
  a <- abs(stats::rnorm(n, 0, .3))
  b <- abs(stats::rnorm(n, 0, .3))
  check(fit, "tau(intercept)", sqrt(a^2 + k^2 * b^2 - 2 * k * r * a * b))
  # the correlation that the conversion gives uncorrelated coefficients
  fit <- converted_fit(~ diag(1 + x | study), prior_heterogeneity = prior_random(sd = half(.3)))
  check(fit, "rho(intercept,x)", -k * b / sqrt(a^2 + k^2 * b^2))
})

test_that("quantities without a value in the chosen units are named with the other units", {
  fit <- converted_fit(~ diag(1 + x | study))
  expect_true("rho(intercept,x)" %in% colnames(as_draws_matrix(fit)))
  expect_false("rho(intercept,x)" %in% colnames(as_draws_matrix(fit, standardized_coefficients = TRUE)))
  expect_error(hypothesis(fit, "rho(intercept,x) > 0", standardized_coefficients = TRUE), class = "RoBMA_error")
  expect_error(hypothesis(fit, "tau(intercept) = 0.1", density_method = "qCMDE"), "KDE", class = "RoBMA_density_error")
  # the same inside a nested allocation
  split <- list(random_variance_allocation("root", terms = c(study = "study", obs = "obs"), sd = prior("gamma", list(2, 2))),
                random_variance_allocation("split", terms = "study", target = "sd_component", parent = allocation_ref("root", "study")))
  fit <- converted_fit(list(study = ~ diag(1 + x | study), obs = ~ 1 | obs), prior_heterogeneity = prior_random(allocation = split))
  for (original in c(TRUE, FALSE)) {
    quantities <- hypothesis_quantities(fit, transform_scaled = original)
    expect_identical("study: rho(intercept,x)" %in% quantities$alias, original)
  }
})

test_that("conditional quantities of random effects use the draws with heterogeneity", {
  fit <- converted_fit(~ us(1 + x | study), model = BMA.mv, sample = 400L)
  on <- .analysis(fit)$events[, "tau"]
  expect_true(any(on) && any(!on))
  draws <- unclass(as_draws_matrix(fit))
  expect_true(all(draws[!on, c("tau(intercept)", "tau(x)")] == 0))
  expect_true(all(is.na(draws[!on, "rho(intercept,x)"])))
  given <- as.data.frame(summary(fit, conditional = TRUE)$estimates_conditional)
  expect_equal(given$Mean[given$parameter == "tau(intercept)"], mean(draws[on, "tau(intercept)"]))
  expect_equal(given$Mean[given$parameter == "rho(intercept,x)"], mean(draws[on, "rho(intercept,x)"]))
})

test_that("summary_heterogeneity() notes the unit of the slopes in variance shares", {
  set.seed(3)
  d <- data.frame(y = rnorm(24), x = rnorm(24, 2, 3), id = rep(1:8, each = 3L))
  notes <- function(...) {
    fit <- brma.mv(yi = y, V = diag(.09, 24L), data = d, measure = "SMD", random = ~ us(1 + x | id), sample = 100L, chains = 1L,
                   burnin = 50L, adapt = 100L, seed = 35L, silent = TRUE, convergence_checks = NULL, ...)
    paste(utils::capture.output(print(summary_heterogeneity(fit))), collapse = " ")
  }
  expect_match(notes(), "slopes per SD of the predictors", fixed = TRUE)
  expect_no_match(notes(standardize_continuous_predictors = FALSE), "per SD", fixed = TRUE)
})

test_that("tests of regions accept the group in the name of a quantity", {
  fit <- converted_fit(~ us(1 + x | study))
  expect_identical(hypothesis(fit, "tau(x | study) > 0.2")$BF, hypothesis(fit, "tau(x) > 0.2")$BF)
  expect_identical(hypothesis(fit, "(tau(x | study) > 0.05) & (tau(x | study) < 0.3)")$BF,
                   hypothesis(fit, "(tau(x) > 0.05) & (tau(x) < 0.3)")$BF)
  expect_error(hypothesis(fit, "tau(x) > tau(intercept)"), "do not depend on the same parameters", class = "RoBMA_error")
})
