half <- prior("normal", list(0, .4), list(0, Inf))
study_data <- local({
  set.seed(1)
  d <- data.frame(study = rep(1:6, each = 4), site = rep(1:8, 3), lab = rep(1:4, 6), visit = rep(1:4, 6), row = 1:24)
  d$x <- stats::rnorm(24)
  d$se <- rep(c(.15, .2, .25), 8)
  d$y <- .2 + stats::rnorm(6, 0, .2)[d$study] + stats::rnorm(24, 0, d$se)
  d
})
settings <- list(measure = "SMD", sample = 400L, burnin = 200L, adapt = 200L, chains = 1L, seed = 1L, silent = TRUE,
                 convergence_checks = NULL)
multivariate <- function(..., data = study_data) {
  do.call(brma.mv, c(list(quote(y), data = data, prior_effect = prior("normal", list(0, 1)), ...), settings))
}

test_that("V accepts a list of the matrices on its diagonal", {
  d <- study_data
  blocks <- lapply(split(d$se, d$study), function(se) .3 * tcrossprod(se) + .7 * diag(se^2))
  V <- matrix(0, 24, 24)
  for (rows in split(d$row, d$study)) V[rows, rows] <- blocks[[d$study[rows[1L]]]]
  expect_equal(coef(multivariate(V = blocks, random = ~ 1 | study)), coef(multivariate(V = V, random = ~ 1 | study)))
  expect_error(multivariate(V = blocks[-1L], random = ~ 1 | study), class = "RoBMA_input_error")
  expect_error(multivariate(V = c(blocks[-1L], list(matrix("a", 4, 4))), random = ~ 1 | study), "square matrices",
               class = "RoBMA_input_error")
})

test_that("a declared level without rows keeps its variance", {
  d <- transform(study_data, visit = factor(visit, levels = 1:5))
  for (random in list(~ hcs(visit | study), ~ har(visit | study))) {
    fit <- multivariate(V = d$se^2, random = random, data = d)
    draws <- unclass(posterior::as_draws_matrix(fit, include_auxiliary = TRUE))
    expect_true(all(c(sprintf("tau(visit[%d])", 1:5), "tau2_mult(visit[5])") %in% colnames(draws)), info = deparse(random))
    expect_true("tau(visit[5])" %in% as.data.frame(summary(fit))$parameter)
  }
})

test_that("a coefficient can have its own SD prior", {
  slope <- prior("gamma", list(2, 8))
  fit <- multivariate(V = study_data$se^2, random = list(study = ~ us(1 + x | study), site = ~ 1 | site),
                      prior_heterogeneity = prior_random(sd = half, study = random_block(terms = list(x = slope))))
  expect_identical(print_prior(fit, "study: tau(intercept)", silent = TRUE), half)
  expect_identical(print_prior(fit, "tau(site)", silent = TRUE), half)
  expect_true(any(grepl("tau(x) ~ Gamma(2, 8)", utils::capture.output(print_prior(fit)), fixed = TRUE)))
  expect_true(is.finite(as.data.frame(hypothesis(fit, "study: tau(x) > 0.1"))$BF10))
  spike <- BayesTools::prior_spike_and_slab(slope, prior("point", list(.5)))
  expect_error(multivariate(V = study_data$se^2, random = ~ us(1 + x | study),
                            prior_heterogeneity = prior_random(study = random_block(terms = list(intercept = half, x = spike)))),
               "several SDs", class = "RoBMA_unavailable")

  # The prior of a coefficient replaces that of its term in any order, and is the only one of a single coefficient.
  point <- function(x) prior("point", list(x))
  printed <- function(random, ..., rescale_priors = 1) {
    fit <- multivariate(V = study_data$se^2, random = random, prior_heterogeneity = prior_random(...), only_priors = TRUE,
                        rescale_priors = rescale_priors, standardize_continuous_predictors = FALSE)
    paste(utils::capture.output(print_prior(fit, "random")), collapse = "\n")
  }
  levels <- list(visit = half, "visit[2]" = point(.9))
  for (terms in list(levels, rev(levels))) {
    text <- printed(~ hcs(visit | study), study = random_block(terms = terms))
    expect_match(text, "tau(visit[2]) ~ Spike(0.9)", fixed = TRUE)
    expect_match(text, "tau(visit[1]) ~ Normal(0, 0.4)", fixed = TRUE)
  }
  own <- random_block(terms = list(x = point(.9)))
  expect_match(printed(~ diag(0 + x | study), sd = half, study = own), "~ Spike(0.9)", fixed = TRUE)
  expect_match(printed(~ diag(0 + x | study), study = own), "~ Spike(0.9)", fixed = TRUE)
  expect_match(printed(list(study = ~ diag(0 + x | study), site = ~ 1 | site), sd = half, study = own), "~ Spike(0.9)", fixed = TRUE)
  expect_error(printed(~ id(1 + x | study), sd = half, study = own), "one common SD", class = "RoBMA_input_error")

  # The SD priors stated in prior_random() keep their scale, as in RoBMA 5.0.0, and a default SD does not.
  expect_match(printed(~ 1 | study, sd = half, rescale_priors = 2), "~ Normal(0, 0.4)", fixed = TRUE)
  blocks <- list(study = ~ 1 | study, site = ~ 1 | site)
  expect_match(printed(blocks, sd = half, rescale_priors = 2), "tau(site) ~ Normal(0, 0.4)", fixed = TRUE)
  shared <- random_variance_allocation("a", terms = c("study", "site"), sd = half)
  expect_match(printed(blocks, allocation = shared, rescale_priors = 2), "tau_total ~ Normal(0, 0.4)", fixed = TRUE)
  correlated <- random_covariance(cor = prior("uniform", list(0, 1)))
  total <- function(by) sub(".*(tau_[a-z]+ ~ [^\n]*).*", "\\1", printed(~ cs(visit | study), covariance = correlated, rescale_priors = by))
  expect_false(identical(total(1), total(2)))
})

test_that("several allocations and separate SDs have the marginal likelihood of their model", {
  d <- study_data
  V <- diag(d$se^2)
  gamma <- prior("gamma", list(2, 8))
  random <- list(study = ~ 1 | study, site = ~ 1 | site, lab = ~ 1 | lab)
  allocation <- random_variance_allocation(name = "a", terms = c("study", "site"), sd = half)
  fit <- multivariate(V = V, random = random, rescale_priors = 1,
                      prior_heterogeneity = prior_random(allocation = allocation, lab = random_block(sd = gamma)))
  expect_true(all(c("a: tau_total", "a: tau2_prop(study)", "tau(lab)") %in% colnames(posterior::as_draws_matrix(fit, include_auxiliary = TRUE))))
  expect_true(all(c("tau(study)", "tau(site)", "tau(lab)") %in% as.data.frame(summary(fit))$parameter))

  # Average the Gaussian likelihood, with the effect integrated out, over prior draws of the SDs.
  set.seed(1)
  n <- 20000L
  total <- abs(stats::rnorm(n, 0, .4))
  share <- stats::runif(n)
  variances <- cbind(total^2 * share, total^2 * (1 - share), stats::rgamma(n, 2, 8)^2)
  kernels <- lapply(d[c("study", "site", "lab")], function(id) outer(id, id, "==") + 0)
  log_likelihood <- apply(variances, 1L, function(v) {
    root <- chol(V + 1 + v[1L] * kernels[[1L]] + v[2L] * kernels[[2L]] + v[3L] * kernels[[3L]])
    -sum(log(diag(root))) - sum(backsolve(root, d$y, transpose = TRUE)^2) / 2 - 12 * log(2 * pi)
  })
  expect_lt(abs(logml(add_marglik(fit)) - log(mean(exp(log_likelihood)))), .15)

  two <- multivariate(V = V, random = c(random, list(row = ~ 1 | row)), prior_heterogeneity = prior_random(allocation = list(
    allocation, random_variance_allocation(name = "b", terms = c("lab", "row"), sd = gamma)
  )))
  expect_true(all(c("a: tau_total", "b: tau_total", "b: tau2_prop(lab)") %in% colnames(posterior::as_draws_matrix(two, include_auxiliary = TRUE))))
  expect_true(is.finite(as.data.frame(hypothesis(two, "b: tau2_prop(lab) > 0.5"))$BF10))
  expect_error(multivariate(V = V, random = random, prior_heterogeneity = prior_random(
    allocation = allocation, site = random_block(sd = gamma), lab = random_block(sd = gamma)
  )), "already has an SD", class = "RoBMA_input_error")
})

test_that("separate allocations report the realized variances of their blocks", {
  V <- study_data$se^2
  point <- function(x) prior("point", list(x))
  random <- list(study = ~ 1 | study, site = ~ 1 | site, lab = ~ 1 | lab, row = ~ 1 | row)
  nested <- list(random_variance_allocation("pool", terms = c(branch = "branch", site = "site"), sd = point(.4)),
                 random_variance_allocation("sub", terms = c("study", "row"), parent = allocation_ref("pool", "branch"),
                                            scale = "mean_variance"))
  fit <- multivariate(V = V, random = random, prior_heterogeneity = prior_random(allocation = nested, lab = random_block(sd = half)))
  draws <- unclass(posterior::as_draws_matrix(fit, include_auxiliary = TRUE))
  expect_equal(as.numeric(draws[, "pool: tau_total"]^2), as.numeric(rowSums(draws[, c("tau(study)", "tau(row)", "tau(site)")]^2)))
  # The child doubles the variance of its branch, so the realized share is not the declared one.
  for (statement in c("pool: tau2_prop(site) > 0.5", "pool: tau_total > 0.5")) {
    expect_error(hypothesis(fit, statement), "different scale paths", class = "BayesTools_hypothesis_unavailable")
  }
  expect_error(print_prior(fit, "pool: tau_total", silent = TRUE), "different scale paths", class = "RoBMA_error")
  expect_true(is.finite(as.data.frame(hypothesis(fit, "tau(site) > 0.1"))$BF10))
  # Their draws can be plotted without a prior.
  for (parameter in c("pool: tau2_prop(site)", "pool: tau2_prop(branch)", "pool: tau_total")) {
    expect_identical(prepare_plot(fit, "posterior", parameter = parameter)$payload$labels, parameter)
  }
  share <- .component_display(.analysis(fit), "pool: tau2_prop(branch)", TRUE)$values
  expect_equal(as.numeric(share), 1 - as.numeric(draws[, "pool: tau2_prop(site)"]))
  # The child doubles the variance of its branch, so the total is between those of its two scale paths.
  range_of <- function(fit, parameter) range(prepare_plot(fit, "posterior", parameter = parameter)$payload$curves$x)
  inside <- function(x, bounds) expect_true(all(x >= bounds[1] - 1e-8 & x <= bounds[2] + 1e-8))
  inside(range_of(fit, "pool: tau_total"), c(.4, .4 * sqrt(2)))
  inside(range_of(fit, "pool: tau2_total"), c(.16, .32))
  # The same names in the only allocation of a model
  single <- multivariate(V = V, random = random[-3L], prior_heterogeneity = prior_random(allocation = nested))
  draws_single <- unclass(posterior::as_draws_matrix(single, include_auxiliary = TRUE))
  a <- .analysis(single)
  expect_equal(as.numeric(.random_display(a, "pool: tau2_prop(branch)", TRUE)$values), 1 - as.numeric(draws_single[, "tau2_prop(site)"]))
  for (parameter in c("pool: tau_total", "tau_total")) inside(range_of(single, parameter), c(.4, .4 * sqrt(2)))
  for (parameter in c("pool: tau2_prop(site)", "pool: tau2_prop(branch)", "tau2_prop(branch)")) inside(range_of(single, parameter), c(0, 1))
  expect_error(hypothesis(single, "pool: tau2_prop(site) > 0.45"), "different scale paths", class = "BayesTools_hypothesis_unavailable")
  # The gate of another allocation does not change the range.
  other <- random_variance_allocation("other", terms = c("lab", "visit"), sd = half, inclusion = list(lab = .5))
  gated <- multivariate(V = V, random = c(random, list(visit = ~ 1 | visit)), prior_heterogeneity = prior_random(allocation = c(nested, list(other))))
  inside(range_of(gated, "pool: tau_total"), c(.4, .4 * sqrt(2)))
  # The largest SD of a leaf of the child includes its multiplier.
  expect_output(print_prior(fit, "tau(study)"), "0.57 * sqrt of", fixed = TRUE)
  panels <- list(prepare_plot(fit, "prior", parameter = "tau(study)")$payload,
                 prepare_plot(fit, "prior", parameter = "study: tau")$payload,
                 prepare_plot(fit, "posterior", parameter = "tau(study)", prior = TRUE)$payload$prior)
  for (panel in panels) expect_equal(max(panel$curves$x), .4 * sqrt(2), tolerance = 1e-3)

  # The total is the fixed SD in the draws with all blocks.
  nested[[2L]] <- random_variance_allocation("sub", terms = c("study", "row"), parent = allocation_ref("pool", "branch"), inclusion = list(study = .5))
  fit <- multivariate(V = V, random = random, prior_heterogeneity = prior_random(allocation = nested, lab = random_block(sd = half)))
  spikes <- prepare_plot(fit, "posterior", parameter = "pool: tau_total")$payload$spikes
  expect_equal(spikes$x, .4)
  expect_equal(spikes$mass, mean(unclass(posterior::as_draws_matrix(fit))[, "tau(study)"] > 0))
  inside(range_of(fit, "pool: tau_total"), c(0, .4))
  inside(range_of(fit, "pool: tau2_total"), c(0, .16))

  # A gated allocation of a single block has its SD, and no share.
  gated <- random_variance_allocation("pool", terms = "study", sd = half, inclusion = list(study = .5))
  fit <- multivariate(V = V, random = random[1:2], prior_heterogeneity = prior_random(allocation = gated, sd = half))
  parameters <- as.data.frame(summary(fit))$parameter
  expect_true(all(c("tau(study)", "tau(site)") %in% parameters))
  expect_false(any(grepl("tau2_prop|tau_total", parameters)))
  zero <- mean(unclass(posterior::as_draws_matrix(fit))[, "tau(study)"] == 0)
  panel <- prepare_plot(fit, "posterior", parameter = "tau(study)", prior = TRUE)$payload
  expect_equal(panel$spikes$mass, zero)
  expect_equal(panel$prior$spikes$mass, .5)
  for (parameter in c("tau(study)", "study: tau", "study: tau2")) {
    expect_equal(prepare_plot(fit, "prior", parameter = parameter)$payload$spikes$mass, .5)
  }
  expect_null(prepare_plot(fit, "posterior", parameter = "tau_pool")$payload$spikes)

  # An allocation of coefficients supplies the SD of its block.
  within <- function(name, block, sd) {
    random_variance_allocation(name, terms = block, sd = point(sd), target = "sd_component", scale = "mean_variance")
  }
  slopes <- list(study = ~ diag(1 + x | study), site = ~ diag(1 + x | site), lab = ~ 1 | lab)
  fit <- multivariate(V = V, random = slopes, standardize_continuous_predictors = FALSE, prior_heterogeneity = prior_random(
    allocation = list(within("a", "study", .2), within("b", "site", .3)), lab = random_block(sd = half)
  ))
  draws <- unclass(posterior::as_draws_matrix(fit))
  block <- function(key) as.numeric(rowSums(draws[, paste0(key, ": tau(", c("intercept", "x"), ")")]^2))
  expect_equal(block("study"), rep(2 * .2^2, nrow(draws)))
  expect_equal(block("site"), rep(2 * .3^2, nrow(draws)))
  text <- paste(utils::capture.output(print_prior(fit, "random")), collapse = "\n")
  expect_match(text, "tau_common ~ Spike(0.3)", fixed = TRUE)
  expect_match(text, "tau(x) = tau_common * sqrt(2 * w[2])", fixed = TRUE)

  # A correlation is a linear map of the beta prior of its partial correlation.
  correlated <- multivariate(V = V, random = ~ 1 + x + se | study, only_priors = TRUE)
  expect_output(print_prior(correlated, "rho(intercept,x)"), "-1 + 2 * Beta(", fixed = TRUE)

  # An allocation without terms leaves out the block that has an allocation of its coefficients.
  prior_of <- function(...) multivariate(V = V, random = slopes, prior_heterogeneity = prior_random(...), only_priors = TRUE)
  open <- prior_of(allocation = list(random_variance_allocation("rest", sd = half), within("a", "study", .2)), site = random_block(sd = half))
  expect_match(paste(utils::capture.output(print_prior(open, "random")), collapse = "\n"), "tau_common ~ Spike(0.2)", fixed = TRUE)
  expect_error(prior_of(allocation = list(random_variance_allocation("a", terms = list("study"), sd = half, target = "sd_component")), sd = half),
               "character vector", class = "RoBMA_input_error")
  # Attributes do not change the block of an allocation, and 'total' is taken.
  target <- stats::na.omit(c("study", NA))
  expect_error(prior_of(allocation = list(random_variance_allocation("a", terms = target, sd = half, target = "sd_component")),
                        study = random_block(terms = list(x = half)), sd = half), "both an allocation and SD priors", class = "RoBMA_input_error")
  expect_error(prior_of(allocation = random_variance_allocation("total", terms = c("study", "site"), sd = half), sd = half),
               "Choose another name", class = "RoBMA_input_error")
  for (sd in list(.2, NULL)) {
    split <- random_variance_allocation("a", terms = "study", sd = if (!is.null(sd)) point(sd), target = "sd_component", scale = "mean_variance")
    expect_error(prior_of(allocation = list(split, within("b", "site", .3)), sd = half, study = random_block(terms = list(x = half))),
                 "both an allocation and SD priors", class = "RoBMA_input_error")
  }
})

test_that("the total of an allocation with scale predictors includes its multipliers", {
  d <- transform(study_data, arm = rep(1:2, 12))
  scaled <- function(sd, ..., slope = NULL) {
    allocation <- list(random_variance_allocation("pool", terms = c(branch = "branch", study = "study"), sd = sd),
                       random_variance_allocation("sub", terms = c("arm_study", "row_arm_study"), parent = allocation_ref("pool", "branch"), ...))
    multivariate(V = d$se^2, random = ~ 1 | study / arm / row, scale = ~ x, prior_scale = slope,
                 prior_heterogeneity = prior_random(allocation = allocation), data = d)
  }
  panel <- function(fit, parameter) prepare_plot(fit, "posterior", parameter = parameter, standardized_coefficients = TRUE)$payload
  inside <- function(panel, bounds) expect_true(all(panel$curves$x >= bounds[1] - 1e-8 & panel$curves$x <= bounds[2] + 1e-8))
  fixed <- prior("point", list(.4))
  totals <- c("tau_total", "pool: tau_total")
  # The child doubles the variance of its branch.
  fit <- scaled(fixed, scale = "mean_variance")
  for (parameter in totals) {
    expect_error(hypothesis(fit, paste(parameter, "> 0.45"), standardized_coefficients = TRUE), "different scale paths",
                 class = "BayesTools_hypothesis_unavailable")
    expect_error(print_prior(fit, parameter, standardized_coefficients = TRUE), "different scale paths", class = "RoBMA_error")
    inside(panel(fit, parameter), c(.4, .4 * sqrt(2)))
    expect_null(panel(fit, parameter)$spikes)
  }
  # At the predictor origin, the total is the fixed SD in the draws with all blocks.
  fit <- scaled(fixed, inclusion = list(arm_study = .5))
  complete <- mean(unclass(posterior::as_draws_matrix(fit))[, "tau(study:arm)"] > 0)
  for (parameter in totals) {
    expect_equal(panel(fit, parameter)$spikes$x, .4)
    expect_equal(panel(fit, parameter)$spikes$mass, complete)
    inside(panel(fit, parameter), c(0, .4))
  }
  # The units of the coefficients do not move it.
  plain <- scaled(fixed)
  for (parameter in totals) {
    expect_equal(prepare_plot(fit, "posterior", parameter = parameter, standardized_coefficients = FALSE)$payload, panel(fit, parameter))
    expect_equal(panel(plain, parameter)$spikes$x, .4)
    expect_equal(prepare_plot(plain, "posterior", parameter = parameter, standardized_coefficients = FALSE)$payload, panel(plain, parameter))
  }
  constant <- scaled(fixed, scale = "mean_variance", slope = list(x = prior("point", list(.2))))
  for (parameter in totals) {
    expect_no_error(prepare_plot(constant, "posterior", parameter = parameter, standardized_coefficients = FALSE))
  }
  # tau2 is the square of tau, without the multipliers of the allocation.
  for (gate in list(NULL, list(row_arm_study = .5))) {
    double <- scaled(half, scale = "mean_variance", inclusion = gate)
    test <- function(statement) as.data.frame(hypothesis(double, statement, standardized_coefficients = TRUE))$BF10
    expect_equal(test("tau2 > 0.04"), test("tau > 0.2"))
    expect_identical(prepare_plot(double, "posterior", parameter = "tau2", standardized_coefficients = TRUE)$payload$labels, "tau2")
  }
  # Without either, the total is the SD at the origin.
  fit <- scaled(half)
  for (probability in c("prior_prob_alt", "posterior_prob_alt")) {
    values <- vapply(totals, function(parameter) {
      as.data.frame(hypothesis(fit, paste(parameter, "> 0.2"), standardized_coefficients = TRUE, include_probabilities = TRUE))[[probability]]
    }, 0)
    expect_equal(values[[1L]], values[[2L]])
  }
})

test_that("a prior overlay needs the priors of the selected levels only", {
  d <- expand.grid(a = factor(1:3), b = factor(c("p", "q", "r")), i = 1:3)
  set.seed(1)
  d$y <- .1 + .3 * (d$a == "3") * (d$b == "r") + stats::rnorm(nrow(d), 0, .2)
  d$se <- .15
  ordered <- BayesTools::prior_ordered(prior("normal", list(0, .5)))
  fit <- do.call(brma, c(list(quote(y), sei = quote(se), mods = ~ a * b, data = d, prior_mods = list(a = ordered, b = ordered, "a:b" = ordered)), utils::modifyList(settings, list(adapt = 1000L))))
  # The last cell is the total of the interaction, whose prior does not depend on the shares.
  overlay <- function(...) prepare_plot(fit, "posterior", ..., prior = TRUE)$payload
  for (panel in list(overlay(parameter = "a[3]:b[r]"), overlay(parameter = "a:b", level = "3,r"))) {
    expect_identical(panel$prior$labels, panel$labels)
    expect_equal(max(panel$prior$curves$y), stats::dnorm(0, 0, .5), tolerance = .01)
  }
  expect_error(overlay(parameter = "a[2]:b[q]"), "several ordered factors", class = "bt_error")
  expect_no_error(overlay(parameter = "a", level = c("2", "3")))
})

test_that("a moderator without an alternative keeps its null prior", {
  average <- function(...) {
    do.call(BMA, c(list(quote(y), sei = quote(se), mods = ~ x + factor(lab), data = study_data, only_priors = TRUE, ...),
                   settings[c("measure", "silent")]))
  }
  fit <- average(prior_mods = list(x = NULL))
  expect_identical(print_prior(fit, "x", silent = TRUE), prior("point", list(0)))
  # one difference from the grand mean for each lab
  expect_length(print_prior(fit, "factor(lab)", silent = TRUE), 4L)
  narrow <- prior("normal", list(0, .1))
  fit <- average(prior_mods = list(x = FALSE), prior_mods_null = list(x = narrow), rescale_priors = 1)
  expect_identical(print_prior(fit, "x", silent = TRUE), narrow)
  expect_error(average(prior_mods = list(x = NULL), prior_mods_null = list(x = NULL)), class = "RoBMA_input_error")
})

test_that("the heterogeneity allocation accepts lists of priors", {
  average <- function(...) {
    do.call(BMA, c(list(quote(y), sei = quote(se), cluster = quote(study), data = study_data, ...), settings))
  }
  uniform <- prior("beta", list(1, 1))
  high <- prior("beta", list(20, 2), prior_weights = 2)
  fit <- average(prior_heterogeneity_allocation = list(uniform, high),
                 prior_heterogeneity_allocation_null = list(prior("point", list(.5)), prior("point", list(0))))
  expect_equal(vapply(print_prior(fit, "rho", silent = TRUE), `[[`, 0, "mass"), c(1, 1, 1, 2) / 5)
  included <- as.data.frame(summary(fit)$inclusion_components)
  expect_equal(included$prior_prob[included$parameter == "Heterogeneity Allocation"], 3 / 5)
  expect_error(average(prior_heterogeneity_allocation = list(uniform, prior("normal", list(0, 1)))), "[0,1]", fixed = TRUE,
               class = "RoBMA_input_error")
})

test_that("weights are powers of selection likelihoods without the estimate-level effects", {
  d <- study_data[1:12, ]
  d$w <- rep(1:2, 6)
  half <- prior("normal", list(0, .5), list(0, Inf))
  select <- function(...) {
    do.call(bselmodel, c(list(quote(y), sei = quote(se), data = d, steps = .025, prior_effect = prior("normal", list(0, 1)),
                              prior_heterogeneity = half, rescale_priors = 1, ...), utils::modifyList(settings, list(sample = 3000L))))
  }
  weighted <- select(weights = quote(w), selection = selection_model("condition"))
  plain <- select(selection = selection_model("condition"))
  a <- .analysis(weighted)
  b <- as.list.environment(.analysis(plain), all.names = TRUE)
  b$draws <- a$draws
  score <- function(a) .joint_log_lik(a, a$draws)
  rows <- vapply(1:12, function(i) .selection_joint(b, b$draws, .location(b), .tau_draws(b), blocks = i), numeric(nrow(a$draws)))
  # Only one repetition has the sampled effect.
  rows <- rows + .selection_repetitions(a, a$draws, .selection_frame(a, a$draws, .location(a), .tau_draws(a)), .tau_draws(a))
  expect_equal(score(a), rowSums(rows))
  # The score averages also this repetition over the estimate-level effect.
  expect_equal(as.numeric(log_lik(weighted)), as.numeric(sweep(.effect_scores(b), 2L, d$w, "*")), tolerance = 1e-6)

  # Integrate the random effects on a grid and average over prior draws.
  set.seed(1)
  n <- 10000L
  mu <- stats::rnorm(n)
  tau <- abs(stats::rnorm(n, 0, .5))
  omega <- stats::runif(n)
  z <- seq(-6, 6, length.out = 121L)
  log_grid <- stats::dnorm(z, log = TRUE) + log(z[2L] - z[1L])
  cutoff <- stats::qnorm(.975)
  total <- numeric(n)
  for (i in 1:12) {
    theta <- mu + outer(tau, z)
    published <- stats::pnorm(cutoff * d$se[i], theta, d$se[i], lower.tail = FALSE)
    log_weight <- if (d$y[i] / d$se[i] > cutoff) 0 else log(omega)
    row <- stats::dnorm(d$y[i], theta, d$se[i], log = TRUE) + log_weight - log(published + (1 - published) * omega)
    total <- total + d$w[i] * log(rowSums(exp(sweep(row, 2L, log_grid, "+"))))
  }
  expect_lt(abs(logml(add_marglik(weighted)) - log(mean(exp(total)))), .2)

  for (selection in list(selection_model("condition", "condition", "condition"), selection_model("condition", weight_rule = "best", group = "study"))) {
    expect_error(select(weights = quote(w), selection = selection), "selected independently", class = "RoBMA_input_error")
  }
  expect_error(select(weights = quote(w), cluster = quote(study), selection = selection_model("integrate", "integrate")),
               "other_random_effects = 'condition'", class = "RoBMA_input_error")
})

test_that("interactions of ordered factors have one total and shares of each factor", {
  set.seed(4)
  d <- expand.grid(a = factor(1:3), b = factor(c("p", "q", "r")), i = 1:3)
  d$g <- factor(rep(c("u", "v"), length.out = nrow(d)))
  d$y <- .1 + .3 * (d$a == "3") * (d$b == "r") + stats::rnorm(nrow(d), 0, .2)
  ordered <- function(...) BayesTools::prior_ordered(prior("normal", list(0, .5)), ...)
  fit <- function(...) {
    suppressWarnings(brma(yi = y, sei = rep(.15, nrow(d)), data = d, measure = "SMD", chains = 2, adapt = 500, burnin = 500,
                          sample = 1000, seed = 1, silent = TRUE, convergence_checks = NULL, ...))
  }
  coding <- c(a = "cumulative", b = "cumulative")
  priors <- list(a = ordered(), b = ordered(), "a:b" = ordered(list(a = list(alpha = c(2, 1)))))
  declared <- fit(mods = ~ a * b, prior_mods = priors, set_contrast_factor_predictors = coding)
  parsed <- fit(mods = ~ a * b, prior_mods = priors, set_contrast_factor_predictors = coding, formula_parsing = "R")
  draws <- as.matrix(posterior::as_draws_matrix(declared, coefficient_coding = "raw"))
  expect_identical(draws, as.matrix(posterior::as_draws_matrix(parsed, coefficient_coding = "raw")))
  at <- c("mu_a{total}:b{total}", "mu_a[share: 2]:b", "mu_a:b[share: q]")
  expect_true(all(at %in% colnames(draws)))
  a <- .analysis(declared)
  first <- a$design$ids[a$design$terms == "a:b"][1L]
  expect_equal(unname(a$draws[, first]), unname(apply(draws[, at], 1L, prod)))

  # The level of a at the last level of b takes a share of a only.
  expect_true(is.finite(suppressWarnings(hypothesis(declared, "a[3]:b[r] = 0", density_method = "qCMDE"))$BF))
  expect_error(hypothesis(declared, "a[2]:b[r] = .1", density_method = "qCMDE"), "Use KDE or test its total",
               class = "RoBMA_density_ordinate_error")
  expect_true(is.finite(hypothesis(declared, "a[2]:b[r] = .1", density_method = "KDE")$BF))
  expect_error(hypothesis(declared, "a[2]:b[q] = .1", density_method = "KDE"), "several ordered factors",
               class = "BayesTools_linear_target_unavailable")

  # An ordered prior of a mixed interaction leaves the other factor alone.
  mixed <- fit(mods = ~ a * g, prior_mods = list(a = ordered(), "a:g" = ordered()),
               set_contrast_factor_predictors = c(a = "cumulative", g = "treatment"), formula_parsing = "R")
  design <- .analysis(mixed)$design
  expect_equal(as.numeric(design$contrasts[["g"]]), c(0, 1))
  expect_identical(sum(design$terms == "a:g"), 2L)
})
