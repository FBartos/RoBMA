test_that("a nearly centered slope preserves the correlation density and posterior chart", {
  d <- data.frame(y = seq(-.12, .24, length.out = 12L), x = seq(-1, 1, length.out = 12L),
                  id = rep(1:4, each = 3L))
  fit <- brma.mv(yi = y, V = diag(.09, 12L), data = d, measure = "SMD", random = ~us(1 + x | id),
                 sample = 200L, chains = 1L, burnin = 100L, adapt = 500L,
                 seed = 35L, silent = TRUE, convergence_checks = NULL)
  h <- hypothesis(fit, "rho > .1", include_probabilities = TRUE)
  expect_equal(h$prior_prob_alt, .45, tolerance = 1e-5)
  compare <- function(standardized) {
    expect_warning(out <- hypothesis(fit, "rho = 0", include_densities = TRUE,
                                     standardized_coefficients = standardized,
                                     density_control = list(samples = 20L)),
                   class = "RoBMA_density_ordinate_warning")
    out
  }
  original <- compare(FALSE)
  fitted <- compare(TRUE)
  expect_equal(original$prior_density, .5, tolerance = 1e-5)
  expect_equal(original$posterior_density, fitted$posterior_density, tolerance = 1e-5)
})

test_that("the two correlation roots give the small-shift prior density at zero", {
  # At fixed share the fitted correlation that maps to zero is
  # -c * sqrt((1-u)/u). Switching the integration order gives this reference.
  for (shift in c(-.04, .04)) {
    s <- list(law = prior("beta", list(1, 1)), rotation = list(c = shift, slope = 1, shift = 0,
              law = prior("uniform", list(-1, 1))))
    low <- shift^2 / (1 + shift^2)
    ref <- stats::integrate(function(u) .5 * sqrt(1 - shift^2 * (1 - u) / u),
                            low, 1, rel.tol = 1e-10)$value
    expect_equal(.rotation_probability(s, 0)$density, ref, tolerance = 1e-5)
  }
})

test_that("a complete variance allocation does not acquire automatic gates", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3), obs = 1:6)
  alloc <- random_variance_allocation("split", terms = c("obs", "group"), weights = c(1, 3))
  expect_error(BMA.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                      random = list(~1 | group, ~1 | obs), only_priors = TRUE,
                      prior_heterogeneity = prior_random(sd = prior("point", list(.3)), allocation = alloc)),
               class = "RoBMA_input_error")
})

test_that("a single inclusion gate belongs to its named child in either position", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), study = rep(1:3, each = 2L), obs = 1:6)
  labels <- c("study", "obs")
  targets <- c("tau(study)", "tau(obs)", "tau_total", "tau2_prop(study)", "tau2_prop(obs)")
  cut <- c(.15, .15, .15, .25, .25)
  for (key in labels) {
    alloc <- random_variance_allocation("split", terms = labels, sd = prior("point", list(.3)),
      inclusion = setNames(list(prior("point", list(.5))), key))
    fit <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                   random = list(study = ~1 | study, obs = ~1 | obs),
                   prior_heterogeneity = prior_random(allocation = alloc),
                   sample = 150L, adapt = 1000L, burnin = 100L, chains = 1L,
                   convergence_checks = NULL, seed = 35L, silent = TRUE)
    z <- as_draws_matrix(fit, include_auxiliary = TRUE)
    h <- hypothesis(fit, paste(targets, ">", cut), conditional = FALSE, include_probabilities = TRUE)
    expected <- vapply(seq_along(targets), function(i) mean(z[, targets[i]] > cut[i]), 0)
    expect_equal(h$posterior_prob_alt, expected)
    expect_equal(h$prior_prob_alt, c(ifelse(key == labels, .375, .75), .875, ifelse(key == labels, .375, .875)))
    given <- hypothesis(fit, "tau2_prop(obs) > .25", conditional = TRUE, include_probabilities = TRUE)
    expect_equal(given$prior_prob_alt, .75)
    expect_equal(given$posterior_prob_alt, mean(z[fit$analysis$events[, "allocationGate1"], "tau2_prop(obs)"] > .25))
  }
})

test_that("a closed parent leaves the multiplier defined, and conditional tests leave its draws out", {
  d <- data.frame(y = rep(c(.10, -.12, .11, -.10), each = 3L), x = rep(-1:1, 4L),
                  study = rep(1:4, each = 3L), obs = 1:12)
  fit <- BMA.mv(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD",
                random = list(study = ~1 + x | study, obs = ~1 | obs),
                prior_heterogeneity = prior("point", list(.3)), sample = 700L,
                adapt = 500L, burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)
  a <- fit$analysis
  on <- a$events[, a$mv$switches[["study"]]]
  raw <- 1 - a$draws[, "block1_share1"]
  expect_true(any(on) && any(!on))
  h <- hypothesis(fit, c("study: tau2_mult(x) > 1", "study: tau_mult(x) > 1",
                         "study: tau2_prop(x) > .5"),
                  conditional = FALSE, standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, c(rep(mean(raw > .5), 2), mean(raw[on] > .5)))
  expect_equal(h$prior_prob_alt, rep(.5, 3))
  h <- hypothesis(fit, c("study: tau2_mult(x) > 1", "study: tau_mult(x) > 1"), standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, rep(mean(raw[on] > .5), 2))
  expect_equal(h$prior_prob_alt, rep(.5, 2))
  expect_match(capture.output(print(h)), "study: tau2_mult(x): conditional on inclusion of study", fixed = TRUE, all = FALSE)

  # the draws of the only random effect, and of one with its own scale
  only <- list(random = ~ us(1 + x | study))
  scaled <- list(random = list(study = ~ us(1 + x | study), obs = ~ 1 | obs), scale = list(study = ~ x))
  for (model in list(only, scaled)) {
    fit <- do.call(BMA.mv, c(model, list(yi = quote(y), V = diag(.1^2, 12L), data = d, measure = "SMD", sample = 700L, adapt = 500L,
                                         burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)))
    draws <- as_draws_matrix(fit, include_auxiliary = TRUE, conditional = TRUE)
    name <- grep("tau2_mult(x)", colnames(draws), fixed = TRUE, value = TRUE)
    kept <- as.numeric(draws[, name])[!is.na(draws[, name])]
    expect_true(length(kept) > 0L && length(kept) < nrow(draws))
    h <- hypothesis(fit, paste(name, "> 1"), include_probabilities = TRUE)
    expect_equal(c(h$posterior_prob_alt, h$prior_prob_alt), c(mean(kept > 1), .5))
    expect_match(capture.output(print(h)), "conditional on inclusion of", fixed = TRUE, all = FALSE)
    expect_equal(prepare_plot(fit, "posterior", name, conditional = TRUE)$payload$retained, length(kept))
    expect_equal(prepare_plot(fit, "posterior", name)$payload$retained, nrow(draws))
  }
})

test_that("conditional multipliers use every gate of a nested effect, and keep their draws without heterogeneity", {
  d <- data.frame(y = rep(c(.10, -.12, .11, -.10), each = 3L), x = rep(-1:1, 4L), f = factor(rep(c("a", "b", "c"), 4L)),
                  study = rep(1:4, each = 3L), obs = 1:12, g = rep(1:2, 6L))
  fit <- function(model, ...) model(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", ..., sample = 500L, adapt = 500L,
                                    burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)
  point <- function(x) prior("point", list(x))

  root <- random_variance_allocation("root", terms = c(branch = "branch", g = "g"), sd = point(.13), inclusion = list(branch = point(.7), g = point(.4)))
  middle <- random_variance_allocation("middle", terms = c("study", "obs"), parent = allocation_ref("root", "branch"),
                                       inclusion = list(study = point(.6), obs = point(.45)))
  split <- random_variance_allocation("split (x)", terms = "study", target = "sd_component", parent = allocation_ref("middle", "study"))
  nested <- fit(brma.mv, random = list(study = ~ us(1 + x | study), obs = ~ 1 | obs, g = ~ 1 | g),
                prior_heterogeneity = prior_random(allocation = list(root, middle, split)))
  a <- .analysis(nested)
  gates <- a$mv$gate_paths[["study"]]
  on <- rowSums(!a$events[, gates]) == 0L
  expect_length(gates, 2L)
  expect_true(sum(on) < min(colSums(a$events[, gates])))
  draws <- as_draws_matrix(nested, include_auxiliary = TRUE)
  # this allocation splits the total variance, so the multiplier of x is its uniform share
  h <- hypothesis(nested, c("study: tau_mult(x) > .8", "study: tau2_mult(x) > .64"), include_probabilities = TRUE)
  posterior <- mean(draws[on, "study: tau2_mult(x)"] > .64)
  expect_equal(h$posterior_prob_alt, rep(posterior, 2))
  expect_equal(h$prior_prob_alt, rep(.36, 2))
  expect_equal(h$BF, rep(posterior / (1 - posterior) / (.36 / .64), 2))
  expect_match(capture.output(print(h)), "conditional on joint inclusion of branch and study", fixed = TRUE, all = FALSE)
  expect_equal(prepare_plot(nested, "posterior", "study: tau2_mult(x)", conditional = TRUE)$payload$retained, sum(on))
  for (component in c("auto", "random")) {
    expect_false(is.null(prepare_plot(nested, "posterior", "split (x): tau_total", component = component, prior = TRUE)$payload$prior))
  }

  # without any heterogeneity no draw includes the effect
  for (random in list(~ us(1 + x | study), ~ hcs(f | study), list(study = ~ us(1 + x | study), obs = ~ 1 | obs))) {
    zero <- fit(BMA.mv, random = random, prior_heterogeneity = FALSE)
    draws <- as_draws_matrix(zero, include_auxiliary = TRUE)
    name <- grep("tau2_mult(", colnames(draws), fixed = TRUE, value = TRUE)[2L]
    expect_equal(hypothesis(zero, paste(name, "> 1"), conditional = FALSE, include_probabilities = TRUE)$posterior_prob_alt, mean(draws[, name] > 1))
    expect_equal(prepare_plot(zero, "posterior", name, conditional = FALSE)$payload$retained, 500L)
    expect_true(all(is.na(as_draws_matrix(zero, include_auxiliary = TRUE, conditional = TRUE)[, name])))
    table <- as.data.frame(summary(zero, conditional = TRUE)$estimates_conditional)
    expect_true(all(is.na(table$Mean[!grepl("^mu", table$parameter)])))
    expect_error(hypothesis(zero, paste(name, "> 1"), conditional = TRUE), class = "RoBMA_error")
    for (type in c("posterior", "prior")) expect_error(prepare_plot(zero, type, name, conditional = TRUE), "no eligible prior state", class = "RoBMA_error")
    expect_false(is.null(prepare_plot(zero, "prior", name, conditional = FALSE)))
  }
  # the SD of a component is not the common SD
  own <- fit(BMA.mv, random = list(study = ~ us(1 + x | study)), scale = list(study = ~ x), prior_heterogeneity = FALSE)
  expect_false(.heterogeneity_absent(.analysis(own)))
  # a single model has nothing to condition on
  single <- fit(brma.mv, random = ~ us(1 + x | study), prior_heterogeneity = point(0))
  expect_equal(hypothesis(single, "tau2_mult(x) > 1", include_probabilities = TRUE)$posterior_prob_alt,
               mean(as_draws_matrix(single, include_auxiliary = TRUE)[, "tau2_mult(x)"] > 1))
})

test_that("the name of a random effect does not change the meaning of its quantities", {
  d <- data.frame(y = rep(c(.10, -.12, .11, -.10), each = 3L), f = factor(rep(c("a", "b", "c"), 4L)), study = rep(1:4, each = 3L), obs = 1:12)
  rows <- draws <- list()
  names <- c("trial", "rho_study", "rho(study)", "tau(study)", "trial: rho", "trial: site")
  for (name in names) {
    fit <- BMA.mv(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", random = setNames(list(~ hcs(f | study), ~ 1 | obs), c(name, "obs")),
                  prior_heterogeneity = list(prior("point", list(0)), prior("point", list(.14))), sample = 200L, adapt = 500L,
                  burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)
    # the condition of a variance uses the variance
    variance <- paste0("tau2(", name, ")")
    values <- as_draws_matrix(fit, include_auxiliary = TRUE, conditional = TRUE)[, variance]
    expect_equal(hypothesis(fit, paste0("`", variance, "` > .01"), include_probabilities = TRUE)$posterior_prob_alt, mean(values > .01, na.rm = TRUE))
    rows[[name]] <- c(summary(fit, conditional = TRUE)$estimates_conditional$rows$role,
                      unlist(lapply(summary_heterogeneity(fit)$tables, function(table) table$rows$role), use.names = FALSE))
    draws[[name]] <- unname(unclass(as_draws_matrix(fit, conditional = TRUE)))
    attributes(draws[[name]]) <- list(dim = dim(draws[[name]]))
  }
  expect_true(all(c("share", "multiplier", "correlation", "sd") %in% rows$trial))
  for (name in names[-1L]) {
    expect_identical(rows[[name]], rows$trial)
    expect_equal(draws[[name]], draws$trial)
  }

  for (name in c("tau(study)", "tau2(study)")) {
    root <- random_variance_allocation(name, terms = c("study", "obs"), sd = prior("uniform", list(0, .3)))
    fit <- brma.mv(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", random = list(study = ~ hcs(f | study), obs = ~ 1 | obs),
                   prior_heterogeneity = prior_random(allocation = root), sample = 200L, adapt = 500L, burnin = 100L, chains = 1L,
                   convergence_checks = NULL, seed = 35L, silent = TRUE)
    h <- hypothesis(fit, paste0("`", name, ": ", c("tau_total` > .2", "tau2_total` > .04")), include_probabilities = TRUE)
    expect_equal(h$prior_prob_alt, rep(1 / 3, 2))
    expect_equal(h$posterior_prob_alt[1L], h$posterior_prob_alt[2L])
  }
})

test_that("the names of a formula, another random effect or a moderator do not change a quantity", {
  d <- data.frame(y = rep(c(.10, -.12, .11, -.10), each = 3L), f = factor(rep(c("a", "b", "c"), 4L)), x = rep(-1:1, 4L), study = rep(1:4, each = 3L),
                  obs = 1:12, g = rep(1:2, 6L), region = rep(c(-1, 2, -1, 1), each = 3L), rho = rep(c(0, 1, 2, 1, -1, 0), 2L))
  fit <- function(random, fn = BMA.mv, ...) fn(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", random = random, ..., sample = 200L, adapt = 500L,
                                               burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)
  conditional <- function(fit) `dimnames<-`(unclass(as_draws_matrix(fit, include_auxiliary = TRUE, conditional = TRUE)), NULL)
  nested <- lapply(c("trial", "trial: rho"), function(name) {
    fit(setNames(list(~ hcs(f | study), ~ 1 | g/obs), c(name, "replicate")), prior_heterogeneity = list(prior("point", list(0)), prior("point", list(.14))))
  })
  expect_equal(conditional(nested[[2L]]), conditional(nested[[1L]]))
  expect_equal(summary(nested[[2L]], conditional = TRUE)$estimates_conditional$rows$role, summary(nested[[1L]], conditional = TRUE)$estimates_conditional$rows$role)
  # One name starts with the other.
  pairs <- lapply(c("other", "trial: rho(study)"), function(name) fit(setNames(list(~ us(1 + x | study), ~ us(1 + x | g)), c("trial", name))))
  expect_equal(conditional(pairs[[2L]]), conditional(pairs[[1L]]))
  expect_identical(summary(pairs[[2L]])$estimates$rows$parameter, sub("other", "trial: rho(study)", summary(pairs[[1L]])$estimates$rows$parameter, fixed = TRUE))
  # Levels that look like a quantity
  levels(d$f) <- c("a", "b: rho(1)", "c: tau(1)")
  labelled <- fit(list(trial = ~ hcs(f | study), replicate = ~ 1 | g/obs), prior_heterogeneity = list(prior("point", list(0)), prior("point", list(.14))))
  expect_equal(conditional(labelled), conditional(nested[[1L]]))
  # Separate SDs of a random effect
  half <- prior("normal", list(0, .3), list(0, Inf))
  separate <- lapply(c("trial", "trial[site]"), function(name) {
    fit(setNames(list(~ us(1 + x | study), ~ 1 | obs), c(name, "obs")), brma.mv, prior_heterogeneity = prior_random(sd = half))
  })
  expect_equal(summary(separate[[2L]])$estimates$rows$role, summary(separate[[1L]])$estimates$rows$role)
  # The interaction region:rho is not the correlation of an allocation 'region'.
  root <- random_variance_allocation("region", terms = c("study", "obs"), sd = prior("uniform", list(0, .3)))
  crossed <- fit(list(study = ~ 1 | study, obs = ~ 1 | obs), brma.mv, mods = ~ region * rho, prior_heterogeneity = prior_random(allocation = root))
  # nor that of a random effect with this name
  named <- lapply(c("region", "area"), function(name) {
    fit(setNames(list(~ hcs(f | study), ~ 1 | obs), c(name, "obs")), brma.mv, mods = ~ region * rho)
  })
  for (type in c("posterior", "diagnostic")) {
    expect_equal(prepare_plot(crossed, type, "region:rho")$payload, prepare_plot(crossed, type, "region:rho", component = "mods")$payload)
    expect_equal(prepare_plot(named[[1L]], type, "region:rho")$payload, prepare_plot(named[[2L]], type, "region:rho")$payload)
  }
  expect_equal(hypothesis(named[[1L]], "region:rho > 0")$BF, hypothesis(named[[2L]], "region:rho > 0")$BF)
  expect_equal(hypothesis(named[[1L]], "region: rho > 0")$BF, hypothesis(named[[2L]], "area: rho > 0")$BF)
  # also in arithmetic
  for (statement in c("(region: rho) > 0", "2 * region: rho > 0", "region: rho - .1 > -.1")) {
    expect_equal(hypothesis(named[[1L]], statement)$BF, hypothesis(named[[1L]], "region: rho > 0")$BF, label = statement)
  }
  expect_equal(hypothesis(named[[1L]], "2 * region:rho > 0")$BF, hypothesis(named[[1L]], "region:rho > 0")$BF)
  for (quantity in c("region: tau(f[a])", "region: tau_common", "tau_total")) {
    expect_equal(hypothesis(named[[1L]], paste("100 *", quantity, "- 5 > 5"))$BF, hypothesis(named[[1L]], paste(quantity, "> .1"))$BF, label = quantity)
  }
  expect_equal(hypothesis(named[[1L]], "region: tau2_mult(f[a]) - 1 > 0")$BF, hypothesis(named[[1L]], "region: tau2_mult(f[a]) > 1")$BF)
  expect_equal(hypothesis(crossed, "100 * region: tau_total > 10")$BF, hypothesis(crossed, "region: tau_total > .1")$BF)
  # with one random effect, random intercepts and splits of nested effects
  same <- function(fit, quantity, value) {
    expect_equal(hypothesis(fit, sprintf("2 * (%s) - 1 > %s", quantity, 2 * value - 1))$BF, hypothesis(fit, paste(quantity, ">", value))$BF, label = quantity)
  }
  levels(d$f) <- c("a", "b", "c")
  d$rate <- d$rho
  one <- fit(list(region = ~ hcs(f | study)), brma.mv, mods = ~ region * rate)
  for (quantity in c("region: rho", "region: tau(f[a])", "region: tau_common")) same(one, quantity, if (quantity == "region: rho") 0 else .1)
  same(one, "region:rate", 0)
  same(one, "region: tau2_mult(f[a])", 1)
  intercepts <- fit(list(study = ~ 1 | study, obs = ~ 1 | obs), brma.mv, mods = ~ study * rate)
  for (quantity in c("study: tau", "obs: tau", "obs: tau(intercept)")) same(intercepts, quantity, .1)
  same(intercepts, "study: tau2", .01)
  same(intercepts, "study:rate", 0)
  split <- fit(list(region = ~ 1 | study/obs, g = ~ 1 | g), brma.mv)
  same(split, "region: tau2_prop(study)", .5)
})

test_that("random effects can have names with brackets", {
  d <- data.frame(y = rep(c(.10, -.12, .11, -.10), each = 3L), x = rep(-1:1, 4L), study = rep(1:4, each = 3L), obs = 1:12, g = rep(1:2, 6L))
  fit <- function(random) BMA.mv(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", random = random, sample = 200L, adapt = 500L,
                                 burnin = 100L, chains = 1L, convergence_checks = NULL, seed = 35L, silent = TRUE)
  rows <- function(fit) c(as.data.frame(summary(fit))$parameter, colnames(as_draws_matrix(fit, include_auxiliary = TRUE)))
  plain <- rows(fit(list(trial = ~ us(1 + x | study), obs = ~ 1 | obs)))
  expect_true(all(c("trial: tau2_prop(x)", "trial: rho(intercept,x)") %in% plain))
  for (name in c("trial (site)", "trial[site]", "trial: site")) {
    named <- fit(setNames(list(~ us(1 + x | study), ~ 1 | obs), c(name, "obs")))
    expect_identical(rows(named), sub("trial", name, plain, fixed = TRUE))
    parent <- fit(setNames(list(~ 1 | study/obs, ~ 1 | g), c(name, "g")))
    expect_s3_class(prepare_plot(parent, "diagnostic", paste0(name, ": tau_total")), "RoBMA_plot_data")
    for (case in list(list(named, "tau(x)"), list(named, "tau2_prop(x)"), list(named, "tau2_mult(x)"), list(named, "rho(intercept,x)"),
                      list(parent, "tau_total"))) {
      for (component in c("auto", "random")) {
        panel <- prepare_plot(case[[1L]], "posterior", paste0(name, ": ", case[[2L]]), component = component, prior = TRUE)$payload
        expect_false(is.null(panel$prior), info = paste(name, case[[2L]], component))
      }
    }
    total <- paste0("split ", name, ": tau_total")
    root <- random_variance_allocation(paste("split", name), terms = c("study", "obs"), sd = prior("normal", list(0, .3), list(0, Inf)))
    allocated <- brma.mv(yi = y, V = diag(.1^2, 12L), data = d, measure = "SMD", random = list(study = ~ us(1 + x | study), obs = ~ 1 | obs),
                         prior_heterogeneity = prior_random(allocation = root), sample = 200L, adapt = 500L, burnin = 100L, chains = 1L,
                         convergence_checks = NULL, seed = 35L, silent = TRUE)
    for (component in c("auto", "random")) {
      expect_false(is.null(prepare_plot(allocated, "posterior", total, component = component, prior = TRUE)$payload$prior))
    }
  }
})

test_that("a nested SD uses each ancestor once and respects the allocation scale", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), x = 1:6,
                  study = rep(1:3, each = 2L), site = rep(1:2, 3L), obs = 1:6)

  # At fixed root t, P(t * sqrt(product(U)) > .2) for independent
  # uniform shares is the finite-series expression below.
  reference <- function(k) {
    stats::integrate(function(t) {
      h <- 2 * log(t / .2)
      series <- Reduce("+", lapply(0:(k - 1L), function(j) h^j / factorial(j)))
      (1 - exp(-h) * series) * stats::dgamma(t, 2, 2)
    }, .2, Inf, rel.tol = 1e-10)$value
  }
  for (depth in 2:3) {
    terms <- if (depth == 2L) c(study = "study", obs = "obs") else c(branch = "branch", site = "site")
    upper <- random_variance_allocation("root", terms = terms, sd = prior("gamma", list(2, 2)))
    declarations <- list(upper)
    random <- list(study = ~diag(1 + x | study), obs = ~1 | obs)
    if (depth == 3L) {
      random$site <- ~1 | site
      declarations[[2L]] <- random_variance_allocation("middle", terms = c("study", "obs"),
                                                       parent = allocation_ref("root", "branch"))
    }
    declarations[[depth]] <- random_variance_allocation("split", terms = "study", target = "sd_component",
      parent = allocation_ref(if (depth == 2L) "root" else "middle", "study"))
    fit <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD", random = random,
                   prior_effect = prior("point", list(.1)), prior_heterogeneity = prior_random(allocation = declarations),
                   chains = 1L, sample = 150L, burnin = 50L, adapt = 500L,
                   seed = 35L, silent = TRUE, convergence_checks = NULL)
    slopes <- "`(mu) study: tau(x)`"
    total <- "`(mu) split: tau_total`"
    h <- hypothesis(fit, paste(c(slopes, total, "tau(study)"), "> .2"),
                    standardized_coefficients = TRUE, include_probabilities = TRUE)
    z <- fit$analysis$draws
    variance <- z[, "tau"]^2 * z[, "allocation1share1"]
    if (depth == 3L) variance <- variance * z[, "allocation2share1"]
    slope <- sqrt(variance * (1 - z[, "block1_share1"]))
    expect_equal(h$posterior_prob_alt, c(mean(slope > .2), rep(mean(variance > .04), 2)))
    expect_equal(h$prior_prob_alt, c(reference(depth), rep(reference(depth - 1L), 2)), tolerance = 1e-5)
    quantities <- hypothesis_quantities(fit, transform_scaled = FALSE)
    axis <- quantities[quantities$parameter == "(mu) study: tau(x)", ]
    expect_true(axis$direction_test)
    expect_true(axis$point_test)
    test <- function(label) hypothesis(fit, paste(label, "= .2"), density_method = "KDE",
                                       standardized_coefficients = TRUE, include_densities = TRUE)
    expect_true(is.finite(test(total)$BF))
    exact <- if (depth == 2L) {
      stats::integrate(function(t) {
        .4 / t^2 * (2 * log(t / .2)) * stats::dgamma(t, 2, 2)
      }, .2, Inf, rel.tol = 1e-10)$value
    } else {
      stats::integrate(function(t) {
        h <- 2 * log(t / .2)
        (2 / .2) * stats::dgamma(h, 3) * stats::dgamma(t, 2, 2)
      }, .2, Inf, rel.tol = 1e-10)$value
    }
    expect_equal(test(slopes)$prior_density, exact, tolerance = 1e-5)
    expect_true(is.finite(test(slopes)$BF))
  }
})

test_that("a named nested formula conditions through its common parent", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), study = rep(1:3, each = 2L),
                  site = rep(1:2, 3L), obs = 1:6)
  fit <- BMA.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                random = list(nested = ~1 | study / obs, site = ~1 | site),
                prior_heterogeneity = prior("point", list(.25)), sample = 150L, chains = 1L,
                burnin = 50L, adapt = 500L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  z <- as_draws_matrix(fit, include_auxiliary = TRUE)
  labels <- c("tau(nested)", "tau(nested: study)", "tau_total")
  h <- hypothesis(fit, paste(labels, "> .1"), conditional = FALSE, include_probabilities = TRUE)
  parent <- sqrt(z[, "tau(nested: study:obs)"]^2 + z[, "tau(nested: study)"]^2)
  expect_equal(h$posterior_prob_alt, c(mean(parent > .1), mean(z[, labels[2]] > .1), mean(z[, labels[3]] > .1)))
  h_leg <- hypothesis(fit, c("tau(nested) > .1", "tau(nested_study) > .1", "tau_total > .1"),
                      conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_leg$posterior_prob_alt, h$posterior_prob_alt)
  cut <- (.1 / .25)^2
  expect_equal(h$prior_prob_alt, c(.5 * (1 - cut), .5 * (1 - cut + cut * log(cut)), .75 - .5 * cut))
})

test_that("qualified random correlations resolve the fitted block, independent of order", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), x = 1:6, lab = rep(1:3, each = 2L), site = rep(1:2, 3L))
  fit <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                 random = list(site = ~1 | site, lab = ~1 + x | lab), prior_heterogeneity = prior("point", list(.3)),
                 prior_effect = prior("point", list(.1)), sample = 150L, chains = 1L, burnin = 50L,
                 adapt = 500L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  h <- hypothesis(fit, c("lab: rho(intercept,x) > 0", "lab: rho > 0"),
                  standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, rep(mean(fit$analysis$draws[, "block2_correlation"] > 0), 2))
  expect_equal(h$prior_prob_alt, c(.5, .5))
  expect_error(hypothesis(fit, "site: rho(intercept,x) > 0"), class = "RoBMA_input_error")
})
