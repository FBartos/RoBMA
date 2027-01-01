# Deletion of the levels of a grouping factor in models with several random
# effects. Covariances written out by hand give the references.
.point <- function(x) prior("point", list(x))

.unit_data <- function() {
  d <- data.frame(study = rep(c("b", "a", "c"), each = 4), lab = rep(c("x", "y"), each = 2, times = 3), drug = rep(c("p", "q", "r"), 4),
                  x = c(.3, -.2, .5, 1, -.7, .1, .9, -.4, .2, .6, -1, .8))
  d$yi <- c(.31, .12, .45, .02, -.11, .2, .35, .17, .4, .28, -.05, .22)
  d$vi <- c(.01, .03, .02, .04, .015, .02, .05, .01, .03, .02, .01, .04)
  d
}

.unit_fit <- function(random, sd, fun = brma.mv, V = d$vi, data = d, d = .unit_data(), ...) {
  fun(yi = yi, V = V, data = data, measure = "SMD", random = random, prior_effect = .point(.1),
      prior_heterogeneity = do.call(prior_random, lapply(sd, function(x) random_block(sd = .point(x)))),
      chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL, ...)
}

# log p(y_D | other estimates) from the covariance of all estimates
.unit_scores <- function(y, mean, covariance, group) {
  density <- function(rows) {
    if (!length(rows)) return(0)
    R <- chol(covariance[rows, rows, drop = FALSE])
    -sum(log(diag(R))) - .5 * (length(rows) * log(2 * pi) + sum(backsolve(R, (y - mean)[rows], transpose = TRUE)^2))
  }
  vapply(unique(group), function(g) density(seq_along(y)) - density(which(group != g)), 0, USE.NAMES = FALSE)
}

test_that("normal models delete the levels of each grouping factor", {
  d <- .unit_data()
  same <- function(x) outer(x, x, "==") + 0
  nested <- paste(d$study, d$lab)
  V <- diag(d$vi)
  V[1, 2] <- V[2, 1] <- .01
  fit <- .unit_fit(list(~ 1 | study/lab, ~ 1 | drug), list(study = .2, lab_study = .1, drug = .15), V = V)
  covariance <- V + .2^2 * same(d$study) + .1^2 * same(nested) + .15^2 * same(d$drug)
  expected <- lapply(list(study = d$study, lab = nested, drug = d$drug), function(g) .unit_scores(d$yi, .1, covariance, g))
  for (unit in names(expected)) {
    score <- log_lik(fit, unit = unit)
    expect_lt(max(abs(sweep(score, 2L, expected[[unit]]))), 1e-8)
    expect_identical(attr(score, "RoBMA_target")$unit, "cluster")
  }
  expect_identical(colnames(log_lik(fit, unit = "study")), sprintf("log_lik_study[%s]", c("b", "a", "c")))
  expect_lt(max(abs(log_lik(fit, unit = "study/lab") - log_lik(fit, unit = "lab"))), 1e-14)
  expect_error(log_lik(fit, unit = "cluster"), "estimate, lab, study, drug", class = "RoBMA_input_error")
  fit <- add_loo(fit, unit = "drug")
  expect_identical(rownames(loo(fit, unit = "drug")$pointwise), sprintf("log_lik_drug[%s]", c("p", "q", "r")))
  expect_equal(unname(loo(fit, unit = "drug")$pointwise[, "elpd_loo"]), expected$drug, tolerance = 1e-8)
})

test_that("a factor means the same with slopes, a single effect and a shared sampling error", {
  d <- .unit_data()
  same <- function(x) outer(x, x, "==") + 0
  one <- .unit_fit(list(~ 1 | study), list(study = .2))
  expect_lt(max(abs(sweep(log_lik(one, unit = "study"), 2L, .unit_scores(d$yi, .1, diag(d$vi) + .04 * same(d$study), d$study)))), 1e-8)
  # A factor with one estimate per level deletes single estimates.
  d$id <- seq_along(d$yi)
  two <- .unit_fit(list(~ 1 | study, ~ 1 | id), list(study = .2, id = .1), d = d)
  expect_identical(log_lik(two, unit = "id"), log_lik(two))
  # The same model with the cluster argument
  cluster <- brma(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = .point(.1), prior_heterogeneity = .point(sqrt(.05)),
    prior_heterogeneity_allocation = .point(.8), chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_lt(max(abs(log_lik(two, unit = "study") - log_lik(cluster, unit = "cluster"))), 1e-8)
  scores <- list(loo(two, unit = "study"), loo(cluster, unit = "cluster"))
  expect_lt(max(abs(loo_compare(scores[[1L]], scores[[2L]])[, "elpd_diff"])), 1e-8)
  expect_lt(max(abs(loo_compare(two, scores[[2L]], unit = "study")[, "elpd_diff"])), 1e-8)
  expect_error(loo_compare(loo(two), scores[[2L]]), class = "RoBMA_input_error")
  # A requested unit has to be that of the scores. One estimate per level is the same as single estimates.
  expect_error(loo_compare(scores[[1L]], scores[[1L]], unit = "id"), "unit 'study' instead of 'id'", class = "RoBMA_input_error")
  expect_error(loo_compare(scores[[1L]], scores[[1L]], unit = NA), class = "RoBMA_input_error")
  expect_error(loo_compare(two, scores[[1L]], unit = "id"), class = "RoBMA_input_error")
  expect_identical(loo_compare(two, two, unit = "id")[, "elpd_diff"], loo_compare(loo(two), loo(two), unit = "id")[, "elpd_diff"])
})

test_that("names of factors have to be unique", {
  d <- .unit_data()
  d$estimate <- d$drug
  fit <- .unit_fit(list(~ 1 | study/lab, ~ 1 | drug/lab), list(study = .2, lab_study = .1, drug = .2, lab_drug = .1), d = d)
  expect_error(loo(fit, unit = "lab"), "study/lab, drug/lab", class = "RoBMA_input_error")
  expect_identical(ncol(log_lik(fit, unit = "drug/lab")), 6L)
  named <- .unit_fit(list(~ 1 | study, ~ 1 | estimate), list(study = .2, estimate = .1), d = d)
  expect_error(loo(named), "Rename it", class = "RoBMA_input_error")
})

test_that("a factor named 'cluster' is not an alias of other factors", {
  d <- .unit_data()
  d$cluster <- d$drug
  fit <- .unit_fit(list(~ 1 | study, ~ 1 | cluster), list(study = .2, cluster = .15), data = d)
  other <- .unit_fit(list(~ 1 | study, ~ 1 | cluster), list(study = .1, cluster = .15), data = d)
  saved <- function(unit) suppressWarnings(list(loo(fit, unit = unit), loo(other, unit = unit)))
  study <- saved("study")
  cluster <- saved("cluster")
  expect_error(loo_compare(study[[1L]], study[[2L]], unit = "cluster"), "instead of 'cluster'")
  expect_error(loo_compare(cluster[[1L]], cluster[[2L]], unit = "study"), "instead of 'study'")
  expect_equal(nrow(suppressWarnings(loo_compare(cluster[[1L]], cluster[[2L]], unit = "cluster"))), 2L)
})
