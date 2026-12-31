# Fixed parameters give an exact Gaussian law of new rows given the estimates.
groups_data <- data.frame(
  y = c(.62, .48, -.35, .1, .05, .9, .33, .71), v = c(.04, .02, .05, .03, .04, .06, .02, .05),
  study = c("A", "A", "B", "B", "B", "C", "C", "D"), est = c(1, 2, 1, 2, 3, 1, 2, 1), x = c(0, 1, 0, 1, 2, 0, 2, 1))

groups_fit <- function(..., fun = brma.mv, V = NULL, prior_heterogeneity = prior("point", list(.5)), samples = 4000L) {
  if (is.null(V)) V <- diag(groups_data$v)
  suppressWarnings(fun(yi = groups_data$y, V = V, data = groups_data, measure = "SMD", ...,
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior_heterogeneity,
    sample = samples, chains = 1L, adapt = 100L, burnin = 10L, seed = 1L, silent = TRUE, convergence_checks = NULL))
}

# Largest standardized errors of the means and covariances of the draws.
expect_law <- function(draws, mean, cov, z = 4.5) {
  draws <- as.matrix(draws)
  S <- nrow(draws)
  sd <- sqrt(diag(cov))
  testthat::expect_lt(max(abs(colMeans(draws) - mean) / pmax(sd, 1e-8)), z / sqrt(S))
  testthat::expect_lt(max(abs(stats::cov(draws) - cov) / pmax(tcrossprod(sd), 1e-8)), z * sqrt(2 / S))
}

# The law of new rows from the covariance of the fitted and new effects.
groups_law <- function(joint, V = diag(groups_data$v), mu = .2) {
  n <- nrow(V)
  old <- seq_len(n)
  gain <- joint[-old, old, drop = FALSE] %*% solve(joint[old, old] + V)
  list(mean = mu + drop(gain %*% (groups_data$y - mu)), cov = joint[-old, -old, drop = FALSE] - gain %*% joint[old, -old, drop = FALSE])
}

test_that("new rows keep the effects of fitted groups and draw those of new groups", {
  fit <- groups_fit(random = ~ 1 | study/est, V = {
    V <- diag(groups_data$v)
    V[1, 3] <- V[3, 1] <- .012
    V
  })
  a <- as.list.environment(.analysis(fit), all.names = TRUE)
  shares <- .mv_weights(a, a$draws[1L, , drop = FALSE])
  a$draws <- a$draws[rep(1L, 6000L), , drop = FALSE]
  tau2 <- .tau_draws(a)[1L, 1L]^2
  new <- data.frame(study = c("A", "A", "B", NA, NA, "Z", "Z"), est = c("1", NA, "3", "1", "1", "5", NA))
  study <- c(groups_data$study, "A", "A", "B", "n1", "n2", "Z", "Z")
  cell <- c(paste(groups_data$study, groups_data$est), "A 1", "n", "B 3", "n1", "n2", "Z 5", "n3")
  nested <- lengths(lapply(a$mv$prediction_groups[names(a$mv$blocks)], `[[`, "columns")) > 1L
  joint <- tau2 * (shares[!nested] * outer(study, study, "==") + shares[nested] * outer(cell, cell, "=="))
  law <- groups_law(joint, a$V)
  set.seed(1)
  geometry <- .linked_geometry(a, new, "Z")
  expect_equal(geometry$joint$kernel[[1L]][1:8, 1:8], a$mv$kernel[[1L]] * 1, ignore_attr = TRUE)
  expect_identical(geometry$linked[, !nested], c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(geometry$linked[, nested], c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  tau <- .prediction_scales(a, new)
  expect_law(.2 + .linked_effects(a, geometry, tau) + .prediction_random(a, geometry$fresh, tau), law$mean, law$cov)

  # the public interface, whose variance shares vary over draws
  expect_error(predict(fit, new, type = "estimate", conditioning_depth = "estimate"), "Use NA for a new group", class = "RoBMA_input_error")
  expect_error(predict(fit, new_groups = "Z", type = "estimate"), "newdata", class = "RoBMA_input_error")
  set.seed(1)
  fitted <- as.matrix(predict(fit, type = "estimate", conditioning_depth = "estimate"))
  set.seed(2)
  again <- as.matrix(predict(fit, groups_data, type = "estimate", conditioning_depth = "estimate"))
  expect_lt(max(abs(colMeans(fitted) - colMeans(again))), .02)
  expect_lt(max(abs(stats::cov(fitted) - stats::cov(again))), .004)
  # marginal predictions ignore the fitted effects
  set.seed(3)
  marginal <- as.matrix(predict(fit, new, type = "estimate", conditioning_depth = "marginal", quiet = TRUE))
  expect_lt(max(abs(colMeans(marginal) - .2)), .04)
  # a response adds new sampling errors
  set.seed(4)
  response <- as.matrix(predict(fit, groups_data, type = "response", conditioning_depth = "estimate", V_new = diag(.04, 8L)))
  expect_lt(max(abs(apply(response, 2L, stats::var) - apply(again, 2L, stats::var) - .04)), .01)
})

test_that("coefficients, scales and relatives of fitted groups enter new rows", {
  slopes <- groups_fit(random = ~ 1 + x | study)
  a <- as.list.environment(.analysis(slopes), all.names = TRUE)
  a$draws <- a$draws[rep(5L, 6000L), , drop = FALSE]
  new <- data.frame(study = c("A", "D", "D", NA), x = c(3, 1, 3, 3))
  Z <- .prediction_design(.effect_plan(a, 1L), a$mv$prediction_groups[[1L]], rbind(groups_data[c("study", "x")], new))
  w <- .mv_weights(a, a$draws[1L, , drop = FALSE])
  pairs <- .effect_plan(a, 1L)$pairs
  G <- matrix(0, 2L, 2L)
  for (m in seq_len(nrow(pairs))) G[pairs[m, 1L], pairs[m, 2L]] <- G[pairs[m, 2L], pairs[m, 1L]] <- w[m]
  study <- c(groups_data$study, "A", "D", "D", "n")
  law <- groups_law(.25 * Z %*% G %*% t(Z) * outer(study, study, "=="))
  tau <- .prediction_scales(a, new)
  geometry <- .linked_geometry(a, new, NULL)
  set.seed(1)
  expect_law(.2 + .linked_effects(a, geometry, tau) + .prediction_random(a, geometry$fresh, tau), law$mean, law$cov)

  R <- matrix(.6, 5L, 5L, dimnames = list(c(LETTERS[1:4], "E"), c(LETTERS[1:4], "E")))
  diag(R) <- 1
  related <- groups_fit(random = ~ 1 | study, R = list(study = R))
  id <- c(groups_data$study, "B", "E", "E")
  law <- groups_law(.25 * unname(R[id, id]))
  set.seed(1)
  expect_law(predict(related, data.frame(study = c("B", "E", "E")), type = "estimate", conditioning_depth = "estimate"), law$mean, law$cov)
  expect_error(predict(related, data.frame(study = "F"), type = "estimate", conditioning_depth = "estimate"), "no row for", class = "RoBMA_input_error")
  expect_error(predict(related, data.frame(study = NA), type = "estimate", conditioning_depth = "estimate"), "Known R", class = "RoBMA_input_error")
  expect_error(predict(related, data.frame(study = "A"), type = "estimate", conditioning_depth = "estimate", new_groups = "A"), "in the fitted data", class = "RoBMA_input_error")
  expect_no_error(predict(related, data.frame(study = "E"), type = "estimate", conditioning_depth = "estimate", new_groups = "E"))

  # Elapsed times are compared in the units of the fitted groups.
  timed <- groups_data
  timed$study <- as.difftime(c(15, 30, 60, 90)[match(groups_data$study, LETTERS[1:4])], units = "mins")
  dimnames(R) <- rep(list(c("15", "30", "60", "90", "1")), 2L)
  fit <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = timed, measure = "SMD", sample = 60L,
                                  chains = 1L, adapt = 50L, burnin = 10L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  new <- data.frame(study = as.difftime(c(60, 1), units = "mins"))
  expect_no_error(predict(fit, new, type = "estimate", conditioning_depth = "estimate", new_groups = new$study[2L]))
  expect_error(predict(fit, new, type = "estimate", conditioning_depth = "estimate", new_groups = new$study[1L]), "in the fitted data", class = "RoBMA_input_error")
  expect_no_error(predict(fit, new, type = "estimate", conditioning_depth = "estimate", new_groups = new$study[0L]))
})

test_that("new estimates of fitted clusters use the sampled cluster effects", {
  fit <- function(fun = brma, ...) suppressWarnings(fun(yi = groups_data$y, sei = sqrt(groups_data$v), cluster = study, data = groups_data, measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.5)),
    prior_heterogeneity_allocation = prior("point", list(.6)), ..., sample = 6000L, chains = 1L, adapt = 200L, burnin = 200L,
    seed = 1L, silent = TRUE, convergence_checks = NULL))
  new <- data.frame(study = c("A", "A", NA, "Z", "Z"), sei = .2)
  study <- c(groups_data$study, "A", "A", "n", "Z", "Z")
  law <- groups_law(.25 * (.6 * outer(study, study, "==") + diag(.4, 13L)))
  cluster <- fit()
  set.seed(1)
  # the chain has fewer effective draws than independent ones
  expect_law(predict(cluster, new, type = "estimate", conditioning_depth = "cluster", new_groups = "Z"), law$mean, law$cov, z = 7)
  expect_error(predict(cluster, new, type = "estimate", conditioning_depth = "cluster"), "Use NA for a new group", class = "RoBMA_input_error")

  # publication does not change the law of a fitted cluster given its estimates when it is integrated
  selected <- lapply(c("integrate", "condition"), function(role) {
    fit(bselmodel, effect_direction = "positive", prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)),
        model = selection_model(other_random_effects = role)))
  })
  set.seed(1)
  expect_law(predict(selected[[1L]], new, type = "estimate", conditioning_depth = "cluster", new_groups = "Z"), law$mean, law$cov)
  for (one in selected) {
    set.seed(1)
    adjusted <- as.matrix(predict(one, new, type = "estimate", conditioning_depth = "cluster", new_groups = "Z"))
    published <- as.matrix(predict(one, new, type = "estimate", conditioning_depth = "cluster", new_groups = "Z", bias_adjusted = FALSE))
    expect_true(all(colMeans(published) > colMeans(adjusted)))
    # the cluster of the first two rows is that of the fitted study
    expect_lt(abs(mean(adjusted[, 1L]) - mean(as.matrix(predict(one, type = "cluster"))[, 1L])), .02)
  }
})

test_that("the depth decides before the labels of new rows", {
  same <- function(x, y) {
    s <- sqrt((apply(x, 2L, stats::var) + apply(y, 2L, stats::var)) / 2)
    expect_lt(max(abs(colMeans(x) - colMeans(y)) / s), 6 * sqrt(2 / nrow(x)))
    expect_lt(max(abs(apply(x, 2L, stats::sd) / apply(y, 2L, stats::sd) - 1)), 6 / sqrt(nrow(x)))
    expect_lt(max(abs(stats::cor(x) - stats::cor(y))), 6 * sqrt(2 / nrow(x)))
  }
  rows <- data.frame(study = groups_data$study, est = groups_data$est, sei = sqrt(groups_data$v))
  fits <- list(estimate = groups_fit(random = ~ 1 | study/est), cluster = suppressWarnings(brma(
    yi = y, vi = v, cluster = study, data = groups_data, measure = "SMD", prior_effect = prior("point", list(.2)),
    prior_heterogeneity = prior("point", list(.5)), prior_heterogeneity_allocation = prior("point", list(.6)),
    sample = 4000L, chains = 1L, adapt = 200L, burnin = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)))
  for (depth in names(fits)) for (level in c("marginal", depth)) for (type in c("estimate", "response")) {
    draw <- function(...) as.matrix(predict(fits[[depth]], ..., type = type, conditioning_depth = level, quiet = TRUE))
    set.seed(1)
    fitted <- draw()
    explicit <- if (type == "response" && depth == "estimate") draw(rows, V_new = groups_data$v) else draw(rows)
    same(fitted, explicit)
  }
  for (depth in names(fits)) {
    fit <- fits[[depth]]
    set.seed(1)
    expect_warning(marginal <- predict(fit, rows, type = "estimate", conditioning_depth = "marginal"), 'Use "declared"', class = "RoBMA_marginal_groups")
    set.seed(1)
    expect_warning(default <- predict(fit, rows, type = "estimate"), 'Use "declared"', class = "RoBMA_marginal_groups")
    expect_identical(default, marginal)
    # only the labels decide
    for (new in list(NULL, rows, data.frame(study = c("A", NA), est = NA))) {
      draw <- function(depth) {
        set.seed(1)
        predict(fit, new, type = "estimate", conditioning_depth = depth)
      }
      expect_identical(draw("declared"), draw(depth))
    }
    expect_error(predict(fit, data.frame(study = "Z", est = 1), type = "estimate", conditioning_depth = "declared"), "Use NA for a new group",
                 class = "RoBMA_input_error")
    shared <- as.matrix(predict(fit, data.frame(study = c("Z", "Z"), est = "Z"), type = "estimate", conditioning_depth = "declared", new_groups = "Z"))
    expect_gt(stats::cor(shared)[1L, 2L], .5)
    expect_error(predict(fit, conditioning_depth = "declared"), "marginal predictors", class = "RoBMA_input_error")
    expect_error(predict(fit, type = "blup", conditioning_depth = "declared"), "fixes conditioning_depth", class = "RoBMA_input_error")
    expect_silent(predict(fit, rows, type = "estimate", quiet = TRUE))
    expect_silent(predict(fit, rows))
    # an unknown label is a new group at marginal depth
    new <- data.frame(study = c("Z", "Z", NA), est = 1)
    set.seed(1)
    expect_silent(plain <- predict(fit, new, type = "estimate"))
    set.seed(1)
    expect_warning(listed <- predict(fit, new, type = "estimate", new_groups = "Z"), "'new_groups' is not used", class = "RoBMA_marginal_groups")
    expect_identical(listed, plain)
    expect_error(predict(fit, rows, type = "blup"), "fitted location", class = "RoBMA_unavailable")
    expect_error(predict(fit, TRUE, type = "estimate", conditioning_depth = depth), "newdata = TRUE", class = "RoBMA_input_error")
  }
  expect_warning(predict(fits$estimate, data.frame(study = "A", est = NA), type = "estimate"), "new effects", class = "RoBMA_marginal_groups")
  expect_error(predict(fits$cluster, rows, type = "estimate", conditioning_depth = "estimate"), 'depth = "cluster"', class = "RoBMA_unavailable")
  expect_error(predict(fits$estimate, rows, type = "estimate", conditioning_depth = "cluster"), "fitted with cluster", class = "RoBMA_input_error")
  simple <- suppressWarnings(brma(yi = y, vi = v, data = groups_data, measure = "SMD", sample = 50L, chains = 1L, adapt = 50L, burnin = 50L,
                                  seed = 1L, silent = TRUE, convergence_checks = NULL))
  for (new in list(NULL, rows)) {
    set.seed(1)
    expect_silent(default <- predict(simple, new, type = "estimate"))
    set.seed(1)
    expect_identical(predict(simple, new, type = "estimate", conditioning_depth = "declared"), default)
  }
  expect_error(predict(simple, conditioning_depth = "declared"), "marginal predictors", class = "RoBMA_input_error")
  expect_error(predict(simple, rows, type = "estimate", new_groups = "Z"), "no grouping variable", class = "RoBMA_input_error")
  expect_error(predict(simple, rows, type = "estimate", conditioning_depth = "estimate"), "omit 'newdata'", class = "RoBMA_unavailable")
})

test_that("the fitted rows as new data reproduce the fitted effects in selection models", {
  arm <- factor(c(1, 2, 1, 2, 1, 1, 2, 1))
  data <- cbind(groups_data, arm = arm)
  fit <- function(random, ...) suppressWarnings(bselmodel.mv(yi = data$y, V = diag(data$v), random = random, data = data, measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.4)), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(...)),
    chains = 1L, sample = 1500L, adapt = 200L, burnin = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  fits <- list(fit(~ 1 | study/est), fit(~ 1 | study/est, other_random_effects = "integrate"),
               fit(list(~ cs(arm | study), ~ 1 | est)), fit(~ 1 + x | study), fit(~ 1 | study/est, known_sampling_variance = "condition"))
  for (one in fits) {
    a <- .analysis(one)
    geometry <- .linked_geometry(a, data, NULL)
    expect_true(all(geometry$linked))
    set.seed(1)
    effect <- .2 + .linked_effects(a, geometry, .prediction_scales(a, data))
    truth <- .true_draws(a)
    sd <- apply(truth, 2L, stats::sd)
    expect_lt(max(abs(colMeans(effect) - colMeans(truth)) / pmax(sd, 1e-8)), 4.5 * sqrt(2 / 1500))
    expect_lt(max(abs(stats::cor(effect) - stats::cor(truth))), .15)
    # known blocks have no uncertainty of their own
    retained <- .fitted_sources(a)$known
    for (key in names(Filter(Negate(is.null), retained))) {
      j <- match(key, names(a$mv$blocks))
      scales <- .prediction_scales(a)
      value <- .known_block_effects(a, geometry, j, retained[[key]], cbind(.block_sd(scales, j), .block_sd(scales, j)), .mv_weights(a, a$draws))
      expect_lt(max(abs(value - retained[[key]])), 1e-5)
    }
    if (isTRUE(a$selection$sampling)) expect_lt(max(abs(effect - truth)), 1e-5)
  }
  # some of these models keep sampled effects and some integrate all of them
  known <- vapply(fits, function(one) length(Filter(Negate(is.null), .fitted_sources(.analysis(one))$known)), 1L)
  expect_true(any(known > 0L) && any(known == 0L))
})

test_that("the law of a new row does not depend on the other new rows", {
  # x = 0 does not inform the slope of a group
  data <- transform(groups_data, x = ifelse(study == "A", 0, 1))
  slope <- function(fun = brma.mv, ...) suppressWarnings(fun(yi = y, V = diag(v), random = ~ 0 + x | study, data = data, measure = "SMD", standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.5)), sample = 6000L, chains = 1L,
    adapt = 100L, burnin = 10L, seed = 1L, silent = TRUE, convergence_checks = NULL, ...))
  biased <- function(role) prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(other_random_effects = role))
  fits <- list(slope(), slope(bselmodel.mv, prior_bias = biased("condition"), effect_direction = "positive"))
  for (fit in fits) for (study in list("A", c("A", "A"), c("A", "A", "B"))) {
    set.seed(1)
    draws <- as.matrix(predict(fit, data.frame(study = study, x = 1), type = "estimate", conditioning_depth = "estimate"))
    expect_lt(abs(stats::sd(draws[, 1L]) - .5), .02)
    if (length(study) > 1L) expect_lt(max(abs(draws[, 1L] - draws[, 2L])), 1e-6)
  }

  # F is independent of the fitted groups and E is related to A
  R <- diag(6L)
  dimnames(R) <- list(LETTERS[1:6], LETTERS[1:6])
  R["A", "E"] <- R["E", "A"] <- .6
  related <- function(...) groups_fit(random = ~ 1 | study, R = list(study = R), ...)
  exact <- groups_law(.25 * unname(R[c(groups_data$study, "A", "E", "E", "F", "F"), c(groups_data$study, "A", "E", "E", "F", "F")]))
  set.seed(1)
  expect_law(predict(related(), data.frame(study = c("A", "E", "E", "F", "F")), type = "estimate", conditioning_depth = "estimate"), exact$mean, exact$cov)
  for (role in c("integrate", "condition")) {
    fit <- related(fun = bselmodel.mv, prior_bias = biased(role), effect_direction = "positive")
    set.seed(1)
    alone <- as.matrix(predict(fit, data.frame(study = c("F", "F")), type = "estimate", conditioning_depth = "estimate"))
    joint <- as.matrix(predict(fit, data.frame(study = c("A", "E", "F", "F")), type = "estimate", conditioning_depth = "estimate"))
    expect_lt(abs(stats::sd(alone[, 1L]) - .5), .02)
    expect_lt(abs(stats::sd(joint[, 3L]) - .5), .02)
    expect_lt(max(abs(joint[, 3L] - joint[, 4L])), 1e-6)
    expect_lt(abs(stats::cor(joint[, 1L], joint[, 3L])), .05)
    # Given the effect of A, a new publication selects on the rest of the effect of E if it integrates that effect.
    published <- as.matrix(predict(fit, data.frame(study = c("A", "E", "F")), type = "estimate", conditioning_depth = "estimate", V_new = diag(.04, 3L), bias_adjusted = FALSE))
    selected_mean <- function(mean, variance) {
      sd <- sqrt(variance + .04)
      z <- (.2 * stats::qnorm(.975) - mean) / sd
      mean + if (role == "integrate") variance / sd * .7 * stats::dnorm(z) / (.3 + .7 * stats::pnorm(z, lower.tail = FALSE)) else 0
    }
    expect_lt(abs(mean(published[, 2L] - selected_mean(.2 + .6 * (published[, 1L] - .2), .25 * .64))), .03)
    expect_lt(abs(mean(published[, 3L]) - selected_mean(.2, .25)), .03)
  }
})

test_that("fitted effects are known when the sampling errors are", {
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)),
                               model = selection_model(other_random_effects = "integrate", known_sampling_variance = "condition"))
  fit <- groups_fit(random = ~ 1 | study, fun = bselmodel.mv, prior_bias = bias, effect_direction = "positive")
  set.seed(1)
  fitted <- as.matrix(predict(fit, type = "estimate", conditioning_depth = "estimate"))
  set.seed(1)
  again <- as.matrix(predict(fit, groups_data["study"], type = "estimate", conditioning_depth = "estimate"))
  expect_lt(max(abs(colMeans(fitted) - colMeans(again))), .05)
  expect_lt(max(abs(apply(fitted, 2L, stats::sd) - apply(again, 2L, stats::sd))), .03)
  expect_lt(max(abs(again[, 1L] - again[, 2L])), 1e-6)
})

test_that("new rows find the fitted groups by any form of their labels", {
  fit <- function(cluster, data = groups_data) eval(bquote(suppressWarnings(brma(yi = y, vi = v, data = data, cluster = .(cluster), measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.5)), sample = 100L, chains = 1L,
    adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))))
  match <- function(fit, new, new_groups = NULL) .matched_clusters(.analysis(fit), new, new_groups)
  id <- c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 4L)
  for (cluster in expression(study, data$study, data[["study"]], data[, "study"])) {
    one <- fit(cluster)
    expect_identical(match(one, groups_data), id)
    expect_error(predict(one, data.frame(study = "typo", sei = .2), type = "estimate", conditioning_depth = "cluster"), "Use NA for a new group", class = "RoBMA_input_error")
  }
  computed <- fit(quote(as.integer(factor(data$study))))
  expect_message(expect_identical(match(computed, groups_data), 5:12), "column 'cluster'")
  expect_identical(match(computed, data.frame(cluster = 3)), 3L)
  expect_message(predict(computed, data.frame(sei = .2), type = "estimate", conditioning_depth = "cluster"), "column 'cluster'")
  expect_silent(predict(computed, data.frame(sei = .2), type = "estimate", conditioning_depth = "cluster", quiet = TRUE))
  labels <- list(as.Date("2024-01-14") + id, as.POSIXct("2024-01-14 10:00", tz = "UTC") + 60 * id,
                 as.difftime(id, units = "mins"), id * 1e5, 1234567890123450 + id)
  for (label in labels) {
    data <- transform(groups_data, study = label)
    one <- withr::with_options(list(scipen = 20), fit(quote(study), data))
    expect_identical(match(one, data), id)
    expect_identical(match(one, rbind(data["study"], data.frame(study = label[1L] + 1000)), label[1L] + 1000), c(id, 5L))
  }
  # known relatives and labels of numbers
  data <- transform(groups_data, study = id * 1e5)
  R <- diag(4L)
  dimnames(R) <- rep(list(as.character(1:4 * 1e5)), 2L)
  related <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = data, measure = "SMD",
    sample = 50L, chains = 1L, adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  withr::with_options(list(scipen = 20), expect_identical(dim(as.matrix(predict(related, data, type = "estimate", conditioning_depth = "estimate"))), c(50L, 8L)))
  # Another form of a fitted label, also if its digits are those of another group
  time <- as.POSIXct("2024-01-14 10:00", tz = "UTC")
  forms <- list(list(as.difftime(c(1, 60, 2, 3), units = "mins"), as.difftime(60, units = "secs")),
                list(time + 3600 * 0:3, structure(time, tzone = "Europe/Amsterdam")), list(1:4 * 100, "1e+02"))
  for (form in forms) {
    data <- transform(groups_data, study = form[[1L]][id])
    dimnames(R) <- rep(list(as.character(form[[1L]])), 2L)
    related <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = data, measure = "SMD",
      sample = 50L, chains = 1L, adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
    kernel <- .linked_geometry(.analysis(related), data.frame(study = form[[2L]]), NULL)$joint$kernel[[1L]]
    expect_identical(kernel[9L, 1:8], as.numeric(id == 1L))
  }
  same <- transform(groups_data, study = c("100", "1e+02")[c(1, 1, 2, 2, 1, 1, 2, 2)])
  expect_error(fit(quote(study), same), "same number", class = "RoBMA_input_error")
  expect_error(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, data = same, measure = "SMD"), "same number", class = "RoBMA_input_error")
})
