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
  geometry <- suppressWarnings(.linked_geometry(a, new))
  expect_equal(geometry$joint$kernel[[1L]][1:8, 1:8], a$mv$kernel[[1L]] * 1, ignore_attr = TRUE)
  expect_identical(geometry$linked[, !nested], c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(geometry$linked[, nested], c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  tau <- .prediction_scales(a, new)
  expect_law(.2 + .linked_effects(a, geometry, tau) + .prediction_random(a, geometry$fresh, tau), law$mean, law$cov)

  # the public interface, whose variance shares vary over draws
  expect_identical(testthat::capture_warnings(predict(fit, new, type = "estimate", conditioning_depth = "estimate")),
                   "The fitted data have no group study = \"Z\". Its effect is a new draw.")
  expect_silent(predict(fit, new, type = "estimate", conditioning_depth = "estimate", quiet = TRUE))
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
  geometry <- .linked_geometry(a, new)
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
  # the matrix has the group, so that its effect is no independent draw
  expect_silent(predict(related, data.frame(study = "E"), type = "estimate", conditioning_depth = "estimate"))

  # Elapsed times are compared in the units of the fitted groups.
  timed <- groups_data
  timed$study <- as.difftime(c(15, 30, 60, 90)[match(groups_data$study, LETTERS[1:4])], units = "mins")
  dimnames(R) <- rep(list(c("15", "30", "60", "90", "1")), 2L)
  fit <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = timed, measure = "SMD", sample = 60L,
                                  chains = 1L, adapt = 50L, burnin = 10L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  new <- data.frame(study = as.difftime(c(60, 1), units = "mins"))
  expect_silent(predict(fit, new, type = "estimate", conditioning_depth = "estimate"))
})

test_that("an extended R predicts new groups from their relatives", {
  levels <- LETTERS[1:6]
  R <- .2 + .7^abs(outer(1:6, 1:6, "-")) * .8
  R[5L, 1:4] <- R[1:4, 5L] <- c(.25, .3, .4, .5)
  R[6L, 1:5] <- R[1:5, 6L] <- c(.35, .4, .5, .55, .4)
  dimnames(R) <- list(levels, levels)
  K <- R * tcrossprod(c(1, 1.1, 1, 1.2, 1.5, 1.2))
  fitted <- LETTERS[1:4]
  new <- data.frame(study = c("E", "B", "F", "E"))
  id <- c(groups_data$study, new$study)
  at <- function(fit, R, depth = "estimate", data = new, ...) {
    predict(fit, data, type = "estimate", conditioning_depth = depth, R = R, quiet = TRUE, ...)
  }
  lower <- min(R[fitted, fitted])
  # the minimum of the fit, so that the fitted groups keep their covariances
  kernels <- list(none = K, cor = R, cor0 = (R - lower) / (1 - lower), cov0 = K - min(K[fitted, fitted]))
  for (scaling in names(kernels)) {
    fit <- groups_fit(random = ~ 1 | study, R = list(study = K[fitted, fitted]), Rscale = scaling)
    joint <- .25 * unname(kernels[[scaling]][id, id])
    law <- groups_law(joint)
    set.seed(1)
    expect_law(at(fit, K[6:1, 6:1]), law$mean, law$cov)
    # without the fitted effects the new groups have the covariance of R
    set.seed(1)
    expect_law(at(fit, list(study = K), "marginal"), rep(.2, 4L), joint[9:12, 9:12])
  }

  # the same as a fit with all groups
  wider <- groups_fit(random = ~ 1 | study, R = list(study = K), Rscale = "cov0", samples = 200L)
  narrow <- groups_fit(random = ~ 1 | study, R = list(study = K[c(fitted, "E"), c(fitted, "E")]), Rscale = "cov0", samples = 200L)
  set.seed(1)
  expected <- as.matrix(at(wider, NULL))
  set.seed(1)
  expect_equal(as.matrix(at(narrow, K)), expected)

  # a distant group that is not in the new data does not matter
  distant <- rbind(cbind(R, G = 0), G = c(rep(0, 6L), 1))
  for (scaling in c("cor0", "cov0")) {
    short <- groups_fit(random = ~ 1 | study, R = list(study = R[fitted, fitted]), Rscale = scaling, samples = 60L)
    set.seed(1)
    expected <- as.matrix(at(short, R))
    set.seed(1)
    expect_equal(as.matrix(at(short, distant)), expected)
    expect_error(at(short, distant, data = data.frame(study = c("A", "G"))), "positive semidefinite", class = "RoBMA_input_error")
    # the fitted groups count also where their effects are not used
    for (type in c("estimate", "scale")) {
      expect_error(predict(short, data.frame(study = "G"), type = type, R = distant, quiet = TRUE), "positive semidefinite", class = "RoBMA_input_error")
    }
  }
  # unused rows with a variance below the smallest covariance, and a group without variation
  low <- distant
  low["G", "G"] <- lower / 2
  set.seed(1)
  expect_equal(as.matrix(at(short, low)), expected)
  low["G", ] <- low[, "G"] <- lower
  for (depth in c("marginal", "estimate")) {
    draws <- as.matrix(at(short, low, depth, data = data.frame(study = "G")))
    expect_lt(max(abs(draws - .2)), 1e-8)
  }
  expect_warning(predict(short, new[1L, , drop = FALSE], type = "estimate", R = R), "their relatives", class = "RoBMA_marginal_groups")
  expect_no_warning(predict(short, new, type = "estimate", R = R, conditioning_depth = "declared"))
  # also if the matrix of the fit has the group
  expect_warning(predict(narrow, new[1L, , drop = FALSE], type = "estimate"), "their relatives", class = "RoBMA_marginal_groups")

  refused <- function(pattern, ..., object = fit) expect_error(at(object, ...), pattern, class = "RoBMA_input_error")
  unnamed <- K
  dimnames(unnamed) <- rep(list(c(LETTERS[1:5], "")), 2L)
  refused("matching row and column names", unnamed)
  refused("no row for \"G\"", K, data = data.frame(study = "G"))
  refused("no row for \"G\"", K, depth = "marginal", data = data.frame(study = "G"))
  refused("no row for the fitted group \"A\"", K[-1L, -1L])
  refused("covariances of the fit", 2 * K)
  # also next to an unused group with a large variance
  changed <- rbind(cbind(K, G = 0), G = c(rep(0, 6L), 2e8))
  changed["A", "A"] <- 1.5
  refused("covariances of the fit", changed)
  refused("names of the fit: study", list(est = K))
  refused("needs a data frame", K, data = NULL)
  # a group without variance has no effect, and does not matter if it is not in the new data
  none <- groups_fit(random = ~ 1 | study, R = list(study = K[fitted, fitted]), Rscale = "none", samples = 60L)
  flat <- rbind(cbind(K, G = 0), G = 0)
  for (depth in c("marginal", "estimate")) {
    expect_lt(max(abs(as.matrix(at(none, flat, depth, data = data.frame(study = "G"))) - .2)), 1e-8)
    draws <- lapply(list(K, flat), function(R) {
      set.seed(1)
      as.matrix(at(none, R, depth))
    })
    expect_equal(draws[[2L]], draws[[1L]])
  }
  for (scaling in c("cor", "cor0")) {
    object <- groups_fit(random = ~ 1 | study, R = list(study = K[fitted, fitted]), Rscale = scaling, samples = 60L)
    draws <- lapply(list(K, flat), function(R) {
      set.seed(1)
      as.matrix(at(object, R))
    })
    expect_equal(draws[[2L]], draws[[1L]])
    refused("positive variances", flat, data = data.frame(study = "G"), object = object)
  }
  expect_error(groups_fit(random = ~ 1 | study, R = list(study = K[fitted, fitted]), Rscale = "scaled"), "Unknown group covariance scaling", class = "RoBMA_input_error")
  expect_no_error(predict(fit, data.frame(x = 1), R = K))

  # a fit with one group
  single <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = K["A", "A", drop = FALSE] / 2), Rscale = "none",
    data = transform(groups_data, study = "A"), measure = "SMD", sample = 60L, chains = 1L, adapt = 50L, burnin = 10L, seed = 1L,
    silent = TRUE, convergence_checks = NULL))
  expect_no_error(at(single, K / 2))
  refused("covariances of the fit", K, object = single)
  refused("does not have", K, object = groups_fit(random = ~ 1 | study, samples = 60L))

  # nested groups are named by all their labels, in any order of the rows
  cells <- c(paste(groups_data$study, groups_data$est, sep = "."), "A.3", "E.1")
  R <- .5^abs(outer(seq_along(cells), seq_along(cells), "-"))
  dimnames(R) <- list(cells, cells)
  nested <- groups_fit(random = ~ 1 | study:est, R = R[1:8, 1:8])
  new <- data.frame(study = c("E", "A", "C"), est = c(1, 3, 2))
  law <- groups_law(.25 * unname(R[c(1:8, 10, 9, 7), c(1:8, 10, 9, 7)]))
  set.seed(1)
  expect_law(at(nested, R[10:1, 10:1], data = new), law$mean, law$cov)

  # a number in the name of a nested group has two forms
  numbered <- transform(groups_data, est = est * 1e5)
  name <- function(R, number) `dimnames<-`(R, rep(list(paste(c(groups_data$study, "E"), number(c(numbered$est, 1e5)), sep = ".")), 2L))
  long <- function(x) format(x, scientific = FALSE, trim = TRUE)
  short <- function(x) format(x, scientific = TRUE, digits = 1L)
  R <- R[c(1:8, 10), c(1:8, 10)]
  fit <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study:est, R = name(R, long)[1:8, 1:8], data = numbered, measure = "SMD",
    sample = 60L, chains = 1L, adapt = 50L, burnin = 10L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  draws <- lapply(list(long, short), function(number) {
    set.seed(1)
    as.matrix(at(fit, name(R, number), data = data.frame(study = c("E", "A"), est = 1e5)))
  })
  expect_equal(draws[[2L]], draws[[1L]])

  # estimates within the studies of a known matrix, against a fit with all studies
  fits <- lapply(list(LETTERS[1:5], fitted), function(k) groups_fit(random = ~ 1 | study / est, R = list(study = K[k, k]), samples = 60L))
  new <- data.frame(study = c("E", "E", "E", "A"), est = c(1, 1, 2, 9))
  draws <- lapply(1:2, function(i) {
    set.seed(1)
    expect_warning(draws <- predict(fits[[i]], new, type = "estimate", conditioning_depth = "declared", R = if (i == 2L) K),
                   "study = \"E\", est = \"1\"; .*est = \"2\"; .*est = \"9\"", class = "BayesTools_new_groups")
    as.matrix(draws)
  })
  expect_equal(draws[[2L]], draws[[1L]])
  expect_equal(draws[[2L]][, 1L], draws[[2L]][, 2L], tolerance = 1e-6, ignore_attr = TRUE)
  expect_gt(stats::sd(draws[[2L]][, 1L] - draws[[2L]][, 3L]), .01)

  # two known matrices, against a fit with all groups
  S <- R[c(1:3, 9), c(1:3, 9)]
  dimnames(S) <- rep(list(1:4), 2L)
  fits <- lapply(list(4L, 3L), function(k) groups_fit(random = list(~ 1 | study, ~ 1 | est), R = list(study = K[seq_len(k + 1L), seq_len(k + 1L)], est = S[seq_len(k), seq_len(k)]),
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), samples = 60L))
  new <- data.frame(study = c("E", "A"), est = c(4, 4), x = 1)
  for (type in c("scale", "terms.scale", "estimate", "response")) {
    draws <- lapply(list(NULL, list(study = K, est = S)), function(R) {
      set.seed(1)
      out <- predict(fits[[1L + !is.null(R)]], new, type = type, R = R, quiet = TRUE, V_new = if (type == "response") diag(.04, 2L),
                     conditioning_depth = if (type %in% c("estimate", "response")) "declared" else "marginal")
      if (is.list(out)) lapply(out, as.matrix) else as.matrix(out)
    })
    expect_equal(draws[[2L]], draws[[1L]], label = type)
  }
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
  expect_warning(draws <- predict(cluster, new, type = "estimate", conditioning_depth = "cluster"), "no group study = \"Z\"", class = "BayesTools_new_groups")
  expect_law(draws, law$mean, law$cov, z = 7)

  # publication does not change the law of a fitted cluster given its estimates when it is integrated
  selected <- lapply(c("integrate", "condition"), function(role) {
    fit(bselmodel, effect_direction = "positive", prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)),
        model = selection_model(other_random_effects = role)))
  })
  set.seed(1)
  expect_law(predict(selected[[1L]], new, type = "estimate", conditioning_depth = "cluster", quiet = TRUE), law$mean, law$cov)
  for (one in selected) {
    set.seed(1)
    adjusted <- as.matrix(predict(one, new, type = "estimate", conditioning_depth = "cluster", quiet = TRUE))
    published <- as.matrix(predict(one, new, type = "estimate", conditioning_depth = "cluster", quiet = TRUE, bias_adjusted = FALSE))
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
    for (new in list(NULL, rows, data.frame(study = c("A", NA), est = NA, sei = .2))) for (type in c("estimate", "response")) {
      V_new <- if (type == "response" && depth == "estimate" && !is.null(new)) new$sei^2
      draw <- function(depth, ...) {
        set.seed(1)
        predict(fit, new, type = type, conditioning_depth = depth, V_new = V_new, ...)
      }
      expect_silent(declared <- draw("declared"))
      expect_identical(declared, draw(depth))
      if (!is.null(new)) expect_identical(attr(declared, "RoBMA_target")$mean_target, "labelled_group_effects")
      if (!is.null(new)) expect_warning(draw("marginal"), 'Use "declared"', class = "RoBMA_marginal_groups")
      expect_silent(draw("marginal", quiet = TRUE))
    }
    expect_warning(shared <- predict(fit, data.frame(study = c("Z", "Z"), est = "Z"), type = "estimate", conditioning_depth = "declared"),
                   "no group study = \"Z\"", class = "BayesTools_new_groups")
    shared <- as.matrix(shared)
    expect_gt(stats::cor(shared)[1L, 2L], .5)
    expect_error(predict(fit, conditioning_depth = "declared"), "marginal predictors", class = "RoBMA_input_error")
    expect_error(predict(fit, type = "blup", conditioning_depth = "declared"), "fixes conditioning_depth", class = "RoBMA_input_error")
    expect_silent(predict(fit, rows, type = "estimate", quiet = TRUE))
    expect_silent(predict(fit, rows))
    # an unknown label is a new group at marginal depth
    new <- data.frame(study = c("Z", "Z", NA), est = 1)
    expect_silent(predict(fit, new, type = "estimate"))
    expect_error(predict(fit, rows, type = "blup"), 'conditioning_depth = "declared"', class = "RoBMA_unavailable")
    expect_error(predict(fit, TRUE, type = "estimate", conditioning_depth = depth), "newdata = TRUE", class = "RoBMA_input_error")
  }
  # this type keeps the fitted effects by itself
  set.seed(1)
  expect_silent(true <- predict(fits$estimate, rows, type = "true"))
  set.seed(1)
  expect_identical(as.matrix(true), as.matrix(predict(fits$estimate, rows, type = "estimate", conditioning_depth = "estimate")))
  expect_warning(predict(fits$estimate, data.frame(study = "A", est = NA), type = "estimate"), "new effects", class = "RoBMA_marginal_groups")
  expect_error(predict(fits$cluster, rows, type = "estimate", conditioning_depth = "estimate"), 'depth = "cluster"', class = "RoBMA_unavailable")
  expect_error(predict(fits$cluster, rows, type = "true"), 'type = "estimate" or "response" with conditioning_depth = "cluster"', class = "RoBMA_unavailable")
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
    geometry <- .linked_geometry(a, data)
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
    narrow <- groups_fit(random = ~ 1 | study, R = list(study = R[1:4, 1:4]), fun = bselmodel.mv, prior_bias = biased(role), effect_direction = "positive")
    selected <- lapply(list(fit, narrow), function(object) {
      set.seed(1)
      as.matrix(predict(object, data.frame(study = c("A", "E", "F")), type = "response", conditioning_depth = "estimate",
                        V_new = diag(.04, 3L), bias_adjusted = FALSE, R = if (identical(object, narrow)) R))
    })
    expect_equal(selected[[2L]], selected[[1L]])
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

test_that("the covariance of new slopes is symmetric up to rounding", {
  K <- .3 + .7 * .6^abs(outer(1:6, 1:6, "-"))
  K[1, 4] <- K[4, 1] <- .25
  K <- K * tcrossprod(c(1, 1.1, 1, 1.2, 1.5, 1.2))
  dimnames(K) <- list(LETTERS[1:6], LETTERS[1:6])
  fit <- groups_fit(random = ~ 1 + x | study, R = list(study = K), Rscale = "cor0", fun = bselmodel.mv, effect_direction = "positive", samples = 60L,
                    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(other_random_effects = "integrate")))
  expect_no_error(predict(fit, data.frame(study = c("E", "B", "F", "E"), x = c(0, 1, 2, 1)), type = "estimate",
                          conditioning_depth = "estimate", bias_adjusted = FALSE, V_new = diag(.04, 4L)))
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

# numbers are written with all digits
with_digits <- function(code) {
  old <- options(scipen = 20)
  on.exit(options(old))
  code
}

test_that("new rows find the fitted groups by any form of their labels", {
  fit <- function(cluster, data = groups_data) eval(bquote(suppressWarnings(brma(yi = y, vi = v, data = data, cluster = .(cluster), measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.5)), sample = 100L, chains = 1L,
    adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))))
  match <- function(fit, new) .matched_clusters(.analysis(fit), new)
  id <- c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 4L)
  for (cluster in expression(study, data$study, data[["study"]], data[, "study"])) {
    one <- fit(cluster)
    expect_identical(match(one, groups_data), id)
    expect_warning(predict(one, data.frame(study = "typo", sei = .2), type = "estimate", conditioning_depth = "cluster"), "typo", class = "BayesTools_new_groups")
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
    one <- with_digits(fit(quote(study), data))
    expect_identical(match(one, data), id)
    expect_warning(index <- match(one, rbind(data["study"], data.frame(study = label[1L] + 1000))), class = "BayesTools_new_groups")
    expect_identical(index, c(id, 5L))
  }
  # known relatives and labels of numbers
  data <- transform(groups_data, study = id * 1e5)
  R <- diag(4L)
  dimnames(R) <- rep(list(as.character(1:4 * 1e5)), 2L)
  related <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = data, measure = "SMD",
    sample = 50L, chains = 1L, adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  with_digits(expect_identical(dim(as.matrix(predict(related, data, type = "estimate", conditioning_depth = "estimate"))), c(50L, 8L)))
  # Another form of a fitted label, also if its digits are those of another group
  time <- as.POSIXct("2024-01-14 10:00", tz = "UTC")
  forms <- list(list(as.difftime(c(1, 60, 2, 3), units = "mins"), as.difftime(60, units = "secs")),
                list(time + 3600 * 0:3, structure(time, tzone = "Europe/Amsterdam")), list(1:4 * 100, "1e+02"))
  for (form in forms) {
    data <- transform(groups_data, study = form[[1L]][id])
    dimnames(R) <- rep(list(as.character(form[[1L]])), 2L)
    related <- suppressWarnings(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, R = list(study = R), data = data, measure = "SMD",
      sample = 50L, chains = 1L, adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
    kernel <- .linked_geometry(.analysis(related), data.frame(study = form[[2L]]))$joint$kernel[[1L]]
    expect_identical(kernel[9L, 1:8], as.numeric(id == 1L))
  }
  same <- transform(groups_data, study = c("100", "1e+02")[c(1, 1, 2, 2, 1, 1, 2, 2)])
  expect_error(fit(quote(study), same), "same number", class = "RoBMA_input_error")
  expect_error(brma.mv(yi = y, V = diag(v), random = ~ 1 | study, data = same, measure = "SMD"), "same number", class = "RoBMA_input_error")
})

test_that("group scales and count models keep fitted effects of new rows", {
  point <- function(x) prior("point", list(x))
  data <- transform(groups_data, obs = 1:8)
  V <- diag(data$v)
  V[1, 3] <- V[3, 1] <- .015
  fit <- suppressWarnings(brma.mv(yi = y, V = V, data = data, measure = "SMD", random = list(study = ~ 1 | study, obs = ~ 1 | obs),
    prior_effect = point(.2), scale = list(study = ~ x, obs = ~ 1), standardize_continuous_predictors = FALSE,
    prior_scale = list(study = list(intercept = point(.3), x = point(.2)), obs = list(intercept = point(.2))),
    chains = 1L, sample = 6000L, adapt = 100L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  new <- data.frame(study = c("A", "A", "B", "Z", "Z", NA), obs = c(1, rep(NA, 5)), x = c(1, 2, 3, 0, 1, 2))
  study <- c(data$study, "A", "A", "B", "Z", "Z", "n")
  obs <- c(1:8, 1, 9:13)
  law <- groups_law(tcrossprod(.3 * exp(.2 * c(data$x, new$x))) * outer(study, study, "==") + .04 * outer(obs, obs, "=="), V)
  set.seed(1)
  expect_law(predict(fit, new, type = "estimate", conditioning_depth = "declared", quiet = TRUE), law$mean, law$cov)

  # without variation within clusters, the effect of a new row is that of its cluster
  counts <- data.frame(study = groups_data$study, w = rep(c(.5, 2), 4L), ai = c(2, 3, 5, 4, 2, 2, 1, 2), ci = c(3, 2, 4, 1, 2, 1, 2, 3), n1i = 6, n2i = 8)
  fit <- suppressWarnings(brma.glmm(ai = ai, ci = ci, n1i = n1i, n2i = n2i, cluster = study, weights = w, data = counts, measure = "OR",
    prior_effect = point(.2), prior_heterogeneity = point(.45), prior_heterogeneity_allocation = point(1), chains = 1L, sample = 250L,
    adapt = 100L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  draws <- as.matrix(predict(fit, data.frame(study = c("A", "Z", "Z", NA)), type = "estimate", conditioning_depth = "declared", quiet = TRUE))
  expect_equal(draws[, 1L], as.matrix(predict(fit, type = "cluster"))[, 1L], ignore_attr = TRUE)
  expect_equal(draws[, 2L], draws[, 3L], ignore_attr = TRUE)
  expect_lt(abs(stats::cor(draws[, 2L], draws[, 4L])), .3)
})

test_that("the grouping columns are read in the same way at every depth", {
  id <- c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 4L)
  related <- function(data, random, R) suppressWarnings(brma.mv(yi = y, V = diag(v), random = random, R = R, Rscale = "none", data = data, measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.5)), sample = 1000L, chains = 1L, adapt = 50L,
    burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  # 60 seconds are the group of 1 minute and not that of 60 minutes
  R <- diag(c(1, 4, 9, 16))
  dimnames(R) <- rep(list(c("1", "60", "2", "3")), 2L)
  timed <- transform(groups_data, study = as.difftime(c(1, 60, 2, 3)[id], units = "mins"))
  fit <- related(timed, ~ 1 | study, list(study = R))
  for (depth in c("marginal", "estimate")) {
    draws <- lapply(list(as.difftime(1, units = "mins"), as.difftime(60, units = "secs")), function(time) {
      set.seed(1)
      as.matrix(predict(fit, data.frame(study = time), type = "estimate", conditioning_depth = depth, quiet = TRUE))
    })
    expect_equal(draws[[1L]], draws[[2L]])
  }
  for (time in list(as.difftime(1, units = "mins"), as.difftime(60, units = "secs"), 1)) {
    expect_warning(predict(fit, data.frame(study = time), type = "estimate"), class = "RoBMA_marginal_groups")
  }
  # paste() writes 1e+05 in the covariance names of nested groups, in either column
  for (nested in list(transform(groups_data, study = id * 1e5), transform(groups_data, est = est * 1e5), transform(groups_data, study = id * 1.2e7),
                      transform(groups_data, study = c("a.1", "a.2", "e.1", "1e")[id]), transform(groups_data, study = id * 1e5, est = est * 1e5))) {
    pasted <- paste(nested$study, nested$est, sep = ".")
    digits <- paste(BayesTools::bt_group_text(nested$study), BayesTools::bt_group_text(nested$est), sep = ".")
    group <- .random_groups(quote(study:est), nested, globalenv())[[1L]]
    for (names in list(pasted, digits)) expect_identical(names[.covariance_rows(group, names)[as.integer(group)]], names)
  }
  nested <- transform(groups_data, est = est * 1e5)
  R <- diag(as.numeric(1:8)^2)
  dimnames(R) <- rep(list(paste(nested$study, nested$est, sep = ".")), 2L)
  expect_match(rownames(R)[1L], "A.1e+05", fixed = TRUE)
  fit <- related(nested, ~ 1 | study:est, list(est_study = R))
  expect_equal(diag(.analysis(fit)$mv$kernel[[1L]]), as.numeric(1:8)^2)
  text <- transform(nested, est = as.character(est))
  for (depth in c("marginal", "estimate")) {
    draws <- lapply(list(nested, text), function(new) {
      set.seed(1)
      as.matrix(predict(fit, new, type = "estimate", conditioning_depth = depth, quiet = TRUE))
    })
    expect_equal(draws[[1L]], draws[[2L]])
  }
  dimnames(R) <- rep(list(c("A.1e+05", "A.100000", paste(nested$study, nested$est, sep = ".")[3:8])), 2L)
  expect_error(related(nested, ~ 1 | study:est, list(est_study = R)), "name the same group", class = "RoBMA_input_error")
  # a new group cannot take the covariance of a fitted group with the same name
  twins <- transform(groups_data, est = ifelse(study == "A", est * 1.2e7, est))
  dimnames(R) <- rep(list(paste(twins$study, as.character(twins$est), sep = ".")), 2L)
  fit <- related(twins, ~ 1 | study:est, list(est_study = R))
  for (depth in c("marginal", "estimate")) {
    expect_error(predict(fit, data.frame(study = "A.1", est = 2e7), type = "estimate", conditioning_depth = depth, quiet = TRUE),
                 "collides with a fitted", class = "RoBMA_input_error")
  }
  both <- .random_groups(quote(study:est), data.frame(study = c("A", "A.1"), est = c(1.2e7, 2e7)), globalenv())[[1L]]
  expect_error(.group_kernel(both, matrix(1, dimnames = list("A.1.2e+07", "A.1.2e+07")), FALSE), "Two groups have the same row", class = "RoBMA_input_error")
  # text with digits is not a number
  sites <- factor(c("site.100", "site.1e+02"))
  expect_identical(.covariance_rows(sites, c("site.1e+02", "site.100")), 2:1)
  expect_error(.group_kernel(sites, matrix(1, dimnames = list("site.100", "site.100")), FALSE), "matching row and column names", class = "RoBMA_input_error")

  # invalid labels of related groups
  R <- diag(4L)
  dimnames(R) <- rep(list(LETTERS[1:4]), 2L)
  fit <- related(groups_data, ~ 1 | study, list(study = R))
  for (depth in c("marginal", "estimate")) for (quiet in c(TRUE, FALSE)) {
    for (labels in list(matrix("A", 2L, 2L), list("A", "B"))) {
      expect_error(predict(fit, data.frame(study = I(labels)), type = "estimate", conditioning_depth = depth, quiet = quiet), class = "RoBMA_input_error")
    }
  }

  # the fitted column has precedence over another column named cluster
  data <- transform(groups_data, cluster = est)
  fit <- suppressWarnings(brma(yi = y, vi = v, cluster = study, data = data, measure = "SMD", sample = 50L, chains = 1L, adapt = 50L, burnin = 50L,
                               seed = 1L, silent = TRUE, convergence_checks = NULL))
  expect_identical(.matched_clusters(.analysis(fit), data), id)
  expect_identical(.prediction_cluster(.analysis(fit), data[c(8, 1, 8), ]), c(1L, 2L, 1L))
  # the depth keeps its position among the arguments
  expect_no_error(predict(fit, NULL, "estimate", TRUE, NULL, NULL, .5, TRUE, TRUE, FALSE, NULL, "cluster"))

  # best selection without a cluster column has one new cluster per row
  best <- suppressWarnings(bselmodel(yi = groups_data$y, vi = groups_data$v, cluster = study, data = groups_data, measure = "SMD", effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(weight_rule = "best")),
    sample = 50L, chains = 1L, adapt = 50L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  for (depth in c("marginal", "cluster")) for (type in c("estimate", "response")) {
    draws <- lapply(list(data.frame(sei = c(.2, .2)), data.frame(study = c(NA, NA), sei = .2)), function(new) {
      set.seed(1)
      as.matrix(predict(best, new, type = type, conditioning_depth = depth, bias_adjusted = FALSE))
    })
    expect_equal(draws[[1L]], draws[[2L]])
  }
})

test_that("a response of a selection model selects on the effects of fitted and new groups", {
  fit <- groups_fit(random = ~ 1 | study, fun = bselmodel.mv, effect_direction = "positive",
                    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(other_random_effects = "integrate")))
  set.seed(1)
  warnings <- testthat::capture_warnings(draws <- predict(fit, data.frame(study = c("A", "Z")), type = "response", conditioning_depth = "declared",
                                                          V_new = c(.04, .04), bias_adjusted = FALSE))
  expect_identical(warnings, "The fitted data have no group study = \"Z\". Its effect is a new draw.")
  # two estimates of a new study share its effect
  pair <- function(labels) {
    set.seed(1)
    stats::cor(as.matrix(predict(fit, data.frame(study = labels), type = "estimate", conditioning_depth = "declared", V_new = c(.04, .04),
                                 bias_adjusted = FALSE, quiet = TRUE)))[1L, 2L]
  }
  expect_gt(pair(c("Z", "Z")), .99)
  expect_lt(abs(pair(c("Z", "Y"))), .1)
  expect_match(attr(draws, "title"), "Observations Posterior Prediction", fixed = TRUE)
  draws <- as.matrix(draws)
  # the fitted effect of A is fixed in the new publication, the effect of Z is a part of it
  A <- groups_data$study == "A"
  variance <- 1 / (1 / .25 + sum(1 / groups_data$v[A]))
  mean <- variance * (.2 / .25 + sum(groups_data$y[A] / groups_data$v[A]))
  selected <- function(center, sd) {
    z <- (.2 * stats::qnorm(.975) - center) / sd
    center + sd * .7 * stats::dnorm(z) / (.3 + .7 * stats::pnorm(z, lower.tail = FALSE))
  }
  expected <- c(stats::integrate(function(z) selected(mean + sqrt(variance) * z, .2) * stats::dnorm(z), -10, 10)$value, selected(.2, sqrt(.29)))
  expect_lt(max(abs(colMeans(draws) - expected) / apply(draws, 2L, stats::sd)), 4.5 / sqrt(nrow(draws)))

  # close relatives, whose conditional covariance has rounding errors
  K <- .98^abs(outer(1:8, 1:8, "-"))
  dimnames(K) <- rep(list(LETTERS[1:8]), 2L)
  fit <- groups_fit(random = ~ 1 | study, fun = bselmodel.mv, effect_direction = "positive", R = list(study = K[1:4, 1:4]), samples = 60L,
                    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(other_random_effects = "integrate")))
  new <- data.frame(study = c("E", "F"))
  geometry <- .linked_geometry(.extend_groups(.analysis(fit), K, new), new)
  expect_true(isSymmetric(geometry$fresh$kernel[[1L]], tol = 0))
  for (type in c("estimate", "response")) {
    expect_no_error(predict(fit, new, type = type, R = K, conditioning_depth = "declared", V_new = c(.04, .04), bias_adjusted = FALSE))
  }
})
