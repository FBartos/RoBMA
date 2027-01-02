test_that("new study labels preserve dependence without reusing fitted effects", {
  d <- data.frame(y = c(.1,.2,.3,-.25,.04,-.15), g = rep(1:3, each = 2L))
  m <- brma(yi = y, sei = rep(.2, 6), cluster = g, data = d, measure = "SMD",
            prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
            prior_heterogeneity_allocation = prior("point", list(.6)),
            sample = 4000L, chains = 1L, adapt = 500L, burnin = 100L, seed = 41L,
            silent = TRUE, convergence_checks = NULL)
  set.seed(53)
  fresh <- as.matrix(predict(m, newdata = list(g = c(1L,1L,2L)), type = "estimate", quiet = TRUE))
  G <- diag(.09,3L)
  G[1,2] <- G[2,1] <- .054
  expect_lt(max(abs(stats::cov(fresh) - G)), .009)
  expect_lt(max(abs(colMeans(fresh) - .1)), .02)
  set.seed(53)
  mapped <- predict(m, newdata = list(cluster = c("new", "new", "other")), type = "estimate")
  expect_equal(as.numeric(mapped), as.numeric(fresh))
  set.seed(53)
  aggregate <- predict(m, newdata = TRUE, type = "cluster")
  expect_equal(ncol(aggregate), 1L)
  expect_lt(abs(stats::var(as.numeric(aggregate)) - .054), .006)
  expect_error(predict(m, type = "response", newdata = TRUE), class = "RoBMA_input_error")
  expect_error(predict(m, newdata = d, type = "true"), class = "RoBMA_unavailable")
  expect_equal(ncol(predict(m, newdata = list(g = c(1,NA)), type = "estimate", quiet = TRUE)), 2L)
})

test_that("V_new and group covariance act on distinct axes", {
  d <- data.frame(y = c(.1,.2,.3,-.25,.04,-.15), g = rep(letters[1:3], each = 2L))
  R <- matrix(c(1,.4,0,.4,2,0,0,0,1.5), 3L, dimnames = list(letters[1:3], letters[1:3]))
  m <- brma.mv(yi = y, V = rep(.04,6), random = ~1 | g, R = list(g = R), Rscale = "none",
               data = d, measure = "SMD", prior_effect = prior("point", list(0)),
               prior_heterogeneity = prior("point", list(.2)), sample = 5000L, chains = 1L,
               adapt = 100L, burnin = 0L, seed = 41L, silent = TRUE, convergence_checks = NULL)
  rows <- data.frame(g = c("a", "a", "b"))
  G <- .04 * R[rows$g, rows$g]
  sampling <- matrix(c(.02,.01,0,.01,.03,0,0,0,.04), 3L)
  set.seed(174)
  latent <- as.matrix(predict(m, newdata = rows, type = "estimate", quiet = TRUE))
  expect_lt(max(abs(latent[, 1L] - latent[, 2L])), 1e-5)
  expect_lt(max(abs(stats::cov(latent) - G)), .007)
  set.seed(174)
  response <- predict(m, newdata = rows, type = "response", V_new = sampling, quiet = TRUE)
  expect_lt(max(abs(stats::cov(as.matrix(response)) - G - sampling)), .008)
  expect_equal(attr(response, "brma_mv_prediction_target")$covariance_target, "V_new")
  expect_equal(as.numeric(predict(m, newdata = rows, type = "terms.scale")$g[1L, ]), unname(sqrt(diag(G))))
  set.seed(174)
  blocks <- predict(m, newdata = rows, type = "response",
                    V_new = list(sampling[1:2, 1:2], matrix(.04)), quiet = TRUE)
  expect_equal(as.numeric(response), as.numeric(blocks))
  set.seed(174)
  factor <- known_v_factor(c(.01,.02,.04), matrix(c(.1,.1,0)))
  low_rank <- predict(m, newdata = rows, type = "response", V_new = factor, quiet = TRUE)
  expect_lt(max(abs(as.numeric(response) - as.numeric(low_rank))), 1e-5)
  expect_error(predict(m, newdata = rows, type = "response"), "V_new")
  expect_error(predict(m, newdata = rows, type = "response", V_new = c(.1,.2)), "dimensions")
  expect_error(predict(m, newdata = cbind(rows, sei = .1), type = "response", V_new = sampling), "diag")
  expect_error(predict(m, newdata = data.frame(x = 1), type = "estimate"), "Known R")
  invalid <- sampling
  invalid[1,2] <- invalid[2,1] <- .08
  expect_error(predict(m, newdata = rows, type = "response", V_new = invalid), "semidefinite")
  raw <- as_draws_matrix(m, include_auxiliary = TRUE)
  expect_false("tau2" %in% colnames(as_draws_matrix(m)))
  expect_equal(as.numeric(raw[, "tau2"]), as.numeric(raw[, "tau"])^2)
})

test_that("new indexed random designs use the fitted ordering and missing labels are independent", {
  d <- data.frame(y = c(.1,.2,.3,-.25,.04,-.15), g = rep(1:2, each = 3L),
                  t = factor(rep(c("m", "a", "z"), 2L), levels = c("m","a","z")))
  random_prior <- prior_random(g = random_block(covariance = random_covariance(
    cor = prior("point", list(.6)), cor_scale = "cor")))
  m <- brma.mv(yi = y, V = rep(.04,6), random = ~ar(t | g), data = d, measure = "SMD",
               prior_effect = prior("point", list(0)), prior_heterogeneity = random_prior,
               sample = 2000L, chains = 1L, adapt = 500L, burnin = 100L, seed = 41L,
               silent = TRUE, convergence_checks = NULL)
  rows <- data.frame(t = c("z","m","a"), g = c(4,4,4))
  set.seed(55)
  x <- predict(m, newdata = rows, type = "estimate")
  scale <- predict(m, newdata = rows, type = "terms.scale")$g
  index <- c(3,1,2)
  expect_lt(max(abs(stats::cov(x / scale) - .6^abs(outer(index, index, "-")))), .1)
  z <- predict(m, newdata = rows["t"], type = "estimate")
  expect_lt(max(abs(stats::cov(z / scale) - diag(3L))), .1)
  expect_error(predict(m, newdata = data.frame(t = "other"), type = "estimate"), "fitted levels")
})

test_that("three blocks retain their coefficient and grouping correlations", {
  d <- data.frame(y = 1:9 / 10, study = rep(letters[1:3], each = 3L), x = 1:9, id = 1:9,
                  lab = rep(letters[1:3], 3))
  m <- brma.mv(yi = y, V = diag(.1,9), random = list(dog = ~1 + x | study, obs = ~1 | id, lab = ~1 | lab),
               data = d, measure = "SMD", sample = 200L, chains = 1L, adapt = 500L, burnin = 100L,
               seed = 1L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(m)
  draws <- a$draws
  shifts <- ranef(m, expand = TRUE)
  fixed <- as.matrix(predict(m))
  expect_lt(max(abs(as.matrix(blup(m)) - fixed - Reduce("+", lapply(shifts, as.matrix)))), 1e-5)
  shifts <- conditional_ranef(m)
  observed_scale <- predict(m, type = "terms.scale")
  new_scale <- predict(m, newdata = d, type = "terms.scale")
  expect_named(observed_scale, names(shifts))
  expect_named(new_scale, names(shifts))
  for (key in names(shifts)) {
    expect_lt(max(abs(observed_scale[[key]] - new_scale[[key]])), 1e-5)
    expect_lt(max(abs(stats::fitted(m, component = "scale")[[key]] - colMeans(new_scale[[key]]))), 1e-5)
  }
  total_rows <- sqrt(Reduce("+", lapply(observed_scale, function(x) as.matrix(x)^2)))
  expect_lt(max(abs(predict(m, type = "scale") - total_rows)), 1e-5)
  total <- as.numeric(pooled_heterogeneity(m, component = "total"))
  Z <- cbind(1, as.numeric(scale(d$x)))
  for (i in c(1L,99L,200L)) {
    shares <- .mv_shares(a, draws[i, , drop = FALSE])[1L, ]
    variance <- shares * draws[i, "tau"]^2
    p <- draws[i, "block1_share1"]
    r <- draws[i, "block1_correlation"]
    cov <- 2 * variance[1L] * r * sqrt(p * (1-p))
    G <- matrix(c(2 * variance[1L] * p, cov, cov, 2 * variance[1L] * (1-p)), 2L)
    dog <- (Z %*% G %*% t(Z)) * outer(d$study, d$study, "==")
    M <- diag(.1 + variance[2L], 9L) + variance[3L] * outer(d$lab, d$lab, "==") + dog
    residual <- d$y - fixed[i, ]
    expect_lt(max(abs(shifts$dog[i,] - dog %*% solve(M, residual))), 1e-5)
    expect_lt(abs(total[i]^2 - G[1,1] - sum(variance[2:3])), 1e-5)
  }
  vars <- colnames(as_draws_matrix(m))
  expect_true(all(c("dog: tau(x)", "dog: rho(intercept,x)") %in% vars))
  expect_false(any(c("topshare1", "block1_share1", "tau_total", "tau2_total") %in% vars))
  expect_true("tau_total" %in% colnames(as_draws_matrix(m, include_auxiliary = TRUE)))
})

test_that("GLMM response rows validate counts and use a retained or prior nuisance draw", {
  d <- data.frame(a = c(3,5,8,7,9,2), b = c(10,21,14,9,11,8), c = c(1,6,6,4,7,3),
                  d = c(14,18,16,14,9,7), study = rep(1:3, each = 2L))
  m <- brma.glmm(ai = a, bi = b, ci = c, di = d, cluster = study, data = d, measure = "OR",
                 chains = 1L, sample = 500L, adapt = 500L, burnin = 100L, seed = 41L,
                 convergence_checks = NULL, silent = TRUE)
  cells <- data.frame(ai = c(2, 4), bi = c(6, 8), ci = c(1, 3), di = c(9, 17))
  totals <- data.frame(n1i = c(8,12), n2i = c(10,20))
  set.seed(88)
  by_cells <- predict(m, newdata = cells, type = "response", as_measure = FALSE)
  set.seed(88)
  by_totals <- predict(m, newdata = totals, type = "response", as_measure = FALSE)
  expect_equal(as.numeric(by_cells), as.numeric(by_totals))
  expect_equal(colnames(by_cells), c("ai[1]", "ci[1]", "ai[2]", "ci[2]"))
  expect_true(all(by_cells >= 0))
  expect_true(all(by_cells <= matrix(c(8,10,12,20), nrow(by_cells), 4, byrow = TRUE)))
  expect_error(predict(m, newdata = cbind(cells, n1i = 11), type = "response"), "disagree")
  expect_error(predict(m, newdata = cbind(totals, ai = 18), type = "response"), "exceed")
  a <- .analysis(m)
  v <- .tau_draws(a)
  cluster_mean <- .cluster_location(a, a$draws, .location(a), v)
  truth <- cluster_mean + .within(a, a$draws, v) * a$draws[, .auxiliary_names(a, "theta")]
  expect_lt(max(abs(as.matrix(predict(m, type = "true")) - truth)), 1e-5)
  set.seed(89)
  counts <- predict(m, type = "response", as_measure = FALSE, conditioning_depth = "estimate")
  set.seed(89)
  eta <- stats::qlogis(a$draws[, .auxiliary_names(a, "pi")])
  simulated <- stats::rbinom(length(eta), rep(d$a + d$b, each = nrow(eta)), stats::plogis(eta + truth/2))
  expect_equal(as.numeric(counts[, seq(1, ncol(counts), 2L)]), simulated)
  # A uniform deletion-weight fixture checks the descriptive Normal PIT
  # independently of the count likelihood integrator.
  w <- matrix(1/nrow(v), nrow(v), ncol(v))
  expect_message(student <- .stored_studentized(a, w), "descriptive normal approximation")
  # The effect of the cluster is averaged given the counts of its other estimate.
  z <- seq(-7, 7, by = .1)
  location <- .location(a)
  within <- .within(a, a$draws, v)
  between <- v * sqrt(.between_share(a, a$draws))
  other <- c(2, 1, 4, 3, 6, 5)
  cdf <- matrix(0, nrow(v), 6L)
  for (i in 1:6) {
    total <- 0
    for (x in z) {
      j <- other[i]
      mass <- stats::dnorm(x) * exp(.Call(C_rm_pair_profile_scores, location[, j, drop = FALSE] + between[, j] * x,
                                          within[, j, drop = FALSE], list(.pair_profile(a, j))))[, 1L]
      cdf[, i] <- cdf[, i] + mass * stats::pnorm(a$y[i], location[, i] + between[, i] * x, sqrt(within[, i]^2 + a$se[i]^2))
      total <- total + mass
    }
    cdf[, i] <- cdf[, i] / total
  }
  expect_lt(max(abs(student$z - stats::qnorm(colSums(w * cdf)))), 1e-4)
})

test_that("selection replicates honor new exemptions and the predictive event", {
  m <- bselmodel(yi = c(.1,.2,-.25,.04), sei = rep(.2,4L), measure = "SMD",
                 prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(.2)),
                 prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2))),
                 effect_direction = "positive", bias_exempt = c(TRUE,FALSE,FALSE,FALSE),
                 chains = 1L, sample = 5000L, adapt = 500L, burnin = 100L, seed = 41L,
                 convergence_checks = NULL, silent = TRUE)
  x <- data.frame(sei = c(.1,.1), bias_exempt = c(FALSE,TRUE))
  set.seed(122)
  observed <- predict(m, newdata = x, type = "response", bias_adjusted = FALSE)
  truth <- predict(m, newdata = x, type = "estimate", bias_adjusted = FALSE)
  threshold <- stats::qnorm(.95) * .1
  sd <- sqrt(.1^2 + .2^2)
  p <- stats::pnorm(-threshold/sd)
  mass <- p + .2*(1-p)
  expect_lt(abs(mean(observed[,1] > threshold) - p/mass), .035)
  expect_lt(abs(mean(observed[,2] > threshold) - p), .035)
  expect_lt(abs(mean(truth[,1]) - .2^2/sd * stats::dnorm(threshold/sd) * .8/mass), .015)
  expect_lt(abs(mean(truth[,2])), .015)
  expect_error(predict(m, newdata = x["sei"], type = "response", bias_adjusted = FALSE), "bias_exempt")
})

test_that("PET offsets use the requested sampling errors and exemptions", {
  m <- bPET(yi = c(.12,.2,-.1,.3), sei = c(.14,.2,.11,.25), measure = "SMD",
            chains = 1L, sample = 200L, adapt = 500L, burnin = 100L, seed = 15L,
            effect_direction = "positive", silent = TRUE, convergence_checks = NULL)
  d <- data.frame(sei = c(.05, .3, .15), bias_exempt = c(FALSE, FALSE, TRUE))
  adjusted <- as.matrix(predict(m, newdata = d))
  observed <- as.matrix(predict(m, newdata = d, bias_adjusted = FALSE))
  expected <- outer(.analysis(m)$draws[, "PET"], c(.05,.3,0))
  expect_lt(max(abs(observed - adjusted - expected)), 1e-5)
  expect_error(predict(m, newdata = list(x = 1), bias_adjusted = FALSE), "sei")
  pooled <- predict(m, newdata = TRUE, bias_adjusted = FALSE)
  expect_lt(max(abs(as.numeric(pooled) - as.numeric(pooled_effect(m, bias_adjusted = FALSE)))), 1e-5)
})

test_that("component scales drive prediction, pooling, projection and influence on the same rows", {
  d <- data.frame(y = 1:6/10, study = rep(letters[1:3], each = 2L), obs = 1:6, x = 1:6)
  V <- diag(.04, 6L)
  fit <- brma.mv(yi = y, V = V, random = list(study = ~1 | study, obs = ~1 | obs),
                 scale = list(study = ~x, obs = ~1), data = d, measure = "SMD",
                 prior_scale = list(study = list(intercept = prior("point", list(.3)),
                                                  x = prior("normal", list(0, .1))),
                                    obs = list(intercept = prior("point", list(.2)))),
                 sample = 200L, chains = 1L, adapt = 500L, burnin = 100L,
                 seed = 1L, silent = TRUE, convergence_checks = NULL)
  x <- as.matrix(as_draws_matrix(fit, include_auxiliary = TRUE, standardized_coefficients = TRUE))
  expect_lt(max(abs(x[, "log_tau_study_intercept"] - log(.3))), 1e-5)
  slope <- as.numeric(x[, "log_tau_study_x"])
  study <- .3 * exp(outer(slope, as.numeric(scale(d$x))))
  all <- predict(fit, type = "terms.scale")
  expect_named(all, c("study", "obs"))
  expect_lt(max(abs(all$study - study)), 1e-5)
  expect_lt(max(abs(all$obs - .2)), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, component = "scale")$study - colMeans(study))), 1e-5)
  fresh <- predict(fit, newdata = data.frame(x = c(1,8)), type = "terms.scale")
  future <- .3 * exp(outer(slope, (c(1,8) - mean(d$x))/stats::sd(d$x)))
  expect_lt(max(abs(fresh$study - future)), 1e-5)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(fit, component = "total")) -
                      sqrt(rowMeans(study)^2 + .2^2))), 1e-5)
  expect_lt(max(abs(x[, "tau_total"] - sqrt(.3^2 + .2^2))), 1e-5)
  # in original units, the SDs of the draws stay at the mean of x and the intercept is the one at x = 0
  x <- as.matrix(as_draws_matrix(fit, include_auxiliary = TRUE))
  expect_lt(max(abs(x[, "tau_total"] - sqrt(.3^2 + .2^2))), 1e-5)
  expect_lt(max(abs(x[, "log_tau_study_intercept"] - (log(.3) - slope * mean(d$x)/stats::sd(d$x)))), 1e-5)
  expect_error(ranef(fit, expand = FALSE), class = "RoBMA_ranef_expand_required")
  shifts <- ranef(fit, expand = TRUE)
  fixed <- as.matrix(predict(fit))
  expected <- matrix(0, nrow(fixed), ncol(fixed))
  leverage <- expected
  for (i in seq_len(nrow(fixed))) {
    K <- tcrossprod(study[i, ]) * outer(d$study, d$study, "==")
    M <- V + K + diag(.2^2, 6L)
    P <- solve(M)
    leverage[i, ] <- rowSums(P)/sum(P)
    expected[i, ] <- drop(K %*% P %*% (d$y - fixed[i, ]))
  }
  expect_lt(max(abs(conditional_ranef(fit)$study - expected)), 1e-5)
  expect_lt(max(abs(stats::hatvalues(fit) - colMeans(leverage))), 1e-5)
  expect_lt(max(abs(blup(fit) - fixed - shifts$study - shifts$obs)), 1e-5)
})

test_that("component conditionals follow the requested SD source", {
  d <- data.frame(y = 1:6/10, study = rep(letters[1:3], each = 2L), obs = 1:6, x = 1:6)
  fit <- BMA.mv(yi = y, V = diag(.04, 6L), random = list(study = ~1 | study, obs = ~1 | obs),
                scale = list(study = ~x, obs = ~1), data = d, measure = "SMD",
                prior_scale = list(study = list(intercept = prior("point", list(.3)),
                                                 x = prior("normal", list(0, .1))),
                                   obs = list(intercept = prior("point", list(.2)))),
                prior_heterogeneity_null = prior("point", list(0)),
                sample = 200L, chains = 1L, adapt = 500L, burnin = 100L,
                seed = 1L, silent = TRUE, convergence_checks = NULL)
  x <- as.matrix(as_draws_matrix(fit, include_auxiliary = TRUE))
  study <- as.numeric(x[, "tau_study_indicator"]) == 2
  obs <- as.numeric(x[, "tau_obs_indicator"]) == 2
  expect_true(all(table(study, obs) > 0L))
  expect_true(all(x[!study, "tau_study"] == 0))
  expect_true(all(x[!obs, "tau_obs"] == 0))
  draws <- predict(fit, type = "terms.scale", conditional = TRUE, quiet = TRUE)
  expect_equal(nrow(draws$study), sum(study))
  expect_equal(nrow(draws$obs), sum(obs))
  expect_equal(nrow(predict(fit, type = "scale", conditional = TRUE, quiet = TRUE)), sum(study | obs))
  expect_equal(nrow(pooled_heterogeneity(fit, component = "study", conditional = TRUE)), sum(study))
  expect_equal(nrow(pooled_heterogeneity(fit, component = "total", conditional = TRUE)), sum(study | obs))
})

test_that("prediction aliases preserve their conditioning depth", {
  fit <- brma(yi = c(.1,.2,-.25,.04), sei = rep(.2,4L), measure = "SMD",
              prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
              chains = 1L, sample = 60L, adapt = 100L, burnin = 0L,
              seed = 41L, silent = TRUE, convergence_checks = NULL)
  aliases <- c(b = "blup", es = "estimate", ef = "effect", o = "outcome", r = "response", m = "marginal")
  for (key in names(aliases)) {
    set.seed(844)
    reference <- predict(fit, type = aliases[[key]])
    set.seed(844)
    expect_equal(predict(fit, type = key), reference)
  }
  expect_error(predict(fit, type = "b", conditioning_depth = "marginal"), "fixes conditioning_depth")
  expect_error(predict(fit, type = "e"), "unique")
})