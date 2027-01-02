test_that("a complete log-scale intercept is resolved before UISD defaults", {
  d <- data.frame(y = 1:6/10, se = .2, x = 1:6)
  normal <- prior("normal", list(0, .3))
  specification <- function(intercept, ...) {
    brma(yi = y, sei = se, scale = ~x, data = d, measure = "GEN",
         prior_effect = normal, prior_scale = list(intercept = intercept, x = normal),
         only_priors = TRUE, ...)
  }
  h <- specification(prior("point", list(.3)))
  expect_equal(.analysis(h, allow_prior = TRUE)$priors$tau$lower, .3)
  expect_error(specification(prior("point", list(0))), class = "RoBMA_prior_error")
  expect_error(specification(prior("point", list(.3)), prior_heterogeneity = NULL),
               class = "RoBMA_prior_intercept_conflict")
})

test_that("component scale ownership follows labels, aliases and unassigned roots", {
  d <- data.frame(y = 1:6/10, x = 1:6, study = rep(1:3, each = 2L), obs = 1:6)
  positive <- prior("point", list(.3))
  normal <- prior("normal", list(0, .5))
  selected <- function(formula, prior, fn = brma.mv, ...) {
    h <- fn(yi = y, V = diag(.04, 6), data = d, measure = "GEN",
      random = list("Study effects" = ~1|study, "Observation effects" = ~1|obs),
      scale = formula, prior_scale = prior, prior_effect = normal, only_priors = TRUE, ...)
    .analysis(h, allow_prior = TRUE)
  }
  formulas <- list(study = ~x, obs = ~1)
  input <- list(study = list(intercept = positive, x = normal), obs = list(intercept = positive))
  a <- selected(formulas, input)
  expect_equal(names(a$component_scale$roots), c("Study_effects", "Observation_effects"))
  expect_equal(unname(a$component_scale$block_root), 1:2)
  expect_equal(a$priors$tau_Study_effects$lower, .3)
  expect_false("tau" %in% names(a$priors))
  global <- prior("gamma", list(2, 2), prior_weights = 3)
  expect_error(selected(formulas, input, prior_heterogeneity = global),
               class = "RoBMA_prior_intercept_conflict")
  partial <- selected(formulas["study"], input["study"], prior_heterogeneity = global)
  expect_equal(partial$priors$tau_Observation_effects, global)
  expect_error(selected(formulas, input, fn = BMA.mv, prior_heterogeneity = global),
               class = "RoBMA_prior_intercept_conflict")
  # A stated null joins every stated intercept, with the stated weights
  weighted <- prior("normal", list(.3, .1), list(0, Inf), prior_weights = 3)
  input <- list(study = list(intercept = weighted, x = normal), obs = list(intercept = weighted))
  plain <- selected(formulas, input, fn = BMA.mv)
  expect_false(any(c("tau_Study_effects", "tau_Observation_effects") %in% names(plain$nulls)))
  b <- selected(formulas, input, fn = BMA.mv, prior_heterogeneity_null = prior("point", list(0), prior_weights = 2))
  expect_equal(unname(b$model$inclusion[c("tau_Study_effects", "tau_Observation_effects")]), c(.6, .6))
  expect_error(BMA(yi = y, sei = rep(.2, 6), data = d, measure = "GEN", scale = ~ x, prior_scale = list(intercept = weighted),
                   prior_heterogeneity_null = prior("point", list(0), prior_weights = 2), only_priors = TRUE),
               class = "RoBMA_prior_intercept_conflict")
  expect_error(selected(formulas, list(x = normal)), "names must exactly match")
  expect_error(selected(list(missing = ~x), list(missing = list(x = normal))), "Unknown")
})

test_that("independent row scales reconstruct the joint MV likelihood", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), x = 1:6,
                  study = rep(1:3, each = 2L), obs = 1:6)
  V <- diag(.04, nrow(d))
  fit <- brma.mv(yi = y, V = V, data = d, measure = "SMD",
    random = list(study = ~1 | study, obs = ~1 | obs), scale = list(study = ~x, obs = ~1),
    prior_scale = list(study = list(intercept = prior("point", list(.3)), x = prior("normal", list(0, .1))),
                       obs = list(intercept = prior("point", list(.2)))),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 1000L,
    seed = 81L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  scales <- .component_scales(a, a$draws)
  expect_equal(names(scales), c("study", "obs"))
  expected <- .3 * exp(outer(a$draws[, "log_tau_study_x"], as.numeric(scale(d$x))))
  expect_lt(max(abs(scales$study - expected)), 1e-5)
  expect_true(all(scales$obs == .2))
  rows <- c(1L, 243L, 500L)
  scores <- log_lik(fit)
  joint <- .joint_log_lik(a, a$draws[rows, , drop = FALSE])
  for (j in seq_along(rows)) {
    i <- rows[j]
    M <- V + diag(.2^2, 6) + tcrossprod(expected[i, ]) * outer(d$study, d$study, "==")
    residual <- d$y - a$draws[i, "mu_intercept"]
    Q <- solve(M)
    reference <- -.5 * (6*log(2*pi) + log(det(M)) + sum(residual * (Q %*% residual)))
    conditional <- stats::dnorm(drop(Q %*% residual) / diag(Q), sd = sqrt(1/diag(Q)), log = TRUE)
    expect_equal(unname(joint[j]), reference, tolerance = 1e-5)
    expect_equal(as.numeric(scores[i, ]), conditional, tolerance = 1e-5)
  }
})

test_that("a covariance shape acts on its component's scales exactly once", {
  d <- data.frame(y = 1:9/10, id = rep(1:3, each = 3), obs = 1:9, x = 1:9)
  V <- diag(.04, 9L)
  fit <- brma.mv(yi = y, V = V, data = d, measure = "SMD",
                 random = list(study = ~1 + x | id, obs = ~1 | obs),
                 scale = list(study = ~x, obs = ~1),
                 prior_heterogeneity = prior("point", list(.2)), sample = 250L, chains = 2L,
                 adapt = 1000L, burnin = 100L, silent = TRUE, convergence_checks = NULL, seed = 128L)
  a <- .analysis(fit)
  expect_equal(a$component_scale$kernel_root, c(1L,1L,1L,2L))
  x <- as.numeric(scale(d$x))
  rows <- c(1L, 243L, 500L)
  scores <- log_lik(fit)
  for (i in rows) {
    draw <- a$draws[i, ]
    sd <- .2 * exp(draw[["log_tau_study_x"]] * x)
    w <- draw[["block1_share1"]]
    cor <- draw[["block1_correlation"]]
    coefficient <- matrix(c(w, cor*sqrt(w*(1-w)), cor*sqrt(w*(1-w)), 1-w), 2L) * 2
    Z <- cbind(1,x)
    shape <- (Z %*% coefficient %*% t(Z)) * outer(d$id,d$id,"==")
    M <- V + diag(.2^2, 9L) + tcrossprod(sd) * shape
    Q <- solve(M)
    delta <- d$y - draw[["mu_intercept"]]
    expected <- stats::dnorm(drop(Q %*% delta) / diag(Q), sd = sqrt(1/diag(Q)), log = TRUE)
    expect_equal(as.numeric(scores[i, ]), expected, tolerance = 1e-5)
  }
  baseline <- prepare_plot(fit, "prior", "study: exp(intercept)")$payload
  log_sd <- prepare_plot(fit, "prior", "log_tau_study_intercept")$payload
  expect_equal(baseline$spikes$x, .2)
  expect_equal(log_sd$spikes$x, log(.2))
  expect_equal(prepare_plot(fit, "prior", "scale:study:x")$payload$curves,
               prepare_plot(fit, "prior", "study: x")$payload$curves)
})

test_that("a nested variance split shares one SD unless an individual block is targeted", {
  d <- data.frame(y = 1:9/10, id = rep(1:3, each = 3), obs = 1:9, x = 1:9)
  h <- brma.mv(yi = y, V = diag(.04, 9L), data = d, measure = "SMD", random = ~1 | id/obs,
               scale = list("component 1" = ~x), prior_heterogeneity = prior("point", list(.2)),
               sample = 250L, chains = 2L, adapt = 1000L, burnin = 100L, seed = 128L,
               silent = TRUE, convergence_checks = NULL)
  a <- .analysis(h)
  expect_equal(unname(a$component_scale$block_root), c(1L,1L))
  blocks <- .component_scales(a, a$draws)
  combined <- BayesTools::bt_component_scales(a$model, a$draws)[[1L]]
  expect_lt(max(abs(blocks[[1L]]^2 + blocks[[2L]]^2 - combined^2)), 1e-8)
  separate <- brma.mv(yi = y, V = diag(.04, 9L), data = d, measure = "SMD", random = ~1 | id/obs,
                      scale = list(obs = ~x), prior_heterogeneity = prior("point", list(.2)),
                      only_priors = TRUE)
  expect_equal(names(.analysis(separate, allow_prior = TRUE)$component_scale$roots), c("id_obs", "id"))
  expect_error(BMA.mv(yi = y, V = diag(.04, 9L), data = d, measure = "SMD", random = ~1 | id/obs,
                      scale = list(obs = ~x), only_priors = TRUE), "nested blocks")
})
