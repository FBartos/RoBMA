test_that("declarations apply to the fitted terms and the intended shared scales", {
  d <- data.frame(y = 1:9/10, se = rep(.25, 9), g = factor(rep(letters[1:3], 3)),
                  x = 1:9, z = rep(1:3, 3), id = rep(1:3, each = 3))
  request <- function(..., fn = brma) {
    fn(yi = y, sei = se, data = d, measure = "SMD", ..., only_priors = TRUE)$analysis
  }
  ridge <- prior_regularized("ridge", prior("normal", list(0, .3), list(0, Inf)))
  a <- request(mods = ~x + z, prior_mods = ridge)
  expect_setequal(a$priors$mu_x$terms, c("x", "z"))
  expect_false(grepl("bsGlobal2", a$model$program))
  law <- request(mods = ~x, prior_informed_field = "medicine")$priors$mu_x
  expect_equal(law$parameters$scale, .215)
  expect_equal(law$parameters$df, 5)
  scalar <- prior_factor("normal", list(0, .3), contrast = "independent")
  a <- request(scale = ~g, prior_scale = list(g = scalar), rescale_priors = 2)
  expect_length(a$scale$ids, 4)
  expect_equal(a$priors[["log_tau_g[1]"]]$parameters$sd, .6)
  a <- request(scale = ~x, prior_scale_null = list(x = NULL), prior_heterogeneity_null = NULL, fn = BMA)
  expect_equal(unname(a$model$inclusion["scale:x"]), 1)
  a <- request(mods = ~g, random = ~us(0 + g | id), fn = BMA.mv)
  expect_equal(unname(a$design$matrix[, -1]), unname(a$mv$structure$Z))
  expect_length(a$mv$structure$laws, 0L)
})

test_that("data preparation precedes prior lookup and prediction aliases respect row identity", {
  d <- brma.norm(yi = c(1,2,3), sei = c(.2,.3,.4), subset = c(TRUE,FALSE,TRUE), only_data = TRUE)
  expect_equal(d$yi, c(1,3))
  expect_equal(d$vi, c(.04,.16))
  d$x <- c(-1,1)
  f <- brma(yi = yi, vi = vi, mods = ~0 + x, measure = "SMD", data = d,
            sample = 25L, burnin = 5L, adapt = 0L, chains = 1L, silent = TRUE, convergence_checks = NULL)
  expect_error(predict(f, newdata = data.frame(x = 1), type = "true"), class = "RoBMA_unavailable")
})

test_that("one shared sampling source reproduces dense joint and deletion scores", {
  d <- data.frame(y = c(.1,.15,.4,-.08), id = 1:4)
  for (V in list(matrix(.03, 4, 4), known_v_factor(rep(.04,4), matrix(c(1,-2,.25,1)/10)))) {
    fit <- brma.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
      prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.15)),
      sample = 5L, burnin = 0L, adapt = 0L, chains = 1L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(fit)
    expect_true(!is.null(a$mv$rank_one))
    M <- a$V + diag(.15^2, 4)
    Q <- solve(M)
    u <- d$y - .1
    expected <- -.5 * (4 * log(2*pi) + log(det(M)) + drop(crossprod(u, Q %*% u)))
    expect_equal(.joint_log_lik(a, a$draws), rep(expected, 5), tolerance = 1e-5)
    expected <- dnorm(drop(Q %*% u) / diag(Q), sd = sqrt(1 / diag(Q)), log = TRUE)
    expect_equal(as.numeric(log_lik(fit)[1, ]), expected, tolerance = 1e-5)
  }
})

test_that("a likelihood power includes the selection normalizer", {
  y <- c(.07, -.15, .55, .22)
  se <- c(.13, .25, .18, .22)
  w <- c(.2, 1, 1.5, 2)
  exempt <- c(FALSE, TRUE, FALSE, FALSE)
  law <- prior_weightfunction(steps = .05, weights = wf_fixed(c(1, .2)))
  f <- bselmodel(yi = y, sei = se, weights = w, bias_exempt = exempt, prior_bias = law,
                 prior_heterogeneity = prior("point", list(.12)), effect_direction = "positive",
                 prior_effect = prior("normal", list(.1, .4)), measure = "SMD", silent = TRUE,
                 sample = 3500L, chains = 2L, burnin = 500L, adapt = 500L, seed = 120L,
                 convergence_checks = NULL)
  density <- function(mu) {
    sd <- sqrt(se^2 + .12^2)
    cut <- qnorm(.95) * se
    normalizer <- .2 + .8 * pnorm(mu - cut, sd = sd)
    adjustment <- ifelse(exempt, 0, log(ifelse(y >= cut, 1, .2)) - log(normalizer))
    w * (dnorm(y, mu, sd, log = TRUE) + adjustment)
  }
  mu <- as.numeric(pooled_effect(f))
  expect_equal(as.numeric(log_lik(f)[1, ]), density(mu[1]), tolerance = 1e-5)
  posterior <- function(m) exp(vapply(m, function(x) sum(density(x)), 0)) * dnorm(m, .1, .4)
  truth <- integrate(function(x) x * posterior(x), -4, 4)$value / integrate(posterior, -4, 4)$value
  expect_lt(abs(mean(mu) - truth), 6 * sd(mu) / sqrt(coda::effectiveSize(mu)))
})

test_that("component switches remove their own variance without redistributing it", {
  d <- data.frame(y = c(.2, -.1, .05, .3, -.25, .02), study = rep(1:3, each = 2), obs = 1:6)
  shared <- BMA.mv(yi = y, vi = rep(.04,6), data = d, measure = "SMD", random = ~1 | study / obs,
                   only_priors = TRUE)
  expect_null(shared$analysis$mv$switches)
  f <- BMA.mv(yi = y, vi = rep(.04,6), data = d, measure = "SMD",
              random = list(study = ~1 | study, obs = ~1 | obs), prior_heterogeneity = prior("point", list(.2)),
              chains = 2L, sample = 500L, burnin = 100L, adapt = 1000L, seed = 41L,
              convergence_checks = NULL, silent = TRUE)
  a <- .analysis(f)
  active <- a$events[, a$mv$switches]
  expect_true(all(table(active[, 1], active[, 2]) > 0))
  share <- a$draws[, "rho"]
  total <- .2 * sqrt(active[, 1] * (1-share) + active[, 2] * share)
  expect_equal(as.numeric(pooled_heterogeneity(f, component = "total")), total)
  parts <- predict(f, type = "terms.scale")
  expect_named(parts, c("study", "obs"))
  expect_equal(as.numeric(parts$study[,1]), .2 * sqrt(active[,1] * (1-share)))
  expect_equal(as.numeric(parts$obs[,1]), .2 * sqrt(active[,2] * share))
  expect_equal(as.numeric(predict(f, type = "scale")[,1]), total)
  expect_equal(as.numeric(as_draws_matrix(f, include_auxiliary = TRUE)[, "tau_total"]), total)
  expect_true(all(c("Heterogeneity: study", "Heterogeneity: obs") %in% rownames(summary(f)$inclusion_components)))
  expect_equal(unname(coef(f)["tau(study) (inclusion)"]), mean(active[,1]))
  expect_false(any(grepl("randomGate", names(coef(f)))))
  expect_true(all(c("Random: study", "Random: obs") %in% names(summary_models(f)$marginal)))
  expect_equal(as.numeric(as_draws_matrix(f)[, "tau(study)_indicator"]), as.numeric(active[,1]))
  first <- predict(f, type = "terms.scale", newdata = d[1, , drop = FALSE])
  expect_equal(as.numeric(first$study), as.numeric(parts$study[,1]))
  expect_equal(as.numeric(first$obs), as.numeric(parts$obs[,1]))
  expect_equal(as.numeric(predict(f, type = "scale", newdata = d[1, , drop = FALSE])), total)
  expect_setequal(names(predict(f, type = "terms.scale", newdata = TRUE)), c("study", "obs"))
  expect_true(all(c("tau(study)", "tau(obs)") %in% prepare_plot(f, "models")$payload$labels))
  h <- hypothesis(f, c("tau > .1", ".1 < tau_total"), conditional = FALSE, include_probabilities = TRUE)
  # Half the prior has one component on, with its share uniform. Both
  # components together are always above .1. Neither component is below it.
  expect_equal(h$prior_prob_alt, rep(.25 + .5 * .75, 2))
  expect_equal(h$posterior_prob_alt, rep(mean(total > .1), 2))
  density <- prepare_plot(f, "posterior", "tau_total")$payload
  expect_equal(sum(density$spikes$mass), mean(total == 0 | total == .2), tolerance = 1e-5)
  expect_equal(nrow(pooled_heterogeneity(f, component = "study", conditional = TRUE)), sum(active[,1]))
  selected <- predict(f, type = "terms.scale", conditional = TRUE, quiet = TRUE)
  expect_equal(nrow(selected$study), sum(active[,1]))
  expect_equal(nrow(selected$obs), sum(active[,2]))
  expect_equal(nrow(predict(f, type = "scale", conditional = TRUE, quiet = TRUE)), sum(rowSums(active) > 0))
})

test_that("a selection argument cannot be lost to a weight function prior", {
  d <- data.frame(y = c(.2, .1, .4, -.1), study = c(1, 1, 2, 2))
  best <- selection_model(weight_rule = "best", group = "study")
  resolve <- function(f, ...) f(yi = y, vi = rep(.04, 4), data = d, measure = "SMD",
    only_priors = TRUE, silent = TRUE, ...)
  own <- function(...) prior_weightfunction("one-sided", .025, ...)

  expect_error(resolve(bselmodel.mv, selection = best, prior_bias = own()),
               "selection disagrees", class = "RoBMA_input_error")
  expect_error(resolve(RoBMA.mv, selection = best, prior_bias = list(own(model = best), own())), "selection disagrees")
  expect_error(resolve(RoBMA.mv, selection = best, prior_bias = prior_none(), prior_bias_null = own()), "selection disagrees")
  expect_true(resolve(bselmodel.mv, prior_bias = own(model = best))$analysis$selection$best)
  expect_true(resolve(bselmodel.mv, selection = best, prior_bias = own(model = best))$analysis$selection$best)
  expect_true(resolve(bselmodel.mv, selection = best, steps = .025)$analysis$selection$best)

  # The default leaves the prior's declaration in place, and a product rule ignores the group.
  expect_true(resolve(bselmodel.mv, selection = selection_model(), prior_bias = own(model = best))$analysis$selection$best)
  grouped <- selection_model(other_random_effects = "integrate", group = "study")
  for (model in list(grouped, selection_model(other_random_effects = "integrate"))) {
    expect_no_error(resolve(bselmodel.mv, selection = grouped, prior_bias = own(model = model)))
  }
  expect_no_error(resolve(RoBMA.mv, selection = best, prior_bias = prior_PET("cauchy", list(0, 1))))
})

test_that("conditional selection separates retained and integrated random sources", {
  d <- data.frame(y = c(.12, -.3, .04, .28, -.1, .4), study = rep(1:3, each = 2), obs = 1:6)
  for (random in list(~1 | study, ~1 | study / obs, list(~1 | study, ~1 | obs))) {
    f <- bselmodel.mv(yi = y, vi = rep(.04,6), data = d, measure = "SMD", effect_direction = "positive",
      prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
      prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1,.3))), random = random,
      chains = 1L, sample = 100L, burnin = 100L, adapt = 1000L, seed = 21L,
      convergence_checks = NULL, silent = TRUE)
    a <- .analysis(f)
    share <- if (is.list(random)) 1 - a$draws[, "rho"] else
      if (length(a$mv$blocks) == 1L) 1 else a$draws[, "rho"]
    mean <- .1 + .2 * sqrt(share) * a$draws[, "gamma[1]"]
    sd <- sqrt(.04 + .04 * (1 - share))
    # Scores average over the effect of the study given the other estimate. Both estimates are nonsignificant.
    z <- seq(-8, 8, by = .02)
    expected <- vapply(1:5, function(s) {
      at <- .1 + .2 * sqrt(rep_len(share, 100L)[s]) * z
      sd <- rep_len(sd, 100L)[s]
      density <- lapply(1:2, function(j) dnorm(d$y[j], at, sd) * .3 / (.3 + .7 * pnorm(at - qnorm(.95) * .2, sd = sd)))
      log(sum(dnorm(z) * density[[1L]] * density[[2L]]) / sum(dnorm(z) * density[[2L]]))
    }, 0)
    expect_lt(max(abs(log_lik(f)[1:5, 1L] - expected)), 2e-5)
    expect_equal(as.numeric(conditional_blup(f)[,1]), mean + (d$y[1] - mean) * (1 - .04 / sd^2), tolerance = 1e-5)
    expect_equal(diag(.latent_cov(a, 1L)), rep(.2^2, 6L))
  }
})

test_that("explicitly absent heterogeneity stays absent in multivariate models", {
  dat <- data.frame(y = c(.1,.2,.3), id = 1:3)
  for (fn in list(brma.mv, BMA.mv)) {
    a <- fn(yi = y, V = diag(.04,3), random = ~1 | id, prior_heterogeneity = NULL,
            data = dat, only_priors = TRUE, measure = "SMD")$analysis
    expect_equal(a$priors$tau$lower, 0)
    expect_equal(a$priors$tau$upper, 0)
    expect_null(a$nulls$tau)
  }
})

test_that("ensemble presets split alternative mass independently of the null", {
  d <- list(yi = c(.1,.2,-.25), sei = rep(.2,3), measure = "GEN",
            prior_effect = prior("normal", list(0, 1)), prior_heterogeneity = prior("point", list(.3)),
            only_priors = TRUE)
  for (n in c(2L,6L)) {
    a <- do.call(RoBMA, c(d, list(model_type = paste0(n, "w"))))$analysis
    expect_equal(a$bias$prior, c(.5, rep(.5/n,n)))
    expect_equal(a$bias$kind, c("none",rep("selection",n)))
    expect_equal(sum(vapply(a$bias$branches[-1], function(x) x$side == "two-sided", logical(1))), 2L)
  }
  expect_equal(do.call(bselmodel,c(d,list(prior_bias = NULL)))$analysis$bias$cuts, c(0,.025,1))
})

test_that("autofit keeps warm-up out of the posterior and observes extension budgets", {
  d <- data.frame(y = c(.2,-.1,.31,.06), se = rep(.2,4))
  run <- function(limit) {
    brma(yi = y, sei = se, data = d, measure = "SMD", autofit = TRUE, silent = TRUE,
         prior_heterogeneity = prior("point", list(.2)), chains = 2L, sample = 25L, burnin = 15L,
         adapt = 0L, seed = 25L, convergence_checks = NULL,
         autofit_control = set_autofit_control(burnin_max_Rhat = limit, min_ESS = 1e9,
                                               max_extend = 2L, sample_extend = 10L))
  }
  for (limit in list(1000, NULL)) {
    f <- run(limit)
    expect_equal(nrow(as_draws_matrix(f)), 90L)
    execution <- .analysis(f)$fit$execution
    expect_equal(execution$burnin, 15)
    expect_equal(execution$sample, 45)
    expect_length(execution$extensions, if (is.null(limit)) 2L else 3L)
    expect_equal(nrow(as_draws_matrix(update(f, sample_extend = 5L))), 100L)
  }
  expect_error(set_autofit_control(sample_extend = 2.5), class = "RoBMA_input_error")
})

test_that("a prior binds its coding and intercept once across predictors", {
  d <- data.frame(y = 1:9/10, se = rep(.25, 9), g = factor(rep(letters[1:3], 3)), x = 1:9,
                  study = rep(1:3, each = 3))
  independent <- prior_factor("normal", list(0, .3), contrast = "independent")
  treatment <- prior_factor("normal", list(0, .2), contrast = "treatment")
  a <- brma.mv(yi = y, sei = se, data = d, mods = ~0 + g, prior_mods = list(g = independent),
               random = ~us(0 + g | study), measure = "SMD", only_priors = TRUE)$analysis
  expect_equal(a$design$matrix, a$mv$structure$Z)
  a <- BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~x,
           prior_mods = list(intercept = prior("point", list(.25))), scale = ~g + g:x,
           prior_scale = list(g = independent, "g:x" = independent), prior_heterogeneity_null = NULL,
           only_priors = TRUE)$analysis
  expect_equal(unname(a$model$inclusion["intercept"]), 1)
  expect_equal(sum(a$scale$terms == "g:x"), 3)
  # the main effect sets the contrast of its factor
  expect_error(BMA(yi = y, sei = se, data = d, measure = "SMD", scale = ~g + g:x, prior_scale = list("g:x" = independent), only_priors = TRUE),
               "need a multivariate prior of g:x", class = "BayesTools_contrast_prior")
  expect_error(BMA(yi = y, sei = se, data = d, measure = "SMD", scale = ~g,
                   prior_scale = list(g = independent), prior_scale_null = list(g = treatment),
                   only_priors = TRUE), "The priors of g have independent and treatment contrasts")
  a <- BMA(yi = y, sei = se, data = d, measure = "SMD", scale = ~x, prior_scale = list(x = NULL),
           prior_heterogeneity_null = NULL, only_priors = TRUE)$analysis
  expect_equal(a$priors$log_tau_x$lower, 0)
  expect_equal(a$priors$log_tau_x$upper, 0)
  expect_null(a$nulls$log_tau_x)
  expect_error(brma.norm(yi = y, sei = se, ni = rep(Inf, 9), only_data = TRUE, data = d),
               class = "RoBMA_input_error")
  expect_error(brma.norm(yi = y, sei = se, mods = ~absent, only_data = TRUE, data = d),
               class = "RoBMA_input_error")
})

test_that("nested scale models keep a shared gate and local covariance replaces its parent", {
  d <- data.frame(y = rep(c(.1, -.15, .12), 3), se = rep(.25, 9), g = factor(rep(letters[1:3],3)),
                  study = rep(1:3, each = 3), x = 1:9)
  run <- function(...) BMA.mv(yi = y, sei = se, data = d, measure = "SMD", ...,
    chains = 2L, sample = 180L, adapt = 1000L, burnin = 150L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  f <- run(random = ~1 | study / g, scale = ~x, prior_heterogeneity = prior("point", list(.2)))
  off <- !.analysis(f)$events[, "tau"]
  expect_true(any(off) && any(!off))
  scales <- predict(f, type = "terms.scale")
  expect_true(all(vapply(scales, function(s) all(s[off,] == 0), logical(1L))))
  expect_true(all(predict(f, type = "scale")[off,] == 0))
  expect_true(all(is.na(as_draws_matrix(f)[off, "log_tau_intercept"])))
  expect_error(run(random = list(~1 | study, ~1 | study:g), scale = ~x), "ambiguous")
  law <- prior_random(covariance = random_covariance(cor = prior("point", list(.8)), cor_scale = "cor"),
                      study = random_block(covariance = random_covariance()))
  a <- run(random = ~ar1(g | study), prior_heterogeneity = law, only_priors = TRUE)$analysis
  expect_equal(a$priors$correlation$distribution, "uniform")
  replacement <- prior_random(covariance = random_covariance(cor_scale = "cor"),
    study = random_block(covariance = random_covariance(cor = prior("point", list(.5)))))
  local <- run(random = ~ar1(g | study), prior_heterogeneity = replacement, only_priors = TRUE)$analysis
  expect_equal(local$priors$correlation$lower, tanh(.5))
  f <- run(random = ~us(1 + g:x | study), set_contrast_factor_predictors = "treatment")
  expect_true("tau(g[b]:x)" %in% colnames(as_draws_matrix(f)))
  expect_true("tau(g[b]:x)" %in% rownames(summary(f)$estimates))
  expect_true("tau(g[b]:x)" %in% rownames(summary_heterogeneity(f)))
})

test_that("an informed centered factor uses a single Student scale", {
  d <- data.frame(y = rep(c(.1,-.15,.12),3), se = rep(.25, 9), g = factor(rep(letters[1:3], 3)))
  a <- BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~g, prior_informed_field = "medicine",
           only_priors = TRUE)$analysis
  expect_length(a$model$structured$globals, 1)
  s <- a$priors[["mu_g[1]"]]$scale
  expect_equal(s$distribution, "invchi")
  expect_equal(s$parameters$df, 5)
  joint <- integrate(function(x) dnorm(.6, sd = x)^2 * exp(BayesTools::bt_log_density(s, x)), 0, Inf,
                     rel.tol = 1e-8)$value
  expect_equal(joint, (1 + 2 * (.6/.215)^2 / 5)^(-3.5) / (2*pi*.215^2), tolerance = 1e-5)
})

test_that("a raw slope correlation ignores the additional derived intercept", {
  d <- data.frame(y = c(.12,-.05,.34,.21,-.18,.45,.08,.29,-.11), study = rep(1:3,each = 3),
                  x = 1:9, z = rep(1:3,3))
  f <- brma.mv(yi = y, vi = rep(.04,9), random = ~us(0 + x + z | study), data = d, measure = "SMD",
               sample = 200L, chains = 2L, burnin = 100L, adapt = 1000L,
               convergence_checks = NULL, seed = 41L, silent = TRUE)
  draws <- as_draws_matrix(f)
  expect_false("share1" %in% colnames(draws))
  expect_true("share1" %in% colnames(as_draws_matrix(f, include_auxiliary = TRUE)))
  expect_true("tau(intercept)" %in% colnames(draws))
  h <- hypothesis(f, "rho(x,z) > 0", include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, mean(draws[, "rho(x,z)"] > 0))
})

test_that("allocation tests and selected covariance use only their declared sources", {
  d <- data.frame(y = c(.1,.2,-.12,.25,-.1,.2), study = rep(1:3, each = 2), obs = 1:6)
  run <- function(fn, random, ...) fn(yi = y, vi = rep(.04, 6), data = d, measure = "SMD",
    random = random, ..., prior_heterogeneity = prior("point", list(.25)), sample = 300L, chains = 2L,
    burnin = 150L, adapt = 1000L, convergence_checks = NULL, seed = 81L, silent = TRUE)
  f <- run(BMA.mv, ~1 | study / obs)
  a <- .analysis(f)
  on <- a$events[, "tau"]
  expect_identical(is.na(as.numeric(as_draws_matrix(f, include_auxiliary = TRUE)[, "rho"])), !on)
  expect_equal(hypothesis(f, "rho > .5", include_probabilities = TRUE)$posterior_prob_alt,
               mean(a$draws[on, "rho"] > .5))
  selected <- run(RoBMA.mv, list(~1 | study, ~1 | obs),
                  prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1,.3))))
  a <- .analysis(selected)
  for (i in which(!duplicated(a$events[, a$mv$switches]))) {
    var <- (.25^2) * sum(.mv_weights(a, a$draws[i, , drop = FALSE]))
    expect_equal(diag(.latent_cov(a, i)), rep(var, 6L))
  }
})

test_that("named cross-formula contrasts apply to their own predictors", {
  d <- data.frame(y = 1:12/100, g = factor(rep(1:3,4)), h = factor(rep(1:2,6)), study = rep(1:4,each=3))
  a <- brma.mv(yi = y, vi = rep(.04,12), data = d, measure = "SMD", mods = ~g, scale = ~h,
               random = ~us(0 + h | study), set_contrast_factor_predictors = c(g="treatment", h="independent"),
               only_priors = TRUE)$analysis
  expect_equal(unname(a$design$contrast), "treatment")
  expect_equal(unname(a$scale$contrast), "independent")
  expect_equal(unname(a$mv$structure$design$contrast), "independent")
})
test_that("auxiliary Gaussian intercepts are joint posterior draws on the standardized scale", {
  d <- data.frame(y = c(.4,.1,-.2,.3), se = c(.1,.2,.3,.2), g = c(1,1,2,2))
  f <- brma.mv(yi = y, sei = se, random = ~1 | g, data = d, measure = "SMD",
      chains = 2L, sample = 1200L, burnin = 200L, adapt = 500L, seed = 42L,
      convergence_checks = NULL, silent = TRUE)
  aux <- as.matrix(as_draws_matrix(f, include_auxiliary = TRUE))
  expect_identical(colnames(aux), c("mu_intercept", "mu__xREx__g_xRE_Zx[1,1]",
                                    "mu__xREx__g_xRE_Zx[2,1]", "tau", "tau2"))
  expect_identical(colnames(as_draws_matrix(f)), c("mu_intercept", "tau"))
  for (j in 1:2) {
    keep <- d$g == j
    precision <- 1 + aux[, "tau"]^2 * sum(d$se[keep]^-2)
    score <- aux[, "tau"] * (sum(d$y[keep]/d$se[keep]^2) - aux[, "mu_intercept"]*sum(d$se[keep]^-2))
    innovation <- (aux[, j+1] - score/precision) * sqrt(precision)
    expect_lt(abs(mean(innovation)), 5 / sqrt(length(innovation)))
    expect_lt(abs(sd(innovation) - 1), 5 / sqrt(2*length(innovation)))
    expect_lt(abs(cor(innovation, aux[,"mu_intercept"])), .1)
  }
})

test_that("automatic extension sizes follow the diagnostics and respect chain units", {
  f <- brma(yi=c(.1,-.15,.22,.07), sei=rep(.2,4), measure="SMD",
    chains=1,sample=50,adapt=0,burnin=10,seed=423,silent=TRUE,
    prior_heterogeneity=prior("point",list(.1)), convergence_checks=NULL)
  grown <- update(f,sample_extend="auto",adapt=0)
  expect_equal(nrow(as_draws_matrix(grown)),1050)
  expect_error(update(f,slab=letters[1:4],adapt=5),class="RoBMA_input_error")
})

test_that("a control or label update never starts a sampler", {
  f <- brma(yi=c(.1,-.15,.22,.07), sei=rep(.2,4), measure="SMD",
    chains=1,sample=50,adapt=0,burnin=10,seed=423,silent=TRUE,
    prior_heterogeneity=prior("point",list(.1)), convergence_checks=NULL)
  f <- add_waic(f)
  old <- .analysis(f)
  changed <- update(f,slab=letters[1:4],autofit_control=list(min_ESS=1e6,max_extend=2L),silent=FALSE)
  a <- .analysis(changed)
  expect_identical(a$fit$execution,old$fit$execution)
  expect_identical(a$results,old$results)
  expect_identical(a$slab,letters[1:4])
  expect_false(a$controls$silent)
  expect_true(.analysis(f)$controls$silent)
  again <- update(changed,autofit_control=list(max_extend=1L))
  expect_equal(.analysis(again)$autofit_control$min_ESS,1e6)
  expect_identical(as_draws_matrix(again),as_draws_matrix(f))
})

test_that("factors made by a function have a coding next to other factors", {
  data <- data.frame(y = seq(-.5, .6, .1), se = .2, x = 1:12, f = factor(rep(c("a", "b", "c"), 4)), g = rep(c("u", "v"), 6))
  coding <- function(formula, contrast = "meandif", part = "mods", ...) {
    arguments <- list(yi = data$y, sei = data$se, data = data, measure = "SMD", set_contrast_factor_predictors = contrast, only_priors = TRUE, ...)
    arguments[[part]] <- formula
    do.call(brma, arguments)$analysis[[c(mods = "design", scale = "scale")[[part]]]]$contrast
  }
  for (part in c("mods", "scale")) {
    expect_identical(coding(~ factor(g) + x, part = part), c("factor(g)" = "meandif"))
    expect_identical(coding(~ f + cut(x, c(0, 5, 13)), part = part), c(f = "meandif", "cut(x, c(0, 5, 13))" = "meandif"))
  }
  expect_identical(coding(~ factor(g) + x, "independent", formula_parsing = "R"), c("factor(g)" = "independent"))
  expect_identical(coding(~ factor(g) + f, c("factor(g)" = "treatment", f = "meandif")), c("factor(g)" = "treatment", f = "meandif"))
  # The contrast of a prior
  expect_identical(coding(~ factor(g) + f, prior_mods = list("factor(g)" = prior_factor("normal", list(0, 1), contrast = "independent"))),
                   c("factor(g)" = "independent", f = "meandif"))
})

test_that("psychology priors are not subfields of medicine", {
  for (subfield in c("van Erp", "Oosterwijk")) {
    expect_error(brma(yi = c(.1, .2, .3), sei = c(.1, .1, .1), measure = "SMD", prior_informed_field = "medicine",
                      prior_informed_subfield = subfield, only_priors = TRUE), "subfield of medicine", class = "RoBMA_input_error")
  }
})

test_that("standardized group effects follow their conditional distribution with latent sampling errors", {
  # Two groups of two estimates with fixed mu = 0, tau = .2 and se = .2
  d <- data.frame(y = c(.3, .3, -.2, .1), g = factor(c(1, 1, 2, 2)), se = .2)
  draws <- function(how) {
    fit <- brma.mv(yi = y, V = diag(se^2), random = ~ 1 | g, data = d, measure = "SMD", known_v_parameterization = how,
                   prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(.2)),
                   chains = 2L, sample = 4000L, burnin = 200L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
    x <- as.matrix(as_draws_matrix(fit, include_auxiliary = TRUE))
    x[, grep("xRE_Zx", colnames(x)), drop = FALSE]
  }
  # The precision is 1 + 2 * .2^2 / .2^2 and the mean the score over it.
  exact <- c(.6, -.1) * .2 / .2^2 / 3
  for (how in c("latent", "auto")) {
    x <- draws(how)
    expect_identical(ncol(x), 2L)
    expect_lt(max(abs(colMeans(x) - exact)), .05)
    expect_lt(max(abs(apply(x, 2, stats::var) - 1 / 3)), .04)
  }
})

test_that("psychology priors are not subfields of medicine", {
  for (subfield in c("van Erp", "Oosterwijk")) {
    expect_error(brma(yi = c(.1, .2, .3), sei = c(.1, .1, .1), measure = "SMD", prior_informed_field = "medicine",
                      prior_informed_subfield = subfield, only_priors = TRUE), "subfield of medicine", class = "RoBMA_input_error")
  }
})
