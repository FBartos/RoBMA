test_that("prediction labels describe the returned draws and preserve raw arm names", {
  d <- data.frame(y = c(.1,.2,-.1,.3,.04,.05), se = .2, g = rep(c("B","A","D"), each = 2))
  f <- brma(yi = y, sei = se, cluster = g, data = d, measure = "SMD",
            chains = 1L, sample = 160L, burnin = 100L, adapt = 500L,
            seed = 41L, silent = TRUE, convergence_checks = NULL)
  expect_identical(names(fitted(f)), paste("Study", seq_len(nrow(d))))
  expect_identical(colnames(log_lik(f, unit = "cluster")), paste0("log_lik_cluster[", unique(d$g), "]"))
  expect_identical(colnames(log_lik(f)), paste0("log_lik[", seq_len(nrow(d)), "]"))
  expect_identical(attr(log_lik(f, unit = "cl"), "RoBMA_target")$targets, unique(d$g))
  expect_equal(fitted(f, component = "lo", unit = "est", conditioning_depth = "est"),
               fitted(f, conditioning_depth = "estimate"))
  expect_equal(predict(f, type = "blup", conditioning_depth = "e"), predict(f, type = "blup"))
  targets <- list(terms = c("mu","location"), estimate = c("theta","estimate"),
                  response = c("yi","response"), cluster = c("mu_cluster","location"),
                  blup = c("theta","location"), terms.scale = c("tau","scale"))
  for (type in names(targets)) {
    mapping <- targets[[type]]
    draws <- predict(f, type = type)
    expect_identical(colnames(draws), paste0(mapping[1], "[", seq_len(nrow(d)), "]"))
    expect_identical(attr(draws, "component"), mapping[2])
    if (!type %in% c("response", "blup")) {
      expect_identical(colnames(predict(f, type = type, newdata = TRUE)), mapping[1])
    }
  }
  expect_identical(attr(blup(f), "component"), "location")
  expect_equal(as.numeric(predict(f, output_measure = "r")), tanh(asinh(as.numeric(predict(f))/2)))
  expect_identical(attr(predict(f, output_measure = "r"), "title"),
                   "Location Term Posterior Prediction (correlation)")
  expect_identical(attr(pooled_effect(f, output_measure = "logOR", transform = "EXP"), "title"),
                   "Pooled Effect Size (odds ratio)")
  expect_identical(attr(ranef(f)$cluster, "component"), "random/cluster")
  expect_identical(attr(ranef(f)$estimate, "component"), "random/estimate")
  g <- brma.glmm(ai = 1:4, ci = 2:5, n1i = rep(10,4), n2i = rep(10,4),
                 chains = 1L, sample = 120L, burnin = 100L, adapt = 500L,
                 seed = 42L, silent = TRUE, convergence_checks = NULL)
  raw <- predict(g, type = "response", as_measure = FALSE)
  expect_identical(attr(raw, "component"), "response")
  expect_identical(colnames(raw), paste0(c("ai[", "ci["), rep(1:4, each = 2L), "]"))
})

test_that("heterogeneity summaries align with summary() mean, SD, and quantile columns", {
  f <- brma(c(.1,.2,-.1,.3), sei = rep(.2,4), measure = "SMD", seed = 3L,
            chains = 1L, sample = 180L, burnin = 100L, adapt = 500L,
            silent = TRUE, convergence_checks = NULL)
  tab <- as.data.frame(summary_heterogeneity(f))
  expect_identical(names(tab), c("component", "parameter", "Mean", "SD",
                                 "CI_0.025", "CI_0.5", "CI_0.975"))
  tau <- as.numeric(pooled_heterogeneity(f))
  expect_equal(tab$SD[tab$parameter == "tau2"], sd(tau^2))
  expect_equal(tab$CI_0.5[tab$parameter == "tau2"], median(tau^2))
  expect_identical(names(as.data.frame(summary_heterogeneity(f, probs = NULL))),
                   c("component", "parameter", "Mean", "SD"))
})

test_that("measure aliases use the same transformations and density Jacobians", {
  x <- c(-.8, .03, .4)
  r <- x / sqrt(x^2 + 4)
  for (id in c("r", "correlation", "COR")) {
    mapped <- .effect_transform(x, "SMD", id, "none", derivative = TRUE)
    expect_equal(mapped$value, r, tolerance = 1e-8)
    expect_equal(mapped$derivative, 4 / (x^2 + 4)^1.5, tolerance = 1e-8)
  }
  expect_equal(.effect_transform(x, "SMD", "Fisher's Z", "ID"), atanh(r))
  expect_equal(.effect_transform(x, "SMD", "Cohen's D"), x)
  expect_equal(.effect_transform(x, "SMD", "logOR", "exp"), exp(pi*x/sqrt(3)))
  expect_error(.effect_transform(x, "RR", "d"), class = "RoBMA_input_error")
  expect_error(.effect_transform(x, "SMD", "unknown"), class = "RoBMA_input_error")
  expect_error(.effect_transform(x, "SMD", "d", "exp"), class = "RoBMA_input_error")
})

test_that("compound-symmetry index cells retain their fitted identities at prediction", {
  d <- expand.grid(outcome = factor(c("A","B")), arm = factor(c("x","y")), study = 1:4)
  d$y <- sin(seq_len(nrow(d))) / 5
  f <- brma.mv(yi = y, V = diag(.04,nrow(d)), data = d,
               random = ~hcs(outcome + arm | study), measure = "SMD",
               sample = 140L, chains = 1L, burnin = 100L, adapt = 500L,
               seed = 37L, silent = TRUE, convergence_checks = NULL)
  observed <- predict(f, type = "terms.scale")$study
  expect_identical(colnames(ranef(f)), paste0("u_study[outcome_arm", d$outcome, ".", d$arm,
                                             " | ", d$study, "]"))
  overall <- summary_heterogeneity(f, component = "total")$estimates
  expect_identical(rownames(overall), c("tau", "tau2", "rho"))
  expect_equal(overall["rho", "Mean"], mean(f$analysis$draws[, "correlation"]))
  expect_identical(attr(observed, "component"), "scale/study")
  rows <- c(3,2,4,2)
  fresh <- predict(f, type = "terms.scale", newdata = d[rows,,drop=FALSE])$study
  expect_equal(as.numeric(fresh), as.numeric(observed[,rows]), tolerance = 1e-6)
  expect_error(predict(f, type = "terms.scale", newdata = d["arm"]), class = "RoBMA_input_error")
  bad <- transform(d, outcome = "unknown")
  expect_error(predict(f, type = "terms.scale", newdata = bad), class = "RoBMA_input_error")
})

test_that("prediction uses sampling columns only when required by its target", {
  d <- data.frame(y = c(.2,.1,.4,.6,.35,.15), sei = rep(c(.1,.2,.3), 2))
  fit <- brma(yi = y, sei = sei, data = d, mods = ~ sei, measure = "SMD",
              chains = 1L, sample = 120L, burnin = 100L, adapt = 500L,
              seed = 45L, silent = TRUE, convergence_checks = NULL)
  x <- predict(fit, newdata = data.frame(sei = c(-1,2)))
  expect_identical(dim(x), c(120L, 2L))
  expect_error(predict(fit, newdata = data.frame(vi = .04)))
  expect_error(predict(fit, newdata = data.frame(vi = .04), type = "response"))
  expect_error(predict(fit, newdata = data.frame(sei = 1e-8), type = "response"),
               class = "RoBMA_data_outside_numerical_domain")
  expect_error(predict(fit, newdata = data.frame(sei = 1001), type = "response"),
               class = "RoBMA_data_outside_numerical_domain")
  expect_error(predict(fit, newdata = data.frame(sei = .2, vi = .04000000000001), type = "response"),
               class = "RoBMA_input_error")
  expect_true(all(is.finite(predict(fit, newdata = data.frame(sei = 0), type = "response"))))
  plain <- brma(yi = y, sei = sei, data = d, measure = "SMD", seed = 48L, chains = 1L,
                sample = 120L, burnin = 100L, adapt = 500L, silent = TRUE, convergence_checks = NULL)
  set.seed(4L)
  paired <- predict(plain, newdata = data.frame(sei = c(.2, NA), vi = c(NA,.09)), type = "response")
  set.seed(4L)
  complete <- predict(plain, newdata = data.frame(sei = c(.2,.3)), type = "response")
  expect_equal(paired, complete)
  expect_error(predict(plain, newdata = data.frame(vi = 1e-14), type = "response"),
               class = "RoBMA_data_outside_numerical_domain")
})

test_that("nested components report their joint path and allocation before local SDs", {
  d <- data.frame(y = c(.2,.1,.4,.6,.35,.15), study = rep(letters[1:3], each = 2L), obs = 1:6)
  fit <- brma.mv(yi = y, V = diag(.04,6), data = d, random = ~1|study/obs,
                 measure = "SMD", seed = 82L, chains = 1L, sample = 120L, burnin = 100L,
                 adapt = 500L, silent = TRUE, convergence_checks = NULL)
  tab <- as.data.frame(summary_heterogeneity(fit))
  expect_identical(unique(tab$component), c("study/obs", "study:obs", "study"))
  expect_error(as.data.frame(summary_heterogeneity(fit), format = "list", row.names = "x"),
               class = "RoBMA_input_error")
  expect_identical(tab$parameter[1:2], c("tau_total", "tau2_total"))
  expect_setequal(colnames(ranef(fit)[["study:obs"]]), paste0("u_study:obs[", d$study, ":", d$obs, "]"))
  # Legacy alias still resolves
  expect_equal(ranef(fit, component = "obs_study"), ranef(fit)[["study:obs"]])
  expect_error(predict(fit, newdata = d, V_new = diag(1e-14,6), type = "response"),
               class = "RoBMA_data_outside_numerical_domain")
})

test_that("postfit wrappers validate forwarded settings and announce unused arguments", {
  d <- data.frame(y = c(.2,.1,.4,.6,.35,.15), study = rep(letters[1:3], each = 2L))
  fit <- brma(yi = y, sei = rep(.2, 6), data = d, cluster = study, measure = "SMD",
              seed = 82L, chains = 1L, sample = 140L, burnin = 100L, adapt = 500L,
              silent = TRUE, convergence_checks = NULL)
  expect_equal(blup(fit, conditioning_depth = "estimate"), blup(fit))
  expect_equal(pooled_effect(fit, conditioning_depth = "marginal"), pooled_effect(fit))
  expect_equal(pooled_heterogeneity(fit, as_measure = TRUE), pooled_heterogeneity(fit))
  expect_equal(predict(fit, as_measure = FALSE), predict(fit))
  expect_error(blup(fit, conditioning_depth = "cluster"), class = "RoBMA_input_error")
  expect_error(pooled_effect(fit, V_new = diag(.04,6)), class = "RoBMA_input_error")
  expect_error(blup(fit, quiet = TRUE), class = "RoBMA_input_error")
  expect_warning(rows <- blup(fit, component = "cluster"), class = "RoBMA_unused_argument")
  expect_equal(rows, blup(fit))
  expect_warning(pred <- fitted(fit, level = 1), class = "RoBMA_unused_argument")
  expect_equal(pred, fitted(fit))
  expect_warning(scores <- log_lik(fit, weight = TRUE), class = "RoBMA_unused_argument")
  expect_equal(scores, log_lik(fit))
  table <- summary_heterogeneity(fit)
  expect_warning(raw <- as.data.frame(table, format = "list"), class = "RoBMA_unused_argument")
  expect_identical(raw, as.data.frame(table))
  # Constant conditional means and covariance isolate deletion-target
  # metadata from the unrelated small-sample p_waic diagnostic.
  known <- brma(yi = y, sei = rep(.2, 6), data = d, cluster = study, measure = "SMD",
                prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
                prior_heterogeneity_allocation = prior("point", list(.3)),
                seed = 12L, chains = 1L, sample = 140L, burnin = 100L, adapt = 500L,
                silent = TRUE, convergence_checks = NULL)
  expect_identical(attr(waic(known, unit = "cl"), "RoBMA_target")$targets, unique(d$study))
})

test_that("a sole known covariance uses the estimate component", {
  fit <- brma.mv(yi = c(.2,.3,.1,-.05), V = diag(.04,4), random = NULL, measure = "SMD",
                 seed = 37L, sample = 120L, chains = 1L, adapt = 500L, burnin = 100L,
                 silent = TRUE, convergence_checks = NULL)
  expect_identical(summary_heterogeneity(fit)$component, "estimate")
  expect_identical(summary_heterogeneity(fit, component = "total")$component, "total")
  expect_equal(predict(fit, type = "terms.scale", newdata = TRUE),
               pooled_heterogeneity(fit, component = "estimate"))
})

test_that("display punctuation cannot alias two distinct index tuples", {
  d <- data.frame(y = seq_len(8)/10, study = rep(1:4, each=2L),
                  a = rep(c("a.b","other"),4), b = rep(c("c","d"),4))
  f <- brma.mv(yi = y, V = diag(.04,8), random = ~cs(a + b | study), data = d,
               measure = "SMD", seed = 45L, sample = 120L, chains = 1L,
               adapt = 500L, burnin = 100L, silent = TRUE, convergence_checks = NULL)
  expect_error(predict(f, type = "terms.scale", newdata = data.frame(a="a", b="b.c")),
               class = "RoBMA_input_error")
})

test_that("anonymous formulas have stable positional names across public outputs", {
  d <- data.frame(y = seq_len(12)/100, a = factor(rep(letters[1:3],4)), g = factor(rep(1:4,each=3)))
  fit <- function(random) brma.mv(yi=y, V=diag(.04,12), data=d, random=random, measure="SMD",
    prior_heterogeneity=prior("point", list(.2)), sample=150L, chains=1L,
    adapt=500L, burnin=100L, seed=72L, parallel=FALSE, silent=TRUE, convergence_checks=NULL)
  f <- fit(list(~1|a, ~1|g))
  ids <- c("a", "g")
  labels <- c("a", "g")
  legacy_ids <- c("component_1", "component_2")
  legacy_labels <- c("component 1", "component 2")
  pooled <- pooled_heterogeneity(f)
  scales <- predict(f, type="terms.scale")
  random <- ranef(f)
  expect_named(pooled, ids)
  expect_named(scales, labels)
  expect_named(fitted(f, component="scale"), labels)
  expect_named(predict(f, type="terms.scale", newdata=TRUE), ids)
  expect_named(random, ids)
  expect_identical(colnames(random[[1]]), paste0("u_a[", levels(d$a), "]"))
  expect_identical(attr(random[[1]], "component"), "random/a")
  expect_identical(attr(scales[[1]], "component"), "scale/a")
  shares <- paste0("tau2_prop(", labels, ")")
  tab <- as.data.frame(summary_heterogeneity(f))
  expect_identical(unique(tab$component), c("a+g", ids))
  expect_identical(tab$parameter, c("tau_total", "tau2_total", shares, "tau", "tau2", "tau", "tau2"))
  expect_identical(as.data.frame(summary(f))$parameter, c("mu", paste0("tau(", labels, ")")))
  draws <- as.matrix(as_draws_matrix(f, include_auxiliary = TRUE))
  expect_true(all(shares %in% colnames(draws)))
  for (j in 1:2) {
    expect_equal(as.numeric(draws[,shares[j]]), (as.numeric(pooled[[j]])/.2)^2, tolerance=1e-6)
    expect_equal(as.numeric(scales[[j]][,1]), as.numeric(pooled[[j]]), tolerance=1e-6)
    for (selector in c(ids[j], legacy_ids[j], legacy_labels[j])) {
      expect_equal(ranef(f, component=selector), random[[j]])
      expect_equal(pooled_heterogeneity(f, component=selector), pooled[[j]])
      expect_equal(summary_heterogeneity(f, component=selector), summary_heterogeneity(f)[[ids[j]]])
    }
  }
  # Public parameter labels and original grouping aliases resolve to
  # the same variance coordinate in each posterior row.
  test <- function(name) hypothesis(f, paste0(name, " > .25"), conditional = FALSE,
                                    include_probabilities = TRUE)$posterior_prob_alt
  expect_equal(test("tau2_prop(component_1)"), test("tau2_prop(a)"))
  expect_equal(test("tau2_prop(component 1)"), test("tau2_prop(a)"))
  expect_equal(test("`tau2_prop(component 1)`"), mean(draws[,shares[1]] > .25))
  panel <- function(name, kind) prepare_plot(f, kind, name)$payload
  expect_equal(panel("tau(component 1)", "posterior"), panel("tau(a)", "posterior"))
  expect_equal(panel("tau2_prop(component_1)", "prior"), panel("tau2_prop(a)", "prior"))
  bma <- BMA.mv(yi=y, V=diag(.04,12), data=d, random=list(~1|a, ~1|g), measure="SMD",
    prior_heterogeneity=prior("point", list(.2)), sample=150L, chains=1L,
    adapt=500L, burnin=100L, seed=72L, parallel=FALSE, silent=TRUE, convergence_checks=NULL)
  expect_true(all(paste0("tau(", labels, ")") %in% as.data.frame(summary(bma))$parameter))
  expect_true(all(paste0("tau(", labels, ")_indicator") %in% colnames(as_draws_matrix(bma))))
  expect_identical(prepare_plot(bma, "models", "component 1: tau")$payload$labels, "tau(a)")
  scaled <- brma.mv(yi=y, V=diag(.04,12), data=d, random=list(~1|a, ~1|g), measure="SMD",
    scale=list("component 1"=~1, "component 2"=~1), sample=150L, chains=1L,
    adapt=500L, burnin=100L, seed=72L, parallel=FALSE, silent=TRUE, convergence_checks=NULL)
  expect_named(pooled_heterogeneity(scaled), ids)
  expect_equal(pooled_heterogeneity(scaled, component="a"),
               pooled_heterogeneity(scaled, component="component 1"))
  reversed <- fit(list(first=~1|g, ~1|a))
  expect_named(ranef(reversed), c("first","a"))
  expect_named(predict(reversed, type="terms.scale"), c("first","a"))
  expect_named(ranef(fit(list(~1|a)), simplify=FALSE), "a")
  expect_error(fit(list(~1|a, a=~1|g)), class="RoBMA_input_error")
})
