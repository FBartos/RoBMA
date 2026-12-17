test_that("retained random-slope selection fits cleanly and supports marglik and LOO", {
  skip_on_cran()
  set.seed(101L)
  d <- data.frame(
    yi = c(0.12, 0.35, -0.05, 0.28, 0.19, 0.42, 0.08, 0.31, 0.15, 0.22, -0.02, 0.38),
    vi = rep(c(0.04, 0.06, 0.05), 4L),
    x = rep(c(-1, 1), 6L),
    study = factor(rep(1:6, each = 2L)),
    obs = factor(1:12)
  )
  fit <- suppressWarnings(bselmodel.mv(
    yi = yi, V = vi, mods = ~ x,
    random = list(~ 1 + x | study, ~ 1 | obs),
    data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    chains = 2L, adapt = 150L, burnin = 150L, sample = 200L, seed = 1L, silent = TRUE
  ))
  expect_s3_class(fit, "brma")
  ml <- suppressWarnings(add_marglik(fit, repetitions = 1L, maxiter = 200L, silent = TRUE))
  expect_true(is.finite(BayesTools::logml(ml)))
  ll <- suppressWarnings(add_loo(fit))
  expect_true(is.finite(loo::loo(ll)$estimates["elpd_loo", "Estimate"]))
})

test_that("auto one-to-one random intercept blocks marginalize alongside mean_centered parents", {
  skip_on_cran()
  set.seed(202L)
  grp <- factor(rep(1:6, each = 4L))
  d <- data.frame(
    yi = rnorm(24L, rep(c(-0.3, 0.2, 0.5, -0.1, 0.4, 0.0), each = 4L), 0.25),
    vi = rep(0.04, 24L),
    x = seq(-1, 1, length.out = 24L),
    grp_study = grp,
    study = factor(seq_len(24L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, mods = ~ x,
    random = list(~ 1 | grp_study, ~ 1 | study),
    data = d, measure = "SMD",
    prior_heterogeneity = prior_random(
      grp_study = random_block(parameterization = "mean_centered")
    ),
    chains = 2L, adapt = 250L, burnin = 250L, sample = 400L, seed = 2L, silent = TRUE
  ))
  expect_identical(fit$analysis$random_backend$grp_study$mode, "mean_centered")
  expect_identical(fit$analysis$random_backend$study$mode, "marginal")
  s <- summary(fit)
  expect_true(all(c("tau_total", "tau2_prop(component 1)", "tau2_prop(component 2)") %in% rownames(s$estimates)))
  expect_equal(length(s$estimates_random), 0L)
  expect_lt(max(s$estimates[, "R_hat"], na.rm = TRUE), 1.1)
})

test_that("joint bias-location sampler mixes well across PET/PEESE and selection branches", {
  skip_on_cran()
  set.seed(305L)
  se <- seq(0.08, 0.35, length.out = 20L)
  d <- data.frame(y = rnorm(20L, 0.25 + 0.5 * se, sqrt(se^2 + 0.02)), se = se)
  fit <- suppressWarnings(RoBMA(
    yi = d$y, sei = d$se, measure = "SMD",
    chains = 2L, adapt = 250L, burnin = 250L, sample = 500L, seed = 1L, silent = TRUE
  ))
  s <- summary(fit)
  expect_lt(max(s$estimates[, "R_hat"], na.rm = TRUE), 1.05)
  expect_gt(min(s$estimates[, "ESS"], na.rm = TRUE), 200)
})

test_that("structured CS random blocks deduplicate identical covariance kernels", {
  set.seed(303L)
  d <- data.frame(
    yi = rnorm(18L, 0.2, 0.3),
    vi = rep(0.04, 18L),
    cluster = factor(rep(1:3, each = 6L)),
    id = factor(seq_len(18L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, random = ~ cs(id | cluster),
    data = d, measure = "SMD",
    chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 3L, silent = TRUE
  ))
  prog_lines <- strsplit(fit$analysis$fit$model$program, "\n", fixed = TRUE)[[1L]]
  expect_lte(sum(grepl("^\\s*kernelWeight\\[", prog_lines)), 2L)
})

test_that("indicator-basis US brma.mv preserves 5.0.0 default summary layout", {
  set.seed(404L)
  d <- data.frame(
    yi = rnorm(16L, rep(c(0.5, -0.5), 8L), 0.3),
    vi = rep(0.05, 16L),
    type = factor(rep(c("sens", "spec"), 8L)),
    id = factor(rep(1:8, each = 2L))
  )
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = vi, mods = ~ 0 + type,
    random = ~ us(0 + type | id),
    data = d, measure = "SMD",
    set_contrast_factor_predictors = c(type = "independent"),
    chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 4L, silent = TRUE
  ))
  s <- summary(fit)
  expect_true(all(c("tau_common", "tau2_mult(type[sens])", "tau2_mult(type[spec])", "rho(type[sens],type[spec])") %in% rownames(s$estimates)))
  expect_equal(length(s$estimates_random), 0L)
})

test_that("malformed pub_groups is rejected by the C selection entrypoint", {
  spec <- list(
    y = c(0.2, 0.3), se = c(0.1, 0.1), cuts = 1.96, reflected = 0,
    bin = c(1, 2), pub_groups = c(1, 2, 3), best = FALSE,
    ranks = matrix(c(1, 2), nrow = 1L), opt_base = c(0, 1, 1, 1e-4, 5e-3, 1, 0),
    branch = 1L, omega = matrix(c(1, 0.5), nrow = 1L),
    loc = matrix(c(0, 0), nrow = 1L), fixed = matrix(c(0.01, 0, 0, 0.01), nrow = 2L),
    kernels = list(), weights = matrix(0, nrow = 1L, ncol = 0L),
    roots = list(), root_index = integer(0)
  )
  expect_error(
    .Call(RoBMA:::C_rm_selection_eval_block, spec, FALSE, 1L),
    "publication group"
  )
})

test_that("parameter_ref parser and formatter handle qualified, nested, and factor labels", {
  r1 <- RoBMA:::.parse_parameter_ref("(mu) article: tau2_prop(pairing)")
  expect_true(r1$mu_prefix)
  expect_identical(r1$owner, "article")
  expect_identical(r1$key, "tau2_prop")
  expect_identical(r1$arg, "pairing")
  expect_identical(r1$family, "proportion")
  expect_identical(RoBMA:::.format_parameter_ref(r1, include_mu = TRUE), "(mu) article: tau2_prop(pairing)")

  r2 <- RoBMA:::.parse_parameter_ref("a:b: tau(x)", blocks = c("a", "a:b"))
  expect_identical(r2$owner, "a:b")
  expect_identical(r2$key, "tau")
  expect_identical(r2$arg, "x")

  r3 <- RoBMA:::.parse_parameter_ref("rho(a: b, c: d)")
  expect_null(r3$owner)
  expect_identical(r3$key, "rho")
  expect_identical(r3$arg, "a: b, c: d")
  expect_true(RoBMA:::.is_random_coordinate("rho(a: b, c: d)"))

  r4 <- RoBMA:::.parse_parameter_ref("foo[dif: a]")
  expect_null(r4$owner)
  expect_identical(r4$key, "foo[dif: a]")
  expect_false(RoBMA:::.is_random_coordinate("foo[dif: a]"))
})

test_that("scalar branch kind tagging assigns explicit tags and rejects conflicts", {
  p0 <- prior("point", list(0))
  p1 <- prior("normal", list(0, 1))
  b_fix <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p0, TRUE, 1))
  expect_identical(b_fix$kind, "fixed")

  b_dir <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p1, TRUE, 1))
  expect_identical(b_dir$kind, "direct")

  b_bad <- b_dir
  b_bad$exchange <- list(info = list(total = TRUE))
  b_bad$scale_shift <- list(prior = data.frame(mean = 0, sd = 1, probability = 1))
  expect_error(RoBMA:::.normalize_scalar_branch(b_bad), "Conflicting scalar branch modifiers")

  b_bad2 <- b_dir
  b_bad2$secondary <- list(id = "u", law = prior("beta", list(1, 1)), reverse = FALSE)
  expect_error(RoBMA:::.normalize_scalar_branch(b_bad2), "secondary split without a primary split")
})

test_that("drmmv_grouped cache distinguishes orthogonal matrices with identical corner entries", {
  skip_on_cran()
  # Construct two 4x4 orthogonal matrices sharing eigenvalues and [1], [GG/2], [GG] entries
  U0 <- diag(4)
  U1 <- diag(4)
  U1[2:3, 2:3] <- matrix(c(0, 1, -1, 0), 2, 2)
  U1 <- U1 %*% diag(c(1, 1, 1, 1))
  # Make U0 and U1 match at flat indices 1, 9 (GG/2 + 1), 16 while differing on inner entries
  U0 <- matrix(c(
    1, 0, 0, 0,
    0, 1, 0, 0,
    0, 0, 1, 0,
    0, 0, 0, 1
  ), 4, 4)
  theta <- pi / 4
  c_t <- cos(theta); s_t <- sin(theta)
  # Rotate rows/cols (2, 3): leaves [1,1]=1, [1,3]=0 (flat idx 9!), and [4,4]=1 identical
  U1 <- matrix(c(
    1,    0,    0, 0,
    0,  c_t,  s_t, 0,
    0, -s_t,  c_t, 0,
    0,    0,    0, 1
  ), 4, 4)
  expect_identical(U0[1L], U1[1L])
  expect_identical(U0[9L], U1[9L])
  expect_identical(U0[16L], U1[16L])
  lam <- c(1, 3, 0.2, 1)
  y <- c(0.1, 2.2, -1.8, 0.3)
  v <- rep(0.05, 4)
  R0 <- U0 %*% diag(lam) %*% t(U0)
  R1 <- U1 %*% diag(lam) %*% t(U1)
  ref_ll <- function(R) {
    S <- diag(v) + R
    as.numeric(-0.5 * (length(y) * log(2 * pi) + determinant(S, logarithm = TRUE)$modulus + crossprod(y, solve(S, y))))
  }
  p1_exact <- 1 / (1 + exp(ref_ll(R0) - ref_ll(R1)))
  prog <- "model {
    z ~ dbern(0.5)
    for (i in 1:4) {
      for (j in 1:4) {
        U[i, j] <- (1 - z) * U0[i, j] + z * U1[i, j]
      }
      mu[i] <- 0
    }
    y[1:4] ~ drmmv_grouped(mu[], v[], gid[], gid[], U[,], lam[], 0, 0, 0, 1)
  }"
  fit <- BayesTools::bt_run(
    program = prog,
    data = list(y = y, v = v, gid = 1:4, U0 = U0, U1 = U1, lam = lam),
    monitor = "z", chains = 2L, adapt = 200L, burnin = 200L, sample = 2000L,
    seed = 7L, modules = "RoBMA"
  )
  p1_hat <- mean(as.matrix(fit$chains)[, "z"])
  expect_lt(abs(p1_hat - p1_exact), 0.04)
  expect_gt(abs(p1_exact - 0.5), 0.2)
})

test_that("hierarchical nested multi-form summary, coef, draws, and hypothesis share exact ownership", {
  skip_on_cran()
  set.seed(505L)
  d <- data.frame(
    yi = rnorm(24L, 0.2, 0.4),
    vi = rep(0.04, 24L),
    study = factor(rep(1:6, each = 4L)),
    obs = factor(rep(1:2, 12L)),
    site = factor(rep(1:4, 6L))
  )
  for (named in c(TRUE, FALSE)) {
    rnd <- if (named) list(nested = ~ 1 | study / obs, site = ~ 1 | site) else list(~ 1 | study / obs, ~ 1 | site)
    fit <- suppressWarnings(brma.mv(
      yi = yi, V = vi, random = rnd, data = d, measure = "SMD",
      chains = 2L, adapt = 150L, burnin = 150L, sample = 250L, seed = 5L, silent = TRUE
    ))
    s <- summary(fit)
    cf <- coef(fit)
    dm <- posterior::as_draws_matrix(fit)
    all_rows <- rbind(s$estimates, s$estimates_random)
    top_nm <- if (named) "nested" else "component 1"
    leaf_nm <- if (named) "nested_study" else "study"
    expect_true(paste0("tau2_prop(", top_nm, ")") %in% rownames(s$estimates))
    expect_true(paste0(top_nm, ": tau_total") %in% rownames(s$estimates_random))
    expect_true(paste0(top_nm, ": tau2_prop(", leaf_nm, ")") %in% rownames(s$estimates_random))
    # Every summary random/allocation row must agree identically with coef(), posterior draws, and hypothesis()
    for (rn in setdiff(rownames(all_rows), "mu")) {
      expect_true(rn %in% colnames(dm), info = paste("missing draw col:", rn))
      expect_equal(unname(all_rows[rn, "Mean"]), mean(dm[, rn]), tolerance = 1e-10, info = rn)
      if (rn %in% names(cf)) {
        expect_equal(unname(cf[[rn]]), mean(dm[, rn]), tolerance = 1e-10, info = rn)
      }
      h <- hypothesis(fit, paste0(rn, " > 0.2"), include_probabilities = TRUE)
      expect_equal(unname(h$posterior_prob_alt), mean(dm[, rn] > 0.2), tolerance = 1e-10, info = rn)
      expect_s3_class(prepare_plot(fit, "posterior", rn), "RoBMA_plot_data")
    }
    # Parent share must strictly exceed individual leaf share
    if (named) {
      expect_gt(mean(dm[, "tau2_prop(nested)"]), mean(dm[, "tau2_prop(nested_study)"]) + 1e-6)
    }
  }

  # Cross-owner component name collisions must fail explicitly with RoBMA_input_error
  expect_error(
    brma.mv(yi = yi, V = vi,
            random = list(nested = ~ 1 | study / obs, nested_study = ~ 1 | site / obs),
            data = d, measure = "SMD", only_priors = TRUE, silent = TRUE),
    "collides", class = "RoBMA_input_error"
  )
  expect_error(
    brma.mv(yi = yi, V = vi,
            random = list(study = ~ 1 | site / obs, ~ 1 | study / obs),
            data = d, measure = "SMD", only_priors = TRUE, silent = TRUE),
    "collides", class = "RoBMA_input_error"
  )

  # Gated BMA.mv .random_display() matches .scalar_projection() on parent and local selectors
  fit_bma <- suppressWarnings(BMA.mv(
    yi = yi, V = vi, random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
    data = d, measure = "SMD",
    chains = 2L, adapt = 150L, burnin = 150L, sample = 250L, seed = 51L, silent = TRUE
  ))
  a_bma <- fit_bma$analysis
  tree_bma <- RoBMA:::.allocation_axis(a_bma)
  for (param in c("tau2_prop(nested)", "nested: tau_total", "nested: tau2_prop(nested_study)")) {
    disp <- RoBMA:::.random_display(a_bma, param, FALSE)
    tgt <- RoBMA:::.allocation_cases(a_bma, tree_bma, param)
    p_all <- RoBMA:::.scalar_projection(a_bma, tgt, conditional = FALSE)
    p_inc <- RoBMA:::.scalar_projection(a_bma, tgt, conditional = TRUE)
    expect_identical(as.logical(disp$included[, 1L]), as.logical(p_inc$event), info = param)
    expect_identical(as.logical(disp$atom[p_all$event, 1L]), as.logical(p_all$atom), info = param)
    expect_s3_class(prepare_plot(fit_bma, "posterior", param), "RoBMA_plot_data")
  }
})

test_that("joint branch-gate sampler targets exact analytic (branch, gate) cell probabilities", {
  skip_on_cran()
  set.seed(606L)
  y <- 0.5 * c(0.15, 0.35, -0.05, 0.55, 0.20, 0.45, 0.10, 0.60)
  se <- c(0.12, 0.16, 0.18, 0.22, 0.14, 0.20, 0.15, 0.25)
  sd_mu <- 0.5
  sd_pet <- 1.0
  sd_peese <- 2.0
  fit <- suppressWarnings(RoBMA(
    yi = y, sei = se, measure = "SMD",
    prior_effect = prior("normal", list(0, sd_mu)),
    prior_effect_null = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(0)),
    prior_heterogeneity_null = NULL,
    prior_bias = list(
      prior_PET("normal", list(0, sd_pet), truncation = list(0, Inf)),
      prior_PEESE("normal", list(0, sd_peese), truncation = list(0, Inf)),
      prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 1)))
    ),
    prior_bias_null = prior_none(),
    chains = 3L, adapt = 400L, burnin = 400L, sample = 2000L, seed = 6L, silent = TRUE
  ))
  # Analytic marginal likelihoods for all 8 (branch x gate) cells
  w <- 1 / se^2
  log_lik_gauss <- function(m) sum(stats::dnorm(y, m, se, log = TRUE))
  int_mu_only <- function(on) {
    if (!on) return(log_lik_gauss(0))
    prec <- sum(w) + 1 / sd_mu^2
    mu_hat <- sum(w * y) / prec
    0.5 * (log(1 / sd_mu^2) - log(prec)) + 0.5 * prec * mu_hat^2 - 0.5 * sum(w * y^2) - 0.5 * sum(log(2 * pi * se^2))
  }
  int_slope <- function(x_col, sd_b, on) {
    integrand <- function(b_vec) {
      vapply(b_vec, function(b) {
        r <- y - b * x_col
        ll_r <- if (!on) {
          sum(stats::dnorm(r, 0, se, log = TRUE))
        } else {
          prec <- sum(w) + 1 / sd_mu^2
          mu_hat <- sum(w * r) / prec
          0.5 * (log(1 / sd_mu^2) - log(prec)) + 0.5 * prec * mu_hat^2 - 0.5 * sum(w * r^2) - 0.5 * sum(log(2 * pi * se^2))
        }
        exp(ll_r + stats::dnorm(b, 0, sd_b, log = TRUE) + log(2))
      }, numeric(1))
    }
    log(stats::integrate(integrand, 0, 12 * sd_b, rel.tol = 1e-10, abs.tol = 0)$value)
  }
  a <- fit$analysis
  b_prior <- a$bias$prior
  b_kind <- a$bias$kind
  g_prior <- c(1 - a$model$inclusion[["intercept"]], a$model$inclusion[["intercept"]])
  ref_log <- matrix(NA_real_, length(b_kind), 2L)
  for (b in seq_along(b_kind)) {
    for (g in 0:1) {
      ml <- switch(b_kind[b],
        none = int_mu_only(g == 1L),
        selection = int_mu_only(g == 1L),
        PET = int_slope(se, sd_pet, g == 1L),
        PEESE = int_slope(se^2, sd_peese, g == 1L)
      )
      ref_log[b, g + 1L] <- log(b_prior[b]) + log(g_prior[g + 1L]) + ml
    }
  }
  ref_p <- exp(ref_log - max(ref_log))
  ref_p <- ref_p / sum(ref_p)
  expect_gt(min(ref_p), 0.04)
  br <- as.integer(a$draws[, "bias_indicator"])
  gt <- as.integer(a$events[, "intercept"])
  emp_p <- matrix(0, length(b_kind), 2L)
  mcse <- matrix(0, length(b_kind), 2L)
  for (b in seq_along(b_kind)) {
    for (g in 0:1) {
      ind <- as.numeric(br == b & gt == g)
      emp_p[b, g + 1L] <- mean(ind)
      mcse[b, g + 1L] <- BayesTools::bt_mean_mcse(ind, a$chain)
    }
  }
  expect_true("RoBMA::IndependentBiasJoint" %in% names(fit$analysis$fit$execution$samplers))
  expect_true(all(abs(emp_p - ref_p) < pmax(4 * mcse, 0.01)))
})

test_that("ordinate plan merging recodes noncanonical strata and native selection rejects invalid mode/sign", {
  x <- stats::qnorm((seq_len(20L) - 0.5) / 20L)
  g <- cbind(rep(0, 20L), rep(1, 20L))
  pa <- BayesTools::bt_ordinate_plan(x = x, gaussian = g, stratum = rep(c("a", "b"), each = 10L))
  pb <- BayesTools::bt_ordinate_plan(x = x, gaussian = g, stratum = rep(c(0L, 1L), each = 10L))
  merged <- RoBMA:::.merge_ordinate_plans(pa, seq_len(20L), pb, 21:40, 40L)
  expect_identical(sort(unique(merged$stratum)), 1:4)
  expect_identical(as.integer(table(merged$stratum)), rep(10L, 4L))

  y_sel <- c(0.25, 0.10)
  par_ok <- list(
    c(0, 0),
    as.numeric(diag(c(0.01, 0.01))),
    c(0.1, 0.1),
    1.96,
    c(1, 0.5),
    c(1, 2),
    c(1, 2),
    c(1, 0, 32, 1024, 8, 1e-4, 0),
    0
  )
  ll_ok <- .Call(RoBMA:::C_rm_selection, y_sel, par_ok, FALSE)
  expect_true(is.numeric(ll_ok) && length(ll_ok) == 1L && is.finite(ll_ok))

  par_bad_mode <- par_ok
  par_bad_mode[[8L]][2L] <- 1.5
  expect_error(.Call(RoBMA:::C_rm_selection, y_sel, par_bad_mode, FALSE), "Invalid selection inputs")

  par_bad_sign0 <- par_ok
  par_bad_sign0[[8L]][1L] <- 0
  expect_error(.Call(RoBMA:::C_rm_selection, y_sel, par_bad_sign0, FALSE), "Invalid selection inputs")

  par_bad_sign15 <- par_ok
  par_bad_sign15[[8L]][1L] <- 1.5
  expect_error(.Call(RoBMA:::C_rm_selection, y_sel, par_bad_sign15, FALSE), "Invalid selection inputs")
})
