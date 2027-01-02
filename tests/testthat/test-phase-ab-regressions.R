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
  expect_true(all(c("tau(grp_study)", "tau(study)") %in% rownames(s$estimates)))
  expect_true(all(c("tau_total", "tau2_prop(grp_study)", "tau2_prop(study)") %in% rownames(summary_heterogeneity(fit)$tables[[1L]])))
  expect_null(s$estimates_random)
  expect_lt(max(s$estimates[, "R_hat"], na.rm = TRUE), 1.1)
})

test_that("joint bias-location sampler mixes well across PET/PEESE and selection branches", {
  skip_on_cran()
  set.seed(305L)
  se <- seq(0.08, 0.35, length.out = 20L)
  d <- data.frame(y = rnorm(20L, 0.25 + 0.5 * se, sqrt(se^2 + 0.02)), se = se)
  fit <- suppressWarnings(RoBMA(
    yi = d$y, sei = d$se, measure = "SMD",
    chains = 2L, adapt = 250L, burnin = 250L, sample = 2000L, seed = 1L, silent = TRUE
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

test_that("the summary of an unstructured factor has the SD of each level and their correlation", {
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
  expect_identical(tail(rownames(s$estimates), 3L), c("tau(type[sens])", "tau(type[spec])", "rho(type[sens],type[spec])"))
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
  expect_true(RoBMA:::.random_coordinate("rho(a: b, c: d)", list()))

  r4 <- RoBMA:::.parse_parameter_ref("foo[dif: a]")
  expect_null(r4$owner)
  expect_identical(r4$key, "foo[dif: a]")
  expect_false(RoBMA:::.random_coordinate("foo[dif: a]", list()))
})

test_that("scalar branch kind tagging assigns explicit tags and rejects conflicts", {
  p0 <- prior("point", list(0))
  p1 <- prior("normal", list(0, 1))
  b_fix <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p0, TRUE, 1))
  expect_identical(b_fix$kind, "fixed")

  b_dir <- RoBMA:::.normalize_scalar_branch(RoBMA:::.scalar_case("x", p1, TRUE, 1))
  expect_identical(b_dir$kind, "direct")

  b_bad <- b_dir
  b_bad$projected <- list(info = list(total = TRUE))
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
    dm <- posterior::as_draws_matrix(fit, include_auxiliary = TRUE)
    all_rows <- s$estimates
    top_nm <- if (named) "nested" else "study/obs"
    leaf_nm <- "study"
    shares <- c(paste0("tau2_prop(", top_nm, ")"), paste0(top_nm, ": tau_total"), paste0(top_nm, ": tau2_prop(", leaf_nm, ")"))
    expect_false(any(shares %in% rownames(s$estimates)))
    expect_length(rownames(all_rows), 4L)
    for (rn in shares) {
      h <- hypothesis(fit, paste0(rn, " > 0.2"), include_probabilities = TRUE)
      expect_equal(unname(h$posterior_prob_alt), mean(dm[, rn] > 0.2), tolerance = 1e-10, info = rn)
      expect_s3_class(prepare_plot(fit, "posterior", rn), "RoBMA_plot_data")
    }
    # Every random row of summary() must agree identically with coef(), posterior draws, and hypothesis()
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
      expect_gt(mean(dm[, "tau2_prop(nested)"]), mean(dm[, "tau2_prop(nested: study)"]) + 1e-6)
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

test_that("fixed-effects correlated-V brma.mv and bPET.mv support log_lik, marglik, and LOO (J == 0)", {
  skip_on_cran()
  set.seed(811L)
  V <- matrix(c(0.05, 0.02, 0, 0,
                0.02, 0.06, 0, 0,
                0, 0, 0.04, 0.015,
                0, 0, 0.015, 0.05), 4L, 4L)
  d <- data.frame(yi = c(0.15, 0.25, -0.10, 0.05))
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = V, measure = "SMD", data = d,
    chains = 2L, adapt = 150L, burnin = 150L, sample = 200L, seed = 1L, silent = TRUE
  ))
  ll <- log_lik(fit)
  expect_true(is.matrix(ll) && all(is.finite(ll)))
  ml <- suppressWarnings(add_marglik(fit, repetitions = 1L, maxiter = 100L, silent = TRUE))
  expect_true(is.finite(BayesTools::logml(ml)))
  fl <- suppressWarnings(add_loo(fit))
  expect_true(is.finite(loo::loo(fl)$estimates["elpd_loo", "Estimate"]))

  fit_pet <- suppressWarnings(bPET.mv(
    yi = yi, V = V, measure = "SMD", data = d,
    chains = 2L, adapt = 150L, burnin = 150L, sample = 200L, seed = 2L, silent = TRUE
  ))
  expect_true(all(is.finite(log_lik(fit_pet))))
  expect_true(is.finite(loo::loo(suppressWarnings(add_loo(fit_pet)))$estimates["elpd_loo", "Estimate"]))
})

test_that("C++20 post-fit kernels match exact R references across mv, selection, quantile, and z-slice paths", {
  set.seed(812L)
  # 1. rm_mv_block_score vs dense solve(M, rhs) for k = 1, 2, 4
  N <- 4L; n <- 6L
  V <- diag(c(0.04, 0.05, 0.06, 0.04)) + 0.01
  K1 <- matrix(1, N, N)
  K2 <- diag(N)
  w <- cbind(rep(0.4, n), rep(0.6, n))
  tau <- matrix(seq(0.1, 0.35, length.out = n), n, N)
  res <- matrix(rnorm(n * N), n, N)
  for (rows in list(1L, 1:2, 1:4)) {
    got <- .Call(RoBMA:::C_rm_mv_block_score, res[, rows, drop = FALSE], V, list(K1, K2), w, tau, NULL, rows)
    ref <- matrix(0, n, length(rows))
    for (i in seq_len(n)) {
      M <- V[rows, rows, drop = FALSE] + (tau[i, 1L]^2) * (w[i, 1L] * K1[rows, rows] + w[i, 2L] * K2[rows, rows])
      ref[i, ] <- solve(M, res[i, rows])
    }
    expect_equal(got, ref, tolerance = 1e-12)
  }

  # 2. rm_normal_selection_loglik & rm_normal_selection_cond_loglik (modes 0-3, 3PSM & 4PSM)
  y <- c(0.15, -0.05, 0.32, 0.08, 0.45)
  se <- c(0.12, 0.18, 0.10, 0.22, 0.15)
  n_d <- 12L
  base_loc <- matrix(rnorm(n_d * 5L, 0.1, 0.1), n_d, 5L)
  base_wit <- matrix(runif(n_d * 5L, 0.05, 0.3), n_d, 5L)
  shift_m <- matrix(rnorm(n_d * 5L, 0.5, 0.2), n_d, 5L)
  z_cuts <- c(Inf, 1.96, 1.2815515655446, -Inf)
  exempt <- c(FALSE, TRUE, FALSE, FALSE, FALSE)
  reg <- c(2L, 1L, 1L, 3L, 1L)
  omega <- cbind(1, runif(n_d, 0.4, 0.9), runif(n_d, 0.1, 0.4))
  obs_w <- c(1, 0.5, 1, 1.2, 0.8)
  idx <- rep(seq_len(n_d), times = 3L)
  del <- seq(-0.4, 0.4, length.out = length(idx))

  # Mode 0: location shift
  loc_exp <- base_loc[idx, , drop = FALSE] + del * shift_m[idx, , drop = FALSE]
  ll_mat <- .Call(RoBMA:::C_rm_normal_selection_loglik, y, se, loc_exp, base_wit[idx, , drop = FALSE],
                  z_cuts, 1.0, exempt, reg, omega[idx, , drop = FALSE], obs_w)
  ll_cond <- .Call(RoBMA:::C_rm_normal_selection_cond_loglik, y, se, base_loc, base_wit,
                   idx, del, shift_m, 0L, z_cuts, 1.0, exempt, reg, omega, obs_w)
  expect_equal(ll_cond, rowSums(ll_mat), tolerance = 1e-12)

  # Mode 1: constant within replacement
  tau_new <- seq(0.05, 0.4, length.out = length(idx))
  ll_mat1 <- .Call(RoBMA:::C_rm_normal_selection_loglik, y, se, base_loc[idx, , drop = FALSE],
                   matrix(tau_new, length(idx), 5L), z_cuts, 1.0, exempt, reg, omega[idx, , drop = FALSE], obs_w)
  ll_cond1 <- .Call(RoBMA:::C_rm_normal_selection_cond_loglik, y, se, base_loc, base_wit,
                    idx, tau_new, NULL, 1L, z_cuts, 1.0, exempt, reg, omega, obs_w)
  expect_equal(ll_cond1, rowSums(ll_mat1), tolerance = 1e-12)

  # Mode 2: proportional within scaling
  mult <- seq(0.5, 1.5, length.out = length(idx))
  ll_mat2 <- .Call(RoBMA:::C_rm_normal_selection_loglik, y, se, base_loc[idx, , drop = FALSE],
                   base_wit[idx, , drop = FALSE] * mult, z_cuts, 1.0, exempt, reg, omega[idx, , drop = FALSE], obs_w)
  ll_cond2 <- .Call(RoBMA:::C_rm_normal_selection_cond_loglik, y, se, base_loc, base_wit,
                    idx, mult, NULL, 2L, z_cuts, 1.0, exempt, reg, omega, obs_w)
  expect_equal(ll_cond2, rowSums(ll_mat2), tolerance = 1e-12)

  # Mode 3: exponential scale regression shift
  ll_mat3 <- .Call(RoBMA:::C_rm_normal_selection_loglik, y, se, base_loc[idx, , drop = FALSE],
                   base_wit[idx, , drop = FALSE] * exp(del * shift_m[idx, , drop = FALSE]),
                   z_cuts, 1.0, exempt, reg, omega[idx, , drop = FALSE], obs_w)
  ll_cond3 <- .Call(RoBMA:::C_rm_normal_selection_cond_loglik, y, se, base_loc, base_wit,
                    idx, del, shift_m, 3L, z_cuts, 1.0, exempt, reg, omega, obs_w)
  expect_equal(ll_cond3, rowSums(ll_mat3), tolerance = 1e-12)

  # Verify against pure R .selection_parts + dnorm
  fake_a <- list(y = y, se = se, bias = list(z = z_cuts, sign = 1, exempt = exempt, region = reg, cuts = c(0, 0.025, 0.1, 1)))
  draws_fake <- omega
  colnames(draws_fake) <- sprintf("omega[%d]", 1:3)
  sd_tot <- sqrt(sweep(base_wit^2, 2L, se^2, "+"))
  ref_ll <- matrix(stats::dnorm(rep(y, each = n_d), base_loc, sd_tot, log = TRUE), n_d, 5L) +
    RoBMA:::.selection_parts(fake_a, draws_fake, base_loc, sd_tot)
  ref_ll <- sweep(ref_ll, 2L, obs_w, "*")
  got_ll <- .Call(RoBMA:::C_rm_normal_selection_loglik, y, se, base_loc, base_wit,
                  z_cuts, 1.0, exempt, reg, omega, obs_w)
  expect_equal(got_ll, ref_ll, tolerance = 1e-12)

  # 3. rm_z_slices vs R loop
  grid <- seq(-3, 3, length.out = 15L)
  mu_z <- matrix(rnorm(8L * 4L), 8L, 4L)
  sd_z <- matrix(runif(8L * 4L, 0.5, 1.5), 8L, 4L)
  inv_z <- matrix(runif(8L * 4L, 0.8, 1.2), 8L, 4L)
  w_g <- matrix(runif(8L * 15L, 0.2, 1.0), 8L, 15L)
  got_zs <- .Call(RoBMA:::C_rm_z_slices, grid, mu_z, sd_z, inv_z, w_g, c(1L, 3L))
  ref_zs <- matrix(0, 8L, 15L)
  for (s in 1:4) {
    mult_s <- if (s %in% c(1L, 3L)) w_g else 1
    for (j in 1:15) {
      ref_zs[, j] <- ref_zs[, j] + stats::dnorm(grid[j], mu_z[, s], sd_z[, s]) * inv_z[, s] *
        (if (is.matrix(mult_s)) mult_s[, j] else 1)
    }
  }
  expect_equal(got_zs, ref_zs / 4, tolerance = 1e-13)
})

test_that("rank-one GLS geometry matches dense GLS geometry and nested projection matches single vs multi-thread", {
  set.seed(813L)
  # Rank-one V = D + c^2 1 1'
  k <- 6L
  V_r1 <- diag(c(0.04, 0.05, 0.06, 0.04, 0.07, 0.05)) + 0.02
  d <- data.frame(yi = c(0.1, 0.25, -0.05, 0.30, 0.18, 0.12), x = seq(-1, 1, length.out = k))
  fit <- suppressWarnings(brma.mv(
    yi = yi, V = V_r1, mods = ~ x, measure = "SMD", data = d,
    chains = 2L, adapt = 100L, burnin = 100L, sample = 100L, seed = 3L, silent = TRUE
  ))
  a_r1 <- fit$analysis
  a_dense <- as.list.environment(a_r1, all.names = TRUE)
  a_dense$mv$rank_one <- NULL
  rows_gls <- seq_len(nrow(a_r1$draws))
  g_r1_m <- RoBMA:::.gls_geometry(a_r1, rows_gls, residuals = TRUE, depth = "marginal")
  g_dn_m <- RoBMA:::.gls_geometry(a_dense, rows_gls, residuals = TRUE, depth = "marginal")
  expect_equal(g_r1_m, g_dn_m, tolerance = 1e-11)
  g_r1_e <- RoBMA:::.gls_geometry(a_r1, rows_gls, residuals = TRUE, depth = "estimate")
  g_dn_e <- RoBMA:::.gls_geometry(a_dense, rows_gls, residuals = TRUE, depth = "estimate")
  expect_equal(g_r1_e, g_dn_e, tolerance = 1e-11)

  # 2-level nested selection projection: single-thread vs 2-thread batch exact agreement + density integrates to n
  se <- c(0.30, 0.28, 0.32, 0.25, 0.29, 0.31)
  corr <- matrix(0.5, 6L, 6L)
  corr[1:3, 1:3] <- 0.7
  corr[4:6, 4:6] <- 0.7
  diag(corr) <- 1.0
  I_nest <- outer(se, se) * corr + diag(0.12, 6L)
  H_nest <- matrix(0.02, 6L, 6L)
  par_nest <- list(
    rep(0.15, 6L),
    as.numeric(I_nest),
    se,
    1.96,
    c(1, 0.4),
    c(1, 2),
    rep(1, 6L),
    c(1, 0, 512, 8192, 8, 5e-3, 1),
    0
  )
  z <- seq(-8, 8, length.out = 201L)
  side <- integer(length(z))
  p_one <- .Call(RoBMA:::C_rm_projection, par_nest, H_nest, z, side)
  expect_true(is.numeric(p_one) && length(p_one) == length(z) && all(is.finite(p_one)) && all(p_one >= 0))
  # Trapezoid integral of sum of n=6 normalized marginal z-densities equals 6
  dz <- z[2L] - z[1L]
  area <- sum(0.5 * (p_one[-1L] + p_one[-length(p_one)]) * dz)
  expect_equal(area, 6.0, tolerance = 0.02)

  tasks <- list(list(par_nest, H_nest), list(par_nest, H_nest), list(par_nest, H_nest))
  b1 <- .Call(RoBMA:::C_rm_projection_batch, tasks, z, side, 1L)
  b2 <- .Call(RoBMA:::C_rm_projection_batch, tasks, z, side, 2L)
  expect_equal(b1[, 1L], p_one, tolerance = 1e-14)
  expect_equal(b1, b2, tolerance = 1e-14)

  # Recycled plot aesthetics on multi-series factor curves
  df3 <- data.frame(yi = c(0.1, 0.2, 0.3, 0.0, 0.15, 0.25), sei = rep(0.2, 6L),
                    grp = factor(rep(c("a", "b", "c"), 2L)))
  fit3 <- suppressWarnings(brma(
    yi = yi, sei = sei, mods = ~ grp, data = df3, measure = "SMD",
    prior_heterogeneity = prior("point", list(0)),
    chains = 1L, adapt = 80L, burnin = 80L, sample = 80L, seed = 11L, silent = TRUE
  ))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(fit3, parameter = "grp", col = c("green", "blue"), lty = c(1, 2)))
})

test_that("C_rm_mv_gaussian_normal_eq matches dense R Cholesky and nested publication RNG matches exact moments", {
  set.seed(821L)
  # 1. C_rm_mv_gaussian_normal_eq vs dense forwardsolve(t(chol(M)), cbind(theta, resid))
  part <- list(1:3, 4L, 5:8)
  N <- 8L
  n_d <- 10L
  V <- matrix(0, N, N)
  K1 <- matrix(0, N, N)
  K2 <- diag(N)
  for (blk in part) {
    k <- length(blk)
    A <- matrix(rnorm(k * k), k, k)
    V[blk, blk] <- crossprod(A) / k + diag(0.1, k)
    K1[blk, blk] <- 1
  }
  theta <- matrix(rnorm(n_d * N), n_d, N)
  resid <- matrix(rnorm(n_d * N), n_d, N)
  w <- cbind(runif(n_d, 0.2, 0.8), runif(n_d, 0.2, 0.8))
  tau <- matrix(runif(n_d * N, 0.1, 0.5), n_d, N)

  got <- .Call(RoBMA:::C_rm_mv_gaussian_normal_eq, theta, resid, V, list(K1, K2), w, tau, NULL, part)
  ref <- matrix(0, n_d, 2L)
  for (i in seq_len(n_d)) {
    G <- (tcrossprod(tau[i, ]) * (w[i, 1L] * K1 + w[i, 2L] * K2))
    wh <- forwardsolve(t(chol(V + G)), cbind(theta[i, ], resid[i, ]))
    ref[i, 1L] <- sum(wh[, 1L]^2)
    ref[i, 2L] <- sum(wh[, 1L] * wh[, 2L])
  }
  expect_equal(got, ref, tolerance = 1e-12)

  # Fixed-effects (J == 0) path
  got0 <- .Call(RoBMA:::C_rm_mv_gaussian_normal_eq, theta, resid, V, list(), NULL, NULL, NULL, part)
  ref0 <- matrix(0, n_d, 2L)
  L0 <- t(chol(V))
  for (i in seq_len(n_d)) {
    wh <- forwardsolve(L0, cbind(theta[i, ], resid[i, ]))
    ref0[i, 1L] <- sum(wh[, 1L]^2)
    ref0[i, 2L] <- sum(wh[, 1L] * wh[, 2L])
  }
  expect_equal(got0, ref0, tolerance = 1e-12)

  # 2. .publication_nested detection + .publication_tilt_nested exactness vs rejection benchmark
  se_n <- c(0.25, 0.30, 0.28, 0.32, 0.26, 0.29)
  corr <- matrix(0.5, 6L, 6L)
  corr[1:3, 1:3] <- 0.7
  corr[4:6, 4:6] <- 0.7
  diag(corr) <- 1.0
  M_n <- outer(se_n, se_n) * corr + diag(0.08, 6L)
  plan_n <- RoBMA:::.publication_nested(M_n, se_n)
  expect_false(is.null(plan_n))
  expect_equal(length(plan_n$groups), 2L)

  mu_n <- rep(0.15, 6L)
  b_n <- list(z = c(Inf, stats::qnorm(0.975), -Inf), sign = 1)
  w_n <- c(1, 0.4)
  elig_n <- rep(TRUE, 6L)
  # Draw 1500 samples from .publication_tilt_nested and verify against brute-force Gaussian rejection
  draws_nest <- t(replicate(1500L, RoBMA:::.publication_tilt_nested(mu_n, plan_n, se_n, b_n, w_n, elig_n, 4096L)))
  expect_true(all(is.finite(draws_nest)))
  L_n <- t(chol(M_n))
  Z_raw <- matrix(stats::rnorm(6L * 30000L), 6L, 30000L)
  Y_raw <- mu_n + L_n %*% Z_raw
  sig_cnt <- colSums(Y_raw > stats::qnorm(0.975) * se_n)
  wt_raw <- w_n[2L]^(6L - sig_cnt)
  wt_raw <- wt_raw / sum(wt_raw)
  ref_mean <- as.numeric(Y_raw %*% wt_raw)
  expect_equal(colMeans(draws_nest), ref_mean, tolerance = 0.04)

  # Also test non-monotone weights on 2-level nested covariance
  b_nm <- list(z = c(Inf, 1.96, 0.5, -Inf), sign = 1)
  w_nm <- c(0.5, 1.0, 0.3)
  y_nm <- RoBMA:::.publication_tilt_nested(mu_n, plan_n, se_n, b_nm, w_nm, elig_n, 4096L)
  expect_length(y_nm, 6L)
  expect_true(all(is.finite(y_nm)))

  # 3. C_rm_selected_joint_rng_block batched C++ matches exact moments for 2-level nested and 1-factor
  n_rep <- 1500L
  cov_list <- rep(list(M_n), n_rep)
  mu_mat <- matrix(rep(mu_n, each = n_rep), n_rep, 6L)
  w_mat <- matrix(rep(w_n, each = n_rep), n_rep, 2L)
  res_cpp <- .Call(
    RoBMA:::C_rm_selected_joint_rng_block,
    mu_mat, cov_list, seq_len(n_rep), seq_len(6L), se_n, b_n$z, 1.0, w_mat, elig_n, 4096.0
  )
  expect_true(all(res_cpp$handled))
  expect_equal(colMeans(res_cpp$out), ref_mean, tolerance = 0.04)

  # Singular matrices at multiple scales are gracefully left unhandled for R fallback
  for (sc_val in c(0.1, 0.04)) {
    M_sing <- matrix(sc_val, 6L, 6L)
    res_sing <- .Call(
      RoBMA:::C_rm_selected_joint_rng_block,
      mu_mat[1:2, , drop = FALSE], list(M_sing, M_sing), 1:2, seq_len(6L), se_n, b_n$z, 1.0,
      w_mat[1:2, , drop = FALSE], elig_n, 4096.0
    )
    expect_false(any(res_sing$handled), info = paste("scale =", sc_val))
    expect_null(RoBMA:::.publication_factor(M_sing), info = paste("R factor scale =", sc_val))
  }

  # 3b. Nested RNG with 1 eligible outcome + exempt siblings preserves shared group dependence
  set.seed(901L)
  se_ex <- rep(0.2, 4L)
  R_ex <- matrix(0.20, 4L, 4L)
  R_ex[1:2, 1:2] <- 0.75
  R_ex[3:4, 3:4] <- 0.75
  diag(R_ex) <- 1.0
  M_ex <- outer(se_ex, se_ex) * R_ex
  elig_ex <- c(TRUE, FALSE, FALSE, FALSE)
  b_ex <- list(z = c(Inf, stats::qnorm(0.975), -Inf), sign = 1)
  w_ex <- c(1, 0.05)
  # Analytic E[Y_1] under 1-sided selection on N(0, 0.2^2), and E[Y_2 | Y_1] = 0.75 * Y_1
  z_cut <- stats::qnorm(0.975)
  p_hi <- stats::pnorm(z_cut, lower.tail = FALSE)
  p_lo <- 1 - p_hi
  e_z_hi <- stats::dnorm(z_cut) / p_hi
  e_z_lo <- -stats::dnorm(z_cut) / p_lo
  w_hi <- w_ex[1L] * p_hi
  w_lo <- w_ex[2L] * p_lo
  ey1_exact <- 0.2 * (w_hi * e_z_hi + w_lo * e_z_lo) / (w_hi + w_lo)
  ey2_exact <- 0.75 * ey1_exact
  ey3_exact <- 0.20 * ey1_exact

  n_ex <- 6000L
  mu_ex <- matrix(0, n_ex, 4L)
  w_ex_mat <- matrix(rep(w_ex, each = n_ex), n_ex, 2L)
  res_ex <- .Call(
    RoBMA:::C_rm_selected_joint_rng_block,
    mu_ex, rep(list(M_ex), n_ex), seq_len(n_ex), seq_len(4L), se_ex, b_ex$z, 1.0,
    w_ex_mat, elig_ex, 4096.0
  )
  expect_true(all(res_ex$handled))
  expect_lt(max(abs(colMeans(res_ex$out) - c(ey1_exact, ey2_exact, ey3_exact, ey3_exact))), 0.015)

  plan_ex <- RoBMA:::.publication_nested(M_ex, se_ex)
  r_ex <- t(replicate(1500L, RoBMA:::.publication_tilt_nested(rep(0, 4L), plan_ex, se_ex, b_ex, w_ex, elig_ex, 4096L)))
  expect_lt(max(abs(colMeans(r_ex) - c(ey1_exact, ey2_exact, ey3_exact, ey3_exact))), 0.025)

  # Entirely exempt nested block draws exact N(0, M_ex)
  res_all_ex <- .Call(
    RoBMA:::C_rm_selected_joint_rng_block,
    mu_ex[1:200, , drop = FALSE], rep(list(M_ex), 200L), seq_len(200L), seq_len(4L), se_ex, b_ex$z, 1.0,
    w_ex_mat[1:200, , drop = FALSE], rep(FALSE, 4L), 4096.0
  )
  expect_true(all(res_all_ex$handled))
  expect_true(all(is.finite(res_all_ex$out)))

  # 3c. Rare publication event projection must not erase density curve via CenterTable cutoff
  se_rare <- rep(0.1, 4L)
  M_rare <- outer(se_rare, se_rare) * R_ex
  z_grid <- c(1.65, 1.70, 1.80, 2.00)
  z_cut5 <- stats::qnorm(0.95)
  args_rare <- lapply(list(
    rep(-0.65, 4L), as.numeric(M_rare), se_rare, z_cut5,
    c(1, 0), c(1, 2), c(1, 0, 0, 0),
    c(1, 0, 512, 8192, 8, 1e-4, 1), 0
  ), as.numeric)
  proj_rare <- .Call(RoBMA:::C_rm_projection, args_rare, matrix(0, 4L, 4L),
                     as.numeric(z_grid), rep(1L, length(z_grid)))
  # Either native projection resolves accurately OR returns NULL for exact fallback (never all zeros!)
  if (is.null(proj_rare)) {
    ctrl_r <- set_selection_likelihood_control()
    proj_rare <- numeric(length(z_grid))
    for (j in 1:4) {
      proj_rare <- proj_rare + RoBMA:::.project_event(
        args_rare, matrix(0, 4L, 4L), M_rare, j, z_grid, rep(1L, length(z_grid)), ctrl_r
      )
    }
  }
  expect_true(all(is.finite(proj_rare)))
  # Analytic: eligible item truncated N(-6.5, 1 | Z > z_cut5) + 3 exempt conditional siblings
  z_star <- z_cut5 - (-6.5)
  lp_trunc <- stats::pnorm(z_star, lower.tail = FALSE, log.p = TRUE)
  d_elig <- exp(stats::dnorm(z_grid, -6.5, 1, log = TRUE) - lp_trunc)
  sib_d <- function(z, rho) {
    cond_z <- (z_cut5 - (-6.5 + rho * (z - (-6.5)))) / sqrt(1 - rho^2)
    exp(stats::dnorm(z, -6.5, 1, log = TRUE) +
          stats::pnorm(cond_z, lower.tail = FALSE, log.p = TRUE) - lp_trunc)
  }
  analytic_rare <- d_elig + sib_d(z_grid, 0.75) + 2 * sib_d(z_grid, 0.20)
  expect_equal(as.numeric(proj_rare), analytic_rare, tolerance = 1e-3)

  # 3d. Predictive quantile solvers preserve exact tail-balanced median and leftmost flat crossing
  mu_sep <- matrix(c(rep(0, 50L), rep(1, 50L)), 100L, 1L)
  tau_sep <- matrix(rep(0.02, 100L), 100L, 1L)
  q_sep <- .Call(RoBMA:::C_rm_mixture_intervals, mu_sep, tau_sep, 0.5)
  expect_equal(as.numeric(q_sep), 0.5, tolerance = 1e-8)

  # Asymmetric separated clusters & point-mass+Gaussian median (Fable R2 P2 #2 / Astra R2 P1 #2)
  q_pt <- .Call(RoBMA:::C_rm_mixture_intervals, mu_sep, matrix(c(rep(0, 50L), rep(0.02, 50L)), 100L, 1L), 0.5)
  expect_equal(as.numeric(q_pt), 0, tolerance = 1e-8)
  mu_3c <- matrix(c(rep(-5, 20L), rep(0, 50L), rep(7, 30L)), 100L, 1L)
  tau_3c <- matrix(rep(0.01, 100L), 100L, 1L)
  q_3c <- .Call(RoBMA:::C_rm_mixture_intervals, mu_3c, tau_3c, c(0.7, 0.9))
  expect_lt(abs(q_3c[1L] - 3.5), 0.01)
  expect_lt(q_3c[1L], q_3c[2L])
  mu_as <- matrix(c(rep(0, 25L), rep(5, 975L)), 1000L, 1L)
  tau_as <- matrix(rep(0.05, 1000L), 1000L, 1L)
  q_as <- .Call(RoBMA:::C_rm_mixture_intervals, mu_as, tau_as, 0.025)
  expect_lt(abs(as.numeric(q_as) - 2.498169), 0.01)

  # Symmetric two-sided zero-weight central interval: leftmost generalized inverse is -qnorm(0.975)*se
  # across both exact and floating-point normalized mixtures (Astra R2 P1 #3).
  se_f <- 0.2
  tau_f <- 0.1
  sd_f <- sqrt(se_f^2 + tau_f^2)
  cut_f <- stats::qnorm(0.975) * se_f
  lims_f <- c(-Inf, -cut_f, cut_f, Inf)
  p_tail <- stats::pnorm(-cut_f, 0, sd_f)
  adj_f <- matrix(c(0.5 / p_tail, 0, 0.5 / p_tail), 1L, 3L)
  pref_f <- c(0, 0.5, 0.5, 1)
  q_flat <- .Call(RoBMA:::C_rm_selected_mixture_quantiles, 0.5, 0, sd_f, adj_f, lims_f, pref_f,
                  numeric(0), numeric(0), -5, 5)
  expect_equal(as.numeric(q_flat), -cut_f, tolerance = 1e-6)

  # Symmetric positive-weight separated selected mixture: unique median is 0 at every SE
  mu_sym <- c(rep(-0.5, 50L), rep(0.5, 50L))
  sd_sym <- rep(0.02, 100L)
  w_sym <- matrix(rep(c(1, 0.5, 1), each = 100L), 100L, 3L)
  for (se_s in c(0.0, 0.010101, 0.020202, 0.040404)) {
    q_s <- RoBMA:::.chart_quantile(0.5, mu_sym, sd_sym, se_s, rep(0.01, 100L), w_sym,
                                   c(-stats::qnorm(0.975), stats::qnorm(0.975)), se_s)
    expect_lt(abs(q_s), 1e-6)
  }
  # Symmetric zero-weight plateau via .chart_quantile across floating-point draws
  q_z50 <- RoBMA:::.chart_quantile(0.5, rep(0, 50L), rep(0.1, 50L), 0.0262626263, rep(1 / 50, 50L),
                                   matrix(rep(c(1, 0, 1), each = 50L), 50L, 3L),
                                   c(-stats::qnorm(0.975), stats::qnorm(0.975)), 0.0262626263)
  expect_equal(q_z50, -stats::qnorm(0.975) * 0.0262626263, tolerance = 1e-6)

  # Extreme selected tail beyond 10 SDs preserves full conditional mass (Astra R3 P1 #2)
  q_hi10 <- RoBMA:::.chart_quantile(c(0.025, 0.5, 0.975), 0, 1, 0, 1, matrix(c(0, 1), 1L, 2L), 10.5, 1)
  expect_equal(q_hi10, c(10.50238965184, 10.56523173313, 10.84272122097), tolerance = 1e-7)
  q_lo10 <- RoBMA:::.chart_quantile(c(0.025, 0.5, 0.975), 0, 1, 0, 1, matrix(c(1, 0), 1L, 2L), -10.5, 1)
  expect_equal(q_lo10, -c(10.84272122097, 10.56523173313, 10.50238965184), tolerance = 1e-7)

  # Unequal-mass & asymmetric separated selected opposing-tail ties (Astra R3 P1 #3 / Fable R3 Note #1)
  for (n_rep in c(40L, 400L, 4000L)) {
    n_lo <- as.integer(round(0.025 * n_rep))
    mu_un <- c(rep(-0.5, n_lo), rep(0.5, n_rep - n_lo))
    q_un <- RoBMA:::.chart_quantile(0.025, mu_un, rep(0.02, n_rep), 0, rep(1 / n_rep, n_rep),
                                    matrix(rep(c(1, 0.5, 1), each = n_rep), n_rep, 3L),
                                    c(-stats::qnorm(0.975), stats::qnorm(0.975)), 0)
    expect_equal(q_un, -0.00146309114, tolerance = 1e-7)
  }
  mu_as2 <- c(rep(-0.5, 50L), rep(0.5, 50L))
  tau_as2 <- c(rep(0.02, 50L), rep(0.035, 50L))
  q_as2 <- RoBMA:::.chart_quantile(0.5, mu_as2, tau_as2, 0.0505, rep(0.01, 100L),
                                   matrix(rep(c(1, 0.5, 1), each = 100L), 100L, 3L),
                                   c(-stats::qnorm(0.975), stats::qnorm(0.975)), 0.0505)
  expect_equal(q_as2, -0.03078321, tolerance = 1e-5)

  # Round-trip empirical fraction tie check for p * n rounding drift (Astra R3 P2 #4)
  q_55_100 <- .Call(RoBMA:::C_rm_mixture_intervals, matrix(c(rep(0, 55L), rep(1, 45L)), 100L, 1L),
                    matrix(rep(0.02, 100L), 100L, 1L), 0.55)
  q_55_300 <- .Call(RoBMA:::C_rm_mixture_intervals, matrix(c(rep(0, 165L), rep(1, 135L)), 300L, 1L),
                    matrix(rep(0.02, 300L), 300L, 1L), 0.55)
  expect_equal(as.numeric(q_55_100), as.numeric(q_55_300), tolerance = 1e-10)
  expect_equal(as.numeric(q_55_100), 0.50008014046, tolerance = 1e-7)

  # 3e. Deep-tail KDE hypothesis evaluates cleanly in log-space without -Inf / NaN
  d_kde <- data.frame(yi = rep(c(0.38, 0.42), 10L), sei = rep(0.1, 20L))
  f_kde <- suppressWarnings(brma(
    yi = yi, sei = sei, data = d_kde, measure = "SMD",
    prior_effect = prior("normal", list(0, 0.71)),
    prior_heterogeneity = prior("point", list(0)),
    chains = 2L, adapt = 100L, burnin = 100L, sample = 200L, seed = 11L, silent = TRUE
  ))
  h_kde <- hypothesis(f_kde, c("mu = 0 vs mu != 0", "mu = 0 vs mu = -0.1"),
                      density_method = "KDE", logBF = TRUE)
  expect_true(all(is.finite(h_kde$BF)))
  # Empty hypothesis side must still raise classed BayesTools_hypothesis_statement error
  expect_error(hypothesis(f_kde, "mu = 0 vs "), class = "BayesTools_hypothesis_statement")
  expect_error(hypothesis(f_kde, " vs mu = 0"), class = "BayesTools_hypothesis_statement")

  # 3f. Selected-model blup() handles exact zero conditional variance boundary cleanly
  d_bv <- data.frame(yi = c(0.2, 0.3), grp = factor(c("a", "a")))
  V_bv <- tcrossprod(c(0.10, 0.19))
  cm_bv <- .Call(RoBMA:::C_rm_mv_cond_moments, matrix(0, 1L, 2L), matrix(0, 1L, 2L), V_bv,
                 list(matrix(1, 2L, 2L)), matrix(1), matrix(0.1, 1L, 2L), NULL, list(1:2))
  expect_null(cm_bv$error)
  expect_true(all(cm_bv$variance >= 0))
  f_bv <- suppressWarnings(bselmodel.mv(
    yi = yi, V = V_bv, random = ~ 1 | grp, data = d_bv, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("point", list(0.1)),
    prior_heterogeneity = prior("point", list(0.1)),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.4)),
                                      model = selection_model(other_random_effects = "integrate")),
    chains = 1L, adapt = 100L, burnin = 0L, sample = 30L, seed = 41L,
    convergence_checks = NULL, silent = TRUE
  ))
  bl_bv <- blup(f_bv)
  expect_true(all(is.finite(as.data.frame(summary(bl_bv))$Mean)))

  # 3g. Multi-threaded NormalizerCache peak stays strictly within byte budget
  prev_st <- .Call(RoBMA:::C_rm_selection_cache, -1, FALSE)
  on.exit(.Call(RoBMA:::C_rm_selection_cache, prev_st[1L], FALSE), add = TRUE)
  .Call(RoBMA:::C_rm_selection_cache, 4096, TRUE)
  se_c <- c(0.2, 0.25, 0.3)
  cov_c <- diag(se_c^2) + 0.04
  batch_c <- lapply(seq_len(512L), function(i) {
    lapply(list(
      rep(-0.5 + i / 512, 3L), as.numeric(cov_c), se_c, 1.96,
      c(1, 0.4), c(1, 2), c(1, 1, 1),
      c(1, 0, 512, 8192, 8, 1e-4, 1), 0
    ), as.numeric)
  })
  res_c <- .Call(RoBMA:::C_rm_selection_batch, c(0.1, 0.2, 0.3), batch_c, TRUE, 4L)
  expect_true(all(is.finite(res_c)))
  st_c <- .Call(RoBMA:::C_rm_selection_cache, -1, FALSE)
  expect_lte(st_c[2L], 4096) # bytes <= limit
  expect_lte(st_c[3L], 4096) # peak_bytes <= limit
  .Call(RoBMA:::C_rm_selection_cache, prev_st[1L], TRUE)

  # 4. Exact Gaussian retained-location conditioning for qCMDE on selection MV model
  set.seed(823L)
  d_sel <- data.frame(
    yi = rnorm(12L, 0.25, 0.35),
    vi = rep(0.05, 12L),
    study = factor(rep(1:4, each = 3L)),
    esid = factor(seq_len(12L))
  )
  V_sel <- diag(d_sel$vi)
  for (s in 1:4) {
    idx_s <- which(d_sel$study == s)
    V_sel[idx_s, idx_s] <- 0.5 * sqrt(outer(d_sel$vi[idx_s], d_sel$vi[idx_s]))
    diag(V_sel)[idx_s] <- d_sel$vi[idx_s]
  }
  f_sel <- suppressWarnings(bselmodel.mv(
    yi = yi, V = V_sel, random = ~ 1 | study / esid, data = d_sel, measure = "SMD",
    prior_bias = prior_weightfunction(steps = 0.025, weights = wf_fixed(c(1, 0.5))),
    chains = 2L, adapt = 150L, burnin = 150L, sample = 200L, seed = 8L, silent = TRUE
  ))
  a_sel <- f_sel$analysis
  pl_q <- RoBMA:::.ordinate_plan(a_sel, c(mu_intercept = 1), seq_len(nrow(a_sel$draws)), "qCMDE")
  expect_gt(sum(!is.na(pl_q$gaussian[, 1L])), 0L)
  h_q <- suppressWarnings(hypothesis(f_sel, "mu = 0 vs mu != 0", density_method = "qCMDE",
                                     density_control = list(samples = 200L), seed = 1L))
  expect_true(is.finite(h_q$BF) && h_q$BF > 0)

  # Regression designs must not apply retained-location qCMDE conditioning (collinear moderators)
  d_sel$grp <- factor(rep(c("a", "b"), each = 6L))
  f_sel_reg <- suppressWarnings(bselmodel.mv(
    yi = yi, V = V_sel, mods = ~ grp, random = ~ 1 | study / esid, data = d_sel, measure = "SMD",
    prior_bias = prior_weightfunction(steps = 0.025, weights = wf_fixed(c(1, 0.5))),
    chains = 2L, adapt = 100L, burnin = 100L, sample = 150L, seed = 9L, silent = TRUE
  ))
  a_sel_reg <- f_sel_reg$analysis
  w_ref <- stats::setNames(c(1, rep(0, length(a_sel_reg$design$ids) - 1L)), a_sel_reg$design$ids)
  pl_reg <- RoBMA:::.ordinate_plan(a_sel_reg, w_ref, seq_len(nrow(a_sel_reg$draws)), "qCMDE")
  expect_true(all(is.na(pl_reg$gaussian[, 1L])))
})

test_that("print_prior(..., parameter = 'random') displays random-effect specs and refuses invalid requests", {
  d <- data.frame(
    yi = rnorm(12L), vi = rep(0.05, 12L), ni = rep(40, 12L),
    study = rep(1:6, each = 2L),
    esid = seq_len(12L),
    outcome = factor(rep(c("A", "B"), 6L)),
    x = seq(-1, 1, length.out = 12L),
    lvl3 = rep(1:3, each = 4L)
  )

  # 2-block nested (v01 vignette contract)
  h_nested <- brma.mv(yi = yi, vi = vi, ni = ni, measure = "SMD",
                      random = ~ 1 | study / esid, data = d, only_priors = TRUE)
  out_n <- utils::capture.output(res_n <- print_prior(h_nested, parameter = "random"))
  expect_s3_class(res_n, "bt_random_prior_summary")
  expect_true(any(grepl("allocation: heterogeneity", out_n, fixed = TRUE)))
  expect_true(any(grepl("tau_total ~", out_n, fixed = TRUE)))
  expect_true(any(grepl("Dirichlet(1, 1)", out_n, fixed = TRUE)))
  expect_true(any(grepl("tau(study:esid) = tau_total * sqrt(w[1])", out_n, fixed = TRUE)))
  expect_true(any(grepl("tau(study) = tau_total * sqrt(w[2])", out_n, fixed = TRUE)))
  expect_identical(utils::capture.output(print_prior(h_nested, parameter = "random", silent = TRUE)), character())

  # Single intercept, HCS, US (D7: standardized_coefficients = FALSE prints fitted-scale note without error), 3-block nested, explicit prior_random
  h_1 <- brma.mv(yi = yi, vi = vi, ni = ni, measure = "SMD",
                 random = ~ 1 | study, data = d, only_priors = TRUE)
  expect_true(any(grepl("block: study", utils::capture.output(print_prior(h_1, parameter = "random")), fixed = TRUE)))

  h_hcs <- brma.mv(yi = yi, vi = vi, ni = ni, measure = "SMD",
                   random = ~ hcs(outcome | study), data = d, only_priors = TRUE)
  out_hcs <- utils::capture.output(print_prior(h_hcs, parameter = "random"))
  expect_true(any(grepl("block: study (hcs)", out_hcs, fixed = TRUE)))
  expect_true(any(grepl("tau_common ~", out_hcs, fixed = TRUE)))
  expect_true(any(grepl("rho ~", out_hcs, fixed = TRUE)))

  h_us <- brma.mv(yi = yi, vi = vi, ni = ni, measure = "SMD",
                  random = ~ us(1 + x | study), data = d, only_priors = TRUE)
  expect_true(any(grepl("block: study (us)", utils::capture.output(print_prior(h_us, parameter = "random")), fixed = TRUE)))
  expect_true(any(grepl("fitted", utils::capture.output(print_prior(h_us, parameter = "random", standardized_coefficients = FALSE)), fixed = TRUE)))

  h_3 <- brma.mv(yi = yi, vi = vi, ni = ni, measure = "SMD",
                 random = ~ 1 | lvl3 / study / outcome, data = d, only_priors = TRUE)
  out_3 <- utils::capture.output(print_prior(h_3, parameter = "random"))
  expect_true(any(grepl("Dirichlet(1, 1, 1)", out_3, fixed = TRUE)))
  expect_false(any(grepl("Dirichlet(1)", out_3, fixed = TRUE)))

  h_exp <- brma.mv(
    yi = yi, vi = vi, ni = ni, measure = "SMD",
    random = list(~ 1 | lvl3, ~ 1 | study),
    prior_heterogeneity = prior_random(
      lvl3 = random_block(sd = prior("normal", list(0, 0.5), list(0, Inf))),
      study = random_block(sd = prior("normal", list(0, 0.3), list(0, Inf)))
    ),
    data = d, only_priors = TRUE
  )
  out_exp <- utils::capture.output(print_prior(h_exp, parameter = "random"))
  expect_true(any(grepl("block: lvl3", out_exp, fixed = TRUE)))
  expect_true(any(grepl("block: study", out_exp, fixed = TRUE)))

  # Non-mv model & plot_prior("random") must refuse with classed errors
  h_plain <- brma(yi = yi, vi = vi, ni = ni, measure = "SMD", data = d, only_priors = TRUE)
  expect_error(print_prior(h_plain, parameter = "random"),
               "does not contain random-effect priors", class = "RoBMA_input_error")
  expect_error(plot_prior(h_nested, parameter = "random"),
               "Cannot plot the full random-effect specification", class = "RoBMA_input_error")
})

test_that("native rm_z_cluster matches adaptive quadrature across sharp, extreme, and hard-cutoff regimes", {
  log_sel_norm_ref <- function(m, sig, cuts, w) {
    lim <- c(-Inf, cuts, Inf)
    lterms <- vapply(seq_along(w), function(b) {
      if (w[b] <= 0) return(-Inf)
      l <- (lim[b] - m) / sig; h <- (lim[b + 1L] - m) / sig
      if (l >= 0) {
        la <- stats::pnorm(-l, log.p = TRUE)
        lb <- if (is.finite(h)) stats::pnorm(-h, log.p = TRUE) else -Inf
        lp <- if (!is.finite(lb)) la else la + log(-expm1(lb - la))
      } else if (h <= 0) {
        la <- stats::pnorm(h, log.p = TRUE)
        lb <- if (is.finite(l)) stats::pnorm(l, log.p = TRUE) else -Inf
        lp <- if (!is.finite(lb)) la else la + log(-expm1(lb - la))
      } else {
        lp <- log(stats::pnorm(h) - stats::pnorm(l))
      }
      log(w[b]) + lp
    }, numeric(1))
    mx <- max(lterms)
    mx + log(sum(exp(lterms - mx)))
  }

  ref_thr <- function(c0, s0, sig0, cuts, w, thr) {
    fw <- function(u) vapply(u, function(uu) exp(stats::dnorm(uu, log = TRUE) - log_sel_norm_ref(c0 + s0 * uu, sig0, cuts, w)), numeric(1))
    fd <- function(u) vapply(u, function(uu) {
      m <- c0 + s0 * uu
      pd <- stats::pnorm((-thr - m) / sig0) + stats::pnorm((m - thr) / sig0)
      exp(stats::dnorm(uu, log = TRUE) - log_sel_norm_ref(m, sig0, cuts, w)) * pd
    }, numeric(1))
    pts <- sort(unique(c(-12, 0, (cuts - c0) / s0, (-thr - c0) / s0, (thr - c0) / s0, 12)))
    pts <- pts[pts >= -12 & pts <= 12]
    iw <- sum(vapply(seq_len(length(pts) - 1L), function(k) stats::integrate(fw, pts[k], pts[k + 1L], rel.tol = 1e-10, abs.tol = 0)$value, numeric(1)))
    id <- sum(vapply(seq_len(length(pts) - 1L), function(k) stats::integrate(fd, pts[k], pts[k + 1L], rel.tol = 1e-10, abs.tol = 0)$value, numeric(1)))
    c(iw, id)
  }

  ref_dens <- function(c0, s0, sig0, cuts, w, zgrid) {
    vapply(zgrid, function(zg) {
      sd_tot <- sqrt(sig0^2 + s0^2)
      m_star <- c0 + (s0 / sd_tot)^2 * (zg - c0)
      s_eff <- s0 * sig0 / sd_tot
      f <- function(v) vapply(v, function(vv) exp(stats::dnorm(vv, log = TRUE) - log_sel_norm_ref(m_star + s_eff * vv, sig0, cuts, w)), numeric(1))
      U <- if (min(w) == 0) 45 else 12
      pts <- sort(unique(c(-U, -20, 0, (cuts - m_star) / s_eff, 20, U)))
      pts <- pts[pts >= -U & pts <= U]
      iv <- sum(vapply(seq_len(length(pts) - 1L), function(k) stats::integrate(f, pts[k], pts[k + 1L], rel.tol = 1e-10, abs.tol = 0)$value, numeric(1)))
      stats::dnorm(zg, c0, sd_tot) * iv
    }, numeric(1))
  }

  thr <- stats::qnorm(0.975)
  zgrid <- sort(unique(c(seq(-3, 6, by = 0.25), -1.96, 1.645, 1.96)))
  cases <- list(
    list(c = 0.5, s = 0.2, sig = 1.2, cuts = c(-1.96, 1.96), w = c(0.2, 0.05, 1.0)),
    list(c = 5.136602, s = 6.223887, sig = 1.067908,
         cuts = c(-1.959964, -1.644854, 0, 1.644854, 1.959964),
         w = c(0.01879233, 0.01879233, 0.01879233, 0.18206746, 0.90366922, 1.0)),
    list(c = 2.0, s = 50.0, sig = 1.0, cuts = c(1.645, 1.96), w = c(0.01, 0.3, 1.0)),
    list(c = -1.0, s = 2.5, sig = 1.1, cuts = 1.96, w = c(1e-8, 1.0)),
    list(c = 1.0, s = 0.6, sig = 1.0, cuts = 1.96, w = c(0.0, 1.0))
  )
  for (cs in cases) {
    rt <- .Call(RoBMA:::C_rm_z_cluster, matrix(cs$c, 1L, 1L), matrix(cs$s, 1L, 1L), matrix(cs$sig, 1L, 1L),
                as.double(cs$cuts), matrix(cs$w, 1L), FALSE, NULL, NULL, thr, 1e-6)
    expect_identical(rt$fail_code, 0L)
    expect_equal(as.numeric(rt$values), ref_thr(cs$c, cs$s, cs$sig, cs$cuts, cs$w, thr), tolerance = 1e-6)

    rg <- .Call(RoBMA:::C_rm_z_cluster, matrix(cs$c, 1L, 1L), matrix(cs$s, 1L, 1L), matrix(cs$sig, 1L, 1L),
                as.double(cs$cuts), matrix(cs$w, 1L), FALSE, as.double(zgrid), NULL, 0, 1e-6)
    expect_identical(rg$fail_code, 0L)
    ref_v <- ref_dens(cs$c, cs$s, cs$sig, cs$cuts, cs$w, zgrid)
    expect_lt(max(abs(rg$values[1L, ] - ref_v)) / max(ref_v), 1e-6)
  }

  # Divergent hard-cutoff threshold (w[1] == 0, s > sig) fails cleanly; density mode still converges
  r_div <- .Call(RoBMA:::C_rm_z_cluster, matrix(1.0, 1L, 1L), matrix(2.0, 1L, 1L), matrix(1.0, 1L, 1L),
                 1.96, matrix(c(0.0, 1.0), 1L), FALSE, NULL, NULL, thr, 1e-6)
  expect_identical(r_div$fail_code, 1L)
  r_div_d <- .Call(RoBMA:::C_rm_z_cluster, matrix(1.0, 1L, 1L), matrix(2.0, 1L, 1L), matrix(1.0, 1L, 1L),
                   1.96, matrix(c(0.0, 1.0), 1L), FALSE, as.double(zgrid), NULL, 0, 1e-6)
  expect_identical(r_div_d$fail_code, 0L)
  ref_div <- ref_dens(1.0, 2.0, 1.0, 1.96, c(0.0, 1.0), zgrid)
  expect_lt(max(abs(r_div_d$values[1L, ] - ref_div)) / max(ref_div), 1e-6)

  # Native w_grid validation rejects negative and non-finite multipliers (Astra R4 Note #4)
  expect_error(.Call(RoBMA:::C_rm_z_cluster, matrix(0, 1L, 1L), matrix(1, 1L, 1L), matrix(1, 1L, 1L),
                     1.96, matrix(c(0.5, 1), 1L), FALSE, c(-1, 2), matrix(c(-1, 1), 1L, 2L), 0, 1e-6))
  expect_error(.Call(RoBMA:::C_rm_z_cluster, matrix(0, 1L, 1L), matrix(1, 1L, 1L), matrix(1, 1L, 1L),
                     1.96, matrix(c(0.5, 1), 1L), FALSE, c(-1, 2), matrix(c(NaN, 1), 1L, 2L), 0, 1e-6))
})

test_that("Round 4 regressions: selection summary, KDE tail warnings, atom ties, hard-cutoff zplot, random priors", {
  pt <- function(x) prior("point", list(x))

  # 1. All-atom empirical-fraction PI_0.55 & quantile monotonicity (Astra R4 P2 #4 / Fable)
  q_atom_100 <- .Call(RoBMA:::C_rm_mixture_intervals, matrix(c(rep(0, 55L), rep(1, 45L)), 100L, 1L),
                      matrix(0, 100L, 1L), 0.55)
  q_atom_300 <- .Call(RoBMA:::C_rm_mixture_intervals, matrix(c(rep(0, 165L), rep(1, 135L)), 300L, 1L),
                      matrix(0, 300L, 1L), 0.55)
  expect_identical(as.numeric(q_atom_100), 0)
  expect_identical(as.numeric(q_atom_300), 0)

  fit_pt <- suppressWarnings(BMA(
    yi = c(0.45, 0.5, 0.55), sei = rep(0.5, 3L), measure = "SMD",
    prior_effect = pt(1), prior_effect_null = pt(0),
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    chains = 1L, sample = 100L, adapt = 100L, burnin = 0L, seed = 6L,
    convergence_checks = NULL, silent = TRUE
  ))
  expect_identical(summary(pooled_effect(fit_pt, probs = c(0.025, 0.55, 0.975)))$PI_0.55, 0)

  # Strict quantile monotonicity across close probabilities
  q_mono <- as.numeric(.Call(RoBMA:::C_rm_mixture_intervals,
                             matrix(c(rep(-25, 10L), rep(25, 10L)), 20L, 1L),
                             matrix(rep(0.05, 20L), 20L, 1L),
                             c(0.499, 0.5, 0.501, 0.51457565533928573)))
  expect_true(all(diff(q_mono) >= 0))

  # 2. Mixed atom + continuous selected bfunnel tie (Astra R4 P2 #3)
  f_mix <- suppressWarnings(RoBMA(
    yi = c(0.2, 0.45), sei = c(0.04, 0.08), measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(0.5), prior_weights = 1.15),
    prior_effect_null = pt(0),
    prior_heterogeneity = prior("point", list(0.02), prior_weights = 0.0125),
    prior_heterogeneity_null = pt(0),
    prior_bias = prior_weightfunction("two-sided", 0.05, wf_fixed(c(1, 0.5))),
    prior_bias_null = NULL,
    chains = 1L, sample = 12000L, adapt = 100L, burnin = 0L, seed = 12L,
    convergence_checks = NULL, silent = TRUE
  ))
  bf_sel <- bfunnel(f_mix, max_samples = 8256, as_data = TRUE)
  bf_unsel <- bfunnel(f_mix, max_samples = 8256, sampling_bias = FALSE, as_data = TRUE)
  expect_equal(bf_sel$refline$x[1L], bf_unsel$refline$x[1L], tolerance = 1e-6)
  # print(summary(fit)) on selection model must not print stray untitled selection_sampling table
  expect_false(any(grepl("slice\\.coarse|selection_sampling", utils::capture.output(print(summary(f_mix))))))

  # 3. Hard-cutoff cluster bselmodel fitted zplot succeeds (Astra R4 P2 #5)
  f_hc <- suppressWarnings(bselmodel(
    yi = c(0.12, 0.15, 0.13, 0.16, 0.17, 0.19), sei = rep(0.05, 6L),
    cluster = rep(1:3, each = 2L), measure = "SMD", effect_direction = "positive",
    prior_effect = pt(0.1), prior_heterogeneity = pt(0.2),
    prior_heterogeneity_allocation = pt(1),
    prior_bias = prior_weightfunction("one-sided", 0.025, wf_fixed(c(1, 0))),
    chains = 1L, sample = 20L, burnin = 50L, adapt = 100L, seed = 21L,
    convergence_checks = NULL, silent = TRUE
  ))
  zp_hc <- prepare_plot(f_hc, "zplot")
  expect_gt(nrow(zp_hc$payload$fitted), 100L)
  expect_true(all(is.finite(zp_hc$payload$fitted$y)))
  expect_true(all(zp_hc$payload$fitted$y[zp_hc$payload$fitted$x < 1.95] == 0))
  expect_true(any(zp_hc$payload$fitted$y[zp_hc$payload$fitted$x > 1.97] > 0))
  expect_error(as_zplot(f_hc), class = "RoBMA_zplot_integration_error")

  # 4. KDE/normal tail-coverage warning on marginal_means and hypothesis (Astra R4 P1 #2)
  d_tail <- data.frame(yi = rep(c(0.55, 0.65), 10L), sei = rep(0.08, 20L), grp = factor(rep(c("A", "B"), 10L)))
  f_tail <- suppressWarnings(BMA(
    yi = yi, sei = sei, mods = ~ grp, data = d_tail, measure = "SMD",
    chains = 2L, adapt = 100L, burnin = 100L, sample = 200L, seed = 17L, silent = TRUE
  ))
  sm_mm <- summary(marginal_means(f_tail, hypothesis_control = list(density_method = "KDE")))
  w_txt <- function(tb) vapply(tb$warnings, `[[`, character(1L), "text")
  expect_true(any(grepl("Posterior samples do not span both sides", w_txt(sm_mm), fixed = TRUE)))
  expect_true(any(grepl("Posterior samples do not span both sides", utils::capture.output(print(sm_mm)), fixed = TRUE)))
  expect_null(attr(as.data.frame(sm_mm), "warnings"))
  h_tail <- hypothesis(f_tail, "intercept = 0 vs intercept != 0", density_method = "KDE")
  expect_true(grepl("Posterior samples do not span both sides", h_tail$warning, fixed = TRUE))

  # 5. print_prior(parameter = "random") D7 fitted-scale display, exchangeable LKJ-vine, no Dirichlet(1)
  d_pr <- data.frame(
    yi = rnorm(12L), vi = rep(0.05, 12L), ni = rep(40, 12L),
    study = rep(1:6, each = 2L), obs = 1:12, lab = rep(1:3, each = 4L),
    x = 1:12, g = factor(rep(c("A", "B", "C"), 4L))
  )
  h_cs <- brma.mv(
    yi = yi, vi = vi, ni = ni, data = d_pr, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs),
    scale = list(study = ~ x, obs = ~ 1),
    prior_scale = list(study = list(intercept = pt(0.3), x = pt(0.6)), obs = list(intercept = pt(0.2))),
    only_priors = TRUE
  )
  out_cs_raw <- utils::capture.output(print_prior(h_cs, parameter = "random", standardized_coefficients = FALSE))
  expect_true(any(grepl("x ~", out_cs_raw, fixed = TRUE)))
  h_sc1 <- brma.mv(yi = yi, vi = vi, ni = ni, data = d_pr, measure = "SMD",
                   random = ~ 1 | study, scale = ~ x, only_priors = TRUE)
  out_sc1_raw <- utils::capture.output(print_prior(h_sc1, parameter = "random", standardized_coefficients = FALSE))
  expect_true(any(grepl("x ~", out_sc1_raw, fixed = TRUE)))
  h_ex <- brma.mv(
    yi = yi, vi = vi, ni = ni, data = d_pr, measure = "SMD",
    random = ~ us(1 + g | study), mods = ~ g,
    set_contrast_factor_predictors = "meandif", only_priors = TRUE
  )
  out_ex <- utils::capture.output(print_prior(h_ex, parameter = "random"))
  expect_true(any(grepl("fixed identity block", out_ex, fixed = TRUE)))
  h_i3 <- brma.mv(
    yi = yi, vi = vi, ni = ni, data = d_pr, measure = "SMD",
    random = list(`Study effects` = ~ 1 | study, `Lab effects` = ~ 1 | lab, obs = ~ 1 | obs),
    only_priors = TRUE
  )
  out_i3 <- utils::capture.output(print_prior(h_i3, parameter = "random"))
  expect_false(any(grepl("Dirichlet(1)", out_i3, fixed = TRUE)))

  # 6. summary.marginal_means.brma subsetting preserves row-specific warnings and clears on non-BF/export (Astra R5 P2)
  d_sub <- data.frame(
    yi = c(rep(c(-0.15, 0.15), 5L), rep(c(0.65, 0.75), 5L)),
    sei = rep(0.08, 20L),
    grp = factor(rep(c("A", "B"), each = 10L))
  )
  f_sub <- suppressWarnings(BMA(
    yi = yi, sei = sei, mods = ~ grp, data = d_sub, measure = "SMD",
    chains = 2L, adapt = 100L, burnin = 100L, sample = 200L, seed = 19L, silent = TRUE
  ))
  sm_sub <- summary(marginal_means(f_sub, hypothesis_control = list(density_method = "KDE")))
  row_a <- which(sm_sub$parameter == "grp[A]")
  row_b <- which(sm_sub$parameter == "grp[B]")
  expect_true(any(grepl("^grp\\[B\\]:", w_txt(sm_sub))))
  expect_false(any(grepl("^grp\\[A\\]:", w_txt(sm_sub))))
  sm_bf <- sm_sub[, c("parameter", "BF10")]
  expect_s3_class(sm_bf, "summary.marginal_means.brma")
  expect_identical(w_txt(sm_bf), w_txt(sm_sub))
  sm_a <- sm_sub[row_a, , drop = FALSE]
  expect_s3_class(sm_a, "summary.marginal_means.brma")
  expect_length(sm_a$warnings, 0L)
  sm_b <- sm_sub[row_b, c("parameter", "BF10"), drop = FALSE]
  expect_s3_class(sm_b, "summary.marginal_means.brma")
  expect_length(sm_b$warnings, 1L)
  expect_true(grepl("^grp\\[B\\]:", w_txt(sm_b)))
  sm_nobf <- sm_sub[, c("parameter", "Mean")]
  expect_length(sm_nobf$warnings, 0L)
  df_sub <- as.data.frame(sm_sub)
  expect_null(attr(df_sub, "warnings"))
  expect_null(attr(df_sub, "warning_rows"))
  # Exact row-label subsetting on bt_table preserves row-anchored warnings
  sm_pb <- sm_sub["grp[B]", c("parameter", "BF10"), drop = FALSE]
  expect_s3_class(sm_pb, "summary.marginal_means.brma")
  expect_length(sm_pb$warnings, 1L)
  expect_true(grepl("^grp\\[B\\]:", w_txt(sm_pb)))
  sm_pa <- sm_sub["grp[A]", c("parameter", "BF10"), drop = FALSE]
  expect_length(sm_pa$warnings, 0L)

  # 7. Selected all-atom bfunnel & grouped funnel at SE = 0 use exact empirical-fraction tie logic (Astra R5/R6 P2)
  f_sa <- suppressWarnings(RoBMA(
    yi = c(0.4, 0.5), sei = c(0.5, 0.5), measure = "SMD", effect_direction = "positive",
    prior_effect = pt(0.5), prior_effect_null = pt(-0.5),
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    prior_bias = prior_weightfunction("two-sided", 0.05, wf_fixed(c(1, 0.5))),
    prior_bias_null = NULL,
    chains = 1L, sample = 280L, adapt = 100L, burnin = 0L, seed = 11L,
    convergence_checks = NULL, silent = TRUE
  ))
  expect_identical(sum(as.numeric(pooled_effect(f_sa)) == -0.5), 7L)
  expect_identical(bfunnel(f_sa, as_data = TRUE)$funnel_edge1$x[1L], -0.5)
  expect_identical(bfunnel(f_sa, as_data = TRUE, sampling_bias = FALSE)$funnel_edge1$x[1L], -0.5)
  expect_identical(summary(pooled_effect(f_sa, probs = c(0.025, 0.5, 0.975)))$PI_0.025, -0.5)

  f_grp <- suppressWarnings(RoBMA(
    yi = c(0.4, 0.5), sei = c(0.5, 0.5), measure = "SMD", effect_direction = "positive",
    prior_effect = pt(0.5), prior_effect_null = pt(-0.5),
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    prior_bias = prior_weightfunction("two-sided", 0.05, wf_fixed(c(1, 0.5))),
    chains = 1L, sample = 280L, adapt = 100L, burnin = 0L, seed = 4L,
    convergence_checks = NULL, silent = TRUE
  ))
  expect_identical(sum(as.numeric(pooled_effect(f_grp)) == -0.5), 7L)
  expect_identical(funnel(f_grp, as_data = TRUE)$funnel_edge1$x[1L], -0.5)
  expect_identical(funnel(f_grp, as_data = TRUE, sampling_bias = FALSE)$funnel_edge1$x[1L], -0.5)
  expect_identical(bfunnel(f_grp, as_data = TRUE)$funnel_edge1$x[1L], -0.5)
  expect_identical(bfunnel(f_grp, as_data = TRUE, sampling_bias = FALSE)$funnel_edge1$x[1L], -0.5)
  # Grouped continuous unselected funnel at positive SE uses tail-stable log-space solver (Astra R7 P2)
  expect_equal(
    funnel(f_grp, sampling_bias = FALSE, as_data = TRUE)$funnel_edge1$x[2:5],
    bfunnel(f_grp, sampling_bias = FALSE, as_data = TRUE)$funnel_edge1$x[2:5],
    tolerance = 1e-6
  )

  # Symmetric 50/50 BMA grouped funnel has exact median 0.25 at every positive SE (Astra R7 P2)
  f_sym <- suppressWarnings(BMA(
    yi = c(0.2, 0.3), sei = c(0.5, 0.5), measure = "SMD",
    prior_effect = pt(0.5), prior_effect_null = pt(0),
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    chains = 1L, sample = 200L, adapt = 100L, burnin = 0L, seed = 1L,
    convergence_checks = NULL, silent = TRUE
  ))
  expect_identical(sum(as.numeric(pooled_effect(f_sym)) == 0), 100L)
  expect_equal(funnel(f_sym, as_data = TRUE)$refline$x[2:10], rep(0.25, 9L), tolerance = 1e-6)

  # Mixed atoms + continuous unselected grouped funnel at SE = 0 matches bfunnel/pooled_effect (Astra R7 P2)
  f_mix38 <- suppressWarnings(RoBMA(
    yi = c(0.4, 0.5), sei = c(0.5, 0.5), measure = "SMD", effect_direction = "positive",
    prior_effect = pt(0.5), prior_effect_null = pt(-0.5),
    prior_heterogeneity = pt(0.05), prior_heterogeneity_null = pt(0),
    prior_bias = prior_weightfunction("two-sided", 0.05, wf_fixed(c(1, 0.5))),
    prior_bias_null = NULL,
    chains = 1L, sample = 280L, adapt = 100L, burnin = 0L, seed = 38L,
    convergence_checks = NULL, silent = TRUE
  ))
  expect_equal(
    funnel(f_mix38, sampling_bias = FALSE, as_data = TRUE)$funnel_edge1$x[1L],
    bfunnel(f_mix38, sampling_bias = FALSE, as_data = TRUE)$funnel_edge1$x[1L],
    tolerance = 1e-6
  )
})
