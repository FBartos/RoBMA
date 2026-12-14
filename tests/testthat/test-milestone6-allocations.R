test_that("deep (>2-share) non-uniform nested allocations match exact warped quadrature", {
  mk_split <- function(a, b, rev = FALSE) list(id = "s", law = prior("beta", list(a, b)), reverse = rev)
  s_fixed <- list(
    fixed = FALSE, slope = 0, shift = 1.5, law = prior("point", list(1.5)),
    split = mk_split(1.2, 0.7),
    secondary = mk_split(2.5, 0.4),
    additional = list(mk_split(0.8, 1.5))
  )
  # Independent log-space 1D+1D warped numerical oracle (U = exp(-S), S = S1 + S2 + S3)
  oracle_fU <- function(u) {
    a <- c(1.2, 2.5, 0.8); b <- c(0.7, 0.4, 1.5)
    fS <- function(j, x) exp(-a[j] * x + (b[j] - 1) * log(-expm1(-x)) - lbeta(a[j], b[j]))
    fS12 <- Vectorize(function(s) {
      p1 <- 1 / b[1]; p2 <- 1 / b[2]
      i1 <- stats::integrate(function(t) {
        w <- 0.5 * t^p1; dw <- 0.5 * p1 * t^(p1 - 1)
        s * fS(1, s * w) * fS(2, s * (1 - w)) * dw
      }, 0, 1, rel.tol = 1e-10, abs.tol = 1e-13)$value
      i2 <- stats::integrate(function(t) {
        omw <- 0.5 * t^p2; dw <- 0.5 * p2 * t^(p2 - 1)
        s * fS(1, s * (1 - omw)) * fS(2, s * omw) * dw
      }, 0, 1, rel.tol = 1e-10, abs.tol = 1e-13)$value
      i1 + i2
    })
    s0 <- -log(u)
    p1 <- 1 / (b[1] + b[2]); p2 <- 1 / b[3]
    i1 <- stats::integrate(function(t) {
      w <- 0.5 * t^p1; dw <- 0.5 * p1 * t^(p1 - 1)
      s0 * fS12(s0 * w) * fS(3, s0 * (1 - w)) * dw
    }, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12)$value
    i2 <- stats::integrate(function(t) {
      omw <- 0.5 * t^p2; dw <- 0.5 * p2 * t^(p2 - 1)
      s0 * fS12(s0 * (1 - omw)) * fS(3, s0 * omw) * dw
    }, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12)$value
    (i1 + i2) / u
  }
  u0 <- (0.3 / 1.5)^2
  res <- RoBMA:::.deep_probability(s_fixed, 0.3)
  expect_equal(res$density, oracle_fU(u0) * 2 * 0.3 / 1.5^2, tolerance = 1e-6)
  expect_equal(res$below + res$above, 1, tolerance = 1e-8)

  # Continuous Gamma(2, 2) root with 3 asymmetric splits
  s_cont <- list(
    fixed = FALSE, slope = 1.2, shift = 0, law = prior("gamma", list(2, 2)),
    split = mk_split(1.2, 0.7),
    secondary = mk_split(2.5, 0.4),
    additional = list(mk_split(0.8, 1.5))
  )
  res_c <- RoBMA:::.deep_probability(s_cont, 0.25)
  oracle_cont <- stats::integrate(function(t) {
    u <- (0.25 / (1.2 * t))^2
    vapply(u, oracle_fU, 0) * (2 * 0.25 / (1.2 * t)^2) * stats::dgamma(t, 2, 2)
  }, 0.25 / 1.2, Inf, rel.tol = 1e-5, abs.tol = 1e-10)$value
  expect_equal(res_c$density, oracle_cont, tolerance = 1e-5)
  expect_equal(res_c$below + res_c$above, 1, tolerance = 1e-6)

  # Zero-endpoint classification with multiplicity ties
  s_tie <- list(
    fixed = FALSE, slope = 0, shift = 1, law = prior("point", list(1)),
    split = mk_split(1, 2), secondary = mk_split(1, 3), additional = list(mk_split(2, 1))
  )
  expect_identical(RoBMA:::.multi_split_zero_density(s_tie, 2L), Inf)
  expect_identical(RoBMA:::.multi_split_zero_density(s_tie, 1L), 0)

  s_unique <- list(
    fixed = FALSE, slope = 0, shift = 2, law = prior("point", list(2)),
    split = mk_split(1, 2), secondary = mk_split(2, 3), additional = list(mk_split(3, 1))
  )
  expect_equal(RoBMA:::.multi_split_zero_density(s_unique, 2L), 2 * 0.25 * 4 * 1.5, tolerance = 1e-10)
})

test_that("3-share non-uniform nested model supports point tests, SD/variance BF invariance, and prior overlays", {
  d <- data.frame(
    y = c(.18, -.12, .25, .04, -.09, .14, .22, -.05),
    x = c(-1, 1, -1, 1, -1, 1, -1, 1),
    study = rep(1:4, each = 2L),
    site = rep(1:2, 4L),
    obs = seq_len(8L)
  )
  declarations <- list(
    random_variance_allocation("root", terms = c(branch = "branch", site = "site"),
                               sd = prior("gamma", list(2, 2)), weights = c(branch = 1.5, site = 0.8)),
    random_variance_allocation("middle", terms = c("study", "obs"),
                               parent = allocation_ref("root", "branch"),
                               weights = c(study = 2.0, obs = 0.6)),
    random_variance_allocation("split", terms = "study", target = "sd_component",
                               parent = allocation_ref("middle", "study"),
                               weights = c(1.2, 0.7))
  )
  fit <- brma.mv(
    yi = y, V = diag(.04, nrow(d)), data = d, measure = "SMD",
    random = list(study = ~ diag(1 + x | study), obs = ~ 1 | obs, site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = declarations),
    chains = 1L, sample = 200L, burnin = 50L, adapt = 300L,
    seed = 41L, silent = TRUE, convergence_checks = NULL
  )
  h_sd <- suppressWarnings(hypothesis(fit, "`(mu) study: tau(x)` = 0.2",
                                      density_method = "qCMDE",
                                      density_control = list(normalization_points = 1024L),
                                      standardized_coefficients = TRUE,
                                      include_densities = TRUE))
  h_var <- suppressWarnings(hypothesis(fit, "`(mu) study: tau2(x)` = 0.04",
                                       density_method = "qCMDE",
                                       density_control = list(normalization_points = 1024L),
                                       standardized_coefficients = TRUE,
                                       include_densities = TRUE))
  expect_true(is.finite(h_sd$BF10))
  expect_equal(h_sd$BF10, h_var$BF10, tolerance = 1e-5)

  p <- prepare_plot(fit, "posterior", "(mu) study: tau(x)", prior = TRUE,
                    standardized_coefficients = TRUE)
  expect_true(is.data.frame(p$payload$prior$curves) && nrow(p$payload$prior$curves) > 10L)
  expect_true(all(is.finite(p$payload$prior$curves$y)))
})

test_that("Astra Note 1: fixed root + Beta(0.5, 1) at tau=0 and Uniform(0,1) at tau2=0 work under qCMDE", {
  d <- data.frame(
    y = c(0.12, -0.05, 0.20, 0.08, -0.10, 0.15),
    se = rep(0.20, 6),
    study = rep(1:3, each = 2L),
    obs = seq_len(6L)
  )
  alloc_a <- random_variance_allocation(
    "root", terms = c("study", "obs"),
    sd = prior("point", list(1)), weights = c(study = 0.5, obs = 1)
  )
  fit_a <- brma.mv(
    yi = y, sei = se, data = d, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = alloc_a),
    chains = 1L, sample = 300L, burnin = 100L, adapt = 300L,
    seed = 51L, silent = TRUE, convergence_checks = NULL
  )
  h_a <- suppressWarnings(hypothesis(fit_a, "tau(study) = 0", density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_a$prior_density, 2 / beta(0.5, 1), tolerance = 1e-8)
  expect_true(is.finite(h_a$posterior_density) && h_a$posterior_density > 0)
  expect_true(is.finite(h_a$BF10))

  alloc_b <- random_variance_allocation(
    "root", terms = c("study", "obs"),
    sd = prior("point", list(1)), weights = c(study = 1, obs = 1)
  )
  fit_b <- brma.mv(
    yi = y, sei = se, data = d, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = alloc_b),
    chains = 1L, sample = 300L, burnin = 100L, adapt = 300L,
    seed = 52L, silent = TRUE, convergence_checks = NULL
  )
  h_b <- suppressWarnings(hypothesis(fit_b, "tau2(study) = 0", density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_b$prior_density, 1, tolerance = 1e-8)
  expect_true(is.finite(h_b$posterior_density) && h_b$posterior_density > 0)
  expect_true(is.finite(h_b$BF10))
})
