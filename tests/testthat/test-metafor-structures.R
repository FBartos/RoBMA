# The covariance of the estimates at one posterior draw, compared with metafor::rma.mv()
# at the same SDs and correlations. This keeps the inputs of rma.mv() available.

metafor_data <- local({
  set.seed(4)
  d <- data.frame(study = rep(1:6, each = 4L), lab = rep(1:4, 6L), arm = rep(letters[1:4], 6L), time = rep(c(1, 2, 4, 7), 6L))
  d$x <- stats::rnorm(24L)
  d$y <- stats::rnorm(24L, .2, .3)
  d
})
metafor_V <- lapply(1:6, function(i) .02 + diag(.01 * (1:4)))

# One posterior draw: the covariance matrix and the SDs and correlations on the scale of the data
structure_draw <- function(random, ...) {
  # The chains are too short to adapt, which does not matter for the covariance at one draw
  fit <- suppressWarnings(do.call(brma.mv, list(yi = quote(y), V = metafor_V, data = metafor_data, random = random, measure = "SMD", ..., formula_parsing = "R",
                               sample = 20L, burnin = 20L, adapt = 50L, chains = 1L, seed = 3L, silent = TRUE,
                               convergence_checks = NULL)))
  a <- .analysis(fit)
  values <- .random_quantities(a, FALSE)
  list(M = .sampling_cov(a) + .latent_cov(a, 20L), values = values[20L, ])
}
metafor_covariance <- function(random, ...) {
  fit <- metafor::rma.mv(y, metafor_V, random = random, data = metafor_data, ...)
  as.matrix(fit$M)
}

test_that("structures of rma.mv() have the same covariance under the same names", {
  skip_if_not_installed("metafor")
  structures <- list(CS = "cs", HCS = "hcs", AR = "ar", HAR = "har", CAR = "car", ID = "id", DIAG = "diag", UN = "un")
  for (name in names(structures)) {
    index <- if (name %in% c("AR", "HAR", "CAR")) "time" else "arm"
    # Unstructured, diagonal and identity terms take coefficients, here one for each level
    left <- if (name %in% c("ID", "DIAG", "UN")) paste("0 +", index) else index
    random <- stats::as.formula(paste0("~ ", structures[[name]], "(", left, " | study)"))
    fit <- structure_draw(random, prior_heterogeneity = prior_random(covariance = random_covariance(structure = name)))
    tau <- fit$values[grep("^tau\\(", names(fit$values))]
    if (!length(tau) || name %in% c("CS", "AR", "CAR", "ID")) tau <- fit$values["tau"]
    rho <- fit$values[grep("^(rho|cor)", names(fit$values))]
    args <- list(random = stats::as.formula(paste("~", index, "| study")), struct = name, tau2 = unname(tau)^2)
    if (name == "UN") {
      # rma.mv() takes the correlations row by row
      pairs <- utils::combn(paste0("arm[", letters[1:4], "]"), 2L)
      rho <- rho[paste0("rho(", pairs[1L, ], ",", pairs[2L, ], ")")]
    }
    if (length(rho)) args$rho <- unname(rho)
    expect_equal(fit$M, do.call(metafor_covariance, args), tolerance = 1e-8, ignore_attr = TRUE, info = name)
  }
})

test_that("upper and lower case names of structures give the same model", {
  terms <- list(~ UN(0 + arm | study), ~ us(0 + arm | study), ~ US(0 + arm | study))
  draws <- lapply(terms, structure_draw)
  expect_equal(draws[[2L]], draws[[1L]])
  expect_equal(draws[[3L]], draws[[1L]])
  expect_error(structure_draw(~ us(0 + arm | study), prior_heterogeneity = prior_random(covariance = random_covariance(structure = "CS"))),
               "does not match the formula", class = "RoBMA_input_error")
})

test_that("random slopes with their own SD priors have the covariance of rma.mv()", {
  skip_if_not_installed("metafor")
  sds <- prior_random(study = random_block(terms = list(intercept = prior("normal", list(0, .4), list(0, Inf)),
                                                        x = prior("gamma", list(2, 8)))))
  for (name in c("GEN", "GDIAG")) {
    fit <- structure_draw(if (name == "GEN") ~ us(1 + x | study) else ~ diag(1 + x | study), prior_heterogeneity = sds,
                          standardize_continuous_predictors = FALSE)
    args <- list(random = ~ x | study, struct = name, tau2 = unname(fit$values[c("tau(intercept)", "tau(x)")])^2)
    if (name == "GEN") args$rho <- unname(fit$values[grep("^(rho|cor)", names(fit$values))])
    expect_equal(fit$M, do.call(metafor_covariance, args), tolerance = 1e-8, ignore_attr = TRUE, info = name)
  }
})

test_that("nested and crossed random intercepts have the covariance of rma.mv()", {
  skip_if_not_installed("metafor")
  half <- prior_random(sd = prior("normal", list(0, .4), list(0, Inf)))
  designs <- list(list(random = list(~ 1 | study, ~ 1 | lab), sds = c("tau(study)", "tau(lab)")),
                  list(random = ~ 1 | study/lab, sds = c("tau(study)", "tau(lab_study)")))
  for (design in designs) {
    random <- design$random
    fit <- structure_draw(random, prior_heterogeneity = half)
    sigma <- fit$values[design$sds]
    expect_equal(fit$M, metafor_covariance(random, sigma2 = unname(sigma)^2), tolerance = 1e-8, ignore_attr = TRUE)
  }
})
