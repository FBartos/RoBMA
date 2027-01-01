.retained_selection <- function(role = "condition", mode = "mean_centered", sd = .25,
                                rule = "product", specification = FALSE, coefficients = FALSE) {
  d <- data.frame(yi = c(.1,.2,-.1,.05), study = factor(rep(c("a","b"), each = 2L)),
                  esid = factor(rep(1:2, 2L)))
  bselmodel.mv(yi = yi, V = diag(.04,4L), random = ~1 | study/esid, data = d, measure = "SMD",
    only_priors = specification, prior_effect = prior("t", list(0,.7,3)),
    prior_heterogeneity = prior_random(sd = prior("point", list(sd)),
      study = random_block(parameterization = mode, monitor = random_monitor(coefficients = coefficients))),
    selection = selection_model(other_random_effects = role, group = "study", weight_rule = rule),
    chains = 2L, sample = 250L, burnin = 150L, adapt = 1000L, seed = 82L,
    convergence_checks = NULL, silent = TRUE)
}

test_that("the selection source role is resolved before its parameterization", {
  h <- .retained_selection(specification = TRUE)
  a <- .analysis(h, allow_prior = TRUE)
  expect_identical(a$selection$source_roles[["study"]], "condition")
  expect_true(a$random_backend$study$retained)
  expect_identical(a$random_backend$study$mode, "mean_centered")
  expect_false(a$random_backend$esid_study$retained)
  expect_length(a$selection$coordinates$charts, 2L)
  for (mode in c("centered", "noncentered")) {
    integrated <- .retained_selection("integrate", mode, specification = TRUE)
    expect_false(.analysis(integrated, allow_prior = TRUE)$random_backend$study$retained)
  }
  error <- tryCatch(.retained_selection("integrate", specification = TRUE), error = identity)
  expect_identical(conditionMessage(error), paste0(
    "Mean-centered parameterization is unavailable for integrated selection source 'study'. ",
    "Use 'random_block(parameterization = \"centered\")' or ",
    "'random_block(parameterization = \"noncentered\")' in 'prior_heterogeneity'."))
  expect_null(conditionCall(error))
  expect_error(.retained_selection(sd = 0, specification = TRUE), "strictly positive")
})

test_that("retained study means reproduce conditional and joint selection densities", {
  for (rule in c("product", "best")) {
    h <- .retained_selection(rule = rule, coefficients = TRUE)
    a <- .analysis(h)
    raw <- a$draws
    z <- raw[, c("context2[1]", "context2[2]")]
    terms <- raw[, sprintf("mu__xREx__study_xRE_coefx[%d,1]", 1:2)]
    centers <- raw[, sprintf("mu__xREx__study_xRE_centerx[%d,1]", 1:2)]
    expect_lt(max(abs(terms - .25*z)), 1e-8)
    expect_lt(max(abs(centers - raw[, "mu_intercept"] - terms)), 1e-8)
    offset <- centers[, c(1L,1L,2L,2L)]
    sd <- sqrt(.04 + .25^2)
    boundary <- .2 * stats::qnorm(.975)
    expect_true(all(a$y < boundary))
    weight <- raw[, "omega[2]"]
    mass <- matrix(stats::pnorm(boundary, offset, sd), nrow(offset))
    density <- matrix(stats::dnorm(rep(a$y, each = nrow(offset)), offset, sd, log = TRUE), nrow(offset))
    # Every companion observation falls in the lower-weight region.
    # An estimate deletion therefore compares the two weights directly.
    expected <- density + log(weight) - log(1 - (1 - weight)*mass)
    # The scores average over the study effect given the other estimate.
    integral <- function(rows, deleted = NULL) {
      total <- 0
      for (u in seq(-8, 8, by = .05)) {
        at <- raw[, "mu_intercept"] + .25 * u
        below <- vapply(a$se, function(se) stats::pnorm(boundary, at, sd), at)
        value <- stats::dnorm(u) * .05
        for (i in setdiff(rows, deleted)) value <- value * stats::dnorm(a$y[i], at, sd)
        if (rule == "product") {
          for (i in setdiff(rows, deleted)) value <- value * weight / (1 - (1 - weight) * below[, i])
        } else {
          value <- value * (if (is.null(deleted)) weight else 1 - (1 - weight) * below[, deleted]) /
            (1 - (1 - weight) * below[, rows[1L]] * below[, rows[2L]])
        }
        total <- total + value
      }
      log(total)
    }
    score <- vapply(1:4, function(i) {
      rows <- if (i < 3) 1:2 else 3:4
      integral(rows) - integral(rows, i)
    }, numeric(nrow(raw)))
    expect_lt(max(abs(log_lik(h) - score)), 2e-5)
    # A best-rule publication receives one weight, and only if neither
    # member clears the threshold. Product weights act independently.
    joint <- if (rule == "best") {
      both <- mass[, c(1L,3L)] * mass[, c(2L,4L)]
      rowSums(density) + 2*log(weight) - rowSums(log(1 - (1-weight)*both))
    } else rowSums(expected)
    expect_lt(max(abs(.joint_log_lik(a, raw) - joint)), 1e-5)
    expect_false(any(grepl("context|centerx", colnames(as_draws_matrix(h)))))
    expect_true(is.finite(logml(add_marglik(h))))
  }
})

test_that("a retained center uses the declared within-tree SD on each draw", {
  d <- data.frame(yi = c(.1,.2,-.1,.05), study = factor(rep(c("a","b"), each = 2L)),
                  esid = factor(rep(1:2, 2L)))
  for (mode in c("mean_centered", "centered", "noncentered")) {
    h <- bselmodel.mv(yi = yi, V = diag(.04,4L), random = ~1 | study/esid, data = d, measure = "SMD",
      prior_effect = prior("t", list(0,.7,3)),
      prior_heterogeneity = prior_random(study = random_block(parameterization = mode,
        monitor = random_monitor(coefficients = TRUE))),
      selection = selection_model(other_random_effects = "condition", group = "study"),
      chains = 2L, sample = 250L, burnin = 150L, adapt = 1000L, seed = 82L,
      convergence_checks = NULL, silent = TRUE)
    x <- .analysis(h)$draws
    effect <- x[, "mu__xREx__study_xRE_coefx[1,1]"]
    # The first share belongs to the nested estimate-level source.
    width <- x[, "tau"] * sqrt(1 - x[, "child1share1"])
    expect_lt(max(abs(effect - width*x[, "context2[1]"])), 1e-8)
    if (mode != "noncentered") {
      center <- x[, "mu__xREx__study_xRE_centerx[1,1]"]
      offset <- if (mode == "mean_centered") x[, "mu_intercept"] else 0
      expect_lt(max(abs(center - effect - offset)), 1e-8)
    }
  }
})
