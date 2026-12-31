test_that("each child keeps its labelled share and marginal beta law", {
  split <- .split_variance(c("A", "B", "C"), c(C = 5, A = 2, B = 3), "top")
  draws <- cbind(topshare1 = .2, topshare2 = .375)
  mv <- list(component_plan = list(laws = split$laws, shares = split$values))
  expect_named(split$values, c("A", "B", "C"))
  expect_equal(.evaluate_components(mv, draws, FALSE), rbind(c(.2, .3, .5)))
  # The second shape sums the concentrations of all other children.
  expect_equal(vapply(split$children, function(x) x$alpha, 0), c(A = 2, B = 3, C = 5))
  expect_equal(vapply(split$children, function(x) x$beta, 0), c(A = 8, B = 7, C = 5))
})

test_that("expanded weights apply the block share exactly once", {
  d <- data.frame(id = 1:6, study = rep(1:3, each = 2), x = 1:6,
                  y = c(.1, .1, .3, .2, .1, .4))
  root <- prior("point", list(.2))
  split <- random_variance_allocation("root", terms = c("id", "study"), sd = root)
  common <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                    random = list(id = ~ 1 | id, study = ~ 1 | study),
                    prior_heterogeneity = prior_random(allocation = split),
                    only_priors = TRUE, silent = TRUE)$analysis
  component <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                       random = ~ 1 | study/id, scale = list("component 1" = ~ x),
                       prior_heterogeneity = root, only_priors = TRUE, silent = TRUE)$analysis
  shared <- cbind(allocation1share1 = .25)
  separate <- cbind(tau_study_id = .2, log_tau_study_id_x = 0, scaleRoot1share1 = .25)
  weights <- .evaluate_components(common$mv, shared, TRUE)
  expanded <- .evaluate_components(component$mv, separate, TRUE)
  expect_equal(weights, rbind(c(.25, .75)))
  expect_equal(.evaluate_components(component$mv, separate, FALSE), weights)
  expect_equal(expanded, rbind(c(1, 1)))

  # Independent estimate and study intercepts with a zero log-SD slope.
  expected <- .2^2 * (.25 * diag(6) + .75 * outer(d$study, d$study, "=="))
  sd <- .component_scales(component, separate)
  expect_equal(.mv_covariance(common, rep(.2, 6), weights, 1:6, sampling = FALSE), expected)
  expect_equal(.mv_covariance(component, sd, expanded, 1:6, sampling = FALSE), expected)
})
