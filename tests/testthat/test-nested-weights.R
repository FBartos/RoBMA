.nested_policy <- list(selection.sampler = "slice.coarse", sampler.nested.weights = TRUE)

.nested_fixture <- function(fine = rep(1,4L), reverse = FALSE) {
  branches <- list(prior_none(), prior_weightfunction("one-sided", c(.05, .5), prior_weights = 2),
                   prior_weightfunction("one-sided", c(.025, .05, .5), wf_cumulative(fine), prior_weights = 3))
  if (reverse) branches <- branches[c(1L,3L,2L)]
  .bias_plan(branches, .2, .15, "positive", FALSE, c(FALSE, TRUE, TRUE))
}

test_that("a unique leading split is the only eligible nested representation", {
  plan <- .nested_fixture()
  compiled <- .bias_code(plan, .nested_policy)
  expect_identical(compiled$nested_weights$branches, c(coarse = 2L, fine = 3L))
  expect_identical(.bias_code(.nested_fixture(reverse = TRUE), .nested_policy)$nested_weights$branches,
                   c(coarse = 3L, fine = 2L))
  expect_false(.bias_code(plan)$nested_weights$realized)
  disabled <- list(selection.sampler = "jags.default", sampler.nested.weights = TRUE)
  expect_false(.bias_code(plan, disabled)$nested_weights$realized)
  retained <- c(.nested_policy, list(all_sources_conditioned = TRUE))
  expect_false(.bias_code(plan, retained)$nested_weights$realized)
  unequal <- .bias_code(.nested_fixture(c(1,2,1,1)), .nested_policy)
  expect_match(unequal$nested_weights$reason, "no eligible")
  for (j in 2:3) {
    more <- c(plan$branches, plan$branches[j])
    repeated <- .bias_plan(more, .2, .15, "positive", FALSE, c(FALSE,TRUE,TRUE,TRUE))
    expect_match(.bias_code(repeated, .nested_policy)$nested_weights$reason, "multiple eligible")
  }
  two <- plan$branches
  two[[2L]]$side <- "two-sided"
  expect_false(.bias_code(.bias_plan(two, .2, .15, "positive", FALSE, plan$alternative),
                          .nested_policy)$nested_weights$realized)
  expect_identical(compiled$monitor, unequal$monitor)
  expect_identical(compiled$data$branchmass, c(1,2,3) / 6)
  rows <- compiled$samplers
  expect_identical(vapply(rows, function(x) x$node, ""), c("branch","nestedA","nestedV","nestedU"))
  expect_identical(rows[[2L]]$active, c(2,3))
  expect_identical(rows[[3L]]$active, c(2,3))
  expect_identical(rows[[4L]]$active, 3)
  expect_identical(vapply(rows, function(x) x$dependent, logical(1)), c(FALSE,TRUE,FALSE,FALSE))
})

test_that("sampler roles describe the stochastic sources, including ordinary branches", {
  branches <- c(.nested_fixture()$branches, list(
    prior_PET("gamma", list(1,2)), prior_PEESE("point", list(.1)),
    prior_weightfunction("two-sided", .1),
    prior_weightfunction("one-sided", c(.1,.2), wf_independent(prior("beta",list(2,2)))),
    prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2)))))
  plan <- .bias_plan(branches, .1, .2, "positive", FALSE, seq_along(branches) > 1)
  rows <- .bias_code(plan, .nested_policy)$samplers
  names(rows) <- vapply(rows, function(x) x$node, "")
  expect_setequal(names(rows), c("branch","nestedA","nestedV","nestedU","slope4","part6[1:2]",
                                "weight7bin2","weight7bin3"))
  expect_identical(rows$slope4$role, "bias_slope")
  expect_identical(rows$slope4$distribution, "gamma")
  expect_identical(rows$weight7bin3$distribution, "beta")
  expect_identical(rows[["part6[1:2]"]]$dimension, 2L)
  expect_true(all(vapply(rows, function(x) is.finite(x$scale) && x$scale > 0, logical(1))))
  single <- .bias_plan(branches[6L], .1, .2, "positive", FALSE, TRUE)
  direct <- .bias_code(single, .nested_policy)$samplers
  expect_length(direct, 1L)
  expect_null(direct[[1L]]$gate)
  expect_null(direct[[1L]]$active)
})

test_that("both representations preserve branch evidence and every simplex spacing", {
  plan <- .nested_fixture()
  # One observation from a standard normal has a uniform one-sided p-value.
  # At p=.2 the selected density, relative to the ordinary one, is w[3]
  # divided by sum(width*w). For uniform simplex spacings use independent
  # exponential variables G: the same ratio is sum(G[tail])/sum(cut*G).
  # Integrating exp(-t*sum(cut*G)) over t gives the reciprocal denominator.
  ratio <- function(cuts) {
    if (!length(cuts)) return(1)
    upper <- c(cuts,1)
    stats::integrate(function(t) vapply(t, function(v) {
      f <- 1/(1+v*upper)
      sum(f[upper > .2]) * prod(f)
    }, 0), 0, Inf, rel.tol = 1e-10)$value
  }
  expected <- vapply(plan$branches, function(branch) ratio(branch$steps), 0)
  mass <- expected*plan$prior
  # A Bernoulli event with probability .025 times the selected likelihood
  # ratio is a bounded likelihood for this fixture. The common constant
  # cancels when comparing posterior branch probabilities.
  for (enabled in c(FALSE, TRUE)) {
    policy <- .nested_policy
    policy$sampler.nested.weights <- enabled
    emitted <- .bias_code(plan, policy)
    run <- function(observed) {
      score <- "score <- omega3 / (.025*omega1 + .025*omega2 + .45*omega3 + .5*omega4)"
      model <- paste(c("model {", emitted$code, score, if (observed) "y ~ dbern(.025*score)", "}"),
                     collapse = "\n")
      data <- emitted$data
      if (observed) data$y <- 1
      fit <- BayesTools::bt_run(model, data, c("branch","score",paste0("omega",1:4)),
                                chains = 2L, sample = 7500L, burnin = 500L, adapt = 1000L, seed = 93L)
      do.call(rbind, fit$chains)
    }
    prior_draws <- run(FALSE)
    posterior <- run(TRUE)
    expect_lt(max(abs(tabulate(posterior[,"branch"], nbins = 3L) / nrow(posterior) - mass/sum(mass))), .035)
    for (j in 2:3) {
      rows <- prior_draws[prior_draws[, "branch"] == j, ]
      expect_lt(abs(mean(rows[, "score"]) - expected[j]), .03)
      map <- plan$map[[j]]
      w <- rows[, paste0("omega", match(seq_len(max(map)), map))]
      k <- ncol(w)
      spacings <- w - cbind(w[, -1L], 0)
      expect_true(all(spacings > 0))
      expect_lt(max(abs(colMeans(spacings) - 1/k)), .015)
      covariance <- (diag(k) - 1/k) / (k*(k+1))
      expect_lt(max(abs(stats::cov(spacings) - covariance)), .006)
    }
  }
})
