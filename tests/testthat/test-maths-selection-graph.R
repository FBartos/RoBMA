test_that("the observation graph subtracts PET and PEESE shifts for negative direction", {
  # Read the JAGS node directly. Post-fit log_lik() computes its own shift.
  y <- c(-.18, -.07, .09)
  se <- c(.12, .24, .16)
  exempt <- c(FALSE, TRUE, FALSE)
  plan <- .bias_plan(list(prior_PET("point", list(.5)), prior_PEESE("point", list(.5))),
                     y, se, "negative", exempt, c(TRUE, TRUE))
  obs <- .observation_code(plan, y, se)
  program <- paste(c("model {", obs$code, "}"), collapse = "\n")
  for (pet in c(TRUE, FALSE)) {
    data <- c(obs$data, list(N = 3L, linear = rep(.1, 3), prec = 1 / (se^2 + .15^2),
                             se = se, PET = .5 * pet, PEESE = .5 * (!pet)))
    con <- textConnection(program)
    graph <- tryCatch(rjags::jags.model(con, data, n.adapt = 0L, quiet = TRUE),
                      finally = close(con))
    location <- rjags::jags.samples(graph, "obsMean", 1L, progress.bar = "none")$obsMean
    offset <- if (pet) .5 * se else .5 * se^2
    expect_equal(as.numeric(location), .1 - ifelse(exempt, 0, offset), tolerance = 1e-12)
  }
})

test_that("both innovations enter the retained sampling error", {
  V <- matrix(c(.04, .02, .02, .09), 2)
  K <- diag(c(.03, .06))
  S <- V + K
  mu <- c(.1, -.1)
  y <- c(-.08, .3)
  z <- c(.7, -.4, -.1, .6)
  # Condition independent Gaussian draws by minimizing their joint squared
  # distance from (e0, u0) in precision units subject to e + u = y - mu.
  e0 <- t(chol(V)) %*% z[1:2]
  u0 <- t(chol(K)) %*% z[3:4]
  e <- solve(solve(V) + solve(K), solve(V, e0) + solve(K, y - mu - u0))
  norm <- prod(.3 + .7 * pnorm(0, mu + drop(e), sqrt(diag(K))))
  base <- -log(2*pi) - .5 * (log(det(S)) + sum((y - mu) * solve(S, y - mu)))
  args <- list(mu, as.numeric(S), sqrt(diag(V)), 0, c(1, .3), c(1, 2), c(1, 2),
               c(-1, 0, 512, 8192, 8, .005, 1), 0, as.numeric(V), as.numeric(K), z)
  expect_equal(.selection_native(y, args, FALSE), base + log(.3 / norm), tolerance = 1e-10)
})
