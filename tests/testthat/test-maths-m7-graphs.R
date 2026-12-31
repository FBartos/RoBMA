test_that("the compiled whitening graph gives the dense random-intercept density", {
  d <- data.frame(y = c(.2, -.1, .34), study = c(1, 1, 2))
  V <- diag(c(.04, .09, .05))
  V[1, 2] <- V[2, 1] <- .012
  tau <- .25
  mu <- rep(.12, 3)
  a <- brma.mv(yi = y, V = V, random = ~1 | study, data = d, measure = "SMD",
               known_v_parameterization = "whitened", only_priors = TRUE,
               prior_heterogeneity = prior("point", list(tau)),
               prior_effect = prior("normal", list(0, .5)))$analysis
  M <- V + tau^2 * outer(d$study, d$study, "==")
  r <- d$y - mu
  target <- -.5 * (3 * log(2 * pi) + log(det(M)) + sum(r * solve(M, r)))

  # With fixed inputs the deviance is deterministic. Use the generated precision.
  graph <- .multivariate_graph(a)
  rjags::load.module("dic", quiet = TRUE)
  con <- textConnection(c("model {", graph$code, "}"))
  on.exit(close(con))
  model <- rjags::jags.model(con, data = c(graph$data, list(N = 3, tau = tau, linear = mu)),
                             n.chains = 1, n.adapt = 0, quiet = TRUE)
  dev <- rjags::jags.samples(model, "deviance", 1, progress.bar = "none")$deviance
  expect_equal(-sum(dev) / 2 + log(abs(det(graph$data$rotate))), target, tolerance = 1e-11)
})
