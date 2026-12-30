# Extracted from test-total-heterogeneity.R:134

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "RoBMA", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
bcg <- local({
  y <- c(-.8893, -1.5854, -1.3481, -1.4416, -.2175, -.7861, -1.6209, .0120, -.4694, -1.3713, -.3394, .4459, -.0173)
  v <- c(.3256, .1946, .4154, .0200, .0512, .0069, .2230, .0040, .0564, .0730, .0124, .5325, .0714)
  data.frame(y = y, v = v, lat = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33),
             year = c(48, 49, 60, 77, 73, 53, 73, 80, 68, 61, 74, 69, 76), kind = rep(c("a", "b", "c"), length.out = 13), lab = rep(1:5, length.out = 13))
})
effect <- prior("normal", list(0, 1))
total <- prior("normal", list(0, .5), list(0, Inf))
fitted_model <- function(fun, ..., sample = 6000L, seed = 1L, data = bcg) {
  do.call(fun, c(list(quote(y), quote(v)), list(...), list(data = data, measure = "RR", prior_effect = effect, prior_heterogeneity = total,
          sample = sample, burnin = 500L, adapt = 500L, chains = 2L, seed = seed, silent = TRUE, convergence_checks = NULL)))
}
x_both <- cbind(lat = drop(scale(bcg$lat)), year = drop(scale(bcg$year)))
integrated_loglik <- function(mean, tau, effect = TRUE) {
  w <- 1 / outer(tau^2, bcg$v, "+")
  r <- matrix(bcg$y, length(tau), nrow(bcg), byrow = TRUE) - mean
  out <- .5 * rowSums(log(w / (2 * pi))) - .5 * rowSums(w * r^2)
  if (!effect) return(out)
  precision <- rowSums(w) + 1
  out - .5 * log(precision) + .5 * rowSums(w * r)^2 / precision
}
grid_model <- function(open, k = length(open), effect = TRUE, n = 80L, x = x_both) {
  q <- (seq_len(n) - .5) / n
  size <- colMeans(x^2)
  g <- expand.grid(total = .5 * stats::qnorm(.5 + q / 2), r2 = q, part = if (k > 1L) q else 1, s1 = c(-1, 1), s2 = if (k > 1L) c(-1, 1) else 1)
  parts <- cbind(g$part, 1 - g$part)
  slope <- cbind(g$s1, g$s2) * sqrt(g$total^2 * g$r2 * parts * rep(size^-1, each = nrow(g))) * rep(c(1, 2) %in% open, each = nrow(g))
  tau <- g$total * sqrt(1 - g$r2 * rowSums(parts[, open, drop = FALSE]))
  loglik <- integrated_loglik(slope %*% t(x), tau, effect)
  peak <- max(loglik)
  weight <- exp(loglik - peak)
  list(evidence = peak + log(mean(weight)), weight = weight / sum(weight), tau = tau, slope = slope, total = g$total)
}

# test -------------------------------------------------------------------------
fit <- fitted_model(BMA, mods = ~ lat + year, prior_mods = prior_R2(prior("beta", list(1, 1), list(0, .5))), sample = 4000L,
                      data = transform(bcg, y = y / 5, v = v + .3))
expect_true(is.finite(logml(add_marglik(fit))))
expect_true(is.finite(suppressWarnings(as.data.frame(hypothesis(fit, "lat = -.1", standardized_coefficients = TRUE)))$BF10))
