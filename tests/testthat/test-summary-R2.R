# The split of the heterogeneity, computed directly from the draws
data <- data.frame(y = c(.1, -.2, .3, .5, .2, .7, .1, .6), v = rep(.04, 8), x = c(-1.2, -.8, -.3, 0, .1, .6, .9, 1.4),
                   z = c(-1, -.6, -.7, .2, .4, .2, 1.1, .9), study = rep(1:4, each = 2))
fit_split <- function(fun, ...) {
  call <- as.call(c(substitute(fun), eval(substitute(alist(...))), quote(data), measure = "SMD", chains = 2L, sample = 300L,
                    burnin = 200L, adapt = 300L, seed = 1L, silent = TRUE, list(convergence_checks = NULL)))
  names(call)[vapply(call, identical, NA, quote(data))] <- "data"
  suppressWarnings(eval(call))
}
population_variance <- function(x) rowMeans((x - rowMeans(x))^2)
row_of <- function(table, name) table$Mean[table$parameter == name]

test_that("summary_R2() divides the variance of the true effects of any meta-regression", {
  fit <- fit_split(brma, yi = y, vi = v, mods = ~ x + z)
  draws <- unclass(posterior::as_draws_matrix(fit))
  explained <- population_variance(draws[, c("mu_x", "mu_z")] %*% t(data[c("x", "z")]))
  random <- draws[, "tau"]^2
  table <- as.data.frame(summary_R2(fit))
  expect_equal(row_of(table, "total"), mean(sqrt(explained + random)), tolerance = 1e-6)
  expect_equal(row_of(table, "moderators"), mean(sqrt(explained)), tolerance = 1e-6)
  expect_equal(row_of(table, "R2"), mean(explained / (explained + random)), tolerance = 1e-6)
  own <- cbind(x = draws[, "mu_x"]^2 * mean((data$x - mean(data$x))^2), z = draws[, "mu_z"]^2 * mean((data$z - mean(data$z))^2))
  expect_equal(row_of(table, "x"), mean(own[, "x"] / rowSums(own)), tolerance = 1e-6)
  expect_false("R2 (prior)" %in% table$parameter)
  expect_output(print(summary_R2(fit)), "Division of the Heterogeneity")
})

test_that("summary_R2() averages the variances of the random effects over the estimates", {
  scaled <- fit_split(brma, yi = y, vi = v, mods = ~ x, scale = ~ z)
  draws <- unclass(posterior::as_draws_matrix(scaled))
  tau <- predict(scaled, type = "scale")
  expect_equal(row_of(as.data.frame(summary_R2(scaled)), "random"), mean(sqrt(rowMeans(unclass(as.matrix(tau))^2))), tolerance = 1e-6)
  slopes <- fit_split(brma.mv, yi = y, V = v, mods = ~ x, random = ~ x | study)
  expect_equal(row_of(as.data.frame(summary_R2(slopes)), "random"),
               mean(sqrt(rowMeans(unclass(as.matrix(predict(slopes, type = "scale")))^2))), tolerance = 1e-6)
  nested <- as.data.frame(summary_R2(fit_split(brma, yi = y, vi = v, mods = ~ x, cluster = study)))
  expect_equal(row_of(nested, "between") + row_of(nested, "within"), 1, tolerance = 1e-8)
})

test_that("summary_R2() of a model average uses the moderators of each draw", {
  fit <- fit_split(BMA, yi = y, vi = v, mods = ~ x + z)
  table <- as.data.frame(summary_R2(fit))
  given <- as.data.frame(summary_R2(fit, conditional = TRUE))
  expect_gt(row_of(given, "x"), row_of(table, "x"))
  expect_error(summary_R2(fit_split(brma, yi = y, vi = v)), class = "RoBMA_unavailable")
  expect_error(summary_R2(1), class = "RoBMA_input_error")
})
