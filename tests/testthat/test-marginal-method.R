test_that("marginal means use qCMDE for Bayes factors and KDE for plots by default", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .8, .9, .7, 1), se = rep(c(.1, .15), 4), f = gl(2, 4, labels = c("a", "b")))
  fit <- suppressWarnings(brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1,
                               sample = 500, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE))
  table <- function(...) suppressWarnings(as.data.frame(summary(marginal_means(fit, parameter = "f", bf = TRUE, ...))))
  default <- table()
  expect_equal(default, table(density_method = "qCMDE"))
  expect_false(isTRUE(all.equal(default$BF10, table(density_method = "KDE")$BF10)))
  test <- function(...) suppressWarnings(as.data.frame(hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0", ...)))
  expect_equal(test(), test(density_method = "qCMDE"))

  curve <- function(means, ...) suppressWarnings(prepare_plot(means, "marginal_means", "f", ...))$payload$curves$y
  kde <- curve(marginal_means(fit, density_method = "KDE"))
  qcmde <- curve(marginal_means(fit, density_method = "qCMDE"))
  expect_equal(curve(marginal_means(fit)), kde)
  expect_equal(curve(marginal_means(fit), density_method = "qCMDE"), qcmde)
  expect_false(isTRUE(all.equal(kde, qcmde)))

  expect_no_error(marginal_means(fit, normal_approximation = TRUE))
  expect_error(marginal_means(fit, normal_approximation = TRUE, density_method = "qCMDE"), class = "RoBMA_input_error")
})
