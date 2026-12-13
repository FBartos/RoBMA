test_that("live plotmath titles and axis labels stay unevaluated in density plots", {
  fit <- review_factor_replay(c("A", "B"), contrast = "meandif")
  means <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  posterior <- prepare_plot(fit, "posterior", "g", prior = TRUE)
  prior <- prepare_plot(fit, "prior", "mu")
  marginal <- prepare_plot(means, "marginal_means", "g", prior = TRUE)

  plots <- list(
    function(...) plot.brma(fit, "mu", ...),
    function(...) plot_prior(fit, "mu", ...),
    function(...) graphics::plot(means, "g", prior = TRUE, ...),
    function(...) draw_plot(posterior, ...),
    function(...) draw_plot(prior, ...),
    function(...) draw_plot(marginal, ...)
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  title <- bquote(mu[.(2L)])
  for (render in plots) {
    expect_invisible(render(main = title, xlab = bquote(beta[i]), ylab = expression(f(theta))))
    graph <- render(plot_type = "ggplot", main = title, xlab = expression(beta[i]), ylab = bquote(f(theta)))
    expect_identical(graph$labels$title, expression(mu[2L]))
    expect_identical(graph$scales$get_scales("x")$name, expression(beta[i]))
    expect_identical(graph$scales$get_scales("y")$name, expression(f(theta)))
  }
  posterior$payload$label <- title
  expect_error(draw_plot(posterior), class = "RoBMA_plot_data_error")
})
