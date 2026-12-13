source(testthat::test_path("common-functions.R"))

test_that("a mixed density grid needs declared atoms while KDE also needs row membership", {
  # The second row is a continuous draw tied with the spike at zero.
  values <- c(0, 0, -.2, .4)
  leaf <- structure(values, class = c("marginal_posterior.simple", "marginal_posterior"))
  points <- data.frame(x = 0, mass = .25)
  density <- BayesTools::posterior_density_attribute(
    x = c(-1, 0, 1), y = c(0, .75, 0), method = "q_grid_cmde", density_method = "qCMDE"
  )
  attached <- .iwmde_attach_posterior_density(leaf, density, points)
  expect_null(BayesTools::posterior_metadata(attached, "atoms")$continuous_rows)
  curve <- .density_projected_curve(attached, values, length(values), NULL, density)$curve
  expect_identical(curve$x, density$x)
  expect_identical(curve$y, density$y)
  expect_identical(curve$atoms, points)
  expect_identical(curve$continuous_mass, .75)
  shifted <- data.frame(x = 1, mass = .25)
  estimated <- .density_projected_curve(attached, values, length(values), NULL, density,
    warnings = "density diagnostic", estimated_atoms = shifted)
  expect_identical(estimated$curve$atoms, shifted)
  expect_identical(estimated$warnings, "density diagnostic")
  expect_error(.density_projected_curve(attached, values, length(values), NULL,
    estimated_atoms = shifted), class = "RoBMA_detached_density_unavailable")
  expect_error(.density_projected_curve(attached, values, length(values), NULL),
               class = "RoBMA_detached_density_unavailable")

  declared <- BayesTools::posterior_atom_attribute(points, source = "synthetic gate")
  declared$continuous_rows <- c(FALSE, TRUE, TRUE, TRUE)
  BayesTools::posterior_metadata(leaf, "atoms") <- declared
  attached <- .iwmde_attach_posterior_density(leaf, density, points)
  expect_identical(BayesTools::posterior_metadata(attached, "atoms"), declared)
  kde <- .density_projected_curve(attached, values, length(values), NULL)$curve
  reference <- stats::density(values[declared$continuous_rows], n = 1000L)
  expect_equal(kde$x, reference$x)
  expect_equal(kde$y, .75 * reference$y)

  # A density on a changed scale cannot inherit the original atom table.
  changed <- .iwmde_attach_posterior_density(leaf, density, data.frame(x = .4, mass = .25))
  expect_null(BayesTools::posterior_metadata(changed, "atoms")$continuous_rows)
  expect_identical(as.numeric(BayesTools::posterior_metadata(changed, "atoms")$locations), .4)
})

test_that("coincident marginal spikes retain a marker in each level's colour", {
  d <- data.frame(yi = c(.1, .2, .3, .2, .1, .4), sei = .15, g = factor(rep(c("a", "b"), 3)))
  fit <- review_prior_replay(BMA(yi = yi, sei = sei, mods = ~ g, data = d, measure = "SMD",
                                 only_priors = TRUE, silent = TRUE))
  means <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  colours <- c("red", "green4")
  for (prior in c(FALSE, TRUE)) {
    prepared <- prepare_plot(means, "marginal_means", "g", prior = prior)
    atoms <- lapply(prepared$payload$layers, function(layer) layer$posterior$curve$atoms)
    expect_equal(nrow(atoms[[1L]]), 1L)
    expect_identical(atoms[[1L]], atoms[[2L]])
    plot <- draw_plot(prepared, "ggplot", col = colours, dots_prior = list(col = colours))
    markers <- Filter(function(x) "xend" %in% names(x), ggplot2::ggplot_build(plot)$data)
    expect_identical(unlist(lapply(markers, "[[", "colour"), use.names = FALSE),
                     rep(colours, if (prior) 2L else 1L))
  }
})

test_that("accepted qCMDE and IWMDE marginal plots preserve mixed measures", {
  skip_if_not_certification("Fresh BMA analysis with both density estimators.")
  skip_on_cran()
  skip_if_not_installed("rjags")
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
  fit <- BMA(yi = yi, sei = sei, mods = ~ g1, data = d, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, sample = 2500L,
             burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
             silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  x <- as.matrix(coda::as.mcmc(fit$fit))
  active <- x[, "mu_intercept_indicator"] == 2 | x[, "mu_g1_indicator"] == 2
  expect_true(any(active) && any(!active))
  for (method in c("qCMDE", "IWMDE")) {
    means <- marginal_means(fit, bf = FALSE, parameter = "g1", type = "averaged",
                            density_method = method,
                            density_control = list(samples = 5000L, n_points = 80L))
    prepared <- prepare_plot(means, "marginal_means", "g1", density_method = method)
    kde <- prepare_plot(means, "marginal_means", "g1", density_method = "KDE")
    expect_identical(prepared$payload$levels, c("a", "b"))
    for (i in seq_along(prepared$payload$levels)) {
      leaf <- means$inference$averaged$mu_g1[[i]]
      density <- BayesTools::posterior_metadata(leaf, "posterior_density")
      expect_identical(density$density_method, method)
      expect_identical(BayesTools::posterior_metadata(leaf, "atoms")$continuous_rows, unname(active))
      curve <- prepared$payload$layers[[i]]$posterior$curve
      expect_identical(curve$x, as.numeric(density$x))
      expect_identical(curve$y, as.numeric(density$y))
      expect_equal(curve$atoms, data.frame(x = 0, mass = mean(!active)))
      expect_equal(curve$continuous_mass, mean(active))
      reference <- stats::density(as.numeric(leaf)[active], n = 1000L)
      expect_equal(kde$payload$layers[[i]]$posterior$curve$y, reference$y * mean(active))
    }
    reference_plot <- graphics::plot(means, "g1", density_method = method, plot_type = "ggplot")
    stored <- unserialize(serialize(prepared, NULL))
    replay <- draw_plot(stored, plot_type = "ggplot")
    expect_equal(ggplot2::ggplot_build(replay)$data, ggplot2::ggplot_build(reference_plot)$data)
  }
})
