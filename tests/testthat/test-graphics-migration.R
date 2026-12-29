# Test the public detached routes with no active graphics device and no
# surviving reference to the source records.
.graphics_case <- function(fun = brma, ...) {
  d <- data.frame(y = c(.12, -.18, .2, .4, -.1, .2, .1, .15), se = rep(c(.1, .2), 4L),
                  g = factor(rep(letters[1:2], 4L)), x = 1:8)
  fun(yi = y, sei = se, data = d, measure = "SMD", ...,
      chains = 2L, sample = 250L, seed = 43L, adapt = 500L, burnin = 150L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
}

test_that("a marginal prior overlay and all mixed spikes use the displayed probability axis", {
  fit <- .graphics_case(BMA, mods = ~g)
  m <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  for (obj in list(fit, m)) {
    kind <- if (inherits(obj, "marginal_means.brma")) "marginal_means" else "posterior"
    panel <- prepare_plot(obj, kind, "g", prior = TRUE)
    layer <- prepare_plot(obj, "lines", "g", prior = TRUE)
    expect_equal(layer$payload, graphics::lines(obj, "g", prior = TRUE, as_data = TRUE))
    expect_equal(prepare_plot(obj, "lines", "g")$payload, graphics::lines(obj, "g", as_data = TRUE))
    expect_equal(layer$payload$spikes$mass, panel$payload$prior$spikes$mass)
    main_auto <- draw_plot(panel, "ggplot", ylim = c(0, 9))
    ratio_auto <- attr(main_auto, "bt_spike_ratio")
    built_auto <- ggplot2::ggplot_build(main_auto)$data
    segments_auto <- Filter(function(x) "yend" %in% names(x), built_auto)
    expect_equal(segments_auto[[1L]]$yend, panel$payload$prior$spikes$mass * ratio_auto)
    expect_equal(segments_auto[[2L]]$yend, panel$payload$spikes$mass * ratio_auto)
    main <- draw_plot(panel, "ggplot", ylim = c(0, 9), ylim2 = c(0, 1))
    built <- ggplot2::ggplot_build(main)$data
    segments <- Filter(function(x) "yend" %in% names(x), built)
    expect_equal(segments[[1L]]$yend, panel$payload$prior$spikes$mass * 9)
    expect_equal(segments[[2L]]$yend, panel$payload$spikes$mass * 9)
    extra <- draw_plot(unserialize(serialize(layer, NULL)), "ggplot", add = TRUE,
                       ylim = c(0, 9), ylim2 = c(0, 1))
    layers <- ggplot2::ggplot_build(main + extra)$data
    expect_equal(layers[[length(layers)]]$yend, layer$payload$spikes$mass * 9)
  }
  # Base mixed-density overlay must match BayesTools' resolved automatic spike ratio
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(fit, "mu", prior = TRUE)
  st_host <- BayesTools::bt_device_state()
  expect_true(!is.null(st_host) && is.finite(st_host$ratio) && st_host$ratio > 0)
  seen_y1 <- numeric(0)
  testthat::local_mocked_bindings(
    arrows = function(x0, y0, x1, y1, ...) { seen_y1 <<- c(seen_y1, y1); invisible(NULL) },
    .package = "graphics"
  )
  graphics::lines(fit, "mu", col = "blue")
  p_mu <- prepare_plot(fit, "lines", "mu")$payload
  expect_equal(seen_y1, p_mu$spikes$mass * st_host$ratio, tolerance = 1e-10)
  expect_error(prepare_plot(m, "lines", "g", prior = TRUE, density_method = "KDE"),
               class = "RoBMA_plot_data_error")
})

test_that("prior selectors, component bands and coordinate diagnostics survive detachment", {
  law <- prior("normal", list(.123456, 1))
  expect_output(print_prior(law, digits = 4), "0.1235")
  expect_identical(print_prior(law, digits = 2, silent = TRUE), law)
  expect_error(print_prior(law, digits = -1), class = "RoBMA_plot_data_error")
  f <- .graphics_case(bselmodel, prior_bias = prior_weightfunction("one-sided", .025))
  expect_output(print_prior(f, "mu", digits = 2), "Normal|Cauchy|t")
  weights <- prepare_plot(f, "prior", "bias")
  expect_equal(weights$payload, plot_prior(f, "bias", as_data = TRUE))
  expect_equal(weights$payload, plot_prior(f, component = "bias", as_data = TRUE))
  expect_equal(weights$payload$line$y, c(1,1,.5,.5))
  combined <- prepare_plot(f, "prior", c("mu", "tau", "bias"))
  expect_named(combined$payload$panels, c("mu", "tau", "bias"))
  expect_equal(combined$payload$panels$bias, weights)
  law <- prior_PET("point", list(.2))
  pet <- .graphics_case(bPET, effect_direction = "negative", prior_bias = law)
  shift <- prepare_plot(pet, "prior", "bias", n_points = 19L)
  expect_equal(shift$payload$line$y, -.2 * shift$payload$line$x)
  expect_equal(shift$payload$line$low, shift$payload$line$high)
  trace <- prepare_plot(f, "diagnostic", "omega")
  expect_equal(trace$payload$values$chain, rep(f$analysis$chain, 2L))
  expect_equal(trace$payload$values$coordinate, rep(trace$payload$panels, each = nrow(f$analysis$draws)))
  expect_equal(plot_diagnostic_trace(f, "omega", as_data = TRUE), trace$payload)
  expect_s3_class(plot_diagnostic_trace(f, "omega", plot_type = "ggplot", individual = FALSE), "ggplot")
  rm(f, pet)
  expect_named(draw_plot(unserialize(serialize(trace, NULL)), "ggplot"), trace$payload$panels)
  expect_named(draw_plot(unserialize(serialize(combined, NULL)), "ggplot"), c("mu","tau","bias"))
  expect_s3_class(draw_plot(shift, "ggplot"), "ggplot")
  broken <- trace
  broken$payload$values$chain[1L] <- 100
  expect_error(draw_plot(broken), class = "RoBMA_plot_data_error")
})

test_that("z-curve overrides choose their own posterior rows, grid and interval", {
  fit <- .graphics_case()
  z <- as_zplot(fit)
  display <- prepare_plot(z, "zplot", plot_extrapolation = TRUE, from = -2, to = 2,
    dots_fit = list(by = 1, probs = c(.1,.9), max_samples = 31, plot_ci = FALSE, color = "purple"),
    dots_extrapolation = list(by = .5, max_samples = 59, col = "red"))
  expected <- graphics::lines(z, as_data = TRUE, from = -2, to = 2, by = 1,
                              probs = c(.1,.9), max_samples = 31, plot_ci = FALSE)
  expect_equal(display$payload$fitted, expected)
  expect_equal(nrow(display$payload$extrapolated), 9L)
  expect_equal(display$payload$target$fitted$draws, 31L)
  expect_equal(display$payload$target$extrapolated$draws, 59L)
  observed <- fit$analysis$y / fit$analysis$se
  counts <- table(cut(observed, breaks = seq(-2, 2, by = .5), include.lowest = TRUE))
  expect_equal(display$payload$counts, as.integer(counts))
  expect_equal(sum(display$payload$counts) + display$payload$n_outside, length(fit$analysis$y))
  expect_equal(prepare_plot(z, "hist"), prepare_plot(z, "zplot_hist"))
  expect_equal(prepare_plot(z, "lines"), prepare_plot(z, "zplot_lines"))
  graph <- draw_plot(unserialize(serialize(display, NULL)), "ggplot")
  layers <- ggplot2::ggplot_build(graph)$data
  expect_length(layers, 4L)
  expect_equal(layers[[2L]]$y, expected$y)
  expect_identical(unique(layers[[2L]]$colour), "purple")
  bad <- display
  bad$payload$counts[1L] <- 999L
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(z, "zplot", dots_extrapolation = list(unsupported = 1),
                            plot_extrapolation = TRUE), class = "RoBMA_plot_data_error")
})

test_that("a portable forest carries transformed intervals, weights and callback labels", {
  skip_if_not_installed("metafor")
  fit <- .graphics_case(weights = rep(c(.7,1), 4L))
  plain <- prepare_plot(fit, "forest", addpred = TRUE, predstyle = "dist")
  transformed <- prepare_plot(fit, "forest", addpred = TRUE, predstyle = "dist", transf = tanh)
  axis <- prepare_plot(fit, "forest", addpred = TRUE, atransf = tanh)
  expect_equal(transformed$payload$studies$yi, tanh(plain$payload$studies$yi))
  expect_equal(plain$payload$studies$likelihood_weight, fit$analysis$weights)
  before <- plain$payload$addpoly_args$preddist
  after <- transformed$payload$addpoly_args$preddist
  expect_equal(after$x, tanh(before$x))
  expect_equal(after$density, before$density / (1 - after$x^2))
  expect_equal(after$pi.lb, tanh(before$pi.lb))
  expect_equal(axis$payload$studies$yi, plain$payload$studies$yi)
  detached <- metafor::forest(fit, addpred = TRUE, atransf = tanh, as_data = TRUE, digits = 3)
  expect_identical(detached$axis,"tanh")
  expect_equal(detached$addpoly_args$digits,3)
  expect_true(.plot_plain(unclass(detached)))
  adapter <- as_metafor_forest(fit, addpred = TRUE, atransf = tanh, digits = 3)
  expect_identical(adapter$forest_args$atransf, tanh)
  expect_identical(adapter$addpoly_args$atransf, tanh)
  expect_equal(adapter$addpoly_args$digits, 3)
  expect_error(metafor::forest(fit, as_data = TRUE, ci.lb = numeric(8)), class = "RoBMA_plot_data_error")
  expect_error(draw_plot(plain, "ggplot", ci.ub = numeric(8)), class = "RoBMA_plot_data_error")
  calls <- 0L
  label <- function(x, shift) {
    calls <<- calls + 1L
    x + shift
  }
  custom <- prepare_plot(fit, "forest", addpred = TRUE, atransf = label, targs = .1, at = c(-1,0,1))
  expect_gt(calls, 0)
  expect_true(.plot_plain(unclass(custom)))
  calls <- 0L
  rm(fit, label)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (record in unserialize(serialize(list(plain, transformed, axis, custom), NULL))) {
    expect_invisible(draw_plot(record))
    expect_s3_class(plot <- draw_plot(record, "ggplot"), "ggplot")
    print(plot)
  }
  expect_equal(calls, 0L)
  expect_equal(as.numeric(plot$scales$get_scales("x")$labels(c(-1,0,1))), c(-.9,.1,1.1))
  expect_invisible(metafor::forest(adapter))
  expect_s3_class(metafor::forest(adapter, plot_type = "ggplot"), "ggplot")
})

test_that("a product-rule funnel resolves sampling and random sources before selection", {
  d <- data.frame(y = c(.31,-.15,.22,.07), obs = 1:4, paper = rep(1:2, each=2L))
  V <- diag(.04,4)
  V[1,2] <- V[2,1] <- .01
  V[3,4] <- V[4,3] <- -.004
  cut <- stats::qnorm(.95)
  mix_cdf <- function(x, se, inside, outside) {
    stats::integrate(function(z) {
      mu <- .1 + z * outside
      left <- stats::pnorm(cut*se, mu, inside)
      prob <- stats::pnorm(x, mu, inside)
      stats::dnorm(z) * (.4*prob + .6*pmax(0,prob-left)) / (1 - .6*left)
    }, -Inf, Inf, rel.tol=1e-8)$value
  }
  for (sampling in c("integrate","condition")) {
    law <- selection_model(other_random_effects = "condition", known_sampling_variance = sampling)
    fit <- bselmodel.mv(yi=y, V=V, random=list(paper=~1|paper,obs=~1|obs), data=d, measure="SMD",
      prior_bias=prior_weightfunction("one-sided", .05, wf_fixed(c(1,.4)), model=law),
      prior_effect=prior("point", list(.1)), scale=list(paper=~1, obs=~1),
      prior_scale=list(paper=list(intercept=prior("point",list(.3*sqrt(.3)))),
                       obs=list(intercept=prior("point",list(.3*sqrt(.7))))),
      effect_direction="positive", chains=1L, sample=25L, adapt=500L, burnin=100L,
      parallel=FALSE, seed=13L, silent=TRUE, convergence_checks=NULL)
    observed <- prepare_plot(fit, "funnel")
    predictive <- prepare_plot(fit, "bfunnel", max_samples=2L)
    for (band in list(observed$payload, predictive$payload)) {
      for (j in c(1L,50L,100L)) {
        se <- band$refline$y[j]
        inside <- sqrt(.7*.3^2 + if (sampling=="integrate") se^2 else 0)
        outside <- sqrt(.3*.3^2 + if (sampling=="condition") se^2 else 0)
        x <- c(band$funnel_edge1$x[j], band$refline$x[j], band$funnel_edge2$x[j])
        actual <- vapply(x, mix_cdf, 0, se=se, inside=inside, outside=outside)
        expect_lt(max(abs(actual-c(.025,.5,.975))), 1e-5)
      }
    }
    if (sampling=="condition") {
      # All variation is retained when the random effects are absent.
      cancel <- prepare_plot(fit, "funnel", sampling_heterogeneity=FALSE)$payload
      expect_equal(cancel$funnel_edge2$x, .1 + stats::qnorm(.975)*cancel$refline$y, tolerance=1e-6)
    }
  }
})

test_that("a unique regression partner is automatic and continuous grids preserve duplicates", {
  fit <- .graphics_case(mods = ~x*g)
  expect_error(regplot(fit, as_data=TRUE), class="RoBMA_input_error")
  at <- c(5,1,7,5)
  grouped <- prepare_plot(fit, "regplot", mod="x", at=at, pi=TRUE, si=TRUE)
  explicit <- regplot(fit, mod="x", by="g", at=at, pi=TRUE, si=TRUE, as_data=TRUE)
  expect_equal(grouped$payload, explicit)
  expect_identical(explicit$by_name, "g")
  expect_equal(explicit$pred$x, rep(sort(at), 2L))
  expect_equal(explicit$pred$y[c(2,6)], explicit$pred$y[c(3,7)])
  expect_equal(explicit$pi$lower[c(2,10)], explicit$pi$lower[c(3,11)])
  expect_length(explicit$sei, 1L)
  expect_equal(regplot(fit, mod="x", psize=0, as_data=TRUE)$points$size, rep(0,8))
  categorical <- prepare_plot(fit, "regplot", mod="g")
  expect_identical(categorical$payload$by_name, "x")
  expect_length(categorical$payload$groups, 3L)
  graph <- draw_plot(categorical, "ggplot", box.width=.45)
  boxes <- ggplot2::ggplot_build(graph)$data[1:3]
  for (layer in boxes) expect_equal(layer$xmax-layer$xmin, rep(.15,2))
  bad <- grouped
  bad$payload$pi$group_id[1L] <- 2L
  expect_error(draw_plot(bad),class="RoBMA_plot_data_error")
})

test_that("residual funnel metadata distinguish deletion from conditioning", {
  fit <- .graphics_case(mods = ~x)
  p <- funnel(fit, type="rstandard", conditioning_depth="marginal", as_data=TRUE)
  expect_equal(p$points$unit, rep("estimate",8))
  expect_equal(p$points$conditioning_depth, rep("marginal",8))
  expect_null(p$points$retained_context)
  f <- .graphics_case(prior_effect=prior("point",list(.1)),prior_heterogeneity=prior("point",list(.2)))
  f <- add_loo(f)
  for (chart in list(funnel(f,residual=TRUE,as_data=TRUE), stats::qqnorm(f,as_data=TRUE))) {
    expect_null(chart$points$conditioning_depth)
    expect_equal(chart$points$retained_context, rep(attr(f$analysis$results$loo,"RoBMA_target")$retained_context,8))
  }
})

test_that("a mixed-contrast interaction retains its structural cells on each scale", {
  d <- expand.grid(x=1:3, f=factor(c("A","B")), h=factor(c("p","q")))
  d$y <- seq(-.2,.2,length.out=nrow(d))
  orth <- prior_factor("mnormal", list(0, .35), contrast="orthonormal")
  tr <- prior_factor("normal", list(1,.4), contrast="treatment")
  fit <- brma(yi=y,sei=rep(.5,nrow(d)),mods=~ x * f * h,data=d,
    measure="GEN",prior_unit_information_sd=1,
    prior_mods=list(f=orth,h=tr,`x:f`=orth,`x:h`=tr,`f:h`=orth,`x:f:h`=orth),
    prior_heterogeneity=prior("point",list(0)),
    chains=1L,sample=300L,burnin=100L,adapt=500L,silent=TRUE,seed=51L,convergence_checks=NULL)
  for (std in c(TRUE,FALSE)) {
    p <- prepare_plot(fit,"posterior","x:f:h",prior=TRUE,standardized_coefficients=std)
    expect_length(p$payload$labels,4L)
    for (layer in list(p$payload,p$payload$prior)) {
      expect_equal(layer$spikes$mass,c(1,1))
      expect_equal(layer$spikes$x,c(0,0))
      expect_equal(layer$spikes$group,p$payload$labels[1:2])
    }
    curve <- p$payload$prior$curves
    sd <- .35 / sqrt(2) / if (std) 1 else stats::sd(d$x)
    expect_equal(curve$y, stats::dnorm(curve$x,sd=sd),tolerance=1e-5)
    point <- prepare_plot(fit, "posterior", "x:f:h[A,p]", prior=TRUE, standardized_coefficients=std)
    expect_null(point$payload$curves)
    expect_equal(point$payload$prior$spikes$mass,1)
    expect_equal(point$payload$spikes$mass,1)
    level <- prepare_plot(fit, "posterior","x:f:h",level="B,q",prior=TRUE,standardized_coefficients=std)
    expect_equal(level$payload$labels,p$payload$labels[4L])
    expect_null(level$payload$spikes)
    expect_s3_class(draw_plot(level,"ggplot"),"ggplot")
  }
  for (n in list(0,1.5,Inf,matrix(100))) {
    expect_error(marginal_means(fit,n_samples=n),class="RoBMA_input_error")
  }
})

test_that("a level selector takes precedence over a collapsed term view", {
  fit <- .graphics_case(BMA, mods=~g)
  one <- prepare_plot(fit, "models", "g[b]", predictor_view="terms")
  expect_equal(one, prepare_plot(fit, "models", "g[b]", predictor_view="levels"))
  alias <- prepare_plot(fit, "models", "mu_g[b]", predictor_view="terms")
  expect_identical(alias$parameter, "mu_g[b]")
  expect_equal(alias$payload, one$payload)
  expect_identical(one$payload$rows$key, "g[b]")
  expect_identical(one$payload$models, prepare_plot(fit,"models")$payload$models)
  expect_equal(BayesTools::bt_prepare_plot(fit,"models","g[b]"), one)
  expect_s3_class(BayesTools::bt_draw_plot(one,"ggplot"),"ggplot")
})

test_that("exchangeable SD axes and level correlations are distinct plot targets", {
  d <- data.frame(y=seq(-.2,.5,length.out=12L),group=factor(rep(letters[1:3],4L)),
                  study=factor(rep(1:4,each=3)))
  fit <- brma.mv(yi=y,V=diag(.04,12),mods=~group,random=~us(1+group|study),data=d,
    measure="SMD",prior_heterogeneity=prior("normal",list(0,.3),list(0,Inf)),
    set_contrast_factor_predictors="meandif",sample=200L,burnin=100L,adapt=500L,chains=1L,
    seed=42L,convergence_checks=NULL,parallel=FALSE,silent=TRUE)
  field <- "rho_total(intercept,group)"
  diagnostic <- prepare_plot(fit,"diagnostic", field, component="random")
  total <- diagnostic$payload$values$y
  signed <- vapply(letters[1:3], function(label) {
    prepare_plot(fit,"diagnostic",paste0("rho(intercept,group[",label,"])"))$payload$values$y
  }, numeric(length(total)))
  # The three unit-length deviation vectors span an isotropic 2D subspace.
  expect_lt(max(abs(rowSums(signed))),1e-8)
  expect_equal(total^2, rowSums(signed^2)*2/3, tolerance=1e-8)
  panel <- prepare_plot(fit, "posterior", field, prior=TRUE, component="random")
  expect_true(all(panel$payload$curves$x >= 0 & panel$payload$curves$x <= 1))
  expect_true(all(panel$payload$prior$curves$x >= 0 & panel$payload$prior$curves$x <= 1))
  sd <- prepare_plot(fit, "diagnostic", "tau(group)")$payload$values$y
  variance <- prepare_plot(fit, "diagnostic", "tau2(group)")$payload$values$y
  expect_equal(sd^2, variance, tolerance=1e-8)
  expect_s3_class(draw_plot(unserialize(serialize(panel,NULL)), "ggplot"), "ggplot")
})

test_that("the forest as_data route also detaches transformation functions", {
  skip_if_not_installed("metafor")
  f <- brma(c(.1,-.15,.22,.32), sei=rep(.2,4L), measure="SMD", seed=72,
            sample=160, adapt=500, burnin=100, chains=1, silent=TRUE, convergence_checks=NULL)
  p <- metafor::forest(f,as_data=TRUE,atransf=exp)
  q <- metafor::forest(f,as_data=TRUE,transf=tanh)
  expect_identical(p$axis,"exp")
  expect_equal(q$studies$yi,tanh(p$studies$yi))
  for (record in list(p,q)) {
    expect_true(.plot_plain(unclass(record)))
    expect_identical(unserialize(serialize(record,NULL)),record)
    expect_null(record$forest_args$atransf)
    expect_null(record$addpoly_args$transf)
  }
})
