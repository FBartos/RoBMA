test_that("Round 2 D1A/D2a/D3a/D4/Q1: unified bt_table summary, compact selection, baseline heterogeneity, and models", {
  skip_if_not_installed("rjags")
  d <- data.frame(
    y     = c(0.12, -0.08, 0.25, 0.41, 0.05, -0.15, 0.30, 0.18, -0.02, 0.22, 0.35, 0.09),
    se    = rep(c(0.14, 0.18, 0.22), 4L),
    study = rep(1:6, each = 2L),
    esid  = seq_len(12L),
    x     = seq(-1, 1, length.out = 12L),
    grp   = factor(rep(c("ctrl", "trt"), 6L))
  )

  # 1. Ordinary location-scale model: D3a header/footnote + Q1 baseline vs pooled heterogeneity
  f_ls <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~ x, scale = ~ x,
               chains = 2L, sample = 200L, burnin = 100L, adapt = 300L,
               seed = 201L, silent = TRUE, convergence_checks = NULL)
  s_ls <- summary(f_ls)
  expect_s3_class(s_ls, "bt_table_set")
  expect_null(s_ls$estimates_random)
  expect_null(s_ls$inclusion_random)
  expect_match(s_ls$title, "Location-Scale Model", fixed = TRUE)
  expect_true(all(c("location", "scale") %in% names(s_ls$tables)))
  txt_ls <- utils::capture.output(print(s_ls))
  expect_true(any(grepl("^Location$", trimws(txt_ls))))
  expect_true(any(grepl("^Scale$", trimws(txt_ls))))
  expect_true(any(grepl("exp(intercept)", txt_ls, fixed = TRUE)))

  het_ls <- summary_heterogeneity(f_ls)
  expect_s3_class(het_ls, "bt_table")
  expect_equal(het_ls["tau", "Mean"], s_ls$estimates_scale["exp(intercept)", "Mean"], tolerance = 1e-10)
  het_ls_fn <- vapply(het_ls$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl("scale formula intercept", het_ls_fn, fixed = TRUE)))
  expect_true(any(grepl("pooled_heterogeneity()", het_ls_fn, fixed = TRUE)))
  # pooled_heterogeneity() still reports observed-sample average
  tau_rows <- .tau_draws(.analysis(f_ls))
  expect_equal(as.numeric(pooled_heterogeneity(f_ls)), rowMeans(tau_rows), tolerance = 1e-10)

  # 2. Component-scale .mv model: D3a no constant-SD duplicate in Scale + Q1 baseline top (study/esid) block
  f_cs <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                  random = ~ 1 | study / esid, scale = list(esid = ~ grp),
                  chains = 2L, sample = 180L, burnin = 80L, adapt = 250L,
                  seed = 202L, silent = TRUE, convergence_checks = NULL)
  s_cs <- summary(f_cs)
  expect_match(s_cs$title, "Location-Scale Model", fixed = TRUE)
  expect_true("tau(study)" %in% rownames(s_cs$estimates))
  scale_tbls <- s_cs$tables[startsWith(names(s_cs$tables), "scale")]
  expect_length(scale_tbls, 1L)
  expect_match(scale_tbls[[1L]]$title, "Scale tau(study:esid)", fixed = TRUE)
  het_cs <- summary_heterogeneity(f_cs)
  expect_s3_class(het_cs, "bt_table_set")
  expect_identical(names(het_cs$tables), c("study/esid", "study:esid", "study"))
  expect_equal(het_cs$tables[["study:esid"]]["tau", "Mean"],
               scale_tbls[[1L]]["exp(intercept)", "Mean"], tolerance = 1e-10)
  top_fn <- vapply(het_cs$tables[["study/esid"]]$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl("pooled_heterogeneity()", top_fn, fixed = TRUE)))

  # 3. Gated BMA.mv: D1A unified Component Inclusion (no fixed tau row, active Effect kept) + D4 summary_models()
  f_g <- BMA.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                random = list(~ 1 | study, ~ 1 | esid),
                prior_effect = prior("normal", list(0, 1)), prior_effect_null = NULL,
                prior_heterogeneity = prior("point", list(0.25)),
                chains = 2L, sample = 180L, burnin = 80L, adapt = 250L,
                seed = 203L, silent = TRUE, convergence_checks = NULL)
  s_g <- summary(f_g)
  inc_rows <- rownames(s_g$inclusion_components)
  expect_true("Effect" %in% inc_rows)
  expect_false("Heterogeneity" %in% inc_rows)
  expect_true(all(c("Heterogeneity: study", "Heterogeneity: esid") %in% inc_rows))
  expect_false(any(c("tau_slab", "rho") %in% rownames(s_g$estimates)))
  expect_true(all(c("tau(study)", "tau(esid)") %in% rownames(s_g$estimates)))
  expect_true(all(c("tau_total", "tau2_prop(study)", "tau2_prop(esid)") %in% rownames(summary_heterogeneity(f_g)$tables[[1L]])))
  # coef() stays decoupled and exposes derived SDs
  cf_g <- stats::coef(f_g)
  expect_true(all(c("tau(study)", "tau(esid)") %in% names(cf_g)))
  # D4: summary_models() omits fixed Effect axis (>1 state only) and labels random gates Excluded/Included
  sm_g <- summary_models(f_g)
  expect_false("Effect" %in% names(sm_g$marginal))
  expect_true(all(c("Random: study", "Random: esid") %in% names(sm_g$marginal)))
  expect_identical(rownames(sm_g$marginal[["Random: study"]]), c("Excluded", "Included"))

  # 4. us() of independent factor cells has the SD of each cell
  f_cells <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                     random = ~ us(0 + grp | study),
                     prior_heterogeneity = prior_random(study = random_block(contrasts = c(grp = "independent"))),
                     chains = 1L, sample = 150L, burnin = 80L, adapt = 250L,
                     seed = 204L, silent = TRUE, convergence_checks = NULL)
  s_cells <- summary(f_cells)
  expect_true(all(c("tau(grp[ctrl])", "tau(grp[trt])") %in% rownames(s_cells$estimates)))
  expect_false(any(grepl("common|mult", rownames(s_cells$estimates))))
  expect_true(all(c("tau(grp[ctrl])", "tau(grp[trt])") %in% rownames(summary_heterogeneity(f_cells))))
  # Single-block .mv explicit component selection (1-row component_map regression)
  expect_no_error(ranef(f_cells, component = "study"))
})

test_that("Round 2 D6b/D7/D8/D9/Topic 5/Q3: prior printing, hypothesis schema, BF tiers, cells, and P3 guides", {
  # D7: compact 2-line simple model vs structured Dirichlet reversal + grouped exact-fraction bias
  d <- data.frame(
    y     = c(0.12, -0.05, 0.28, 0.35, 0.04, -0.10, 0.22, 0.17),
    se    = rep(0.18, 8L),
    study = rep(1:4, each = 2L),
    esid  = seq_len(8L),
    f1    = factor(rep(c("low", "high"), 4L)),
    f2    = factor(rep(c("low", "high"), each = 4L)),
    x     = seq(-1, 1, length.out = 8L)
  )
  p_simple <- brma(yi = y, sei = se, data = d, measure = "SMD", only_priors = TRUE)
  out_simple <- utils::capture.output(print_prior(p_simple))
  expect_lte(length(out_simple[nzchar(trimws(out_simple))]), 3L)

  p_rev <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                   random = ~ 1 | study / esid,
                   prior_heterogeneity = prior_random(
                     allocation = random_variance_allocation(
                       name = "heterogeneity", terms = c("esid_study", "study"),
                       weights = c(esid_study = 5, study = 2)
                     )
                   ),
                   only_priors = TRUE)
  out_rev <- utils::capture.output(print_prior(p_rev))
  expect_true(any(grepl("w ~ Dirichlet(5, 2)", out_rev, fixed = TRUE)))
  expect_true(any(grepl("tau(study:esid) = tau_total * sqrt(w[1])", out_rev, fixed = TRUE)))
  expect_true(any(grepl("tau(study) = tau_total * sqrt(w[2])", out_rev, fixed = TRUE)))

  # 2-block beta rho reversal check: rho = Beta(2, 5) -> w = (1 - rho, rho) ~ Dirichlet(5, 2)
  p_mv_nested <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                         random = ~ 1 | study / esid, only_priors = TRUE)
  a_rev <- as.list.environment(.analysis(p_mv_nested, allow_prior = TRUE), all.names = TRUE)
  a_rev$priors$rho <- prior("beta", list(2, 5))
  out_mv_nested <- utils::capture.output(.print_prior_random(a_rev, TRUE, list(digits = 2L, silent = FALSE)))
  expect_true(any(grepl("w ~ Dirichlet(5, 2)", out_mv_nested, fixed = TRUE)))
  expect_true(any(grepl("tau(study:esid) = tau_total * sqrt(w[1])", out_mv_nested, fixed = TRUE)))
  expect_true(any(grepl("tau(study) = tau_total * sqrt(w[2])", out_mv_nested, fixed = TRUE)))

  p_robma <- RoBMA(yi = d$y, sei = d$se, measure = "SMD", only_priors = TRUE)
  out_robma <- utils::capture.output(print_prior(p_robma))
  expect_true(any(grepl("^\\s*null:", out_robma)))
  expect_true(any(grepl("^\\s*alternative:", out_robma)))
  expect_true(any(grepl("\\(1/[0-9]+\\)", out_robma)))

  # D9: adaptive reciprocal < 1 + tier promotion + outward provenance bounds
  expect_identical(BayesTools::bt_format_bf(c(0.5, 0.1683, 1 / 13.41, 1 / 66.57, 1 / 2999)),
                   c("1/2.000", "1/5.942", "1/13.41", "1/66.57", "1/2999"))
  expect_identical(BayesTools::bt_format_bf(c(9.9996, 99.996, 999.96, 1523000, 1 / 1523000)),
                   c("10.00", "100.0", "1000", "1.523 x 10^6", "1/(1.523 x 10^6)"))
  expect_identical(BayesTools::bt_format_bf(14999.7, bound = ">",
                                            bound_provenance = data.frame(num = 14999, den = 1)), ">14999")
  expect_identical(BayesTools::bt_format_bf(1 / 14999.7, bound = "<",
                                            bound_provenance = data.frame(num = 1, den = 14999)), "<1/14999")
  expect_identical(BayesTools::bt_format_bf(c(0.9999, 1, 0.602)), c("1.000", "1.000", "1/1.661"))

  # Unified log(Inclusion BF) header, summary_models MC bounds, and marginal_means output-scale title
  d_z_mm <- data.frame(yi = c(0.4, 0.45, 0.5, 0.35, 0.42, 0.48), vi = rep(0.01, 6L),
                       g = factor(c("a", "a", "a", "b", "b", "b")))
  f_z_mm <- suppressWarnings(BMA(
    yi = yi, vi = vi, measure = "ZCOR", mods = ~ g, data = d_z_mm,
    chains = 1L, sample = 150L, burnin = 50L, adapt = 200L,
    seed = 209L, silent = TRUE, convergence_checks = NULL
  ))
  expect_identical(summary(f_z_mm, logBF = TRUE)$tables[["inclusion"]]$columns$inclusion_BF$title, "log(Inclusion BF)")
  expect_identical(summary(f_z_mm, logBF = TRUE, BF01 = TRUE)$tables[["inclusion"]]$columns$inclusion_BF$title, "log(Exclusion BF)")
  sm_z_txt <- paste(utils::capture.output(print(summary_models(f_z_mm))), collapse = "\n")
  expect_true(grepl("<1/149\\.0", sm_z_txt) && grepl(">149\\.0", sm_z_txt))
  expect_true(grepl("1/[0-9]+\\.[0-9]{3}", sm_z_txt))
  mm_cor <- suppressWarnings(marginal_means(f_z_mm, output_measure = "COR", bf = FALSE))
  expect_identical(summary(mm_cor)$title, "Model-Averaged Marginal Means (correlation)")

  # Topic 5 + D8: predictor-attached cells across meandif/orthonormal & hypothesis schema
  skip_if_not_installed("rjags")
  f_int <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~ f1 * f2 + f1 * x,
                set_contrast_factor_predictors = "meandif",
                prior_heterogeneity = prior("point", list(0)),
                chains = 1L, sample = 200L, burnin = 80L, adapt = 250L,
                seed = 205L, silent = TRUE, convergence_checks = NULL)
  s_int <- summary(f_int)
  mod_rn <- rownames(s_int$estimates_mods)
  expect_true(all(c("f1[dif: low]:f2[dif: low]", "f1[dif: low]:x") %in% mod_rn))
  expect_true(is.data.frame(s_int$estimates_mods$axes) && nrow(s_int$estimates_mods$axes) > 0L)
  h_int <- hypothesis(f_int, c("f1[dif: low]:x > 0", "f1[dif: low]:x = f1[dif: high]:x"),
                      density_method = "KDE")
  expect_s3_class(h_int, "bt_table")
  expect_identical(names(h_int$columns)[names(h_int$columns) == "BF"], "BF")
  expect_false("BF10" %in% names(h_int$columns))
  expect_true("BF10" %in% names(as.data.frame(h_int)))
  expect_identical(h_int$rows$parameter[2L], "f1[dif: low]:x - f1[dif: high]:x")
  h_pw <- hypothesis(f_int, "f1[dif: low]:x < 0 vs f1[dif: low]:x = 0 vs f1[dif: low]:x > 0",
                     density_method = "KDE", include_pairwise = TRUE)
  expect_s3_class(h_pw, "bt_table_set")
  expect_identical(names(h_pw$tables), c("hypothesis", "hypothesis/pairwise"))
  expect_s3_class(h_pw$pairwise, "bt_table")

  # Topic 7 / Q3: P3 boundary-pole guide for visible endpoint poles only
  p_pole <- prepare_plot(prior("beta", list(0.5, 1)), "prior")
  gg_pole <- draw_plot(p_pole, "ggplot")
  expect_s3_class(gg_pole, "ggplot")
  b_pole <- ggplot2::ggplot_build(gg_pole)$data
  has_p3 <- function(layers) {
    any(vapply(layers, function(d) {
      all(c("x", "xend", "colour", "linetype") %in% names(d)) &&
        any(d$x == d$xend & tolower(as.character(d$colour)) %in% c("grey75", "#bfbfbf"))
    }, logical(1L)))
  }
  expect_true(has_p3(b_pole))
  b_crop <- ggplot2::ggplot_build(draw_plot(p_pole, "ggplot", xlim = c(0.1, 1)))$data
  expect_false(has_p3(b_crop))

  # P2.17: RoBMA custom overlay route emits P3 boundary-pole guide in both ggplot and base
  p_norm <- prepare_plot(prior("normal", list(0, 1)), "prior")
  gg_ov <- draw_plot(p_norm, "ggplot") + draw_plot(p_pole, "ggplot", add = TRUE)
  expect_true(has_p3(ggplot2::ggplot_build(gg_ov)$data))
})

test_that("Round 2 cross-review regressions: selectors, comma collisions, structured location-scale, nested allocations, cached names, and diagnostics", {
  skip_if_not_installed("rjags")

  # 1. F1 + P1.5: Reversed positional interaction & dif: on treatment/marginal axes must refuse (never misbind)
  set.seed(301L)
  d_mh <- expand.grid(a = factor(c("low", "high")), h = factor(c("low", "high")), rep = 1:3)
  d_mh$y <- 0.2 * (d_mh$a == "high") - 0.3 * (d_mh$h == "high") + 0.5 * (d_mh$a == "high" & d_mh$h == "low") + rnorm(nrow(d_mh), 0, 0.08)
  d_mh$se <- 0.15
  f_tr <- brma(yi = y, sei = se, data = d_mh, measure = "SMD", mods = ~ a * h,
               set_contrast_factor_predictors = "treatment",
               prior_heterogeneity = prior("point", list(0)),
               chains = 1L, sample = 150L, burnin = 60L, adapt = 200L,
               seed = 301L, silent = TRUE, convergence_checks = NULL)
  mm_tr <- marginal_means(f_tr)
  expect_error(hypothesis(mm_tr, "h:a[high,low] > 0"), class = "RoBMA_input_error")
  expect_error(hypothesis(mm_tr, "a[dif: high]:h[low] > 0"), class = "RoBMA_input_error")
  expect_error(hypothesis(f_tr, "a[dif: high] > 0"), class = "RoBMA_input_error")
  expect_equal(hypothesis(mm_tr, "h[low]:a[high] > 0.6")$BF,
               hypothesis(mm_tr, "a[high]:h[low] > 0.6")$BF, tolerance = 1e-12)

  # 2. P1.6 + P2.16: Comma-containing factor levels never collide in prepare_plot(), and special chars round-trip
  d_cm <- expand.grid(g = factor(c("a", "a,b")), h = factor(c("c", "b,c")), rep = 1:2)
  d_cm$y <- ifelse(d_cm$g == "a,b" & d_cm$h == "c", -0.6, ifelse(d_cm$g == "a" & d_cm$h == "b,c", 0.7, 0.0))
  d_cm$se <- 0.15
  f_cm <- brma(yi = y, sei = se, data = d_cm, measure = "SMD", mods = ~ g * h,
               set_contrast_factor_predictors = "independent",
               prior_heterogeneity = prior("point", list(0)),
               chains = 1L, sample = 150L, burnin = 60L, adapt = 200L,
               seed = 302L, silent = TRUE, convergence_checks = NULL)
  p_ab_c <- prepare_plot(f_cm, "posterior", 'g["a,b"]:h[c]')
  p_a_bc <- prepare_plot(f_cm, "posterior", 'g[a]:h["b,c"]')
  expect_identical(p_ab_c$payload$labels, 'g["a,b"]:h[c]')
  expect_identical(p_a_bc$payload$labels, 'g[a]:h["b,c"]')
  expect_false(isTRUE(all.equal(p_ab_c$payload$curves$x, p_a_bc$payload$curves$x)))

  d_sp <- data.frame(
    y = c(-0.4, 0.5, 0.1, 0.3, -0.2, 0.6),
    se = rep(0.15, 6L),
    g = factor(c("O'Brien", "5 [mg]", "A]B", "O'Brien", "5 [mg]", "A]B"))
  )
  f_sp <- brma(yi = y, sei = se, data = d_sp, measure = "SMD", mods = ~ g,
               set_contrast_factor_predictors = "independent",
               prior_heterogeneity = prior("point", list(0)),
               chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
               seed = 303L, silent = TRUE, convergence_checks = NULL)
  for (lbl in rownames(summary(f_sp)$estimates_mods)) {
    h_sp <- hypothesis(f_sp, paste(lbl, "> 0"))
    expect_true(is.finite(h_sp$BF))
  }

  # 3. F2 + P1.3 + F3 + P1.2 + P2.6 + P1.4: Structured location-scale (hcs + global scale, us + component scale)
  set.seed(304L)
  d_mv <- data.frame(
    y = rnorm(12, 0.2, 0.25),
    se = rep(0.12, 12L),
    g = factor(rep(c("ctrl", "trt"), 6L)),
    study = rep(paste0("s", 1:6), each = 2L),
    obs = seq_len(12L),
    site = rep(paste0("k", 1:4), each = 3L),
    x = seq(-1, 1, length.out = 12L)
  )
  f_hcs_sc <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                      random = ~ hcs(g | study), scale = ~ x,
                      chains = 1L, sample = 150L, burnin = 60L, adapt = 250L,
                      seed = 304L, silent = TRUE, convergence_checks = NULL)
  s_hcs <- summary(f_hcs_sc)
  expect_true("exp(intercept)" %in% rownames(s_hcs$estimates_scale))
  expect_true(any(grepl("^rho", rownames(s_hcs$estimates))))
  expect_s3_class(summary_heterogeneity(f_hcs_sc), "bt_table")
  expect_s3_class(summary_heterogeneity(f_hcs_sc, component = "total"), "bt_table")
  expect_s3_class(summary_heterogeneity(f_hcs_sc, component = "tau"), "bt_table")

  f_cs_struct <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                         random = list(study = ~ 1 + x | study), scale = list(study = ~ x),
                         chains = 1L, sample = 150L, burnin = 60L, adapt = 250L,
                         seed = 305L, silent = TRUE, convergence_checks = NULL)
  s_cs_st <- summary(f_cs_struct)
  expect_true("exp(intercept)" %in% rownames(s_cs_st$estimates_scale))
  expect_true(any(grepl("rho", rownames(s_cs_st$estimates))))
  expect_true(all(s_cs_st$estimates$rows$role[grepl("tau2_prop\\(", s_cs_st$estimates$rows$parameter)] == "share"))
  expect_true(all(s_cs_st$estimates$rows$role[grepl("rho", s_cs_st$estimates$rows$parameter)] == "correlation"))

  # P1.4: Original-scale SD intercept in print_prior() matches shifted point prior
  d_mv$x_shift <- seq(2, 5, length.out = 12L)
  f_sh <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                  random = ~ 1 | study, scale = ~ x_shift,
                  prior_heterogeneity = prior("point", list(0.4)),
                  prior_scale = list(x_shift = prior("point", list(0.5))),
                  chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                  seed = 306L, silent = TRUE, convergence_checks = NULL)
  pp_orig <- paste(capture.output(print_prior(f_sh, standardized_coefficients = FALSE)), collapse = "\n")
  expect_false(grepl("exp\\(intercept\\) ~ Spike\\(0\\.4\\)", pp_orig))
  expect_true(grepl("exp\\(intercept\\) ~ .*\\* Spike\\(0\\.4\\)", pp_orig))

  # 4. P1.1 + F4 + F7 + F8 + P2.2 + P2.4 + P2.19: Nested + sibling component-scale, slash-safe print, aliases, canonical plots/interpret
  f_nest_sc <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                       random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
                       scale = list(nested = ~ x, site = ~ x),
                       chains = 1L, sample = 150L, burnin = 60L, adapt = 250L,
                       seed = 307L, silent = TRUE, convergence_checks = NULL)
  s_nsc <- summary(f_nest_sc)
  expect_true("nested: tau2_prop(study:obs)" %in% colnames(as_draws_matrix(f_nest_sc, include_auxiliary = TRUE)))
  expect_true("tau(nested: study:obs)" %in% rownames(s_nsc$estimates))
  interp_sc <- interpret(f_nest_sc, scope = "scale")
  expect_true(any(grepl("tau\\(nested\\)", interp_sc)))
  expect_true(any(grepl("tau\\(site\\)", interp_sc)))

  f_un_nest <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                       random = list(~ 1 | study / obs, ~ 1 | site),
                       chains = 1L, sample = 150L, burnin = 60L, adapt = 250L,
                       seed = 308L, silent = TRUE, convergence_checks = NULL)
  expect_no_error(capture.output(print(pooled_heterogeneity(f_un_nest))))
  expect_s3_class(as.data.frame(pooled_heterogeneity(f_un_nest)), "data.frame")
  expect_s3_class(summary_heterogeneity(f_un_nest, component = "component 1"), "bt_table")
  expect_s3_class(summary_heterogeneity(f_un_nest, component = "component_1"), "bt_table")
  expect_s3_class(summary_heterogeneity(f_un_nest, component = "(study/obs)"), "bt_table")
  med_c1 <- stats::median(as.numeric(as_draws_matrix(f_un_nest, include_auxiliary = TRUE)[, "tau(study/obs)"]))
  expect_equal(hypothesis(f_un_nest, paste("tau(component_1) >", med_c1))$BF,
               hypothesis(f_un_nest, paste("tau(study/obs) >", med_c1))$BF, tolerance = 1e-12)
  hq_nest <- hypothesis_quantities(f_un_nest)
  expect_false(any(grepl("obs_study", hq_nest$alias, fixed = TRUE)))
  pp_post <- prepare_plot(f_un_nest, "posterior", "tau(study:obs)")
  expect_identical(pp_post$parameter, "tau(study:obs)")
  expect_identical(pp_post$payload$labels, "tau(study:obs)")

  # P2.4: Nested multi-form + structured sibling exposes sibling covariance
  f_nest_cov <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                        random = list(nested = ~ 1 | study / obs, site = ~ 1 + x | site),
                        chains = 1L, sample = 150L, burnin = 60L, adapt = 250L,
                        seed = 309L, silent = TRUE, convergence_checks = NULL)
  expect_true(any(grepl("^site: rho", rownames(summary(f_nest_cov)$estimates))))

  # 5. P1.7 + P2.7 + P2.13 + F9 + F12 + P2.8 + P2.6 + P2.3 + P2.18
  f_zero_het <- BMA(yi = y, sei = se, data = d_mv, measure = "SMD",
                    prior_heterogeneity = prior("point", list(0)),
                    prior_heterogeneity_null = NULL,
                    chains = 1L, sample = 150L, burnin = 60L, adapt = 200L,
                    seed = 310L, silent = TRUE, convergence_checks = NULL)
  expect_false("Heterogeneity" %in% rownames(summary(f_zero_het)$inclusion))
  df_bf01 <- as.data.frame(summary(f_zero_het, BF01 = TRUE))
  expect_true("exclusion_BF" %in% names(df_bf01))
  df_lbf01 <- as.data.frame(summary(f_zero_het, BF01 = TRUE, logBF = TRUE))
  expect_true("log_exclusion_BF" %in% names(df_lbf01))

  # P2.7: All-fixed BMA.mv drops fixed axes from summary_models()
  f_all_fix <- BMA.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                      random = ~ 1 | study,
                      prior_effect_null = NULL, prior_heterogeneity_null = NULL,
                      chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                      seed = 311L, silent = TRUE, convergence_checks = NULL)
  expect_length(summary_models(f_all_fix)$marginal, 0L)
  expect_identical(nrow(summary_models(f_all_fix, type = "individual")$individual), 1L)

  # F12 + P2.8 + P2.6: Univariate location-scale prior printing & fallback + component validation
  f_uni_sc <- brma(yi = y, sei = se, data = d_mv, measure = "SMD", mods = ~ x, scale = ~ g:x,
                   chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
                   seed = 312L, silent = TRUE, convergence_checks = NULL)
  txt_uni_sc <- paste(capture.output(print_prior(f_uni_sc, standardized_coefficients = FALSE)), collapse = "\n")
  expect_true(grepl("scale: tau", txt_uni_sc, fixed = TRUE))
  expect_match(txt_uni_sc, "g\\[trt\\]:x ~ [0-9.]+ \\* Normal\\(0, 0.5\\)")
  expect_error(summary_heterogeneity(f_uni_sc, component = "bogus"), class = "RoBMA_input_error")

  # P2.3: Binary numeric slopes in us(0 + a + b | study) expose tau2_prop in the draw matrix with auxiliary quantities
  d_mv$a_num <- as.numeric(d_mv$g == "trt")
  d_mv$b_num <- 1 - d_mv$a_num
  f_bin <- brma.mv(yi = y, V = diag(d_mv$se^2), data = d_mv, measure = "SMD",
                   random = ~ us(0 + a_num + b_num | study),
                   standardize_continuous_predictors = FALSE,
                   chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
                   seed = 313L, silent = TRUE, convergence_checks = NULL)
  expect_true("tau2_prop(a_num)" %in% colnames(as_draws_matrix(f_bin, include_auxiliary = TRUE)))

  # P2.18: Missed requested precision target emits a warning on hypothesis() (nonzero random tau => positive MCSE)
  f_re_prec <- BMA(yi = y, sei = se, data = d_mv, measure = "SMD",
                   chains = 1L, sample = 250L, burnin = 60L, adapt = 200L,
                   seed = 314L, silent = TRUE, convergence_checks = NULL)
  expect_warning(
    h_prec <- hypothesis(f_re_prec, "mu = 0.1", density_method = "qCMDE",
                         density_control = list(target_relative_mcse = 1e-4, samples = 150L)),
    class = "RoBMA_density_ordinate_warning"
  )
  expect_true(grepl("precision target missed", density_diagnostics(h_prec)$warnings[1L], fixed = TRUE))
  # P2.9: bt_table_subset() on hypothesis preserves diagnostics & metadata
  h_pair <- suppressWarnings(hypothesis(f_re_prec, c("mu = 0.05", "mu = 0.1"), density_method = "qCMDE",
                                        density_control = list(samples = 150L)))
  h_sub2 <- BayesTools::bt_table_subset(h_pair, i = 2L)
  expect_equal(density_diagnostics(h_sub2)$evaluation_value, 0.1)
  expect_equal(h_sub2$metadata$raw_BF, h_pair$metadata$raw_BF[2L])
})

test_that("Round 2 re-review regressions: component-scale selectors, single-term prior owner, default-null zero core, cached named leaf, diagnostic titles, roles, anchored warnings, '#' levels, scale moderator", {
  skip_if_not_installed("rjags")
  set.seed(401L)
  d <- data.frame(
    y = rnorm(18, 0.15, 0.25),
    se = rep(0.15, 18L),
    k = factor(rep(c("a", "b", "c"), 6L)),
    g = factor(rep(c("ctrl", "trt"), 9L)),
    h = factor(rep(c("lo", "hi"), each = 9L)),
    study = rep(paste0("s", 1:6), each = 3L),
    obs = seq_len(18L),
    site = rep(paste0("k", 1:6), 3L),
    x = seq(2, 5, length.out = 18L)
  )

  # 1. Opus #1 + Astra P2.1 + Opus #3: Component-scale factor hypotheses, plots & hypothesis_quantities()
  f_cs <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                  random = list(~ 1 | study, ~ 1 | obs),
                  scale = list(study = ~ k),
                  chains = 1L, sample = 150L, burnin = 60L, adapt = 200L,
                  seed = 401L, silent = TRUE, convergence_checks = NULL)
  b1 <- hypothesis(f_cs, "log_tau_study_k[b] > 0")$BF
  expect_equal(hypothesis(f_cs, "study:k[b] > 0")$BF, b1, tolerance = 1e-12)
  expect_equal(hypothesis(f_cs, "scale:study:k[b] > 0")$BF, b1, tolerance = 1e-12)
  expect_equal(hypothesis(f_cs, "(log_tau) study: k[b] > 0")$BF, b1, tolerance = 1e-12)
  expect_equal(hypothesis(f_cs, "(log_tau) study: k[b] - (log_tau) study: k[c] > 0")$BF,
               hypothesis(f_cs, "log_tau_study_k[b] - log_tau_study_k[c] > 0")$BF, tolerance = 1e-12)
  expect_error(hypothesis(f_cs, "log_tau_study_k[zz] > 0"), class = "RoBMA_input_error")
  pp_cs <- prepare_plot(f_cs, "posterior", "log_tau_study_k[b]")
  expect_identical(pp_cs$payload$labels, "study: k[b]")
  pp_cs2 <- prepare_plot(f_cs, "posterior", "scale:study:k[b]")
  expect_identical(pp_cs2$payload$labels, "study: k[b]")

  f_cs_int <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                      random = list(study = ~ 1 + x | study, obs = ~ 1 | obs),
                      scale = list(study = ~ g * h),
                      chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                      seed = 402L, silent = TRUE, convergence_checks = NULL)
  expect_s3_class(hypothesis_quantities(f_cs_int), "data.frame")

  # 2. Astra P1.1 + P2.9: Single-term print_prior(f, "tau") uses a$scale; moderator named 'scale' preserved
  d$scale <- d$x^2
  f_own <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~ g:x + scale, scale = ~ x,
                prior_heterogeneity = prior("point", list(0.4)),
                prior_scale = list(x = prior("point", list(0.5))),
                chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                seed = 403L, silent = TRUE, convergence_checks = NULL)
  expect_equal(print_prior(f_own, "tau", silent = TRUE, standardized_coefficients = FALSE), print_prior(f_own, "tau", silent = TRUE))
  p_tau_auto <- print_prior(f_own, "exp(intercept)", silent = TRUE, standardized_coefficients = FALSE)
  expect_true(is.list(p_tau_auto) && !inherits(p_tau_auto, "bt_law"))
  expect_equal(p_tau_auto[[1L]]$multiplier * p_tau_auto[[1L]]$law$lower,
               0.4 * exp(-0.5 * mean(d$x) / sd(d$x)), tolerance = 1e-6)
  txt_full <- paste(capture.output(print_prior(f_own)), collapse = "\n")
  expect_true(grepl("(^|\n)scale:", txt_full))
  expect_true(grepl("scale: tau", txt_full, fixed = TRUE))

  # 3. Astra P1.3: Structurally zero Spike(0) with default Spike(0) null omitted from Component Inclusion & interpret()
  f_zdef <- BMA(yi = y, sei = se, data = d, measure = "SMD",
                prior_heterogeneity = prior("point", list(0)),
                chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
                seed = 404L, silent = TRUE, convergence_checks = NULL)
  expect_false("Heterogeneity" %in% rownames(summary(f_zdef)$inclusion))
  expect_false(any(grepl("heterogeneity", interpret(f_zdef, scope = "components"), ignore.case = TRUE)))

  # 4. Opus #2 + Astra P2.3 + P2.4 + P2.5: Cached named nested 1-col leaf, canonical diagnostic titles, roles
  f_nn <- brma.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD",
                  random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
                  chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
                  seed = 405L, silent = TRUE, convergence_checks = NULL)
  sh_nn <- summary_heterogeneity(f_nn)
  top_rows <- sh_nn$tables[[1L]]$rows
  expect_true(all(top_rows$role[startsWith(top_rows$parameter, "tau2_prop(")] == "share"))
  diag_nn <- prepare_plot(f_nn, "diagnostic", "tau(nested: study:obs)")
  expect_identical(diag_nn$payload$main_default, "tau(nested: study:obs)")
  expect_true(all(grepl("^tau\\(nested: study:obs\\) chain ", diag_nn$payload$labels)))
  # Simulate HEAD legacy named nested record with both nested_obs_study and nested_study
  unlockBinding("mv", f_nn$analysis)
  mv_old <- f_nn$analysis$mv
  mv_old$component_map$d6b <- NULL
  mv_old$component_map$id[1:2] <- c("nested_obs_study", "nested_study")
  mv_old$component_map$label[1:2] <- c("nested_obs_study", "nested_study")
  assign("mv", mv_old, envir = f_nn$analysis)
  expect_identical(names(ranef(f_nn)), c("nested: study:obs", "nested: study", "site"))
  expect_true(is.finite(hypothesis(f_nn, "tau(nested: study) > 0.05")$BF))

  # Moderator named rho keeps role = "coefficient"
  d$rho <- d$x
  f_mrho <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~ rho,
                 prior_heterogeneity = prior("point", list(0)),
                 chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                 seed = 406L, silent = TRUE, convergence_checks = NULL)
  expect_identical(summary(f_mrho)$estimates_mods$rows$role[rownames(summary(f_mrho)$estimates_mods) == "rho"], "coefficient")

  # 5. Astra P2.2 + P2.8: Comma-containing individual = TRUE & '#' inside factor levels
  d_cm <- expand.grid(g = factor(c("a", "a,b")), h = factor(c("c", "b,c")), rep = 1:2)
  d_cm$y <- rnorm(nrow(d_cm), 0, 0.2); d_cm$se <- 0.15
  f_cm2 <- brma(yi = y, sei = se, data = d_cm, measure = "SMD", mods = ~ g * h,
                set_contrast_factor_predictors = "independent",
                prior_heterogeneity = prior("point", list(0)),
                chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                seed = 407L, silent = TRUE, convergence_checks = NULL)
  p_ind <- prepare_plot(f_cm2, "posterior", "g:h", individual = TRUE)
  expect_s3_class(p_ind, "RoBMA_plot_data")
  expect_identical(length(unique(p_ind$payload$levels)), length(p_ind$payload$levels))

  d_h <- data.frame(y = c(0.1, -0.2, 0.3, 0.0), se = rep(0.15, 4L),
                    g = factor(c("Arm #1", "Arm #2", "Arm #1", "Arm #2")))
  f_h <- brma(yi = y, sei = se, data = d_h, measure = "SMD", mods = ~ g,
              set_contrast_factor_predictors = "independent",
              prior_heterogeneity = prior("point", list(0)),
              chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
              seed = 408L, silent = TRUE, convergence_checks = NULL)
  expect_true(is.finite(hypothesis(f_h, "g[Arm #1] > 0")$BF))

  # 6. Astra P2.7 + P2.10: bt_table_subset() drops removed row's anchored warning; exhausted budget never recommends density_control$samples
  f_ex <- BMA(yi = y, sei = se, data = d, measure = "SMD",
              chains = 1L, sample = 120L, burnin = 50L, adapt = 200L,
              seed = 409L, silent = TRUE, convergence_checks = NULL)
  h_ex <- suppressWarnings(hypothesis(f_ex, c("mu = 0.7", "mu = 0.1"), density_method = "qCMDE",
                                      density_control = list(target_relative_mcse = 1e-4, samples = 200L)))
  txt_ex1 <- paste(capture.output(print(BayesTools::bt_table_subset(h_ex, i = 1L))), collapse = "\n")
  txt_ex2 <- paste(capture.output(print(BayesTools::bt_table_subset(h_ex, i = 2L))), collapse = "\n")
  expect_false(grepl("mu = 0.7", txt_ex2, fixed = TRUE))
  expect_false(grepl("Increase 'samples'", txt_ex1, fixed = TRUE))
})

test_that("A2 + B2 proportion conditioning is unified across summary, hypothesis, plots, and footnotes", {
  # 1. Auto nested + sibling BMA.mv: local share ignores site, top-level share unifies on nested & site,
  #    global leaf share uses A2 (nested active, mixing site=1 and site=0).
  set.seed(501L)
  n_st <- 8L
  d_ns <- data.frame(
    study = factor(rep(seq_len(n_st), each = 2L)),
    obs   = factor(seq_len(2L * n_st)),
    site  = factor(rep(1:4, times = 4L)),
    se    = rep(0.10, 2L * n_st)
  )
  st_eff <- rnorm(n_st, 0, 0.55)
  d_ns$y <- st_eff[as.integer(d_ns$study)] + rnorm(nrow(d_ns), 0, 0.35)
  f_ns <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
    chains = 2L, sample = 300L, burnin = 150L, adapt = 300L,
    seed = 501L, silent = TRUE, convergence_checks = NULL
  ))
  a_ns <- f_ns$analysis
  dm_ns <- as_draws_matrix(f_ns, include_auxiliary = TRUE)
  g_nested <- a_ns$events[, a_ns$mv$switches[["nested_study"]]]
  g_site   <- a_ns$events[, a_ns$mv$switches[["site"]]]
  g_both   <- g_nested & g_site
  expect_true(any(g_nested & !g_site) && any(g_both))

  est_c <- as_draws_matrix(f_ns, conditional = TRUE, include_auxiliary = TRUE)
  est_c <- cbind(Mean = colMeans(unclass(est_c), na.rm = TRUE))
  # Local share: ignores site across summary, hypothesis (region + point), and prepare_plot
  expect_equal(unname(est_c["nested: tau2_prop(study:obs)", "Mean"]),
               mean(dm_ns[g_nested, "nested: tau2_prop(study:obs)"]), tolerance = 1e-10)
  h_loc <- hypothesis(f_ns, "nested: tau2_prop(study:obs) > 0.3", conditional = TRUE,
                      include_probabilities = TRUE)
  expect_equal(h_loc$posterior_prob_alt,
               mean(dm_ns[g_nested, "nested: tau2_prop(study:obs)"] > 0.3), tolerance = 1e-10)
  expect_equal(h_loc$prior_prob_alt, 0.7, tolerance = 1e-10)
  fn_loc <- paste(unlist(lapply(h_loc$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("nested: tau2_prop(study:obs): conditional on inclusion of nested", fn_loc, fixed = TRUE))
  expect_false(grepl("site", fn_loc, fixed = TRUE))
  expect_false(grepl("nested_obs_study", fn_loc, fixed = TRUE))
  h_loc_pt <- suppressWarnings(hypothesis(f_ns, "nested: tau2_prop(study:obs) = 0.3",
                                          conditional = TRUE, density_method = "qCMDE",
                                          density_control = list(samples = 40L),
                                          include_densities = TRUE))
  expect_equal(h_loc_pt$prior_density, 1, tolerance = 1e-6)
  expect_true(is.finite(h_loc_pt$BF))
  p_loc <- prepare_plot(f_ns, "posterior", "nested: tau2_prop(study:obs)",
                        conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_loc$retained, sum(g_nested))
  expect_null(p_loc$spikes)
  expect_null(p_loc$prior$spikes)
  expect_equal(p_loc$prior$curves$y, rep(1, nrow(p_loc$prior$curves)), tolerance = 1e-6)

  # Top-level shares: unified on g_nested & g_site across summary, hypothesis, and prepare_plot
  expect_equal(unname(est_c["tau2_prop(nested)", "Mean"]),
               mean(dm_ns[g_both, "tau2_prop(nested)"]), tolerance = 1e-10)
  expect_equal(unname(est_c["tau2_prop(site)", "Mean"]),
               mean(dm_ns[g_both, "tau2_prop(site)"]), tolerance = 1e-10)
  expect_equal(unname(est_c["tau2_prop(nested)", "Mean"] + est_c["tau2_prop(site)", "Mean"]),
               1, tolerance = 1e-10)
  cut_top <- round(stats::median(dm_ns[g_both, "tau2_prop(nested)"]), 3)
  h_top <- hypothesis(f_ns, paste("tau2_prop(nested) >", cut_top), conditional = TRUE,
                      include_probabilities = TRUE)
  expect_equal(h_top$posterior_prob_alt,
               mean(dm_ns[g_both, "tau2_prop(nested)"] > cut_top), tolerance = 1e-10)
  expect_equal(h_top$prior_prob_alt, 1 - cut_top, tolerance = 1e-10)
  fn_top <- paste(unlist(lapply(h_top$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("tau2_prop(nested): conditional on joint inclusion of nested and site", fn_top, fixed = TRUE))
  p_top <- prepare_plot(f_ns, "posterior", "tau2_prop(nested)",
                        conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_top$retained, sum(g_both))
  expect_null(p_top$spikes)

  # Global leaf share under A2: continuous whenever nested is active (both site=1 and site=0)
  p_s <- a_ns$model$inclusion[[a_ns$mv$switches[["site"]]]]
  h_gl <- hypothesis(f_ns, "tau2_prop(nested: study:obs) > 0.2", conditional = TRUE,
                     include_probabilities = TRUE)
  expect_equal(h_gl$posterior_prob_alt,
               mean(dm_ns[g_nested, "tau2_prop(nested: study:obs)"] > 0.2), tolerance = 1e-10)
  expect_equal(h_gl$prior_prob_alt,
               p_s * (1 - 0.2 + 0.2 * log(0.2)) + (1 - p_s) * (1 - 0.2), tolerance = 1e-6)
  fn_gl <- paste(unlist(lapply(h_gl$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("tau2_prop(nested: study:obs): conditional on inclusion of nested", fn_gl, fixed = TRUE))
  expect_false(grepl("site", fn_gl, fixed = TRUE))
  h_gl_pt <- suppressWarnings(hypothesis(f_ns, "tau2_prop(nested: study:obs) = 0.2",
                                         conditional = TRUE, density_method = "qCMDE",
                                         density_control = list(samples = 40L),
                                         include_densities = TRUE))
  expect_equal(h_gl_pt$prior_density, p_s * (-log(0.2)) + (1 - p_s) * 1, tolerance = 1e-5)
  expect_true(is.finite(h_gl_pt$BF))
  p_gl <- prepare_plot(f_ns, "posterior", "tau2_prop(nested: study:obs)",
                       conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_gl$retained, sum(g_nested))
  expect_null(p_gl$spikes)
  expect_null(p_gl$prior$spikes)
  x_gl <- p_gl$prior$curves$x
  keep_gl <- x_gl > 0.05 & x_gl < 0.95
  expect_equal(p_gl$prior$curves$y[keep_gl], p_s * (-log(x_gl[keep_gl])) + (1 - p_s) * 1, tolerance = 1e-4)

  # 2. Explicit child-gated nested allocation: nested: tau2_prop(obs) ignores sibling site
  gate_half <- prior("point", list(0.5))
  top_alloc <- random_variance_allocation(
    "root", terms = c(nested = "nested", site = "site"),
    sd = prior("point", list(0.35)),
    inclusion = list(nested = gate_half, site = gate_half)
  )
  sub_alloc <- random_variance_allocation(
    "nested", terms = c("study", "obs"),
    parent = allocation_ref("root", "nested"),
    inclusion = list(study = gate_half, obs = gate_half)
  )
  f_cg <- suppressWarnings(brma.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs, site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = list(top_alloc, sub_alloc)),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 300L,
    seed = 502L, silent = TRUE, convergence_checks = NULL
  ))
  a_cg <- f_cg$analysis
  g_map <- setNames(names(a_cg$mv$gate_labels), unname(a_cg$mv$gate_labels))
  ev_loc_cg <- a_cg$events[, g_map[["nested"]]] & a_cg$events[, g_map[["study"]]] & a_cg$events[, g_map[["obs"]]]
  expect_true(any(ev_loc_cg & !a_cg$events[, g_map[["site"]]]))
  h_cg <- hypothesis(f_cg, "nested: tau2_prop(obs) > 0.3", conditional = TRUE, include_probabilities = TRUE)
  u_obs_cg <- 1 - a_cg$draws[, "allocation2share1"]
  expect_equal(h_cg$posterior_prob_alt, mean(u_obs_cg[ev_loc_cg] > 0.3), tolerance = 1e-10)
  expect_equal(h_cg$prior_prob_alt, 0.7, tolerance = 1e-10)
  fn_cg <- paste(unlist(lapply(h_cg$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("nested: tau2_prop(obs): conditional on joint inclusion of nested, study, and obs", fn_cg, fixed = TRUE))
  expect_false(grepl("site", fn_cg, fixed = TRUE))
  p_cg <- prepare_plot(f_cg, "posterior", "nested: tau2_prop(obs)", conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_cg$retained, sum(ev_loc_cg))
  expect_null(p_cg$spikes)

  # 3. 2-way flat BMA.mv: summary, hypothesis, and prepare_plot all unify on study & site
  f_2w <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(study = ~ 1 | study, site = ~ 1 | site),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 300L,
    seed = 503L, silent = TRUE, convergence_checks = NULL
  ))
  a_2w <- f_2w$analysis
  dm_2w <- as_draws_matrix(f_2w, include_auxiliary = TRUE)
  both_2w <- a_2w$events[, a_2w$mv$switches[["study"]]] & a_2w$events[, a_2w$mv$switches[["site"]]]
  expect_true(any(both_2w) && any(!both_2w))
  s_2w <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_2w, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_2w["tau2_prop(study)", "Mean"]),
               mean(dm_2w[both_2w, "tau2_prop(study)"]), tolerance = 1e-10)
  expect_equal(unname(s_2w["tau2_prop(site)", "Mean"]),
               mean(dm_2w[both_2w, "tau2_prop(site)"]), tolerance = 1e-10)
  cut_2w <- round(stats::median(dm_2w[both_2w, "tau2_prop(study)"]), 3)
  h_2w <- hypothesis(f_2w, paste("tau2_prop(study) >", cut_2w), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_2w$posterior_prob_alt, mean(dm_2w[both_2w, "tau2_prop(study)"] > cut_2w), tolerance = 1e-10)
  expect_equal(h_2w$prior_prob_alt, 1 - cut_2w, tolerance = 1e-10)
  fn_2w <- paste(unlist(lapply(h_2w$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("tau2_prop(study): conditional on joint inclusion of study and site", fn_2w, fixed = TRUE))
  p_2w <- prepare_plot(f_2w, "posterior", "tau2_prop(study)", conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_2w$retained, sum(both_2w))

  # 4. 3-way gated split: summary, hypothesis (region + qCMDE + IWMDE), prepare_plot, and footnote unify on A2
  d_3w <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15),
                     group = rep(1:2, each = 3L), visit = rep(1:3, 2L), obs = 1:6)
  split_3w <- random_variance_allocation(
    "split", terms = c("visit", "obs", "group"), weights = c(1, 2, 3),
    inclusion = list(visit = gate_half, obs = gate_half, group = gate_half)
  )
  f_3w <- suppressWarnings(brma.mv(
    yi = y, V = diag(.25^2, 6L), data = d_3w, measure = "SMD",
    random = list(group = ~ 1 | group, visit = ~ 1 | visit, obs = ~ 1 | obs),
    prior_heterogeneity = prior_random(sd = prior("point", list(.3)), allocation = split_3w),
    prior_effect = prior("point", list(.1)),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 400L,
    seed = 504L, silent = TRUE, convergence_checks = NULL
  ))
  a_3w <- f_3w$analysis
  dm_3w <- as_draws_matrix(f_3w, include_auxiliary = TRUE)
  on_3w <- a_3w$events[, a_3w$mv$switches]
  nondeg_grp <- on_3w[, a_3w$mv$switches[["group"]]] & rowSums(on_3w) >= 2L
  s_3w <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_3w, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_3w["tau2_prop(group)", "Mean"]),
               mean(dm_3w[nondeg_grp, "tau2_prop(group)"]), tolerance = 1e-10)
  h_3w <- hypothesis(f_3w, "tau2_prop(group) > 0.3", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_3w$posterior_prob_alt, mean(dm_3w[nondeg_grp, "tau2_prop(group)"] > 0.3), tolerance = 1e-10)
  expect_equal(h_3w$prior_prob_alt, mean(stats::pbeta(0.3, 3, 1:3, lower.tail = FALSE)), tolerance = 1e-10)
  fn_3w <- paste(unlist(lapply(h_3w$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("tau2_prop(group): conditional on inclusion of group with at least one of visit, obs", fn_3w, fixed = TRUE))
  h_3w_qc <- suppressWarnings(hypothesis(f_3w, "tau2_prop(group) = 0.2", conditional = TRUE,
                                         density_method = "qCMDE", density_control = list(samples = 80L),
                                         include_densities = TRUE))
  expect_equal(h_3w_qc$prior_density, mean(stats::dbeta(0.2, 3, 1:3)), tolerance = 1e-6)
  expect_true(is.finite(h_3w_qc$BF))
  h_3w_iw <- suppressWarnings(hypothesis(f_3w, "tau2_prop(group) = 0.2", conditional = TRUE,
                                         density_method = "IWMDE", density_control = list(samples = 100L),
                                         include_densities = TRUE))
  expect_equal(h_3w_iw$prior_density, mean(stats::dbeta(0.2, 3, 1:3)), tolerance = 1e-6)
  expect_true(is.finite(h_3w_iw$BF))

  # 5. Component-scale nested+sibling: .component_display() keeps global leaf share whenever nested root is active
  d_ns$x <- seq_len(nrow(d_ns))
  f_cs <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
    scale = list(nested = ~ x, site = ~ 1),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 300L,
    seed = 505L, silent = TRUE, convergence_checks = NULL
  ))
  a_cs <- f_cs$analysis
  r_nested <- a_cs$component_scale$roots[[1L]]$id
  r_site   <- a_cs$component_scale$roots[[2L]]$id
  expect_true(any(a_cs$events[, r_nested] & !a_cs$events[, r_site]))
  disp_cs_leaf <- RoBMA:::.component_display(a_cs, "tau2_prop(nested_obs_study)", FALSE)
  expect_identical(as.logical(disp_cs_leaf$included[, 1L]), as.logical(a_cs$events[, r_nested]))
  disp_cs_site <- RoBMA:::.component_display(a_cs, "tau2_prop(site)", FALSE)
  expect_identical(as.logical(disp_cs_site$included[, 1L]),
                   as.logical(a_cs$events[, r_nested] & a_cs$events[, r_site]))

  # 6. Component-scale local nested shares (scaled & unscaled): summary, hypothesis, plots, and catalog all agree
  s_cs <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_cs, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  dm_cs <- as_draws_matrix(f_cs, include_auxiliary = TRUE)
  ev_rn <- a_cs$events[, r_nested]
  expect_true("nested: tau2_prop(study:obs)" %in% colnames(dm_cs))
  expect_equal(unname(s_cs["nested: tau2_prop(study:obs)", "Mean"]),
               mean(dm_cs[ev_rn, "nested: tau2_prop(study:obs)"]), tolerance = 1e-10)
  h_cs <- hypothesis(f_cs, "nested: tau2_prop(study:obs) > 0.3", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_cs$posterior_prob_alt,
               mean(dm_cs[ev_rn, "nested: tau2_prop(study:obs)"] > 0.3), tolerance = 1e-10)
  expect_equal(h_cs$prior_prob_alt, 0.7, tolerance = 1e-10)
  p_cs <- prepare_plot(f_cs, "posterior", "nested: tau2_prop(study:obs)", conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_cs$retained, sum(ev_rn))
  expect_null(p_cs$spikes)
  hq_cs <- hypothesis_quantities(f_cs)
  expect_true("nested: tau2_prop(study:obs)" %in% hq_cs$alias)

  # Unscaled nested root + scaled site (unnamed): local shares and subtotal work
  f_csu <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(~ 1 | study / obs, ~ 1 | site),
    scale = list("study/obs" = ~ 1, site = ~ x),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 300L,
    seed = 506L, silent = TRUE, convergence_checks = NULL
  ))
  expect_true(is.finite(hypothesis(f_csu, "study/obs: tau2_prop(study:obs) > 0.3", conditional = TRUE)$BF))
  expect_true(is.finite(hypothesis(f_csu, "study/obs: tau_total > 0.5", conditional = TRUE)$BF))
  expect_s3_class(prepare_plot(f_csu, "posterior", "study/obs: tau2_prop(study:obs)",
                               conditional = TRUE, prior = TRUE), "RoBMA_plot_data")
  expect_s3_class(prepare_plot(f_csu, "posterior", "study/obs: tau_total",
                               conditional = TRUE, prior = TRUE), "RoBMA_plot_data")

  # 7. Nonzero heterogeneity null (2-level and 3-level nested): summary, hypothesis, plot, and rho all keep positive null draws
  f_nz2 <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = ~ 1 | study / obs,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.55)),
    prior_heterogeneity_null = prior("point", list(0.45)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 507L, silent = TRUE, convergence_checks = NULL
  ))
  a_nz2 <- f_nz2$analysis
  dm_nz2 <- as_draws_matrix(f_nz2, include_auxiliary = TRUE)
  expect_true(any(!a_nz2$events[, "tau"]) && any(a_nz2$events[, "tau"]))
  expect_false(anyNA(dm_nz2[, "rho"]))
  s_nz2 <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_nz2, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_nz2["tau2_prop(study)", "Mean"]),
               mean(dm_nz2[, "tau2_prop(study)"]), tolerance = 1e-10)
  cut_nz2 <- round(stats::median(dm_nz2[, "tau2_prop(study)"]), 3)
  h_nz2 <- hypothesis(f_nz2, paste("tau2_prop(study) >", cut_nz2), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_nz2$posterior_prob_alt, mean(dm_nz2[, "tau2_prop(study)"] > cut_nz2), tolerance = 1e-10)
  expect_equal(h_nz2$prior_prob_alt, 1 - cut_nz2, tolerance = 1e-10)
  p_nz2 <- prepare_plot(f_nz2, "posterior", "tau2_prop(study)", conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_nz2$retained, nrow(dm_nz2))

  d_ns$lab <- factor(rep(1:4, each = 4L))
  f_nz3 <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = ~ 1 | lab / study / obs,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.55)),
    prior_heterogeneity_null = prior("point", list(0.45)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 508L, silent = TRUE, convergence_checks = NULL
  ))
  a_nz3 <- f_nz3$analysis
  dm_nz3 <- as_draws_matrix(f_nz3, include_auxiliary = TRUE)
  expect_true(any(!a_nz3$events[, "tau"]) && any(a_nz3$events[, "tau"]))
  s_nz3 <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_nz3, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_nz3["tau2_prop(lab)", "Mean"]),
               mean(dm_nz3[, "tau2_prop(lab)"]), tolerance = 1e-10)
  cut_nz3 <- round(stats::median(dm_nz3[, "tau2_prop(lab)"]), 3)
  h_nz3 <- hypothesis(f_nz3, paste("tau2_prop(lab) >", cut_nz3), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_nz3$posterior_prob_alt, mean(dm_nz3[, "tau2_prop(lab)"] > cut_nz3), tolerance = 1e-10)

  # 8. tau(<parent>) matches nested: tau_total on child-gated trees (Opus P2-2) and root: tau2_prop(nested) refuses cleanly
  d_cgw <- data.frame(y = c(.10, -.08, .06, -.05, .04, -.07),
                      study = rep(1:3, each = 2L), obs = 1:6, site = rep(1:2, 3L))
  f_cgw <- suppressWarnings(brma.mv(
    yi = y, V = diag(.25^2, 6L), data = d_cgw, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs, site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = list(top_alloc, sub_alloc)),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 300L,
    seed = 512L, silent = TRUE, convergence_checks = NULL
  ))
  a_cgw <- f_cgw$analysis
  gm_w <- setNames(names(a_cgw$mv$gate_labels), unname(a_cgw$mv$gate_labels))
  expect_true(any(a_cgw$events[, gm_w[["nested"]]] & !a_cgw$events[, gm_w[["study"]]] & !a_cgw$events[, gm_w[["obs"]]]))
  h_par1 <- hypothesis(f_cgw, "tau(nested) > 0.2", conditional = TRUE, include_probabilities = TRUE)
  h_par2 <- hypothesis(f_cgw, "nested: tau_total > 0.2", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_par1$posterior_prob_alt, h_par2$posterior_prob_alt, tolerance = 1e-10)
  expect_equal(h_par1$prior_prob_alt, h_par2$prior_prob_alt, tolerance = 1e-10)
  expect_error(hypothesis(f_cgw, "root: tau2_prop(nested) > 0.3", conditional = TRUE),
               class = "RoBMA_density_method_unavailable")
  hq_cg <- hypothesis_quantities(f_cgw)
  expect_false(hq_cg$direction_test[hq_cg$alias == "tau"])

  # 9. Root SD with zero among its alternatives:
  #    - Conditional SDs retain the declared alternative mixture (including its point(0) mass) consistently across summary, hypothesis, and plot.
  #    - Conditional shares exclude undefined 0/0 (tau = 0) draws consistently across summary, hypothesis, and plot, with "with positive tau" footnote.
  mix_tau <- list(prior("point", list(0)), prior("point", list(0.4)))
  f_mix_ns <- suppressWarnings(BMA.mv(
    yi = y, V = diag(.25^2, 6L), data = d_cgw, measure = "SMD",
    random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = mix_tau,
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 509L, silent = TRUE, convergence_checks = NULL
  ))
  a_mn <- f_mix_ns$analysis
  dm_mn <- as_draws_matrix(f_mix_ns, include_auxiliary = TRUE)
  g_mn <- a_mn$events[, a_mn$mv$switches[["nested_study"]]]
  pos_mn <- RoBMA:::.tau_positive_event(a_mn) & g_mn
  expect_true(any(!RoBMA:::.tau_positive_event(a_mn)) && any(pos_mn))
  s_mn <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_mix_ns, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  # SD uses gate inclusion g_mn across summary and hypothesis (matching alternative bt_mixture contract)
  expect_equal(unname(s_mn["nested: tau_total", "Mean"]),
               mean(dm_mn[g_mn, "nested: tau_total"]), tolerance = 1e-10)
  h_mn <- hypothesis(f_mix_ns, "nested: tau_total > 0.2", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_mn$posterior_prob_alt, mean(dm_mn[g_mn, "nested: tau_total"] > 0.2), tolerance = 1e-10)
  expect_equal(h_mn$prior_prob_alt, 0.5 * (1 - (0.2 / 0.4)^2), tolerance = 1e-6)
  # Local share uses positive root SD (pos_mn) across summary, hypothesis, and plot, with positive-tau footnote
  expect_equal(unname(s_mn["nested: tau2_prop(study:obs)", "Mean"]),
               mean(dm_mn[pos_mn, "nested: tau2_prop(study:obs)"]), tolerance = 1e-10)
  h_mn_sh <- hypothesis(f_mix_ns, "nested: tau2_prop(study:obs) > 0.3", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_mn_sh$posterior_prob_alt,
               mean(dm_mn[pos_mn, "nested: tau2_prop(study:obs)"] > 0.3), tolerance = 1e-10)
  expect_equal(h_mn_sh$prior_prob_alt, 0.7, tolerance = 1e-10)
  fn_mn <- paste(unlist(lapply(h_mn_sh$footnotes, `[[`, "text")), collapse = " ")
  expect_true(grepl("inclusion of nested with positive tau", fn_mn, fixed = TRUE))
  p_mn_sh <- prepare_plot(f_mix_ns, "posterior", "nested: tau2_prop(study:obs)", conditional = TRUE)$payload
  expect_identical(p_mn_sh$retained, sum(pos_mn))

  # Flat 2-way with zero-containing mixture: shares exclude tau = 0 across summary, hypothesis, and plot
  f_mix_2w <- suppressWarnings(BMA.mv(
    yi = y, V = diag(.25^2, 6L), data = d_cgw, measure = "SMD",
    random = list(study = ~ 1 | study, site = ~ 1 | site),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = mix_tau,
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 510L, silent = TRUE, convergence_checks = NULL
  ))
  a_m2 <- f_mix_2w$analysis
  dm_m2 <- as_draws_matrix(f_mix_2w, include_auxiliary = TRUE)
  pos_m2 <- RoBMA:::.tau_positive_event(a_m2) &
    a_m2$events[, a_m2$mv$switches[["study"]]] & a_m2$events[, a_m2$mv$switches[["site"]]]
  expect_true(any(pos_m2))
  s_m2 <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_mix_2w, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_m2["tau2_prop(study)", "Mean"]),
               mean(dm_m2[pos_m2, "tau2_prop(study)"]), tolerance = 1e-10)
  cut_m2 <- round(stats::median(dm_m2[pos_m2, "tau2_prop(study)"]), 3)
  h_m2 <- hypothesis(f_mix_2w, paste("tau2_prop(study) >", cut_m2), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_m2$posterior_prob_alt, mean(dm_m2[pos_m2, "tau2_prop(study)"] > cut_m2), tolerance = 1e-10)
  p_m2 <- prepare_plot(f_mix_2w, "posterior", "tau2_prop(study)", conditional = TRUE)$payload
  expect_identical(p_m2$retained, sum(pos_m2))

  # Identically zero root SD refuses global share cleanly
  f_z2 <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(study = ~ 1 | study, site = ~ 1 | site),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0)),
    chains = 1L, sample = 100L, burnin = 50L, adapt = 100L,
    seed = 511L, silent = TRUE, convergence_checks = NULL
  ))
  expect_error(hypothesis(f_z2, "tau2_prop(study) > 0.5", conditional = TRUE),
               class = "RoBMA_density_method_unavailable")

  # 10. hypothesis_quantities() global-leaf parameter round-trip (Astra P2 #5)
  hq_ns <- hypothesis_quantities(f_ns)
  gl_row <- hq_ns[hq_ns$alias == "tau2_prop(nested: study:obs)", , drop = FALSE]
  expect_identical(nrow(gl_row), 1L)
  expect_identical(gl_row$parameter, "tau2_prop(nested: study:obs)")
  expect_true(is.finite(hypothesis(f_ns, paste(gl_row$parameter, "> 0.2"), conditional = TRUE)$BF))

  # 11. interpret(conditional = TRUE) survives a zero-draw sibling component (Opus P3 #9)
  ev_orig <- f_ns$analysis$events
  unlockBinding("events", f_ns$analysis)
  on.exit(assign("events", ev_orig, envir = f_ns$analysis), add = TRUE)
  ev_zs <- ev_orig
  ev_zs[, f_ns$analysis$mv$switches[["site"]]] <- FALSE
  assign("events", ev_zs, envir = f_ns$analysis)
  it_zs <- interpret(f_ns, conditional = TRUE)
  expect_true(is.character(it_zs) && length(it_zs) >= 1L)
  assign("events", ev_orig, envir = f_ns$analysis)

  # 12. Permuted component-scale order resolves each root to its own blocks (Opus P1-1 + Astra P1 #1)
  d_ns$visit <- factor(rep(1:2, each = 8L))
  f_perm <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(nested = ~ 1 | study / obs, other = ~ 1 | site / visit),
    scale = list(other = ~ 1, nested = ~ 1),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 513L, silent = TRUE, convergence_checks = NULL
  ))
  h_pn <- hypothesis(f_perm, "nested: tau_total > 0.3", conditional = TRUE, include_probabilities = TRUE)
  h_tn <- hypothesis(f_perm, "tau_nested > 0.3", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_pn$posterior_prob_alt, h_tn$posterior_prob_alt, tolerance = 1e-10)
  expect_equal(h_pn$BF, h_tn$BF, tolerance = 1e-10)
  h_po <- hypothesis(f_perm, "other: tau_total > 0.1", conditional = TRUE, include_probabilities = TRUE)
  h_to <- hypothesis(f_perm, "tau_other > 0.1", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_po$posterior_prob_alt, h_to$posterior_prob_alt, tolerance = 1e-10)
  # site is a 1-block scaled root in f_csu -> site: tau_total must refuse (not alias nested)
  expect_error(hypothesis(f_csu, "site: tau_total > 0.2", conditional = TRUE), class = "RoBMA_input_error")

  # 13. Prior-only component-scale queries work for local shares and unscaled subtotals (Opus P2-1 + Astra P2 #5)
  f_cs_pr <- BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(nested = ~ 1 | study / obs, site = ~ 1 | site),
    scale = list(site = ~ x), only_priors = TRUE
  )
  expect_s3_class(prepare_plot(f_cs_pr, "prior", "nested: tau2_prop(study)"), "RoBMA_plot_data")
  expect_s3_class(prepare_plot(f_cs_pr, "prior", "nested: tau_total"), "RoBMA_plot_data")
  expect_true(is.list(print_prior(f_cs_pr, "nested: tau2_prop(study)", silent = TRUE)))
  expect_true(is.list(print_prior(f_cs_pr, "nested: tau_total", silent = TRUE)))

  # 14. hypothesis_quantities() parameter column round-trips for unnamed nested owners containing '/' (Opus P2-2 + Astra P2 #6)
  f_un_rt <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_ns$se^2), data = d_ns, measure = "SMD",
    random = list(~ 1 | study / obs, ~ 1 | site),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 514L, silent = TRUE, convergence_checks = NULL
  ))
  for (fit_u in list(f_un_rt, f_csu)) {
    hq_u <- hypothesis_quantities(fit_u)
    slashed <- hq_u[hq_u$direction_test & grepl("/", hq_u$parameter, fixed = TRUE), , drop = FALSE]
    expect_gt(nrow(slashed), 0L)
    for (p_sel in slashed$parameter) {
      res_u <- tryCatch(hypothesis(fit_u, paste(p_sel, "> 0.3"), conditional = TRUE),
                        error = function(e) e)
      expect_false(inherits(res_u, "error") && grepl("Unknown term", conditionMessage(res_u), fixed = TRUE),
                   info = p_sel)
    }
  }

  # 15. Structured correlations and coefficient shares use positive-root variance across summary, draws, hypothesis, and plots (Astra P1 #2 + P2 #4)
  d_st <- data.frame(
    y = c(.25, -.18, .31, -.09, .15, -.22, .28, -.14, .19, -.05, .22, -.11),
    se = rep(0.12, 12L),
    study = factor(rep(1:4, each = 3L)),
    g = factor(rep(c("a", "b", "c"), 4L)),
    x = rep(c(-1, 0, 1), 4L)
  )
  f_cs_mix <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ cs(g | study),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = list(prior("point", list(0)), prior("point", list(0.25))),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 515L, silent = TRUE, convergence_checks = NULL
  ))
  a_cm <- f_cs_mix$analysis
  dm_cm <- as_draws_matrix(f_cs_mix)
  pos_cm <- RoBMA:::.tau_positive_event(a_cm)
  expect_true(any(!pos_cm) && any(pos_cm))
  expect_true(all(is.na(dm_cm[!pos_cm, "rho"])))
  expect_false(anyNA(dm_cm[pos_cm, "rho"]))
  s_cm <- summary(f_cs_mix, conditional = TRUE)$estimates_conditional
  expect_equal(unname(s_cm["rho", "Mean"]), mean(dm_cm[pos_cm, "rho"]), tolerance = 1e-10)
  h_cm <- hypothesis(f_cs_mix, "rho > 0.2", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_cm$posterior_prob_alt, mean(dm_cm[pos_cm, "rho"] > 0.2), tolerance = 1e-10)
  p_cm <- prepare_plot(f_cs_mix, "posterior", "rho", conditional = TRUE)$payload
  expect_identical(p_cm$retained, sum(pos_cm))

  f_dg_nz <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ diag(1 + x | study),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.30)),
    prior_heterogeneity_null = prior("point", list(0.20)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 516L, silent = TRUE, convergence_checks = NULL
  ))
  a_dn <- f_dg_nz$analysis
  dm_dn <- as_draws_matrix(f_dg_nz, include_auxiliary = TRUE)
  expect_true(any(!a_dn$events[, "tau"]) && any(a_dn$events[, "tau"]))
  s_dn <- cbind(Mean = colMeans(unclass(as_draws_matrix(f_dg_nz, conditional = TRUE, include_auxiliary = TRUE)), na.rm = TRUE))
  expect_equal(unname(s_dn["tau2_prop(x)", "Mean"]), mean(dm_dn[, "tau2_prop(x)"]), tolerance = 1e-10)
  expect_equal(unname(s_dn["tau_common", "Mean"]), mean(dm_dn[a_dn$events[, "tau"], "tau_common"]), tolerance = 1e-10)
  h_dn <- hypothesis(f_dg_nz, "tau2_prop(x) > 0.5", conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_dn$posterior_prob_alt, mean(dm_dn[, "tau2_prop(x)"] > 0.5), tolerance = 1e-10)
  p_dn <- prepare_plot(f_dg_nz, "posterior", "tau2_prop(x)", conditional = TRUE)$payload
  expect_identical(p_dn$retained, nrow(dm_dn))

  # Rotated us(1 + x | study) with zero alternative and positive null selects positive-null draws only
  d_st$x_shift <- d_st$x + 2
  f_rot <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ us(1 + x_shift | study),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0)),
    prior_heterogeneity_null = prior("point", list(0.15)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 517L, silent = TRUE, convergence_checks = NULL
  ))
  a_rot <- f_rot$analysis
  dm_rot <- as_draws_matrix(f_rot)
  pos_rot <- RoBMA:::.tau_positive_event(a_rot)
  expect_true(sum(pos_rot) > 10L && any(!pos_rot))
  cut_rot <- stats::median(dm_rot[pos_rot, "rho(intercept,x_shift)"])
  h_rot <- hypothesis(f_rot, paste("rho(intercept,x_shift) >", formatC(cut_rot, format = "f", digits = 6)),
                      standardized_coefficients = FALSE, conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_rot$posterior_prob_alt,
               mean(dm_rot[pos_rot, "rho(intercept,x_shift)"] > as.numeric(formatC(cut_rot, format = "f", digits = 6))),
               tolerance = 1e-10)

  # 16. Named root and deeper parent subtotals with gated strict descendants refuse cleanly (Astra P2 #3 + Opus P3 #2)
  expect_error(hypothesis(f_cgw, "root: tau_total > 0.2", conditional = TRUE),
               class = "RoBMA_density_method_unavailable")
  expect_false("root: tau_total" %in% hq_cg$alias)
  d_dp <- data.frame(
    y = c(.10, -.08, .06, -.05, .04, -.07),
    study = rep(1:3, each = 2L), obs = 1:6, visit = rep(1:2, each = 3L), site = rep(1:2, 3L)
  )
  a_r3 <- random_variance_allocation("root", terms = c(branch = "branch", site = "site"), sd = prior("point", list(0.3)))
  a_m3 <- random_variance_allocation("middle", terms = c(nested = "nested", visit = "visit"),
                                     parent = allocation_ref("root", "branch"),
                                     inclusion = list(visit = gate_half))
  a_n3 <- random_variance_allocation("nested", terms = c("study", "obs"),
                                     parent = allocation_ref("middle", "nested"),
                                     inclusion = list(study = gate_half, obs = gate_half))
  f_dp <- suppressWarnings(brma.mv(
    yi = y, V = diag(.25^2, 6L), data = d_dp, measure = "SMD",
    random = list(study = ~ 1 | study, obs = ~ 1 | obs, visit = ~ 1 | visit, site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(allocation = list(a_r3, a_m3, a_n3)),
    chains = 1L, sample = 150L, burnin = 50L, adapt = 200L,
    seed = 518L, silent = TRUE, convergence_checks = NULL
  ))
  expect_error(hypothesis(f_dp, "middle: tau_total > 0.1", conditional = TRUE),
               class = "RoBMA_density_method_unavailable")
  expect_error(hypothesis(f_dp, "tau(branch) > 0.1", conditional = TRUE),
               class = "RoBMA_density_method_unavailable")
  expect_true(is.finite(hypothesis(f_dp, "nested: tau_total > 0.1", conditional = TRUE)$BF))

  # 17. Component-scale rotated and 3-axis Cholesky correlations use root-positive event and support original-scale plots (Opus P1-1 + Astra P1 #2 + Astra P2 #5)
  d_st$z <- rep(c(-1, 1, 0), 4L)
  f_cs_rot <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ us(1 + x_shift | study),
    scale = list(study = ~ 1),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 519L, silent = TRUE, convergence_checks = NULL
  ))
  a_cr <- f_cs_rot$analysis
  dm_cr <- as_draws_matrix(f_cs_rot)
  pos_cr <- RoBMA:::.root_positive_event(a_cr, a_cr$component_scale$roots[[1L]]$id)
  expect_true(sum(pos_cr) > 10L && any(!pos_cr))
  cut_cr <- as.numeric(formatC(stats::median(dm_cr[pos_cr, "rho(intercept,x_shift)"]), format = "f", digits = 6))
  h_cr <- hypothesis(f_cs_rot, paste("rho(intercept,x_shift) >", cut_cr),
                     standardized_coefficients = FALSE, conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_cr$posterior_prob_alt,
               mean(dm_cr[pos_cr, "rho(intercept,x_shift)"] > cut_cr), tolerance = 1e-10)
  p_cr <- prepare_plot(f_cs_rot, "posterior", "rho(intercept,x_shift)",
                       standardized_coefficients = FALSE, conditional = TRUE, prior = TRUE)$payload
  expect_identical(p_cr$retained, sum(pos_cr))

  f_cs_cpc <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ us(1 + x + z | study),
    scale = list(study = ~ 1),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = list(prior("point", list(0)), prior("point", list(0.25))),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 520L, silent = TRUE, convergence_checks = NULL
  ))
  a_cc <- f_cs_cpc$analysis
  dm_cc <- as_draws_matrix(f_cs_cpc)
  pos_cc <- RoBMA:::.root_positive_event(a_cc, a_cc$component_scale$roots[[1L]]$id)
  expect_true(sum(pos_cc) > 10L && any(!pos_cc))
  cut_cc <- as.numeric(formatC(stats::median(dm_cc[pos_cc, "rho(x,z)"]), format = "f", digits = 6))
  h_cc <- hypothesis(f_cs_cpc, paste("rho(x,z) >", cut_cc), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_cc$posterior_prob_alt, mean(dm_cc[pos_cc, "rho(x,z)"] > cut_cc), tolerance = 1e-10)

  # 18. Multi-block structured correlations and shares: mixture/positive-null events, plain 'rho' plots without spikes, and footnote (Opus P1-2 + Astra P1 #1 + Astra P2 #4 + Opus P3 #1)
  d_st$site <- factor(rep(1:2, 6L))
  f_mb_cs <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = list(study = ~ cs(g | study), site = ~ 1 | site),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = list(prior("point", list(0)), prior("point", list(0.25))),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 521L, silent = TRUE, convergence_checks = NULL
  ))
  dm_mb <- as_draws_matrix(f_mb_cs)
  pos_mb <- !is.na(dm_mb[, "study: rho"])
  expect_true(sum(pos_mb) > 10L && any(!pos_mb))
  cut_mb <- as.numeric(formatC(stats::median(dm_mb[pos_mb, "study: rho"]), format = "f", digits = 6))
  h_mb <- hypothesis(f_mb_cs, paste("study: rho >", cut_mb), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_mb$posterior_prob_alt, mean(dm_mb[pos_mb, "study: rho"] > cut_mb), tolerance = 1e-10)
  p_mb <- prepare_plot(f_mb_cs, "posterior", "study: rho", conditional = TRUE, prior = FALSE)$payload
  expect_identical(p_mb$retained, sum(pos_mb))
  expect_true(is.null(p_mb$spikes) || nrow(p_mb$spikes) == 0L)
  expect_gt(nrow(p_mb$curves), 0L)

  d_st_sc <- d_st
  d_st_sc$y <- d_st$y + rep(c(-0.15, 0.15, -0.15, 0.15), each = 3L)
  f_mb_cs_sc <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st_sc$se^2), data = d_st_sc, measure = "SMD",
    random = list(study = ~ cs(g | study), site = ~ 1 | site),
    scale = list(site = ~ x),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = list(prior("point", list(0)), prior("point", list(0.25))),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 522L, silent = TRUE, convergence_checks = NULL
  ))
  dm_ms <- as_draws_matrix(f_mb_cs_sc)
  pos_ms <- !is.na(dm_ms[, "study: rho"])
  expect_true(sum(pos_ms) > 10L && any(!pos_ms))
  cut_ms <- as.numeric(formatC(stats::median(dm_ms[pos_ms, "study: rho"]), format = "f", digits = 6))
  h_ms <- hypothesis(f_mb_cs_sc, paste("study: rho >", cut_ms), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_ms$posterior_prob_alt, mean(dm_ms[pos_ms, "study: rho"] > cut_ms), tolerance = 1e-10)
  p_ms <- prepare_plot(f_mb_cs_sc, "posterior", "study: rho", conditional = TRUE, prior = FALSE)$payload
  expect_identical(p_ms$retained, sum(pos_ms))
  expect_true(is.null(p_ms$spikes) || nrow(p_ms$spikes) == 0L)
  expect_gt(nrow(p_ms$curves), 0L)

  f_mb_dg <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = list(study = ~ diag(1 + x | study), site = ~ 1 | site),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = list(prior("point", list(0)), prior("point", list(0.25))),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 523L, silent = TRUE, convergence_checks = NULL
  ))
  dm_md <- as_draws_matrix(f_mb_dg, include_auxiliary = TRUE)
  pos_md <- !is.na(dm_md[, "study: tau2_prop(x)"])
  expect_true(sum(pos_md) > 10L && any(!pos_md))
  cut_md <- as.numeric(formatC(stats::median(dm_md[pos_md, "study: tau2_prop(x)"]), format = "f", digits = 6))
  h_md <- hypothesis(f_mb_dg, paste("study: tau2_prop(x) >", cut_md), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_md$posterior_prob_alt, mean(dm_md[pos_md, "study: tau2_prop(x)"] > cut_md), tolerance = 1e-10)
  expect_true(any(grepl("positive tau", capture.output(print(h_md)), fixed = TRUE)))

  # 19. Nested structured positive-null models keep all positive-SD draws in block correlations and common-scale plots (Astra P1 #1 + P2 #3)
  d_st$lab <- factor(rep(1:2, each = 6L))
  f_ns_cs <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ cs(g | lab / study),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.30)),
    prior_heterogeneity_null = prior("point", list(0.15)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 524L, silent = TRUE, convergence_checks = NULL
  ))
  dm_nc <- as_draws_matrix(f_ns_cs)
  expect_false(anyNA(dm_nc[, "lab:study: rho"]))
  cut_nc <- as.numeric(formatC(stats::median(dm_nc[, "lab:study: rho"]), format = "f", digits = 6))
  h_nc <- hypothesis(f_ns_cs, paste("lab:study: rho >", cut_nc), conditional = TRUE, include_probabilities = TRUE)
  expect_equal(h_nc$posterior_prob_alt, mean(dm_nc[, "lab:study: rho"] > cut_nc), tolerance = 1e-10)
  p_nc <- prepare_plot(f_ns_cs, "posterior", "lab:study: rho", conditional = TRUE, prior = FALSE)$payload
  expect_identical(p_nc$retained, nrow(dm_nc))

  f_ns_sc <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ diag(1 + x_shift | lab / study),
    scale = ~ x,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.30)),
    prior_heterogeneity_null = prior("point", list(0.15)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 525L, silent = TRUE, convergence_checks = NULL
  ))
  dm_nsc <- as_draws_matrix(f_ns_sc, include_auxiliary = TRUE)
  expect_false(anyNA(dm_nsc[, "lab:study: tau2_prop(x_shift)"]))
  p_nsc <- prepare_plot(f_ns_sc, "posterior", "lab:study: tau2_prop(x_shift)", conditional = TRUE, prior = FALSE)$payload
  expect_identical(p_nsc$retained, nrow(dm_nsc))
  s_nsc <- summary(f_ns_sc, conditional = TRUE)$estimates_conditional
  expect_equal(unname(s_nsc["lab:study: tau(x_shift)", "Mean"]),
               mean(dm_nsc[.analysis(f_ns_sc)$events[, "tau"], "lab:study: tau(x_shift)"]), tolerance = 1e-10)

  # 20. Explicit prior_random(sd = ...) correlations exclude zero-SD draws and mixtures cleanly (Astra P1 #1 + Opus P2-1)
  f_exp_zero <- suppressWarnings(brma.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = list(study = ~ us(1 + x | study), site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(sd = prior("point", list(0.2)),
                                       study = random_block(sd = prior("point", list(0)))),
    chains = 1L, sample = 150L, burnin = 50L, adapt = 200L,
    seed = 526L, silent = TRUE, convergence_checks = NULL
  ))
  expect_error(hypothesis(f_exp_zero, "study: rho(intercept,x) > 0", conditional = FALSE),
               class = "RoBMA_density_method_unavailable")
  expect_error(prepare_plot(f_exp_zero, "posterior", "study: rho(intercept,x)", conditional = FALSE, prior = FALSE),
               class = "RoBMA_density_method_unavailable")

  d_exp <- d_st
  d_exp$y <- d_st$y + rep(c(-0.25, 0.25, -0.2, 0.2), each = 3L) * (1 + d_st$x)
  mix_exp <- BayesTools::bt_mixture(list(prior("point", list(0)), prior("point", list(0.22))))
  # one spike for the several SDs of an unstructured block is refused
  expect_error(brma.mv(
    yi = y, V = diag(0.04, 12L), data = d_exp, measure = "SMD",
    random = list(study = ~ us(1 + x | study), site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(sd = prior("point", list(0.1)),
                                       study = random_block(sd = mix_exp)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 527L, silent = TRUE, convergence_checks = NULL
  ), "several SDs", class = "RoBMA_unavailable")

  f_exp_cs <- suppressWarnings(brma.mv(
    yi = y, V = diag(0.04, 12L), data = d_exp, measure = "SMD",
    random = list(study = ~ cs(g | study), site = ~ 1 | site),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior_random(sd = prior("point", list(0.1)),
                                       study = random_block(sd = mix_exp)),
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 528L, silent = TRUE, convergence_checks = NULL
  ))
  dm_ec <- as_draws_matrix(f_exp_cs, include_auxiliary = TRUE)
  pos_ec <- is.finite(dm_ec[, "study: rho"])
  expect_true(sum(pos_ec) > 10L && any(!pos_ec))
  cut_ec <- as.numeric(formatC(stats::median(dm_ec[pos_ec, "study: rho"]), format = "f", digits = 6))
  h_ec <- hypothesis(f_exp_cs, paste("study: rho >", cut_ec), conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_ec$posterior_prob_alt, mean(dm_ec[pos_ec, "study: rho"] > cut_ec), tolerance = 1e-10)
  p_ec <- prepare_plot(f_exp_cs, "posterior", "study: rho", conditional = FALSE, prior = FALSE)$payload
  expect_identical(p_ec$retained, sum(pos_ec))

  # 21. 3-axis slope-slope original-scale prior overlay works while so does the one of the shifted intercept (Astra P2 #2)
  f_cpc_shift <- suppressWarnings(BMA.mv(
    yi = y, V = diag(d_st$se^2), data = d_st, measure = "SMD",
    random = ~ us(1 + x + x_shift | study),
    scale = list(study = ~ 1),
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    chains = 2L, sample = 200L, burnin = 100L, adapt = 200L,
    seed = 529L, silent = TRUE, convergence_checks = NULL
  ))
  p_sl_orig <- prepare_plot(f_cpc_shift, "posterior", "rho(x,x_shift)",
                            standardized_coefficients = FALSE, conditional = TRUE, prior = TRUE)$payload
  p_sl_std <- prepare_plot(f_cpc_shift, "posterior", "rho(x,x_shift)",
                           standardized_coefficients = TRUE, conditional = TRUE, prior = TRUE)$payload
  expect_equal(p_sl_orig$prior$curves, p_sl_std$prior$curves)
  expect_identical(p_sl_orig$retained, p_sl_std$retained)
  shifted <- prepare_plot(f_cpc_shift, "posterior", "rho(intercept,x_shift)",
                          standardized_coefficients = FALSE, conditional = TRUE, prior = TRUE)$payload$prior$curves
  expect_lt(abs(sum(diff(shifted$x) * (utils::head(shifted$y, -1L) + utils::tail(shifted$y, -1L)) / 2) - 1), .02)
})
