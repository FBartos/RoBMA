# RoBMA 6.0.0.9000

- Refit analyses with the matching BayesTools and RoBMA releases.
- Run chains with `parallel = TRUE` in threads instead of new R processes. The option `jags.worker_output` has no effect anymore.

- Prepare plot data with `prepare_plot()`, render saved panels with `draw_plot()`, compose multi-trace plots with `combine_plots()`, and style ggplot2 displays with `theme_robma()` and `ggplot2::autoplot()`.
- Request standalone prior and overlay data with as_data = TRUE.
- Inspect fitted JAGS sampler assignments, corrections and indicator probabilities with selection_sampler_info().
- Estimate marginal likelihoods and compare models using BayesTools' built-in bridge methods, including product-space bridge sampling for gated and multi-branch models.
- Include prediction intervals (`PI_*`) in `summary()` output for `marginal_means()` on fitted `brma` models.
- Support point hypotheses and prior overlays for random-share ordered-level contrasts.
- Support point hypothesis tests and prior overlays for nested heterogeneity allocations with more than two shares.
- Enable `conditioning_depth = "cluster"` and `"estimate"` z-curves for weight-function selection models, displaying the fitted selected density by default.
- Sample the coefficients, the heterogeneity and the PET or PEESE slope of normal models jointly, also with clusters.
- Move between models of publication bias together with all their parameters in `RoBMA()`.
- Auxiliary posterior draws now reflect the parameters sampled by each model.

- Use a shared observation selection for paired counts, sampling covariance, formulas and study labels.
- Fit scalar prior mixtures and retain component membership in individual model summaries.
- Use multiple columns for compound-symmetry indices and declared random block names.
- Compute evidence for sparse cumulative selection weights from the original simplex spacings.
