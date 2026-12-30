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
- Sample the unadjusted, PET and PEESE models jointly in eligible clustered and multivariate averages over publication bias.
- Move between models of publication bias together with all their parameters in `RoBMA()`.
- Auxiliary posterior draws now reflect the parameters sampled by each model.

- Use a shared observation selection for paired counts, sampling covariance, formulas and study labels.
- Treat logical predictors as factors with the levels `FALSE` and `TRUE`, as `lm()` does.
- Drop factor levels without observations from the model.
- Report the coefficients of reference levels that a formula such as `~ f + f:x` fixes at zero in a message.
- Refuse priors of factor interactions that depend on the order of the levels.
- Apply `rescale_priors` to uniform, gamma, exponential, lognormal and ordered priors.
- Accept mixture and spike-and-slab priors in `brma()` and the other single-model functions, with the inclusion of the parameter in `summary()`.
- Average `marginal_means()` with equal weight across the levels of the other factors under every contrast.
- Report `log_tau_intercept` of posterior draws and hypotheses on the log scale; `tau` is the SD.
- Restrict the conditional `tau_total` of models with several random effects to draws with heterogeneity.
- Return summaries, hypotheses, marginal means and heterogeneity as tables with an `as.data.frame()` method.
- Print Bayes factors with digits that suit their size, and those below one as `1/x`.
- Print a separate scale table for each random effect with a scale formula.
- Report heterogeneity with a scale formula at the scale intercept in plots, tests and `as_draws()`, as in `summary_heterogeneity()`.
- Accept every coefficient name that `summary()` prints, such as `log(x)`, `poly(x, 2)1`, `factor(k)[6]` and `study: x`, in `hypothesis()` and plots.
- Return `as_draws()` coefficients in the original units of the predictors, as `summary()` does. `standardized_coefficients = TRUE` returns the standardized ones, and `conditional = TRUE` sets draws without the term to `NA`.
- Average the conditional `rho` of clustered models over the draws with heterogeneity.
- Average conditional variance shares and correlations over the models in which they vary.
- Use the option `default_bias_weightfunction.alpha` for all default weight functions, not only those of `bselmodel()`.
- Fit scalar prior mixtures and retain component membership in individual model summaries.
- Use multiple columns for compound-symmetry indices and declared random block names.
- Compute evidence for sparse cumulative selection weights from the original simplex spacings.
