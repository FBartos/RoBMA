# RoBMA · independent rewrite

Use the paired BayesTools rewrite in an isolated R library. Existing analyses require their original software. This draft targets the existing RoBMA analysis functions.

```r
library(RoBMA)
d <- data.frame(yi = c(.1, .25, -.18, .28, .15, -.03),
                sei = rep(.15, 6), g = factor(rep(c("a", "b"), 3)))
fit <- BMA(yi = yi, sei = sei, data = d, mods = ~g, measure = "SMD", seed = 35)
summary(fit)
means <- marginal_means(fit, bf = FALSE)
hypothesis(means, "g[a] = g[b]", density_method = "KDE")
panel <- prepare_plot(fit, "models", parameter = "g")
draw_plot(panel, "ggplot")
```

## What runs

The normal constructors, paired-arm GLMMs and multivariate constructors compile a common request. For example, a correlated sampling matrix and nested intercepts can be specified by `brma.mv(yi, V, random = ~1 | study / estimate, data = studies, measure = "SMD")`. Gaussian random terms are integrated where possible. Paired binomial and Poisson likelihoods share one midpoint per pair. A continuity correction is confined to descriptive transformations.

The analysis record contains the fitted design, declared priors, events and source identity. Extending chains creates a new generation. Public summaries, predictions and plots use the same fitted coordinates. `prepare_plot()` produces serializable numerical panels. `draw_plot()` consumes a panel independently of the model.

The probability of all observations together is the input to bridge sampling. A pointwise deletion score for correlated estimates conditions on the remaining estimates. Multiplying those scores does not recover the joint likelihood. For eligible selection outcomes, the graph uses interval probabilities and truncated normals or a normalized powered density. Exempt outcomes retain the ordinary Gaussian law.

## Sampling and inference

- `formula_parsing = "R"` uses R's term-specific coding. Declared contrast coding remains the default. The stored design supplies moderator, scale and random-slope predictions.
- `brma.mv()` accepts independent coefficient SDs, nested allocations, explicit variance removals and named scale predictors. A nonnegative moderator can supply an allocation's total SD. `BMA.mv()` and `RoBMA.mv()` assign inclusion gates themselves and reject a second complete allocation.
- Selection can integrate known sampling covariance or condition on the sampling error. Product and best publication rules share a compiled JAGS and R likelihood. Posterior prediction, deletion and z curves use the same fitted publication groups. The exact cache can be retained across an extension. Set `selection.cache_max_bytes` before fitting to limit memory.
- Extension with `update(fit, sample_extend = "auto")` uses the monitored convergence criteria. Metadata updates leave posterior draws and derived results intact.

## Limits of this draft

- Inspect the selection sampler, correction diagnostics and actual node assignments with `selection_sampler_info(fit = fit)`. A custom update requires eligible model declarations. Set `RoBMA.options(selection.sampler = "jags.default")` for a stock-JAGS comparison.
- Use bridge sampling for single models. The integrated Gaussian evidence route also covers some mixtures. Conditional z curves for selection models and changing the model formula through `update()` are outside the supported interface.
- A numerical target can be unavailable at the requested precision. Inspect Monte Carlo errors, particularly for rare events and distant point hypotheses. Deep variance trees can support region tests without a point density.
- Auxiliary monitors depend on the sampled representation. Use `ranef()`, `blup()` or `predict()` for fitted effects.

Run the installed tests and the analyses under `tests/scenarios/rewrite` with the matching BayesTools build. Some comparisons additionally require metadat, metafor and statmod. Original scenarios, vignettes and historical output are migration references. They require separate review before release.
