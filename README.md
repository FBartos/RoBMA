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

## Limits of this draft

- Selection with dependent sampling errors, grouped selection integration and custom sampler instrumentation are outside the current backend. Selection with diagonal sampling errors supports an integrated estimate effect and one retained group. Direct JAGS sampling exposes no coarse-correction acceptance rates.
- Random structures include two nested or crossed intercepts and individual structured blocks. More general allocation trees and custom latent parameterizations require further work.
- Evidence for mixtures is limited to the supported integrated families. The density estimators report unavailable targets and diagnostic failures. Inspect Monte Carlo errors, particularly for rare events and distant point hypotheses.
- Auxiliary monitor names and counts depend on the sampled representation. Marginalized random effects do not have latent chain columns. Use `ranef()`, `blup()` or `predict()` for fitted effects.

Run the installed tests and the analyses under `tests/scenarios/rewrite` with the matching BayesTools build. Some comparisons additionally require metadat, metafor and statmod. Original scenarios, vignettes and historical output are migration references. They require separate review before release.
