# RoBMA · independent rewrite

Use the paired BayesTools rewrite in an isolated R library. Existing analyses require their original software. This is a working subset of the target public interface.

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

## Current scope

The six normal-outcome constructors are `brma`, `BMA`, `bPET`, `bPEESE`, `bselmodel` and `RoBMA`. They support subsets of their former arguments. The analysis record owns one fitted source. An extension creates a new generation and recomputes or drops cached results. A marginal result references the originating analysis. Plots are prepared from numerical tables and can be drawn in a separate process.

The selection likelihood factors each eligible observation into a categorical interval probability and a Normal density truncated to that interval. Multiplying the two gives the normalized selection density. Exempt observations use the ordinary Gaussian likelihood. Post-fit log likelihoods use an independent direct calculation.

The current scope includes observed Gaussian effects with known standard errors, independent heterogeneity, fixed-effect predictors, spike-and-slab averaging, cumulative and fixed selection weights, and PET and PEESE. Evidence integration covers Gaussian and fixed coefficients with up to eight gates and no bias adjustment. Point-null tests currently require explicit KDE on fitted models. Directional tests use region odds. There is no automatic substitution for qCMDE or IWMDE.

Multilevel models, GLMMs, scale predictors, alternate selection mechanisms, general marginal inference, all plotting families and many public methods still need implementation. The tests and `tests/scenarios/rewrite/bcg.R` exercise the current implementation. Original vignettes, scenario scripts and reference files remain as evidence for subsequent ports. Do not release this branch as a complete replacement.
