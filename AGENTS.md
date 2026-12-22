# RoBMA

The user-facing analysis functions are the compatibility boundary on this
branch. A saved object from an earlier implementation requires refitting.
Keep the matched BayesTools installation first in an isolated agent library.
The contracts in .agents/instructions describe statistical targets, including
multivariate-targets.md, selected-normal.md and decision-rationale.md.
Older implementation paths and data structures there are historical.

## Ownership

- R/constructors.R and request.R resolve calls. R/rows.R owns original row
  selection, missing data and numerical limits. Apply the same retained
  order to outcomes, predictors, covariance axes and study labels.
- R/outcomes.R, variance.R, component-scale.R, allocation.R and exchangeable.R
  describe the model. Bind declared random units before fitting. Preserve
  zero boundaries, conditional populations, scale ownership and block labels.
- R/fit.R, random-graph.R and selection-plan.R generate JAGS equations.
  R/sampler-plan.R chooses optional transitions, and sampler-report.R reads
  their instrumentation. A gate transport uses the same coordinate basis for
  the outcome, design and offset in either direction.
- R/evaluate.R, evidence.R and selection-*.R distinguish normalized joint
  scores, estimate and group deletion scores, and predictive conditioning.
  R/paired.R and src/paired.cpp integrate a midpoint shared by both arms.
  R/predict.R and estimates.R own user-facing estimands. Numerical domains
  apply to public inputs in the units of the requested measure.
- R/hypothesis.R, scalar-*.R, density-*.R, marginal.R and prior-*.R own
  domain targets. Use the same event for prior and posterior probabilities.
  Preserve precision warnings, structural atoms and undefined quantities.
- R/plot-draw.R, plot-bias.R, plot-bridge.R, plot-panels.R, plot-selectors.R,
  plots-*.R, prior-display.R and zplot.R separate preparation from rendering on
  top of the shared BayesTools plotting core (bt_plot_spec, bt_pretty_axes,
  combine_plots, bt_plot_collection, theme_bayestools). Follow
  .agents/instructions/plotting.md. Test prepared records in fresh processes
  without the fit, including layers and random state.

## Working and verifying

Shared probability laws, joint samples, parsing, bridge solvers and JAGS
execution belong in BayesTools. Register domain methods on its generics.
Use the workspace agent R launcher and match the actual installed versions
in workers. Run focused tests under tests/testthat, then the installed suite
through R CMD check. The independent analyses under tests/scenarios/rewrite
run from the package root. Preserve historical snapshots, scenario budgets
and vignette caches until release review. Maintain NAMESPACE, man pages and
NEWS.md alongside changes. The parent workspace policies apply.
