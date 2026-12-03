# Robust Bayesian Model-Averaged Meta-Analysis

Fits a robust Bayesian model-averaged meta-analysis. The default
ensemble averages across models with and without an effect,
heterogeneity, and publication-bias adjustment.

## Usage

``` r
RoBMA(
  yi,
  vi,
  sei,
  weights,
  ni,
  mods,
  scale,
  cluster,
  bias_exempt,
  data,
  slab,
  subset,
  measure,
  effect_direction = "detect",
  prior_effect,
  prior_heterogeneity,
  prior_mods,
  prior_scale,
  prior_heterogeneity_allocation,
  prior_bias,
  prior_effect_null,
  prior_heterogeneity_null,
  prior_mods_null,
  prior_scale_null,
  prior_heterogeneity_allocation_null,
  prior_bias_null,
  standardize_continuous_predictors = TRUE,
  set_contrast_factor_predictors = "meandif",
  formula_parsing = "declared",
  prior_unit_information_sd,
  rescale_priors = 1,
  prior_informed_field,
  prior_informed_subfield,
  model_type = "PSMA",
  sample = 5000,
  burnin = 2000,
  adapt = 500,
  chains = 3,
  thin = 1,
  parallel = FALSE,
  autofit = FALSE,
  autofit_control = set_autofit_control(),
  convergence_checks = set_convergence_checks(),
  seed = NULL,
  silent,
  selection = BayesTools::selection_model(),
  selection_control = set_selection_likelihood_control(),
  ...
)
```

## Arguments

- yi:

  a vector of effect sizes, or a formula with the effect size on the
  left-hand side and location moderators on the right-hand side (for
  example `yi ~ x1 + x2`). If a formula is supplied, `mods` must not be
  specified. See
  [data_input](https://fbartos.github.io/RoBMA/dev/reference/data_input.md)
  for the supported ranges of effects and sampling SEs.

- vi:

  a vector of sampling variances. Either `vi` or `sei` must be supplied
  for normal models.

- sei:

  a vector of standard errors. Either `vi` or `sei` must be supplied for
  normal models.

- weights:

  an optional vector of finite positive likelihood weights. For
  normal/effect-size models, each weight powers the estimate likelihood.
  For constructors with GLMM raw-count input, each weight powers the
  paired two-arm likelihood for one study. An integer weight \\w\\
  repeats that conditional likelihood contribution \\w\\ times, with the
  declared latent-effect and grouping structure held fixed. Positive
  fractional likelihood powers are also supported.

- ni:

  an optional vector of sample sizes. Used for `measure = "GEN"` or when
  estimating the unit information standard deviation.

- mods:

  an optional matrix, data.frame, or formula specifying location
  moderators (meta-regressors). Formula input is evaluated in `data` and
  supports explicit columns and standard formula operators, including
  `^` as R's crossing operator with a literal whole exponent of at least
  2: `(x + z)^2` expands to `x + z + x:z`, and `x^2` is not a quadratic
  term (`x + x^2` is `x`). Precompute transformed predictors, such as a
  squared predictor, as columns in `data`; inline calls such as
  [`I()`](https://rdrr.io/r/base/AsIs.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html), spline constructors,
  and user functions are not supported.

- scale:

  an optional matrix, data.frame, or formula specifying scale predictors
  for location-scale models. Formula input is evaluated in `data` and
  follows the same explicit-column formula grammar as `mods`.
  Random-formula models also accept a named list targeting top-level
  random components or concrete random-effect blocks; see
  [`brma.mv()`](https://fbartos.github.io/RoBMA/dev/reference/brma.mv.md).

- cluster:

  an optional vector of cluster identifiers for multilevel
  meta-analysis.

- bias_exempt:

  an optional logical vector with one value per original outcome row. A
  `TRUE` row stays in the analysis with zero PET/PEESE offset. Under
  product selection, its weight is one. Under best-p-value selection,
  only nonexempt outcomes compete to determine the publication's weight.
  A fully exempt publication has weight one. An exempt outcome can still
  be associated with selection through its correlation with a nonexempt
  outcome. Omission is equivalent to all `FALSE`. The indicator must be
  nonmissing on rows retained for analysis.

- data:

  an optional data frame containing the variables.

- slab:

  an optional vector of study labels.

- subset:

  an optional logical or numeric vector specifying a subset of data to
  be used. Subsetting precedes missing-row removal; retained-row outcome
  and predictor checks follow these steps. Type, shape, and existing
  extraction checks can still reject malformed inputs before subsetting.
  Row selection (by `subset` or missing-row removal) drops factor levels
  left without rows from `mods`, `scale`, and random-effect grouping
  factors. The index variable of a structured random-effect term
  (`cs()`, `hcs()`, `ar1()`, `har()` with one index variable) keeps its
  declared levels, which define the covariance structure; the variables
  of a multi-variable `cs(a + b | group)` index follow the ordinary
  rule, because that index is built from their observed combinations. If
  an index variable that keeps its levels is also used in `mods` or
  `scale` and loses one of its levels to the selection, the fit stops
  with an error of class `RoBMA_structured_index_level_removed` (also
  `RoBMA_data_error`); remove the level from the data with
  [`droplevels()`](https://rdrr.io/r/base/droplevels.html) or use a
  separate column for the moderator.

- measure:

  a character string specifying the effect size measure.
  Normal/effect-size constructors require an explicit value and support
  `"SMD"`, `"ZCOR"`, `"RR"`, `"OR"`, `"HR"`, `"RD"`, `"IRR"`, and
  `"GEN"`. Use `"GEN"` only for general effect sizes without a known
  unit information standard deviation. GLMM raw-count constructors
  support only `"OR"` and `"IRR"` and default to `"OR"`.

- effect_direction:

  direction used by publication-bias adjustments. `"positive"` assumes
  statistically significant positive estimates are more likely to be
  selected; `"negative"` mirrors the selection direction; `"detect"`
  infers the direction from the fitted data.

- prior_effect:

  prior distribution(s) for the alternative effect component(s).

- prior_heterogeneity:

  prior distribution(s) for the alternative heterogeneity component(s).

- prior_mods:

  prior distribution(s) for alternative moderator components. A single
  prior applies to all terms; a named list can specify term-specific
  components. This argument can be specified only when `mods` is
  specified. For a formula without an intercept (`~ 0 + x`), an
  `intercept` entry other than a point prior at zero stops with an error
  of class `RoBMA_prior_intercept_conflict` (also of class
  `RoBMA_prior_error`). A named alternative `intercept` must be a single
  simple or point prior; it is the complete intercept prior and replaces
  the global effect mixture. Specify it in one place: null-list
  intercepts and explicit global effect declarations left without a
  consumer are refused. Ordinary term entries replace only their
  alternative component. A named
  [`prior_regularized()`](https://fbartos.github.io/RoBMA/dev/reference/prior_regularized.md)
  group shares its shrinkage scale across the selected moderator
  alternatives. The terms keep their individual null components and
  inclusion weights. The default mean-difference coding regularizes the
  factor's centered contrasts jointly and uses one inclusion indicator
  for the entire term. Set the group's `contrast` to choose the coding
  of a factor main effect. Interactions use their factors' fitted
  codings. If the group supplies only the interaction, an explicit
  contrast must match each constituent fitted with contrasts. Omit
  `contrast` to inherit a mixed design.

- prior_scale:

  prior distribution(s) for alternative scale-regression components. A
  single prior applies to all terms; a named list can specify
  term-specific components. This argument can be specified only when
  `scale` is specified. When `scale` is a named list of formulas, give a
  named list with a named list of term priors for each scale component;
  a single prior is not accepted there, for all components or within
  one. A named alternative `intercept` must be a single positive simple
  or point prior; it is the complete SD prior used by `log(intercept)`.
  Global heterogeneity declarations remain meaningful when they supply
  another random root or its inclusion weights; declarations replaced
  without a consumer are refused. Null-list intercept declarations are
  unavailable. Use a named
  [`prior_regularized()`](https://fbartos.github.io/RoBMA/dev/reference/prior_regularized.md)
  group to shrink selected log-scale slopes.

- prior_heterogeneity_allocation:

  prior distribution(s) for the alternative cluster-level heterogeneity
  allocation component(s). This argument can be specified only when
  `cluster` is specified.

- prior_bias:

  prior distribution(s) for alternative publication-bias component(s),
  such as weight functions, PET, or PEESE.

  Alternative prior arguments can be:

  - A single prior distribution object (creates a mixture with one
    alternative)

  - A list of prior distributions (creates a mixture with multiple
    alternatives)

  - `NULL` or `FALSE` (omits the alternative hypothesis component)

  See
  [`publication_bias_prior_specification`](https://fbartos.github.io/RoBMA/dev/reference/publication_bias_prior_specification.md)
  for details on specifying publication-bias priors and
  [`prior_specification`](https://fbartos.github.io/RoBMA/dev/reference/prior_specification.md)
  for details on specifying meta-analytic parameter priors.

- prior_effect_null:

  prior distribution(s) for the null effect component(s).

- prior_heterogeneity_null:

  prior distribution(s) for the null heterogeneity component(s).

- prior_mods_null:

  prior distribution(s) for null moderator components. A named
  `intercept` entry, including `NULL` or `FALSE`, is unavailable: put
  the complete intercept prior in `prior_mods`, or use global prior
  arguments without a formula-list intercept. The same rule applies to
  `prior_scale_null`. A single prior applies to all terms; a named list
  can specify term-specific components. This argument can be specified
  only when `mods` is specified. A point prior at zero,
  `prior("point", list(0))`, declares no contrast: as the null of a
  factor term, given for the term or for all terms, it fixes the term at
  zero in the contrast of the term's alternative and keeps its prior
  weight. Otherwise, the null and the alternative prior of a factor term
  need the same contrast; a conflict stops with an error of class
  `RoBMA_prior_contrast_conflict` (also of class `RoBMA_prior_error`)
  that names the term and the remedies. The same rules apply to
  `prior_scale_null`.

- prior_scale_null:

  prior distribution(s) for null scale-regression components. A single
  prior applies to all terms; a named list can specify term-specific
  components. This argument can be specified only when `scale` is
  specified; with a named list of `scale` formulas it takes the shape of
  `prior_scale`. A point prior at zero as the null of a factor term
  follows the contrast of the term's alternative, as in
  `prior_mods_null`.

- prior_heterogeneity_allocation_null:

  prior distribution(s) for the null cluster-level heterogeneity
  allocation component(s). This argument can be specified only when
  `cluster` is specified.

- prior_bias_null:

  prior distribution(s) for null publication-bias component(s), usually
  [`prior_none()`](https://fbartos.github.io/RoBMA/dev/reference/prior_none.md).
  See
  [`publication_bias_prior_specification`](https://fbartos.github.io/RoBMA/dev/reference/publication_bias_prior_specification.md).

  Null prior arguments can be:

  - A single prior distribution object (creates a mixture with one null)

  - A list of prior distributions (creates a mixture with multiple
    nulls)

  - `NULL` or `FALSE` (omits the null hypothesis component)

  Defaults to a point mass (spike) at zero for effect and heterogeneity
  parameters.

- standardize_continuous_predictors:

  logical. Whether to standardize continuous predictors. Defaults to
  `TRUE`.

- set_contrast_factor_predictors:

  character. How to set contrast for factor predictors. Defaults are
  constructor-specific and shown in each function usage. Single-model
  constructors use `"treatment"`; model-averaging constructors use
  `"meandif"`. Accepted values are `"treatment"`, `"meandif"`,
  `"orthonormal"`, and `"independent"`. Independent coding creates one
  coefficient per factor level. Random-coefficient blocks reuse the
  resolved fixed-factor contrast unless `random_block(contrasts = ...)`
  overrides it. A warning is issued when default or inherited
  independent contrasts make a fixed or random design overspecified.
  With the default `formula_parsing = "declared"`, a factor uses one
  contrast in all terms of a formula (a term with an independent prior
  is exempt and codes all its factors by level), also in an interaction
  whose lower-order term is omitted, such as `g:x` in `~ g + g:x` or
  `~ g / x`: the omitted term is zero in that contrast's coordinates.
  With treatment contrasts, the slope of `x` is zero at the reference
  level of `g`; with mean-difference or orthonormal contrasts, the
  slopes of `x` average to zero over the levels of `g`. For one slope
  per level, specify an independent prior for that term, e.g.,
  `prior_mods = list("g:x" = prior_factor("normal", list(0, 1), contrast = "independent"))`
  (or `prior_scale` for a scale formula), or include the missing term
  (`~ g * x`). A call whose formulas or random-effect blocks fix such a
  reference-level coefficient at zero signals one message of class
  `RoBMA_formula_reference_zero` (also of class
  `BayesTools_formula_reference_zero`) that names the cases (field
  `cases`) and the remedies available in that call; suppress it with
  `suppressMessages(classes = "RoBMA_formula_reference_zero")`.

- formula_parsing:

  character. How the factors of the model's formulas are coded:
  `"declared"` (the default) or `"R"`. The setting applies to every
  formula of the call (`mods` or a `yi` formula, `scale`, and `random`)
  and is kept with the fitted object, whose methods (prediction,
  marginal means, summaries, prior plots, hypotheses, marginal
  likelihood) use the same design. With `"declared"` (BayesTools'
  declared coding), the columns of a term depend only on the term and
  the contrasts of its factors (see `set_contrast_factor_predictors`):
  `~ 0 + g` has a structural zero intercept and the contrast columns of
  `g`, and `~ g + g:x` is `~ g * x` with the coefficients of `x` fixed
  at zero. With `"R"`, the design is the one
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  builds for the written formula with the factors' contrasts: a factor
  whose lower-order term the formula omits, and the first factor of a
  formula without an intercept, are coded by level indicators. So
  `~ 0 + g` has one coefficient per level of `g` (for example, a model
  with two intercepts for a factor with two levels) and `~ g + g:x` has
  one slope of `x` per level of `g`; random-coefficient blocks, such as
  `us(1 + g:x | id)`, are coded the same way. As in R, the coding of a
  formula without an intercept depends on the order of its factors. The
  priors are those of the declared coding, default or explicit, and the
  design is that of
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  with the contrasts of the priors. Where R's coding codes a factor by
  level indicators, a treatment prior (the default of the constructors
  without model averaging) applies its distribution to each level
  coefficient, and an independent prior codes every factor of its term
  by level indicators. A mean-difference, orthonormal, or ordered prior
  (other than a point prior at zero) describes coefficients such a term
  does not have, so the default `"meandif"` contrast of the
  model-averaging constructors, and such an explicit prior, are refused
  with an error of class `RoBMA_formula_parsing_prior` (also
  `RoBMA_prior_error`) that names the term: give it an explicit
  treatment or independent prior (and its null the same contrast), or
  set `set_contrast_factor_predictors = "treatment"`. The design differs
  from
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  where BayesTools documents it (see the Details of
  [`BayesTools::JAGS_formula()`](https://fbartos.github.io/BayesTools/reference/JAGS_formula.html)):
  a scale formula keeps its intercept, so `scale = ~ 0 + g` is fitted as
  `~ g` (with a warning), not with one log-scale coefficient per level;
  a logical predictor of a random-coefficient block keeps its single
  `TRUE` column (`diag(0 + flag + g | id)` has the columns `flagTRUE`,
  `gb`, and `gc`, where
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  also gives `flagFALSE`); and a logical predictor that R codes by one
  indicator per level in a fixed formula (`~ 0 + flag`) is refused
  unless `standardize_continuous_predictors` makes it numeric. With
  standardized continuous predictors (the default), the summaries report
  the coefficients on the original predictor scale, which BayesTools
  derives from the fitted design, under either coding: for a formula
  without an intercept whose own coefficients cannot hold the shift from
  centering, such as `~ 0 + x`, the original-scale coefficients include
  the intercept that centering induces, and a model whose original-scale
  coefficients BayesTools cannot derive for a formula (such as `~ g:x`,
  or `~ g:h + g:x` under `"R"`) is fitted, and that formula is
  summarized on the standardized scale with a note (see
  [`summary.brma()`](https://fbartos.github.io/RoBMA/dev/reference/summary.brma.md)).
  As in R, the design can be overparameterized: a warning reports when
  the terms with default priors that R codes by level indicators are
  linearly dependent together with the intercept (such as `~ g:h`, whose
  level cells sum to the intercept); a design made rank-deficient by
  explicit priors (an independent prior on `g:h` in `~ g + g:h`, which
  also codes `h` by level indicators) is not checked. Model averaging
  keeps the design of the complete formula and fixes the coefficients of
  a removed term at zero, which is not R's coding of the formula without
  that term: with treatment contrasts, the models of `~ g * x` without
  `x` keep the slopes `gb:x` and `gc:x` relative to the reference level
  `a` and fix the slope of `a` at zero, whereas R codes `~ g + g:x` with
  a free slope for every level of `g`. The note of class
  `RoBMA_formula_reference_zero` belongs to the declared coding and is
  not signalled with `"R"`. A `yi`, `mods`, `scale`, or `random` formula
  with the attribute `"coding"` is refused with an error of class
  `RoBMA_formula_coding` (also `RoBMA_data_error`): the coding is set by
  this argument (the attribute `"declared"` is accepted with the
  default).

- prior_unit_information_sd:

  numeric. The unit information standard deviation (\\\sigma\_{unit}\\).
  Cannot be used together with `prior_informed_field`.

- rescale_priors:

  numeric. A scaling factor for supported prior distributions. Point and
  none priors are unchanged; supplied
  [`prior_random()`](https://fbartos.github.io/RoBMA/dev/reference/prior_random.md)
  scale architectures and publication-bias priors are not rescaled. The
  default PEESE prior separately uses its documented UISD adjustment,
  independently of `rescale_priors`. Defaults to 1.

- prior_informed_field:

  character. The field of the informed prior distributions. Omit to use
  the standard default prior specification; explicit `NULL` is invalid.

- prior_informed_subfield:

  character. The subfield of the informed prior distributions. Can only
  be specified together with `prior_informed_field`. Omit to use the
  field-specific default, such as `"Cochrane"` for
  `prior_informed_field = "medicine"`; explicit `NULL` is invalid.

- model_type:

  character string specifying predefined publication-bias model
  ensembles. One of:

  - `"PSMA"` (default): Full RoBMA-PSMA ensemble with 6 weight
    functions + PET + PEESE

  - `"6w"`: Six weight function models

  - `"2w"`: Two weight function models

  - `"PP"`: PET-PEESE models only

  Custom `prior_bias` replaces the preset alternative bias components.
  If `prior_bias` is omitted, `model_type` determines the default
  alternatives even when `prior_bias_null` is customized or omitted.

- sample:

  numeric. Number of MCMC samples to save per chain; each chain runs
  `sample * thin` sampling iterations. Defaults to `5000`.

- burnin:

  numeric. Length of burn-in in samples per chain at the thinning
  `thin`, like `sample`: each chain runs `burnin * thin` burn-in
  iterations. Defaults to `2000`. With at least two chains, the chains
  are checked for agreement over the last `min(burnin_extend, burnin)`
  samples of burn-in, taken every `thin` iterations (at least 100
  samples), before sampling starts, and with `autofit` burn-in is
  extended until they agree (see `burnin_max_Rhat` in
  [`set_autofit_control()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA_control.md)
  for when the check runs). With `burnin` below 100 the check does not
  run, and with `burnin` at most `burnin_extend` it checks the whole
  burn-in. The fitted JAGS object (`object$fit$burnin`) reports the
  burn-in that was run, in samples; the fitting settings
  (`object$fit_control$burnin`) keep the requested value.

- adapt:

  numeric. Length of the adaptation phase in samples per chain at the
  thinning `thin`: where a sampler adapts, each chain runs
  `adapt * thin` adaptation iterations. Defaults to `500`.

- chains:

  numeric. Number of MCMC chains. Defaults to `3`.

- thin:

  numeric. Thinning interval: one sample is retained every `thin`
  iterations. Defaults to `1`. `adapt`, `burnin` and `sample` count
  samples at this thinning, so a fit requests
  `(adapt + burnin + sample) * thin` iterations per chain before any
  automatic extensions of burn-in or sampling (without the adaptation
  iterations when no sampler adapts); see `thin` in
  [`BayesTools::JAGS_fit()`](https://fbartos.github.io/BayesTools/reference/JAGS_fit.html)
  for the largest settings.

- parallel:

  logical. Whether to run MCMC chains in parallel. Defaults to `FALSE`.

- autofit:

  logical. Whether to automatically extend the MCMC chains if
  convergence is not met. Defaults to `FALSE`.

- autofit_control:

  list of autofit control settings. See
  [`set_autofit_control()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA_control.md)
  for details.

- convergence_checks:

  list of convergence check settings. See
  [`set_convergence_checks()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA_control.md)
  for details.

- seed:

  numeric. Random seed for reproducibility. Defaults to `NULL`.

- silent:

  logical. Whether to suppress fitting progress and some diagnostic
  warnings. Defaults to `RoBMA.get_option("silent")`.

- selection:

  specification created by
  [`selection_model()`](https://fbartos.github.io/RoBMA/dev/reference/selection_model.md)
  for automatically constructed weightfunction priors. The default
  integrates estimate-level random effects and the complete sampling
  error, and conditions on other random effects. Each source can instead
  be conditioned upon or integrated through the corresponding
  selection-model setting. The default `weight_rule = "product"` needs
  no publication groups and ignores `group`. Publication grouping is
  active only for `weight_rule = "best"`. Explicit `prior_bias` objects
  retain their own selection specification; this argument does not
  overwrite it. Conditioning on sampling variation retains the entire
  sampling-error realization, including in ordinary univariate models.
  This sampling setting requires omitted or unit observation `weights`.

- selection_control:

  numerical integration settings created by
  [`set_selection_likelihood_control()`](https://fbartos.github.io/RoBMA/dev/reference/set_selection_likelihood_control.md).
  These affect numerical evaluation, without changing the conditioning
  model or the vector weighting rule.

- ...:

  additional advanced arguments. Fitting functions reject unused
  arguments; currently recognized internal arguments include
  `only_data`, `only_priors`, `is_JASP`, and `is_JASP_prefix`.

## Value

A fitted object of class `c("RoBMA", "brma")`. The object contains
checked `data`, checked `priors`, the JAGS `fit`, cached `summary`, and
cached `coefficients`. It can be passed to
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`funnel()`](https://fbartos.github.io/RoBMA/dev/reference/funnel.md),
[`add_loo()`](https://fbartos.github.io/RoBMA/dev/reference/add_loo.brma.md),
and related methods.

## Details

`RoBMA()` uses product-space Bayesian model averaging. Inclusion Bayes
factors and model-averaged estimates are obtained from mixture priors
for effect, heterogeneity, moderators, scale regression, and
publication-bias components.

By default, `model_type = "PSMA"` includes selection-model weight
functions together with PET and PEESE publication-bias adjustments. Use
[`BMA()`](https://fbartos.github.io/RoBMA/dev/reference/BMA.md) for
model averaging without publication-bias adjustment, or
[`brma()`](https://fbartos.github.io/RoBMA/dev/reference/brma.md) for
fitting a single meta-analytic model.

`RoBMA()` uses normal/effect-size input (`yi` with `vi` or `sei`).
Raw-count GLMM model averaging is provided by
[`BMA.glmm()`](https://fbartos.github.io/RoBMA/dev/reference/BMA.glmm.md).

`selection` configures every generated default weightfunction. Its
default integrates estimate-level random effects and the complete
sampling error, and conditions on other random effects. Explicit priors
retain their nested
[`selection_model()`](https://fbartos.github.io/RoBMA/dev/reference/selection_model.md)
settings. Active selection branches must share the same conditioning
choices. Only `weight_rule = "best"` branches require and must share a
publication partition. Product branches ignore `group`; an ensemble
without `"best"` needs no publication groups and accepts `group = NULL`.
Branches can differ in weight-height priors, bins, and `weight_rule`.
These fixed model choices do not introduce new inclusion parameters.

Product-space objects support predictive comparison with
[`add_loo()`](https://fbartos.github.io/RoBMA/dev/reference/add_loo.brma.md)
and
[`add_waic()`](https://fbartos.github.io/RoBMA/dev/reference/add_waic.brma.md).
Bridge-sampling marginal likelihood via
[`add_marglik()`](https://fbartos.github.io/RoBMA/dev/reference/add_marglik.brma.md)
is not available for product-space model-averaging objects.

## See also

[publication_bias_prior_specification](https://fbartos.github.io/RoBMA/dev/reference/publication_bias_prior_specification.md),
[`RoBMA.mv()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA.mv.md),
[`BMA()`](https://fbartos.github.io/RoBMA/dev/reference/BMA.md),
[`brma()`](https://fbartos.github.io/RoBMA/dev/reference/brma.md),
[`bselmodel()`](https://fbartos.github.io/RoBMA/dev/reference/bselmodel.md),
[`bPET()`](https://fbartos.github.io/RoBMA/dev/reference/bPET.md),
[`bPEESE()`](https://fbartos.github.io/RoBMA/dev/reference/bPEESE.md),
[`summary.brma()`](https://fbartos.github.io/RoBMA/dev/reference/summary.brma.md),
[`plot.brma()`](https://fbartos.github.io/RoBMA/dev/reference/plot.brma.md)

## Examples

``` r
if (FALSE) { # \dontrun{
if (requireNamespace("metadat", quietly = TRUE)) {
  data(dat.lehmann2018, package = "metadat")

  fit <- RoBMA(
    yi      = yi,
    vi      = vi,
    data    = dat.lehmann2018,
    measure = "SMD",
    seed    = 1,
    silent  = TRUE
  )

  summary(fit)
  plot(fit)
}
} # }
```
