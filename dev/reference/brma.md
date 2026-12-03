# Bayesian Meta-Analysis

Function for fitting normal-likelihood/effect-size random-effects,
meta-regression, multilevel, and location-scale meta-analytic models.
`brma.norm()` is an alias for `brma()`; raw-count GLMM models use
[`brma.glmm()`](https://fbartos.github.io/RoBMA/dev/reference/brma.glmm.md).

## Usage

``` r
brma(
  yi,
  vi,
  sei,
  weights,
  ni,
  mods,
  scale,
  cluster,
  data,
  slab,
  subset,
  measure,
  prior_effect,
  prior_heterogeneity,
  prior_mods,
  prior_scale,
  prior_heterogeneity_allocation,
  standardize_continuous_predictors = TRUE,
  set_contrast_factor_predictors = "treatment",
  formula_parsing = "declared",
  prior_unit_information_sd,
  rescale_priors = 1,
  prior_informed_field,
  prior_informed_subfield,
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

- prior_effect:

  prior distribution for the effect size (\\\mu\\) parameter (the
  intercept). If omitted and consumed, a default prior is constructed.
  In single-model functions, explicit `NULL` or `FALSE` sets a spike at
  zero.

- prior_heterogeneity:

  prior distribution for the heterogeneity (\\\tau\\) parameter. If
  omitted and consumed, a default prior is constructed. In single-model
  functions, explicit `NULL` or `FALSE` sets a spike at zero. For
  [`brma.mv`](https://fbartos.github.io/RoBMA/dev/reference/brma.mv.md)
  random-effect formulas, this can also be a partial or complete
  [`prior_random`](https://fbartos.github.io/RoBMA/dev/reference/prior_random.md)
  object; see
  [`random_effect_prior_specification`](https://fbartos.github.io/RoBMA/dev/reference/random_effect_prior_specification.md).

- prior_mods:

  prior distribution for the moderators (\\\beta\\) parameters. A single
  prior applies to all terms; a named list can specify term-specific
  priors. A named
  [`prior_regularized()`](https://fbartos.github.io/RoBMA/dev/reference/prior_regularized.md)
  group, such as
  `list(shrinkage = prior_regularized("horseshoe", scale = global))`,
  shares a positive prior `global` on the shrinkage scale across
  otherwise unassigned slopes. Use `terms` to select slopes or give
  separate groups to learn separate scales. Treatment and independent
  contrasts shrink individual coefficients. Mean-difference and
  orthonormal contrasts shrink the centered factor contrasts jointly.
  For a factor main effect, the group uses
  `set_contrast_factor_predictors` unless its `contrast` is specified.
  Interaction terms use their factors' fitted codings. If a group
  supplies only the interaction, its explicit contrast must match each
  constituent fitted with contrasts. Omit `contrast` to inherit a mixed
  design. Omitting `prior_mods` or setting it to `NULL` uses the default
  priors. This argument requires `mods`. A formula without an intercept
  (`~ 0 + x`) fixes the location intercept at zero, so an `intercept`
  entry of the list is accepted only as a point prior at zero; any other
  `intercept` prior stops with an error of class
  `RoBMA_prior_intercept_conflict` (also of class `RoBMA_prior_error`).
  A named `intercept` entry supplies the complete intercept prior.
  Explicit competing global effect declarations are refused when this
  would discard them. Named `NULL` or `FALSE` intercept entries are
  invalid; specify the complete prior in one place.

- prior_scale:

  prior distribution for the scale (\\\delta\\) parameters. A single
  prior applies to all terms; a named list can specify term-specific
  priors. If omitted or `NULL`, default priors are used. This argument
  can be specified only when `scale` is specified. Named
  [`prior_regularized()`](https://fbartos.github.io/RoBMA/dev/reference/prior_regularized.md)
  groups apply to the log-scale slopes in the same way as in
  `prior_mods`. A named `intercept` entry supplies the complete positive
  SD prior used by `log(intercept)`. Global heterogeneity declarations
  remain meaningful when they supply another random root or its
  model-inclusion weights; declarations fully replaced without a
  consumer raise `RoBMA_prior_intercept_conflict`.

- prior_heterogeneity_allocation:

  prior distribution for the fraction of heterogeneity allocated to the
  cluster-level component in multilevel models (\\\rho\\, a variance
  fraction rather than a random-coefficient correlation). If omitted or
  `NULL`, defaults to `Beta(1, 1)`. This argument can be specified only
  when `cluster` is specified.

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

- ...:

  additional advanced arguments. Fitting functions reject unused
  arguments; currently recognized internal arguments include
  `only_data`, `only_priors`, `is_JASP`, and `is_JASP_prefix`.

## Value

A fitted object of class `c("brma.norm", "brma")`. The object contains
checked `data`, checked `priors`, the JAGS `fit`, cached `summary`, and
cached `coefficients`. If the corresponding package options are enabled,
it can also contain cached LOO, WAIC, or marginal likelihood results.
The advanced internal `only_data = TRUE` and `only_priors = TRUE` paths
return partially constructed objects.

## Details

### Prior distributions

Prior distributions must be specified for all model parameters. This
typically includes the pooled effect \\\mu\\ and between-study
heterogeneity \\\tau\\. In the case of meta-regression, the pooled
effect \\\mu\\ corresponds to the intercept, and additional prior
distributions for the regression coefficients are required. In the case
of a location-scale model, the between-study heterogeneity corresponds
to the intercept of the scale regression, and additional prior
distributions for the scale regression coefficients are required.

There are several ways to specify the prior distributions:

1.  via a standardized effect size `measure` with known unit information
    standard deviation,

2.  by estimating unit information standard deviation using sample sizes
    `ni`,

3.  by manually setting `prior_unit_information_sd`,

4.  by specifying informed empirical prior distributions via
    `prior_informed_field` and `prior_informed_subfield`,

5.  or via fully custom specification using the `prior_effect`,
    `prior_heterogeneity`, `prior_mods`, `prior_scale`, and
    `prior_heterogeneity_allocation` arguments.

In all cases, the prior behavior can be further modified by the
`rescale_priors`, `standardize_continuous_predictors`, and
`set_contrast_factor_predictors` arguments.

#### (1) Specifying prior distributions via standardized effect size measures with known

unit information standard deviation This is the easiest way to specify
prior distributions. The width of prior distributions is based on a
fraction of the known unit information standard deviation (`UISD`)
(Röver et al. 2021) . The default prior distributions for the parameters
are set as follows:

|                           |                                    |
|---------------------------|------------------------------------|
| effect size:              | Normal(0, \\\frac{1}{2}\\ `UISD`)  |
| heterogeneity:            | Normal+(0, \\\frac{1}{4}\\ `UISD`) |
| effect moderation:        | Normal(0, \\\frac{1}{4}\\ `UISD`)  |
| heterogeneity moderation: | Normal(0, \\\frac{1}{2}\\)         |

The heterogeneity moderation parameters are multiplicative, as such they
are independent of `UISD`.

The default fraction of the `UISD` can be changed via
[`RoBMA.options()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA_options.md)
using one of the following arguments: `"default_UISD.effect"`,
`"default_UISD.heterogeneity"`, `"default_UISD.mods"`,
`"default_UISD.scale"`.

The known `UISD` for standardized effect size measures (`measure`) are
set as follows:

|           |              |
|-----------|--------------|
| `"SMD"`:  | \\\sqrt{2}\\ |
| `"ZCOR"`: | \\1\\        |
| `"RR"`:   | \\\sqrt{4}\\ |
| `"OR"`:   | \\\sqrt{4}\\ |
| `"HR"`:   | \\\sqrt{4}\\ |
| `"IRR"`:  | \\\sqrt{4}\\ |

See Chapter 2.4 in Spiegelhalter et al. (2004) and Chapter 1 in Grieve
(2022) .

#### (2) Estimating unit information standard deviation using sample sizes

When effect sizes are on a non-standardized scale (`measure = "GEN"`) or
use a standardized effect size without known `UISD`, the `UISD` can be
estimated from sample sizes (`ni`) and standard errors (`sei`) following
Equation 6 in Röver et al. (2021) . The estimated `UISD` is then used to
scale the default prior distributions as described in section (1).

Note that the known `UISD` for standardized effect size measures
(section (1)) is used if available, even when `ni` is provided.

#### (3) Manually setting unit information standard deviation

Alternatively, the `UISD` can be specified directly via the
`prior_unit_information_sd` argument. This is useful when the
appropriate scale for prior distributions is known a priori or when
multiple analyses are to be performed on subsets of the same data
(re-estimating `UISD` on different subsets of the data can lead to
slightly different prior distributions for different subsets; see
[`estimate_unit_information_sd()`](https://fbartos.github.io/RoBMA/dev/reference/estimate_unit_information_sd.md)).
The specified `prior_unit_information_sd` is then used to scale the
default prior distributions as described in section (1).

Note that the manually specified `prior_unit_information_sd` takes
precedence over the estimated `UISD` from `ni` (section (2)) and the
known `UISD` from `measure` (section (1)). It cannot be combined with
`prior_informed_field`.

#### (4) Specifying informed empirical prior distributions

Informed prior distributions can be specified via the
`prior_informed_field` and `prior_informed_subfield` arguments.
Currently, only `prior_informed_field = "medicine"` with subfields
defined in
[`BayesTools::prior_informed_medicine_names`](https://fbartos.github.io/BayesTools/reference/prior_informed_medicine_names.html)
is supported, which uses empirically derived prior distributions from
medical meta-analyses as described in Bartoš et al. (2021) and Bartoš et
al. (2023) .

When `prior_informed_field = "medicine"`, the default
`prior_informed_subfield` is `"Cochrane"` (i.e., using the whole CDSR
database as a reference). The informed prior distributions are available
for the following effect size measures:

|          |                              |
|----------|------------------------------|
| `"SMD"`: | standardized mean difference |
| `"OR"`:  | log odds ratio               |
| `"RR"`:  | log risk ratio               |
| `"RD"`:  | risk difference              |
| `"HR"`:  | log hazard ratio             |

Note that informed prior distributions are only available for the effect
size (\\\mu\\) and heterogeneity (\\\tau\\) parameters. For effect
moderation (`prior_mods`), the informed effect prior is scaled by a
factor of `RoBMA.get_option("default_informed_priors.mods")`. For
heterogeneity moderation (`prior_scale`), a normal prior with standard
deviation specified by
`RoBMA.get_option("default_informed_priors.scale")` is used.

#### (5) Fully custom prior distributions

Prior distributions can be fully customized by directly specifying the
`prior_effect`, `prior_heterogeneity`, `prior_mods`, `prior_scale`, and
`prior_heterogeneity_allocation` arguments. These should be prior
distribution objects created via
[`BayesTools::prior()`](https://fbartos.github.io/BayesTools/reference/prior.html)
or related functions (e.g.,
[`prior_factor()`](https://fbartos.github.io/RoBMA/dev/reference/prior_factor.md)).

#### Rescaling prior distributions

The `rescale_priors` argument allows rescaling supported prior
distributions by a multiplicative factor. For example,
`rescale_priors = 2` doubles the standard deviations/scales of normal,
Cauchy, t, and inverse-gamma prior distributions, making them more
diffuse. Point and none priors are unchanged.

#### Handling of continuous and factor predictors

When `standardize_continuous_predictors = TRUE`, continuous moderator
and scale predictors are internally standardized before fitting.
Reported summaries are transformed back to the original predictor scale
by default; use `standardized_coefficients = TRUE` in
[`summary()`](https://rdrr.io/r/base/summary.html) or related methods to
inspect coefficients on the standardized scale.

Factor predictors use the contrast specified by
`set_contrast_factor_predictors`. The default `"treatment"` follows
standard treatment coding. Model-averaging functions default to
`"meandif"` so inclusion priors for factor levels are centered on
deviations from the grand mean. By default, a factor keeps this contrast
in every term of a formula (declared coding); `formula_parsing = "R"`
codes the formulas as
[`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
does, for example with one coefficient per level of `g` in
`mods = ~ 0 + g`.

## References

Bartoš F, Gronau QF, Timmers B, Otte WM, Ly A, Wagenmakers E (2021).
“Bayesian model-averaged meta-analysis in medicine.” *Statistics in
Medicine*, **40**(30), 6743–6761.
[doi:10.1002/sim.9170](https://doi.org/10.1002/sim.9170) .  
  
Bartoš F, Otte WM, Gronau QF, Timmers B, Ly A, Wagenmakers E (2023).
“Empirical prior distributions for Bayesian meta-analyses of binary and
time-to-event outcomes.”
[doi:10.48550/arXiv.2306.11468](https://doi.org/10.48550/arXiv.2306.11468)
. Preprint available at https://doi.org/10.48550/arXiv.2306.11468.  
  
Grieve AP (2022). *Hybrid frequentist/Bayesian power and Bayesian power
in planning clinical trials*. Chapman and Hall/CRC.  
  
Röver C, Bender R, Dias S, Schmid CH, Schmidli H, Sturtz S, Weber S,
Friede T (2021). “On weakly informative prior distributions for the
heterogeneity parameter in Bayesian random-effects meta-analysis.”
*Research Synthesis Methods*, **12**(4), 448–474.
[doi:10.1002/jrsm.1475](https://doi.org/10.1002/jrsm.1475) .  
  
Spiegelhalter DJ, Abrams KR, Myles JP (2004). *Bayesian approaches to
clinical trials and health-care evaluation*. John Wiley and Sons.
[doi:10.1002/0470092602](https://doi.org/10.1002/0470092602) .

## See also

[`RoBMA()`](https://fbartos.github.io/RoBMA/dev/reference/RoBMA.md),
[`BMA()`](https://fbartos.github.io/RoBMA/dev/reference/BMA.md),
[`brma.glmm()`](https://fbartos.github.io/RoBMA/dev/reference/brma.glmm.md),
[`summary.brma()`](https://fbartos.github.io/RoBMA/dev/reference/summary.brma.md),
[`plot.brma()`](https://fbartos.github.io/RoBMA/dev/reference/plot.brma.md),
[`predict.brma()`](https://fbartos.github.io/RoBMA/dev/reference/predict.brma.md)

## Examples

``` r
if (FALSE) { # \dontrun{
if (requireNamespace("metadat", quietly = TRUE) &&
    requireNamespace("metafor", quietly = TRUE)) {
  data(dat.bcg, package = "metadat")
  dat <- metafor::escalc(
    measure = "RR",
    ai      = tpos,
    bi      = tneg,
    ci      = cpos,
    di      = cneg,
    data    = dat.bcg
  )

  fit <- brma(
    yi      = yi,
    vi      = vi,
    mods    = ~ ablat + year,
    data    = dat,
    measure = "RR",
    seed    = 1,
    silent  = TRUE
  )

  summary(fit)
  predict(fit, type = "terms")
}
} # }
```
