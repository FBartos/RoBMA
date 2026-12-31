<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Point, region and multiple hypothesis comparisons

Supplies one prior and posterior population to the hypothesis engine.

| | |
| --- | --- |
| Function | `.hypothesis_source()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.affine()`](dot-affine.md), [`.point_evidence()`](dot-point_evidence.md), [`.prior_partition_masses()`](dot-prior_partition_masses.md), [`.project_target()`](dot-project_target.md) |
| Referred to by | [`.affine()`](dot-affine.md), [`.hypothesis_table()`](dot-hypothesis_table.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`summary.marginal_means.brma()`](summary.marginal_means.brma.md) |
| Name also occurs in | `.hypothesis_table()`, `summary.marginal_means.brma()` |

## Model and estimand of hypothesis evidence

For a scalar contrast $`T`$ and common event $`E`$ from
[`.project_target()`](dot-project_target.md), write $`P`$ and $`Q`$ for its prior and
posterior laws given $`E`$. A region $`A`$ restricts the prior to
$`P(\cdot\mid A)`$. A point has the induced nuisance prior of
[`.point_evidence()`](dot-point_evidence.md). Relative to the unrestricted model, their
marginal likelihood ratios are

```math
S(A)=Q(A)/P(A),\qquad S(t)=f_y(t)/f(t),\qquad S(\mathrm{unconstrained})=1.
```

Use $`BF_{10}=S(H_1)/S(H_0)`$. Statements about marginal levels
use the fitted linear predictor even when displayed in other units.

## Derivation

**Step 1.** `contrast` builds [`.affine()`](dot-affine.md) differences. For a region,
restricting the prior multiplies its density or mass by
$`\mathbf{1}_A/P(A)`$. Its posterior expectation gives
$`S(A)`$. `prior` supplies [`.prior_partition_masses()`](dot-prior_partition_masses.md) and
`draws` supplies projected values, atom flags, event and groups.
Thus $`Q(A)`$ is estimated by the fraction of retained rows in
the region.

**Step 2.** For directions and intervals, include a boundary atom only for a
closed end. Logical negation, intersection and union apply to the
same scalar. For separate atoms evaluate each leaf's own weights
before combining truth values. A lone region compares against its
complement, giving posterior odds divided by prior odds. Every
compared region, including that complement, needs positive prior mass.

**Step 3.** `point` supplies [`.point_evidence()`](dot-point_evidence.md), the negative log of the
point score. A lone equality or inequality written with `!=`
tests the point as null against the unrestricted model. With
explicit `vs` the left side is the alternative. The complement
of an atom-free point has score one.

**Step 4.** For $`K>2`$ use disjoint points, directions or intervals on the
same contrast and event. Logical regions, `!=` and `unconstrained`
are excluded. Compare each to the equal mixture of the others and
optionally to each competitor separately.

```math
BF_{i,-i}=\frac{(K-1)S_i}{\sum_{j\ne i} S_j},\qquad BF_{ij}=\frac{S_i}{S_j}.
```

**Step 5.** `BayesTools::bt_hypothesis_source()` binds callbacks, chain IDs and
labels. `.run_hypothesis()` passes this source, the statement and the
pairwise flag to `BayesTools::bt_hypothesis()`. An unsupported side
yields a warning and a ratio of zero or infinity. Two unsupported
sides yield a warning and `NA`.

**Step 6.** For log ratios use weight $`w_j=1`$ for the numerator and
$`-1`$ for a single denominator, or minus each competitor's share
of their total score. For retained fraction $`r`$, sum over regions
with nonzero weight on each retained draw.

```math
Z=\frac{1}{r}\sum_j w_j\left(\frac{\mathbf{1}_{A_j}}{\widehat Q(A_j)}-1\right).
```

Set $`Z=0`$ elsewhere. With exact prior masses, `BF_error` is 100
times the sum of the chain-aware MCSE of the mean of $`Z`$ and
the relative point MCSEs weighted by $`|w_j|`$. A nonzero weight
on a region with no hits or a point without diagnostics gives `NA`.

## What must not change

Use the same event on both sides. Average competing model scores on the
likelihood scale. Preserve point masses in region tests, including
when a point test would be unavailable.

## Decisions

None recorded

## Checks

`tests/testthat/test-region-precision.R` and `tests/testthat/test-maths-marginal-means.R`
