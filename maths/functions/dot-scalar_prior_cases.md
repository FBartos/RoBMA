<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior mixture for a scalar hypothesis

Expands the branches used by [`.scalar_prior()`](dot-scalar_prior.md), [`.allocation_prior_cases()`](dot-allocation_prior_cases.md)
and point-mass comparisons. Posterior projection uses the same case selection.

| | |
| --- | --- |
| Function | `.scalar_prior_cases()` in [R/scalar-case.R](../../R/scalar-case.R) |
| Refers to | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.divided_part()`](dot-divided_part.md), [`.hypothesis_source()`](dot-hypothesis_source.md), [`.point_evidence()`](dot-point_evidence.md), [`.scalar_prior()`](dot-scalar_prior.md) |
| Referred to by | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.prior_partition_masses()`](dot-prior_partition_masses.md), [`.scalar_prior()`](dot-scalar_prior.md) |
| Name also occurs in | `.allocation_prior_cases()`, `.prior_partition_masses()`, `.scalar_prior()` |

## Model and estimand of a scalar under the selected event

Let state $`j`$ have prior probability $`p_j`$ and parameter law
$`P_j`$. For a reported scalar $`g_j`$ and eligible states $`E`$,
the prior for testing any set $`A`$ is

```math
P(g\in A\mid E)=\frac{\sum_{j\in E}p_j P_j(g_j\in A)}{\sum_{j\in E}p_j}.
```

The posterior uses the corresponding sampled rows. Undefined rows do not
supply zeros. A genuine spike contributes its full mass.

## Derivation

**Step 1.** Retain positive `probability` and require `include` for conditional results.
For an ordinary branch the raw coordinate is

```math
X=(aZ+b)\sqrt{\prod_k U_k},
```

where `slope` and `shift` are $`a,b`$, `law` describes $`Z`$, and
the splits use their stated fractions or complements. Fold a point
$`Z=z`$ into $`b+az`$ and a fixed fraction into both coefficients.
A zero root stays zero under every split.

**Step 2.** Expand independent law mixtures by multiplying the state probability by
each component weight. When requested, expand the log-scale shift mixture
the same way. A constant shift $`m`$ multiplies both coefficients by
$`e^m`$. A random shift needs `.scale_probability()`. Correlations
and exchangeable units retain their own joint maps.

**Step 3.** For an atom map its location directly to $`wX^p`$ or $`w\log X`$
using `weights`, `power` and `logged`. Continuous densities require the
inverse Jacobian in [`.scalar_prior()`](dot-scalar_prior.md). Leave normalization to the caller.
[`.divided_part()`](dot-divided_part.md) first replaces the splits of a divided total by one law.

**Step 4.** For a region and its complement let $`p`$ and $`q`$ be its prior
and posterior probabilities under the same event. The Bayes factor
for the region is $`[q/(1-q)]/[p/(1-p)]`$. [`.hypothesis_source()`](dot-hypothesis_source.md)
supplies `BayesTools::bt_hypothesis_source()` with the contrast, prior
partition, projected draws, point evaluation, chains and labels.
`BayesTools::bt_hypothesis()` compares the requested regions.

**Step 5.** For a continuous point null with the induced conditional nuisance
prior, [`.point_evidence()`](dot-point_evidence.md) returns the log evidence against the point,

```math
\log BF_{10}=\log f_{\rm prior}(x\mid E)-\log f_{\rm post}(x\mid E).
```

A common nonsingular Jacobian cancels. In particular at positive
variance $`v`$, both SD densities take the factor $`1/(2\sqrt v)`$.
At zero, for independent $`S\sim N(\mu,\sigma^2)`$ and SD $`T`$,
conditioning on $`S`$ gives

```math
f_{T^2 e^{2S}}(0+)=f_{T^2}(0+) E[e^{-2S}]=f_{T^2}(0+) e^{-2\mu+2\sigma^2}.
```

For a random shift, [`.scalar_prior()`](dot-scalar_prior.md) currently returns zero when
the SD density vanishes, losing any nonzero variance limit.
An atom at the null precludes this density comparison.

## What must not change

Preserve the distinction between branch membership (`rows`), eligibility
(`include`) and prior mass. A fixed positive root times a random share is random.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-milestone6-allocations.R`
