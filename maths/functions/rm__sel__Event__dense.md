<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shifted Halton integration for dependent estimates

General numerical rule in `Event::normalizer_dense()`.

| | |
| --- | --- |
| Function | `rm::sel::Event::dense()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Referred to by | [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::Event::normalizer_cov()`](rm__sel__Event__normalizer_cov.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Name also occurs in | `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_paths.h`, `src/selection_types.h` |

## Model and estimand of the dense Gaussian normalizer

For $`X\sim N(s\mu,LL^\top)`$ on the signed scale and one publication
under best or a product block, compute $`\log E[H(X)]`$. Integrating
out the final innovation leaves an integral over $`[0,1]^{n-1}`$.

## Derivation

**Step 1.** For product use [`Event::sequence()`](rm__sel__Event__sequence.md) or [`Event::mixture()`](rm__sel__Event__mixture.md), optionally
in batches via [`paths::sum()`](rm__sel__paths__sum.md). For best let $`R`$ be the smallest
eligible rank. Telescoping the weights gives

```math
E[W_R]=W_1+\sum_{j=2}^{J}(W_j-W_{j-1})P(R\ge j).
```

The event requires every eligible rank to be at least $`j`$.
Evaluate its indicator product by [`Event::sequence()`](rm__sel__Event__sequence.md) at the same
uniforms. A negative path combination triggers an error.

**Step 2.** In dimension $`i`$, `radical` reverses the base-$`p_i`$ digits
of index $`k`$ after the radix point, using distinct primes.
Add a fixed seed-based `shift` per replicate and dimension modulo one.
`fold` maps $`t`$ to $`1-|2t-1|`$. Both inverse branches have
absolute derivative one half, preserving uniform measure. Exact
endpoints are replaced by the midpoint.

**Step 3.** For `rep` $`=B`$ replicates let `acc` hold log sums of `end`
$`=N`$ contributions. Subtract their maximum $`a`$ and exponentiate
to get $`S_b`$. Compute `log_mean` and `se_est` as

```math
a+\log(\bar S/N),\qquad \sqrt{\frac{\sum_b(S_b-\bar S)^2}{B(B-1)}}.
```

**Step 4.** Extend the prefixes by doubling to the cap. Require `se_est` times
2.36 at most the relative tolerance times `mean`. Check the relative
change against the same tolerance when a previous finite value exists.
Without one, acceptance requires the final budget. Otherwise fail.

## What must not change

Preserve the deterministic design and average over points and replicates.
Both diagnostics can pass while missing a rare winner, even giving a
best-rule probability below the largest marginal probability of rank
one when the two weights are $`(1,0)`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-parity-review.R`
* `tests/testthat/test-corrected-sampler.R`
