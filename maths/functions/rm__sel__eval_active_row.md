<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mean weight of one Gaussian row

Used by [`Event::conditional_ac()`](rm__sel__Event__conditional_ac.md) and the factor rules.

| | |
| --- | --- |
| Function | `rm::sel::eval_active_row()` in [src/selection_types.h](../../src/selection_types.h) |
| Refers to | [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md) |
| Referred to by | [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md), [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::projected_log_mass()`](rm__sel__projected_log_mass.md), [`rm::selected_repetition()`](rm__selected_repetition.md) |
| Name also occurs in | `src/projection.h`, `src/selection_integrals.cpp`, `src/selection_repeat.h`, `src/selection_types.h` |

## Model and estimand of a Gaussian step weight

For a signed candidate $`X\sim N(m,d^2)`$, $`d>0`$, and sampling SE
$`s`$, partition the line by descending cuts $`c_0=\infty,\ldots,c_{K+1}=-\infty`$.
Bin $`j=0,\ldots,K`$ has weight $`w_j`$. The target is

```math
E[w(X)]=\sum_{j=0}^K w_j\int_{s c_{j+1}}^{s c_j}\frac1d\varphi((x-m)/d)\,dx.
```

## Derivation

**Step 1.** `ActiveCuts::build` joins adjacent identical weights by additivity.
Put $`z=(x-m)/d`$, so $`dx=d\,dz`$. With
$`t_j=(s c_j-m)/d`$, each mass is

```math
p_j=\Phi(t_j)-\Phi(t_{j+1})=\Phi(-t_{j+1})-\Phi(-t_j).
```

Use the latter in the upper tail. `cdf` uses
$`\Phi(t)=\operatorname{erfc}(-t/\sqrt2)/2`$.

**Step 2.** `acc` adds $`w_jp_j`$. A constant returns directly. With one cut,
add the smaller weight to the difference times the probability of
the heavier side, $`\Phi(\pm\mathrm{zc})`$, with `zc` equal to $`-t_1`$.

**Step 3.** `log_eval_active_row` skips zero weights. For log tails $`a>b`$,
`log_phi_interval` uses $`a+\log[-\operatorname{expm1}(b-a)]`$.
With $`l_j=\log w_j+\log p_j`$ and `max_lt` $`=M=\max l_j`$, return

```math
M+\log\sum_j\exp(l_j-M).
```

## What must not change

Keep both tails and use the sampling SE for the thresholds even when the candidate SD differs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-mv-fastpaths.R`
