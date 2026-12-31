<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian prediction on the z scale

Provides the row laws for fitted z curves and extrapolation.

| | |
| --- | --- |
| Function | `.z_population()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.conditional_effect_moments()`](dot-conditional_effect_moments.md) |
| Referred to by | [`.z_slices()`](dot-z_slices.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Name also occurs in | `.z_slices()`, `as_zplot.brma()` |

## Model and estimand of replicated z statistics

Given one posterior row let latent effect $`T_i\sim N(m_i,v_i)`$.
Replicate $`Y_i=T_i+e_i`$ with fresh independent marginal error
$`e_i\sim N(0,s_i^2)`$. The target is $`Z_i=Y_i/s_i`$ at the chosen depth.

## Derivation

**Step 1.** Marginal prediction takes `.row_scale()` squared. For unselected
clusters use [`.blup_draws()`](dot-blup_draws.md) and the following variance calculation.
Other fitted cases use [`.conditional_effect_moments()`](dot-conditional_effect_moments.md).

**Step 2.** Let $`h_i`$ and $`b_i^2`$ be within and between variances and
$`d_i=s_i^2/w_i`$. At cluster depth fix the cluster BLUP and use
$`v_i=h_i`$. At estimate depth the working projection uses precision
$`q=1+\sum_{j\in g}b_j^2/(h_j+d_j)`$ for the shared standard normal.
With nonunit powers and within-cluster variation this can differ from
the fitted precision $`1+\sum_{j\in g}w_j b_j^2/(h_j+s_j^2)`$.
At fixed cluster effect the conditional variance is $`h_i f_i`$
with `fraction` $`f_i=d_i/(h_i+d_i)`$. The conditional mean has
cluster loading $`b_i f_i`$ after shrinkage. Total variance gives

```math
v_i=h_i f_i+b_i^2 f_i^2/q.
```

**Step 3.** The change $`y=s_i z`$ gives $`f_Z(z)=s_i f_Y(s_i z)`$, hence
`mu` $`=m_i/s_i`$ and `sd` $`=\sqrt{1+v_i/s_i^2}`$.
Store reciprocal reporting mass in `inverse` where required.

## What must not change

The sampling variance in the replication is unpowered. The cluster
reference fixes the fitted mean at cluster depth.

## Decisions

None recorded

## Checks

* `tests/testthat/test-zplot-conditioning.R`
* `tests/testthat/test-zplot.R`
