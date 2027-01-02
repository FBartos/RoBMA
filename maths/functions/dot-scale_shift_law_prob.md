<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior at the original scale intercept

Integrates a normal slope shift for scalar tests and projected prior densities.

| | |
| --- | --- |
| Function | `.scale_shift_law_prob()` in [R/scalar-scale.R](../../R/scalar-scale.R) |
| Refers to | [`.scalar_prior()`](dot-scalar_prior.md) |
| Referred to by | [`.scale_prior()`](dot-scale_prior.md) |
| Name also occurs in | `.prior_pdf()`, `.scale_probability()` |

## Model and estimand of a shifted SD prior

Within a mixture component the root $`T\ge0`$ is independent of
$`S\sim N(\mu,\sigma^2)`$. The original SD is $`Y=T e^S`$.
The targets are its density, atom and strict tails at $`x`$ (`at`).

## Derivation

**Step 1.** For a constant shift, pass the root law, threshold and scale
$`e^\mu`$ to `BayesTools::bt_law_probability()`. For continuous
roots the code also treats $`\sigma<10^{-10}`$ as zero.
A fixed positive `shift` $`t`$ gives log mean $`\log t+\mu`$
and log SD $`\sigma`$. For an untruncated lognormal root add log
means and log variances. A zero root stays at zero.

**Step 2.** Otherwise, at fixed $`s`$ the inverse is `y_val` $`=xe^{-s}`$.
For positive $`x`$ and support $`[L,H]`$ it lies inside support
between `s_lo` $`=l=\log(x/H)`$ and `s_hi` $`=h=\log(x/L)`$.
With $`\phi_S(s)=e^{-(s-\mu)^2/(2\sigma^2)}/(\sigma\sqrt{2\pi})`$,

```math
P(Y<x)=P(S<l)+\int_l^h F_T(xe^{-s})\phi_S(s)\,ds,
```

```math
P(Y>x)=P(S>h)+\int_l^h [1-F_T(xe^{-s})]\phi_S(s)\,ds,
```

```math
f_Y(x)=\int_l^h f_T(xe^{-s})e^{-s}\phi_S(s)\,ds.
```

At zero, $`f_Y(0+)=f_T(0+)E[e^{-S}]=f_T(0+)e^{-\mu+\sigma^2/2}`$.

**Step 3.** Add `base_bel` and `base_abv` outside the integration interval.
Use `BayesTools::bt_quantile()` on the root to place cuts,
`BayesTools::bt_law_probability()` at the inverse for tails and
`.eval_root_log_density_t()` for the normalized root density.
Near natural beta or gamma endpoints divide raw tails by the retained
prior mass, recovered from the normalized density constant.

**Step 4.** For endpoint distance $`d u^q`$ use Jacobian $`dq u^{q-1}`$.
Infinite tails use $`d u/(1-u)`$ with Jacobian $`d/(1-u)^2`$.
Check convergence and `active_mass` $`=P(l<S<h)`$ before combining
the two tails. `.scale_probability()` averages each field with the
slope mixture probabilities.

## What must not change

The density alone needs the inverse scale factor. For a log intercept
[`.scalar_prior()`](dot-scalar_prior.md) applies a further factor $`e^z`$ at log threshold $`z`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
