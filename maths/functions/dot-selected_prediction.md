<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent publication intervals

Samples unadjusted outcomes or latent effects for independent selection rows.

| | |
| --- | --- |
| Function | `.selected_prediction()` in [R/predict.R](../../R/predict.R) |
| Refers to | none |
| Referred to by | [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()` |

## Model and estimand of scalar selected prediction

On the signed scale $`Y=T+e`$, $`T\sim N(\mu,\tau^2)`$ and
$`e\sim N(0,s^2)`$ independently. Publication multiplies the density
on interval $`j`$ by $`\omega_j`$. Let $`\sigma^2=\tau^2+s^2`$.

## Derivation

**Step 1.** Standardize signed effect boundaries to `lo` and `hi`. Each bin
has unnormalized mass $`a_j=\omega_j[\Phi(h_j)-\Phi(l_j)]`$.
The normalized density there is

```math
f(y)=\frac{\omega_j\phi((y-\mu)/\sigma)}{\sigma\sum_k a_k}.
```

**Step 2.** Draw the interval using cumulative `mass` after subtracting the
maximum log mass and exponentiating. Invert a uniform CDF value
between its endpoints. Reflect right tails by $`\Phi(-x)=1-\Phi(x)`$.

**Step 3.** At realized $`y`$ the weight cancels. Draw truth with mean
$`\mu+k(y-\mu)`$ and variance $`ks^2`$, `gain` $`k=\tau^2/\sigma^2`$.
Exempt rows use their ordinary marginal law. Undo the sign.

## What must not change

Use sampling SEs for cutpoints and total SD for standardization.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-predictions.R`
* `tests/testthat/test-prediction-parity.R`
