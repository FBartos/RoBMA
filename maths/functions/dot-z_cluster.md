<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrating selected z densities

Supplies independent product selection curves and marginal discovery integrals.

| | |
| --- | --- |
| Function | `.z_cluster()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | none |
| Referred to by | [`.z_conducted()`](dot-z_conducted.md), [`.z_slices()`](dot-z_slices.md), [`as_zplot.brma()`](as_zplot.brma.md), [`rm_z_cluster()`](rm_z_cluster.md) |
| Name also occurs in | `.z_slices()`, `as_zplot.brma()` |

## Model and estimand of a conditional reporting context

For $`H\sim N(0,1)`$ let $`f_h`$ be the normal z density with
mean $`m+c h`$ and SD $`s`$. Define $`A(h)=\int W(z)f_h(z)\,dz`$.
For reporting weights $`W`$ the fitted row density is

```math
\int\phi(h) W(z) f_h(z)/A(h)\,dh.
```

Exempt rows take $`W=1`$. The ordinary marginal extrapolation drops
the numerator weight and removes regression bias.

## Derivation

**Step 1.** For a new cluster evaluate `BayesTools::bt_contributions()` on
the model and selected draws and multiply by the design transpose.
Apply the requested offset. Divide location and between SD by
the SE for `center` and `outer`. Set `inner` to the square root
of one plus within variance divided by sampling variance.

**Step 2.** At cluster depth keep the fitted cluster draw. Normalize the fresh
within-cluster observation via `.chart_selection()`. At estimate
depth set $`k=h/(h+d)`$ for within variance $`h`$ and original
sampling variance $`d`$. For fitted center $`b`$, use

```math
m=[b+k(y-b)]/\mathrm{SE},\quad c=\sqrt{k d}/\mathrm{SE},\quad s=1.
```

**Step 3.** `C_rm_z_cluster` integrates over the outer normal. For a threshold
it integrates $`1/A(H)`$ and the two-sided normal tail divided by
$`A(H)`$. For a grid it uses `w_grid` where requested. Other
normalized product rows integrate to one given the context.

## What must not change

Keep the normalizer inside the integral. The retained posterior cluster
already incorporates its observed reporting event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-zplot-conditioning.R`
* `tests/testthat/test-milestone7-zplot.R`
