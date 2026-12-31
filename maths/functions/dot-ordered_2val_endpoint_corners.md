<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Limiting density at a product extreme

[`.ordinate_plan()`](dot-ordinate_plan.md) and [`.ordered_special_point_groups()`](dot-ordered_special_point_groups.md) use the two-
and three-weight corners to identify nonzero limits for the joint plans.

| | |
| --- | --- |
| Function | `.ordered_2val_endpoint_corners()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.ordered_special_point_groups()`](dot-ordered_special_point_groups.md), [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Referred to by | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md) |
| Name also occurs in | `.ordered_special_point_groups()`, `.ordinate_plan()` |

## Model and estimand of an ordered endpoint

Let $`T`$ have continuous density $`f_T`$ independently of
$`P\sim\mathrm{Dirichlet}(\alpha)`$. For $`Y=T c^\top P`$, the target
is each corner's contribution to the prior density as $`Y`$ approaches
a finite nonzero support extreme from inside. The posterior numerator
weights these contributions by the corresponding data likelihoods.

## Derivation

**Step 1.** Compare the four products of the bounds of $`T`$ with the smallest
and largest weight. At an extreme $`t_e s_e`$, group the coordinates
at $`s_e`$ (shape $`a`$) against the rest (shape `p_u` equal to
$`p`$). The mass $`U`$ away from the corner is beta with shapes
$`p,a`$. Write $`H`$ for the average distance of the other weights
from $`s_e`$, weighted by their independent relative shares.

**Step 2.** At inward distance $`x`$ of the total, `BayesTools::bt_law_end_asymp()`
takes `law_T` and its endpoint side and supplies `q_t` and the log
constant in $`f_T(t)\sim C x^{q-1}`$. To first order, product
distance is $`d=|s_e|x+|t_e|HU`$. Set $`z=|s_e|x/d`$.
Convolving the two scaled powers gives

```math
f_Y(t_e s_e\mp d)\sim\frac{C\,d^{p+q-1}\mathrm{E}[H^{-p}]}{\mathrm{B}(p,a)|s_e|^q|t_e|^p}\int_0^1 z^{q-1}(1-z)^{p-1}\,dz.
```

The integral is $`\mathrm{B}(p,q)`$. `log_f_end` takes the log
coefficient at $`p+q=1`$. Smaller sums diverge and larger sums
contribute zero.

**Step 3.** For two weights $`H`$ is `span`. For three,
`.ordered_3val_endpoint_corners()` uses the middle fraction
$`Z\sim\mathrm{Beta}(A_2,A_{\rm other})`$ within the remaining mass.

```math
H=(1-Z)(v_3-v_1)+Z|v_2-s_e|.
```

`BayesTools::bt_beta_quad_nodes()` takes these shapes and order 32
for the expectation of `h_z` raised to $`-p`$.

## What must not change

Retain all corners attaining the same extreme. Zero products require
their own limits.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl` and `tests/testthat/test-ordered-levels.R`.
