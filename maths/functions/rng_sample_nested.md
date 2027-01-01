<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The nested publication draw

Samples the parent and child factors of a two-level Gaussian block.

| | |
| --- | --- |
| Function | `rng_sample_nested()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`rng_sample_r1()`](rng_sample_r1.md) |
| Referred to by | [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the nested publication draw

With independent standard normals and row units $`u_i`$, let
$`Y_i=\mu_i+u_i(pZ_0+e_g Z_g+s_iU_i)`$ in group $`g`$. Draw from
this law tilted by the product of eligible publication weights.

## Derivation

**Step 1.** `rng_detect_nested_unit()` divides covariance entries by $`u_i u_j`$.
Off-diagonals equal `common` $`p^2`$ plus $`e_g^2`$ within group.
Verify the partition and subtract both terms from the diagonal to
obtain $`s_i^2`$. With zero common variance sample groups independently.

**Step 2.** Integrate row innovations as in [`rng_sample_r1()`](rng_sample_r1.md). Write $`D(z)`$
for the product of direct factors given parent $`z`$ and
$`H_g(z,t)`$ for each remaining group's product given child $`t`$.
The target is proportional to

```math
\phi(z)D(z)\prod_g\phi(t_g)H_g(z,t_g).
```

**Step 3.** Bound each child product by $`B_g(z,t)`$ constant on child cells.
Integrate this bound by summing normal cell probabilities times heights
to get $`T_g(z)`$. Bound $`D(z)\prod_g T_g(z)`$ by $`B_0`$
on each parent cell using row bounds or favorable monotone endpoints.

**Step 4.** Draw the parent proportional to $`\phi B_0`$ then children
proportional to $`\phi B_g/T_g`$. Cancelling the proposal gives
the acceptance probability whose log is `log_z0_ratio` plus `log_g_ratio`:

```math
\frac{D(z)\prod_g T_g(z)}{B_0(z)}\prod_g\frac{H_g(z,t_g)}{B_g(z,t_g)}.
```

**Step 5.** Draw conditional rows after acceptance. A sole eligible row can enter
`direct_sd` with variance $`u_i^2(e_g^2+s_i^2)`$. Given its observed
deviation $`r=(y_i-\mu_i)/u_i-pz`$, normal regression restores
$`Z_g\mid r\sim N(e_g r/(e_g^2+s_i^2),s_i^2/(e_g^2+s_i^2))`$
for its exempt siblings.

## What must not change

The two log ratios use the same uniform. Retain the shared child even
if only one row determines its publication weight.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-selected-joint-rng.R`
