(* Exact normalization, joint quadratic and conditional moments in .rank_one_terms.
   The final integral checks the square-root Jacobian in .unit_probability. *)
$MaxExtraPrecision = 100;
v = {v1, v2, v3};
b = {b1, b2, b3};
r = {r1, r2, r3};
cov = DiagonalMatrix[v] + Outer[Times, b, b];
q = 1 + Total[b^2/v];
center = Total[b r/v]/q;
residual = r - b center;
quadratic = center^2 + Total[residual^2/v];
variance = 1/(1/v1 - (b1/v1)^2/q);
adjustment = variance residual[[1]]/v1;
regression = cov[[1, 2 ;;]] . Inverse[cov[[2 ;;, 2 ;;]]];
same[x_, y_] := TrueQ[Together[x - y] === 0];
(* Integrate the completed square including the normalizing constant. *)
mass = Integrate[Exp[-a (z - m)^2/2]/Sqrt[2 Pi], {z, -Infinity, Infinity},
                   Assumptions -> a > 0 && Element[m, Reals]];
(* For k = 1, p = 3 and eta = 1, T^2 is Beta(1/2, 3/2). *)
cdf = Integrate[x^(-1/2) (1-x)^(1/2)/Beta[1/2,3/2], {x, 0, t^2},
                  Assumptions -> 0 < t < 1];
density = 2 Sqrt[1-t^2]/Beta[1/2,3/2];
checks = {
  "Gaussian mass" -> TrueQ[FullSimplify[mass == 1/Sqrt[a], a > 0]],
  "joint determinant" -> same[Det[cov], q Times @@ v],
  "joint quadratic" -> same[r . Inverse[cov] . r, quadratic],
  "conditional variance" -> same[cov[[1,1]] - regression . cov[[2 ;;,1]], variance],
  "conditional mean" -> same[regression . r[[2 ;;]], r1 - adjustment],
  "radial density" -> TrueQ[FullSimplify[D[cdf,t] == density, 0 < t < 1]],
  "right limit" -> TrueQ[FullSimplify[Limit[density,t -> 0] == 4/Pi]]
};
Scan[Print[#] &, checks];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]
