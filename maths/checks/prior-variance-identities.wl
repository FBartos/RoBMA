(* Signed projections. Squaring the support equation loses the cross sign. *)
row = {1, -1}/Sqrt[2];
sd = DiagonalMatrix[Sqrt[{1/5, 4/5}]];
covariance = sd . {{1, 1/2}, {1/2, 1}} . sd;
cross = 2 row[[1]] row[[2]];
projected = row[[1]]^2/5 + 4 row[[2]]^2/5 + cross covariance[[1, 2]];

(* A noncentral normal scaled by -2 has mean -2 and SD 2.
   At its new mean, evaluate the source density by the inverse map. *)
scale = -2;
at = -2;
inverse = at/scale;
height = PDF[NormalDistribution[1, 1], inverse]/Abs[scale];

(* Condition on uniform U, so V has CDF v^3. The implementation
   conditions on V instead. Use the resulting CDF and its derivative. *)
low = x^2/4;
cdf = low + Integrate[(low/u)^3, {u, low, 1}, Assumptions -> 0 < x < 2];
density = 3 x (1 - low^2)/4;
checks = {
  "signed covariance" -> TrueQ[Simplify[projected == row . covariance . row]],
  "signed inverse" -> TrueQ[Simplify[height == PDF[NormalDistribution[-2, 2], at]]],
  "fixed root tails and density" -> TrueQ[FullSimplify[
    cdf == (3 low - low^3)/2 && D[cdf, x] == density, 0 < x < 2]]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]
