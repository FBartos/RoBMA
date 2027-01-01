(* For X uniform on (0,2), T = -3 X^2 has this CDF on (-12,0).
   Compare its derivative with the density from .point_evidence(). *)
cdf = 1 - Sqrt[-t/3]/2;
x = Sqrt[-t/3];
jacobian = 3 * 2 * x;
density = D[cdf, t];
checks = {
  "variance density" -> TrueQ[FullSimplify[density == (1/2)/jacobian, -12 < t < 0]],
  "nonunit SD" -> TrueQ[(jacobian /. t -> -3/4) == 3],
  "missing SD detected" -> TrueQ[(density /. t -> -3/4) != (1/2)/(3 * 2)]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]
