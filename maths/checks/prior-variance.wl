(* Inverse Jacobians for a two-axis covariance, and constants for allocation. *)
$MaxExtraPrecision = 100;
zero[expr_] := TrueQ[Together[expr] === 0];
disc = 1 - t^2 (1 - y^2);
rho[sign_] := -t (1 - y^2) + sign y Sqrt[disc];
jac[sign_] := (t y + sign Sqrt[disc])^2/Sqrt[disc];
(* Substitute the proposed roots into the squared covariance identity.
   The original signs and support are checked against dense matrices in R. *)
branch[sign_] := With[{r = rho[sign]},
  zero[(r + t)^2 - y^2 (1 + 2 r t + t^2)] &&
  zero[D[r, y] - sign jac[sign]]];
q = (y Sqrt[(1 - r^2)/(1 - y^2)] - r)/c;
u = 1/(1 + q^2);
inverse = 2 q u^2 Sqrt[(1 - r^2)/(1 - y^2)]/(c (1 - y^2));

(* At fixed projected variance x, |correlation| <= 1 gives the share interval. *)
delta = a^2 - b^2;
cross = 2 a b;
support = (x - b^2 - delta v)^2 - cross^2 v (1 - v) -
          ((v - b^2 - delta x)^2 - cross^2 x (1 - x));
unitRow = PolynomialReduce[support, {a^2 + b^2 - 1}, {a, b}][[2]];

(* Two independent uniform fractions. Integrate first over the second
   fraction at fixed root k and differentiate the resulting probability. *)
cdf = (x/k)^2 + Integrate[x^2/(k^2 v), {v, (x/k)^2, 1}, Assumptions -> 0 < x < k];
alloc = -2 x Log[(x/k)^2]/k^2;

(* Upper endpoint H = 2. T has density 1/(2 sqrt(2-t)) on (1,2).
   U ~ Beta(1,1/2). At y = H - e use t = H - e z in f_T(t) f_(Y|T)(y). *)
root = 2 - e z;
joint = e/(2 Sqrt[2 - root]) (2 - e)/(root^2 Sqrt[1 - ((2 - e)/root)^2]);
leading = Limit[joint, e -> 0, Direction -> "FromAbove", Assumptions -> 0 < z < 1];
endpoint = Integrate[leading, {z, 0, 1}];
codeLimit = 1/2 (2/2)^(1/2) Gamma[3/2]/Gamma[1] Gamma[1/2]/Gamma[1];

checks = {
  "increasing correlation root" -> branch[1],
  "decreasing correlation root" -> branch[-1],
  "inverse share derivative" -> zero[D[u, y] + inverse],
  "projected variance support" -> zero[unitRow],
  "two uniform fractions" -> TrueQ[FullSimplify[D[cdf, x] == alloc, 0 < x < k]],
  "upper density constant" -> TrueQ[FullSimplify[endpoint == codeLimit]]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]
