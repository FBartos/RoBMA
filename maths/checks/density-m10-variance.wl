(* For rho ~ Beta(2,3) truncated to [1/10,9/10], differentiate the
   probability of B^2 (1-rho) <= v. The SD and variance densities
   coincide at SD = 1/2, so evaluate at SD = 2/5 instead. *)
root = 4/5;
at = (2/5)^2;
pdf[r_] := 12 r (1 - r)^2;
mass = Integrate[pdf[r], {r, 1/10, 9/10}];
cdf = Integrate[pdf[r], {r, 1 - v/root^2, 9/10}]/mass;
reference = D[cdf, v] /. v -> at;
sdDensity = 2 Sqrt[at] pdf[1 - at/root^2]/(root^2 mass);
varianceDensity = sdDensity/(2 Sqrt[at]);

(* A root with density k t near zero has this local CDF after squaring
   and scaling. Its right derivative follows from the probability alone. *)
rootCDF = Integrate[k t, {t, 0, Sqrt[v]/s}];
rightLimit = Limit[rootCDF/v, v -> 0, Direction -> "FromAbove"];

results = {
  "variance from share CDF" -> TrueQ[varianceDensity == reference],
  "missing inverse derivative detected" -> TrueQ[sdDensity != reference],
  "variance from root CDF" -> TrueQ[rightLimit == k/(2 s^2)]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
