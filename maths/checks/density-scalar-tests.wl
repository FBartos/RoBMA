(* Exact identities for density-chart.R, density-evaluate.R, density-scalar.R
   and scalar-evaluate.R. Run with math -script density-scalar-tests.wl. *)
zero[expr_] := TrueQ[Together[expr] === 0];

(* Restrict a correlated Gaussian likelihood and two Normal priors to a line. *)
prec = {{a, b}, {b, c}};
r = {r1, r2}; d = {d1, d2}; v = {v1, v2};
z = {z1, z2}; mu = {m1, m2}; prior = DiagonalMatrix[{p1, p2}];
logK[t_] := -((r - d t).prec.(r - d t) + (z + v t - mu).prior.(z + v t - mu))/2;
q = d.prec.d + v.prior.v;
g = d.prec.r + v.prior.(mu - z);
normal[t_] := -q (t - g/q)^2/2;

(* Compare a retained Normal intercept with the change in its log prior. *)
context = e - delta slope/scale;
shifted = delta slope e/scale - delta^2 (slope/scale)^2/2;

(* Both paired variance forms use this identity, with arbitrary covariance. *)
cov = {{vp, cross}, {cross, vn}};
variance[w_] := w.cov.w;
pool = variance[{1/2, 1/2}];

(* A Beta(1/2,2) share has CDF (3 sqrt(u) - u^(3/2))/2.
   Differentiate the transformed CDF, including the endpoint limit. *)
cdf[u_] := (3 Sqrt[u] - u^(3/2))/2;
positive = 0 < y < total;
sdDensity = FullSimplify[D[cdf[(y/total)^2], y], positive];
varDensity = D[cdf[y/total], y];
sdJac = 3 (1 - (y/total)^2)/(2 total);
varJac = 3 (1 - y/total)/(4 total Sqrt[y/total]);

(* Independent U uniform and V,T with densities 2v and 3t^2 on (0,1).
   Integrate P(T^2 U V <= y) by splitting at t=sqrt(y) and v=y/t^2. *)
inner = Integrate[2 v0, {v0, 0, y/t^2}] +
        Integrate[2 v0 y/(t^2 v0), {v0, y/t^2, 1}];
productCDF = Integrate[3 t^2, {t, 0, Sqrt[y]}] +
             Integrate[3 t^2 inner, {t, Sqrt[y], 1}, Assumptions -> 0 < y < 1];
endpoint = Limit[productCDF/y, y -> 0, Direction -> "FromAbove"];
inverseProduct = Integrate[2 v0/v0, {v0, 0, 1}] Integrate[3 t^2/t^2, {t, 0, 1}];

results = {
  "Gaussian square" -> zero[logK[t] - logK[0] - normal[t] + normal[0]],
  "retained context" -> zero[-(context^2 - e^2)/2 - shifted],
  "paired variance" -> zero[variance[{1, -1}] - (2 vp + 2 vn - 4 pool)],
  "SD Jacobian" -> zero[sdDensity - sdJac],
  "variance Jacobian" -> TrueQ[FullSimplify[varDensity == varJac, positive]],
  "variance root limit" -> zero[Limit[(k Sqrt[y]/total)/(2 total Sqrt[y]), y -> 0] - k/(2 total^2)],
  "nested endpoint" -> zero[endpoint - inverseProduct],
  "missing paired covariance detected" -> !zero[variance[{1, -1}] - (vp + vn)]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
