(* Exact checks of src/jeffreys.h. Run with math -script jeffreys.wl. *)
$MaxExtraPrecision = 100;
zero[x_] := TrueQ[Together[x] === 0];
v = {v1, v2};
l = {l1, l2};
within = {h1, h2};
random = DiagonalMatrix[within] + Outer[Times, l, l];
m = DiagonalMatrix[v] + random;
trace = Tr[MatrixPower[Inverse[m].random, 2]];
d = v + within;
w = within/d;
uz = l^2 v/d^2;
den = 1 + Total[l^2/d];
cluster = w.w + 2 w.uz/den + (Total[uz]/den)^2;

(* Compare with the expected negative second derivative of the log likelihood.
   Evaluate exact Gaussian second moments after differentiating. *)
s = {{2, 1}, {1, 3}};
cov = {{3, -1}, {-1, 2}} + t^2 s;
e = {x, y};
ll = -Log[2 Pi] - Log[Det[cov]]/2 - e.Inverse[cov].e/2;
info = Expand[-D[ll, {t, 2}]] /. {x^2 -> cov[[1, 1]], x y -> cov[[1, 2]], y^2 -> cov[[2, 2]]};
h2 = Tr[MatrixPower[Inverse[cov].(t^2 s), 2]]/2;

(* A generic lower triangular Cholesky factor and a symmetric covariance. *)
lower = {{a, 0}, {b, c}};
white = Inverse[lower].random.Transpose[Inverse[lower]];
dense = Tr[MatrixPower[Inverse[lower.Transpose[lower]].random, 2]];
results = {
  "cluster" -> zero[cluster - trace],
  "symmetric solve" -> zero[Total[Flatten[white]^2] - dense],
  "conditional information" -> zero[info/(2 2) - h2/t^2],
  "tail constant" -> TrueQ[Limit[h2, t -> Infinity] == 1],
  "missing cross term detected" -> !zero[cluster - 2 w.uz/den - trace]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
