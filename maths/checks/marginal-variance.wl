(* Run with math -script marginal-variance.wl.
   Average SD over two interacting factors and an additive third factor.
   Integrate a two-axis Gaussian random effect via its covariance matrix. *)
cell[i_, j_, k_] := base Exp[b i + c j + h i j + f k];
direct = Sum[cell[i, j, k], {i, 0, 1}, {j, 0, 1}, {k, 0, 2}]/12;
byGroup = base (1 + Exp[b] + Exp[c] + Exp[b + c + h])/4 (1 + Exp[f] + Exp[2 f])/3;
q = {u, v};
cov = {{a, r}, {r, d}};
dense = g direct^2 q.cov.q;
packed = g byGroup^2 (u^2 a + 2 u v r + v^2 d);
results = {
  "mean SD" -> TrueQ[Simplify[direct == byGroup]],
  "predictive variance" -> TrueQ[Simplify[dense == packed]],
  "missing covariance detected" -> TrueQ[Simplify[(dense - g byGroup^2 (u^2 a + v^2 d)) /. {g -> 1, u -> 1, v -> 1, r -> 1/4, base -> 1, b -> 0, c -> 0, h -> 0, f -> 0}] == 1/2]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
