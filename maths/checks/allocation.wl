(* Exact check of .split_variance(). Run with math -script allocation.wl. *)
alpha = {2, 3, 5, 4};
b = {x, y, z};
shares = {x, (1-x) y, (1-x) (1-y) z, (1-x) (1-y) (1-z)};
jac = Det[Outer[D, Most[shares], b]];
dirichlet = Gamma[Total[alpha]] Times @@ (shares^(alpha - 1)/Gamma[alpha]);
stick = Times @@ Table[With[{a = alpha[[j]], r = Total[Drop[alpha, j]], u = b[[j]]},
  u^(a-1) (1-u)^(r-1)/Beta[a, r]], {j, 3}];
results = {
  "sum of shares" -> TrueQ[Expand[Total[shares]] == 1],
  "normalized density" -> TrueQ[Expand[dirichlet jac - stick] === 0],
  "missing Jacobian detected" -> TrueQ[(dirichlet != stick) /. {x -> 1/2, y -> 1/3, z -> 1/5}]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
