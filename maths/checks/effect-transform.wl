(* Run with math -script effect-transform.wl. Use d as the independent
   variable to check the four rates in .effect_transform(). *)
r = d/Sqrt[4 + d^2];
ell = Pi d/Sqrt[3];
z = ArcTanh[r];
units = {d, r, z, ell};
rates = {2 Cosh[z], Sech[z]^2, 1, 2 Pi Cosh[z]/Sqrt[3]};
same[a_, b_] := TrueQ[FullSimplify[a == b, Element[d, Reals]]];
results = {
  "values" -> same[units, {2 Sinh[z], Tanh[z], z, 2 Pi Sinh[z]/Sqrt[3]}],
  "forward Jacobians" -> same[D[units, d], rates D[z, d]],
  "odds ratio from correlation" -> same[D[Exp[ell], d]/D[r, d], Exp[ell] rates[[4]]/rates[[2]]],
  "omitted exponential detected" -> !same[D[Exp[ell], d]/D[r, d], rates[[4]]/rates[[2]]]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
