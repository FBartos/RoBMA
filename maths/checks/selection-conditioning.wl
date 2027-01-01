(* The error, effect and projected context are Gaussian before publication.
   Test the change of conditioning measure, including the z-scale Jacobian. *)
positive = a > 0 && b > 0 && se > 0 && Element[{m, z, t}, Reals];
normal[x_, v_] := Exp[-x^2/(2 v)]/Sqrt[2 Pi v];
zero[x_] := TrueQ[FullSimplify[x == 0, positive]];
delta = se z - m;
joint = se normal[t, a] normal[delta - t, b];
given = a delta/(a + b);
scale2 = a b/(a + b);
projected = se normal[delta, a + b] normal[t - given, scale2];

(* First two unnormalized moments of the upper step by direct integration. *)
stepMoments = Table[Integrate[x^j normal[x, 1], {x, h, Infinity},
    Assumptions -> Element[h, Reals]], {j, 0, 2}];
tail = Erfc[h/Sqrt[2]]/2;

(* Regression of sampling errors on a correlated two-row sum.
   Compare the simulation residual with the conditional density obtained
   by adding the error and effect precision matrices. *)
v = {{4, 1}, {1, 3}};
g = {{2, -1}, {-1, 5}}/2;
gain = v . Inverse[v + g];
comp = IdentityMatrix[2] - gain;
conditional = Inverse[Inverse[v] + Inverse[g]];
results = {
  "z normalization" -> zero[Integrate[projected, {z, -Infinity, Infinity},
      Assumptions -> positive] - normal[t, a]],
  "Gaussian convolution" -> zero[Integrate[joint, {t, -Infinity, Infinity},
      Assumptions -> positive] - se normal[delta, a + b]],
  "joint and conditional densities" -> zero[joint - projected],
  "whitened cluster error" -> With[{f = (b/a)/(1 + b/a)},
      zero[scale2 - a f] && zero[given - (1 - f) delta]],
  "step mass and moments" -> TrueQ[FullSimplify[
      stepMoments == {tail, normal[h, 1], tail + h normal[h, 1]}, Element[h, Reals]]],
  "error mean coefficients" -> (gain === conditional . Inverse[g]),
  "error residual covariance" -> (comp . v . Transpose[comp] +
      gain . g . Transpose[gain] === conditional)
};
Print[results];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
