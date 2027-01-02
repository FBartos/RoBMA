(* The free spacings of .nested_graph in R/nested-weights.R. *)
jacobian[spacing_, vars_] := Det[Table[D[x, y], {x, spacing}, {y, vars}]];
coarse = {a (1 - v), a v};
fine = Prepend[coarse, (1 - a) u];
(* The omitted first spacing is one minus the sum of the free spacings. *)
interior[x_List] := And @@ Thread[x > 0] && Total[x] < 1;
supportOK = Resolve[ForAll[{a, u, v},
  Implies[0 < a < 1 && 0 < u < 1 && 0 < v < 1,
    interior[coarse] && interior[fine]]], Reals];
jc = jacobian[coarse, {a, v}];
jf = jacobian[fine, {u, a, v}];
coarseOK = FullSimplify[2 a/Abs[jc] == 2!, 0 < a < 1];
fineOK = FullSimplify[6 a (1 - a)/Abs[jf] == 3!, 0 < a < 1];

(* Integrate the normalized joint density over the shared normal factor.
   Compare with Event::r1_logpdf at unequal SDs and opposite loadings. *)
sd = {2/3, 3/5, 1/2};
load = {1/4, -1/3, 2/5};
res = {r, s, t};
phi[x_] := Exp[-x^2/2]/Sqrt[2 Pi];
joint = phi[z] Times @@ MapThread[(phi[(#1 - #2 z)/#3]/#3) &, {res, load, sd}];
marginal = Integrate[joint, {z, -Infinity, Infinity}, Assumptions -> Element[res, Reals]];
denom = 1 + Total[(load/sd)^2];
center = Total[load res/sd^2]/denom;
quad = center^2 + Total[((res - center load)/sd)^2];
density = Exp[-quad/2]/((2 Pi)^(3/2) Sqrt[denom] Times @@ sd);
densityOK = FullSimplify[marginal == density, Element[res, Reals]];

(* Event::sampling_error. Compare the residual map to conditioning the
   joint Gaussian in precision form for noncommuting covariances. *)
known = {{4, 1}, {1, 3}};
inner = {{2, -1}, {-1, 5}};
gain = known . Inverse[known + inner];
left = IdentityMatrix[2] - gain;
cov = left . known . Transpose[left] + gain . inner . Transpose[gain];
conditional = Inverse[Inverse[known] + Inverse[inner]];
results = {"simplex support" -> supportOK,
  "coarse simplex" -> coarseOK, "fine simplex" -> fineOK,
  "factor density" -> densityOK, "error covariance" -> (cov == conditional),
  "error mean" -> (gain == conditional . Inverse[inner])};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
