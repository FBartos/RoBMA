(* Two estimates with a shared sampling error. Compare the joint
   normal conditional with the scalar solve and innovation factors. *)
g = {g1, g2};
d = {d1, d2};
l = {l1, l2};
r = {r1, r2};
latent = DiagonalMatrix[g];
noise = DiagonalMatrix[d] + Outer[Times, l, l];
gain = latent . Inverse[latent + noise];
post = latent - gain . latent;
m = d + g;
q = 1 + (l/m) . l;
center = (l/m) . r/q;
k = g/m;
shift = k (r - l center);
cov = DiagonalMatrix[k d] + Outer[Times, k l, k l]/q;
complement = IdentityMatrix[2] - gain;
innovation = complement . latent . Transpose[complement] + gain . noise . Transpose[gain];

(* Normalizing the sampling law of one repetition at a fixed residual.
   The first two moments are with respect to the latent deviation. *)
logKernel = -x^2/(2 h) - (y - x)^2/(2 v) - Log[2 Pi h]/2 - Log[2 Pi v]/2;
normalizer = Integrate[Exp[-b x^2 + c x + f], {x, -Infinity, Infinity},
  Assumptions -> b > 0 && Element[{c, f}, Reals]];
(* Derivatives in the linear coefficient give the mean and variance. *)
coeff = CoefficientList[Expand[logKernel], x];
rules = {b -> -coeff[[3]], c -> coeff[[2]], f -> coeff[[1]]};
average = D[Log[normalizer], c] /. rules;
variance = D[Log[normalizer], {c, 2}] /. rules;
a = h/(h + v);
(* Convolution adds h. Log derivatives alone lose the constant. *)
marginal = Exp[-y^2/(2 (h + v))]/Sqrt[2 Pi (h + v)];
(* Weights w repeat each estimate with its own deviation, so its integrated
   normal density is powered. Two estimates share the cluster effect z. *)
clusterKernel = -z^2/2 - w1 (r1 - b1 z)^2/(2 (h1 + v1)) - w2 (r2 - b2 z)^2/(2 (h2 + v2));
q = 1 + w1 b1^2/(h1 + v1) + w2 b2^2/(h2 + v2);
centre = (w1 b1 r1/(h1 + v1) + w2 b2 r2/(h2 + v2))/q;
zero[expr_] := And @@ (TrueQ[Cancel[Together[#]] === 0] & /@ Flatten[{expr}]);
checks = {
  TrueQ[FullSimplify[(normalizer /. rules) == marginal,
    Assumptions -> h > 0 && v > 0 && Element[y, Reals]]],
  zero[gain . r - shift],
  zero[post - cov],
  zero[post - innovation],
  zero[average - a y],
  zero[variance - a v],
  zero[-D[clusterKernel, {z, 2}] - q],
  zero[(D[clusterKernel, z] /. z -> 0)/q - centre]
};
Print[checks];
Exit[If[TrueQ[And @@ checks], 0, 1]];
