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

(* Normalizing the powered sampling law at a fixed residual.
   The first two moments are with respect to the latent deviation. *)
logKernel = -x^2/(2 h) - w (y - x)^2/(2 v) - Log[2 Pi h]/2 - w Log[2 Pi v]/2;
normalizer = Integrate[Exp[-b x^2 + c x + f], {x, -Infinity, Infinity},
  Assumptions -> b > 0 && Element[{c, f}, Reals]];
(* Derivatives in the linear coefficient give the mean and variance. *)
coeff = CoefficientList[Expand[logKernel], x];
rules = {b -> -coeff[[3]], c -> coeff[[2]], f -> coeff[[1]]};
average = D[Log[normalizer], c] /. rules;
variance = D[Log[normalizer], {c, 2}] /. rules;
a = h/(h + v/w);
(* A powered normal is a constant times a normal with variance v/w.
   Convolution adds h. Log derivatives alone lose the constant. *)
mass = (2 Pi v)^((1 - w)/2)/Sqrt[w];
marginal = mass Exp[-y^2/(2 (h + v/w))]/Sqrt[2 Pi (h + v/w)];
zero[expr_] := And @@ (TrueQ[Cancel[Together[#]] === 0] & /@ Flatten[{expr}]);
checks = {
  TrueQ[FullSimplify[(normalizer /. rules) == marginal,
    Assumptions -> h > 0 && v > 0 && w > 0 && Element[y, Reals]]],
  zero[gain . r - shift],
  zero[post - cov],
  zero[post - innovation],
  zero[average - a y],
  zero[variance - a v/w]
};
Print[checks];
Exit[If[TrueQ[And @@ checks], 0, 1]];
