(* Labelled children of .split_variance() for concentrations {2,3,5}.
   Integrate the normalized simplex density with each child fixed at x. *)
joint[a_, b_, c_] := 9! a b^2 c^4/(1! 2! 4!);
marginals = Integrate[{
    joint[x, y, 1-x-y], joint[y, x, 1-x-y], joint[y, 1-x-y, x]},
    {y, 0, 1-x}];
beta[a_, b_] := x^(a-1) (1-x)^(b-1)/Beta[a, b];
matches[shapes_] := Expand[marginals - MapThread[beta, {{2, 3, 5}, shapes}]] === {0, 0, 0};

(* Unequal shares make a permutation observable at a single exact draw. *)
shares = {u, (1-u) v, (1-u) (1-v)};
ordered[w_] := (w /. {u -> 1/5, v -> 3/8}) === {1/5, 3/10, 1/2};
results = {
  "label order" -> ordered[shares],
  "beta marginals" -> matches[{8, 7, 5}],
  "swapped children detected" -> !ordered[shares[[{2, 1, 3}]]],
  "wrong marginal detected" -> !matches[{9, 7, 5}]
};
Print[Column[results]];
Exit[If[AllTrue[Values[results], TrueQ], 0, 1]]
