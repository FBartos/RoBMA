(* Run with math -script maths/checks/sampling-graph.wl. All identities use exact inputs. *)
ClearAll["Global`*"];
zero[x_] := TrueQ[And @@ (Together[#] === 0 & /@ Flatten[{x}])];
check[name_, value_] := (Print[name, "  ", value]; TrueQ[value]);

(* Integrate a held-out powered Gaussian against the retained N(m,1/q).
   Compare the normalizing constant and exponent separately. *)
assume = v > 0 && w > 0 && q > 0 && Element[{r, b, m}, Reals];
quad = Expand[q (z - m)^2 + w (r - b z)^2/v];
curvature = Coefficient[quad, z, 2];
mode = -Coefficient[quad, z, 1]/(2 curvature);
area = Integrate[Exp[-a z^2/2], {z, -Infinity, Infinity}, Assumptions -> a > 0];
normalizer = Sqrt[q/(2 Pi)] (2 Pi v)^(-w/2) (area /. a -> curvature);
variance = v/w + b^2/q;
offset = (2 Pi v)^((1-w)/2)/Sqrt[w];
scoreConstant = offset/Sqrt[2 Pi variance];
scoreExponent = (r - b m)^2/variance;

(* The beta midpoint density includes dp/dx. Differentiate its log,
   then add the two binomial arm scores in the shared (x,z) coordinates. *)
prob[t_] := 1/(1 + Exp[-t]);
p = prob[x];
logPrior = (a-1) Log[p] + (b-1) Log[1-p] + Log[D[p,x]] - Log[Beta[a,b]];
eta = {x+(mu+s z)/2, x-(mu+s z)/2};
counts = {y1,y2}; totals = {n1,n2};
logPair = logPrior - z^2/2 + w Sum[counts[[i]] eta[[i]] -
   totals[[i]] Log[1+Exp[eta[[i]]]], {i,2}];
design = {{1,s/2},{1,-s/2}};
probs = prob /@ eta;
grad = {a (1-p)-b p,-z} + w Transpose[design].(counts-totals probs);
hessian = DiagonalMatrix[{(a+b) p (1-p),1}] +
  w Transpose[design].DiagonalMatrix[totals probs (1-probs)].design;
tri = {{rx,cross},{0,rz}};
shift = {(tx-cross tz/rz)/rx,tz/rz};

(* Three Dirichlet masses, shapes 2,3,4. The absolute Jacobian is
   positive for 0 < u,v < 1 and this ordering of the first two masses. *)
mass = {1-u,u (1-v),u v};
jac = Det[D[Take[mass,2],{{u,v}}]];
joint = 8!/(1! 2! 3!) mass[[1]] mass[[2]]^2 mass[[3]]^3 jac;
ratios = u^6 (1-u)/Beta[7,2] v^3 (1-v)^2/Beta[4,3];
results = {
  check["powered normal constant", FullSimplify[normalizer == scoreConstant, assume]],
  check["powered normal exponent", zero[quad - curvature (z-mode)^2 - scoreExponent]],
  check["pair gradient", zero[D[logPair,{{x,z}}]-grad]],
  check["pair curvature", zero[D[logPair,{{x,z},2}]+hessian]],
  check["quadrature map", zero[tri.shift-{tx,tz}]],
  check["quadrature Jacobian", zero[Det[D[shift,{{tx,tz}}]]-1/(rx rz)]],
  check["Dirichlet ratio density", zero[joint-ratios]]
};
Exit[If[And @@ results, 0, 1]]
