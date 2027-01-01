(* Exact identities for the ordered density integrals. *)
check[name_, value_] := If[TrueQ[value], Print["PASS ", name],
  Print["FAIL ", name, "  ", value]; Exit[1]];

(* Densities of the two independent beta coordinates, with T fixed.
   Test the nonzero numerator by eliminating V and changing U to x.
   The two signs exchange the shapes of the positive and negative groups. *)
beta[u_, a_, b_] := u^(a-1) (1-u)^(b-1)/Beta[a,b];
mixed[sgn_] := Module[{a=3,b=2,c=4,p=2,n=3,t=5/2,h,m,u,v,k,j,r,s,physical,warped},
  h = p+n;
  {k,j,r,s} = If[sgn == 1, {b,a,p,n}, {a,b,n,p}];
  m = z/r;
  u = m+(1-m) x;
  v = (n u+sgn z)/(h u);
  physical = beta[u,a+b,c] beta[v,a,b] D[u,x]/(t u h);
  warped = beta[x,k,c] Beta[k,c] (1-m)^(c+k-1) (r/h)^(k-1) ((s u+z)/h)^(j-1) /
    (Beta[a+b,c] Beta[a,b] t h);
  Together[physical-warped] == 0];
check["positive residual", mixed[1]];
check["negative residual", mixed[-1]];

(* Moving total on either side of zero. *)
check["total and share Jacobian",
  FullSimplify[Abs[D[(y/t-c0)/h,y]] == 1/(Abs[t] h),
    Assumptions -> h>0 && Element[t, Reals] && t != 0]];
check["inverse share constant",
  FullSimplify[Integrate[beta[u,a,b]/u,{u,0,1},Assumptions -> a>1 && b>0] ==
    (a+b-1)/(a-1), Assumptions -> a>1 && b>0]];

(* A product corner with q=p=1/2, distances 2 x and 3 u. *)
corner = Integrate[x^(-1/2) ((d-2 x)/3)^(-1/2)/3,{x,0,d/2},Assumptions -> d>0];
check["corner convolution", FullSimplify[corner == Beta[1/2,1/2]/Sqrt[6], d>0]];

(* Gaussian likelihood on a uniform share and on an unbounded total line. *)
assume = a>0 && Element[b,Reals];
cdf[z_] := (1+Erf[z/Sqrt[2]])/2;
mass = cdf[(1-b/a) Sqrt[a]]-cdf[-b/Sqrt[a]];
whole = Sqrt[2 Pi/a] Exp[b^2/(2 a)];
check["uniform share", FullSimplify[
  Integrate[Exp[b u-a u^2/2],{u,0,1},Assumptions -> assume] == whole mass, assume]];
check["Gaussian line", FullSimplify[
  Integrate[Exp[b w-a w^2/2],{w,-Infinity,Infinity},Assumptions -> assume] == whole, assume]];
Exit[0];
