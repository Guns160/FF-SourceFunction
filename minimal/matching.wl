(* matching.md and examples F-H. Algebra/model checks only, not QCD input. *)
Module[{a,b,m,n,e,w,h,t,r,u,x,p,q,k,s,aa,bb,v,cm,op,wgt,prop,vertex,id,
        state,mode,g,j,ft,q2,logInt,zero,checks,ell,c,extra,bs,nr,eta},
  zero[y_] := And @@ (TrueQ[Together[#] == 0] & /@ Flatten[{y}]);
  cm = (a t+b r)/(a+b);
  mode = Exp[I m t] (w g[t]+I g'[t]);
  op = {{1,I},{-I,1}}; state = {g[t],h[t]};
  j = D[state,t]+I op.state;
  prop = I^2/(((e+q)^2-w^2)((e-q)^2-w^2));
  aa = I Residue[prop,{q,e-w}]; bb = I Residue[prop,{q,-e-w}];
  wgt = DiagonalMatrix[{1/2,1/3}];
  vertex = {{2,1+I},{1-I,-3}}; id = IdentityMatrix[2];
  v = DiagonalMatrix[{(2+I)/3,(-2+I)/4}];
  ft = -I s Sqrt[x]/(x-I s)^2;
  q2 = ((1+k/e)p^2+(1-k/e)k^2)/4;
  logInt = 4 Pi/(1+k/e) Log[1+(1+k/e)p^2/((1-k/e)k^2)];
  ell = (1+a t)(2/3+c t)/(2(1/3-c t));
  extra = {{1,0},{0,1}} - (I wgt.(-I vertex).wgt).v;
  nr = Inverse[extra].(I wgt.(-I vertex).wgt)/5;
  bs = Inverse[id-(-I vertex).(I wgt.wgt.v)].(-I vertex);
  checks = <|
    "external state normalization" -> zero[FullSimplify[
      Sqrt[m n/(a b)] Sqrt[a b/(m n)]-1, m>0&&n>0&&a>0&&b>0]],
    "gluon weight vs resonant amplitude and yield" -> zero[{
      Limit[(1-(1+k^2)^(-1/4))/k^2,k->0]-1/4,
      Limit[((1+k^2)^(-1/2)-1)/k^2,k->0]+1/2}],
    "spectral gap estimate" -> TrueQ[FullSimplify[
      Abs[1/(x-u)-1/x]<=2u/b^2 && Abs[1/(x-u)]<=2/b,
      Element[x,Reals] && Abs[x]>=b>0 && 0<=u<b/2]],
    "same out, different threshold" -> zero[{
      Integrate[Exp[I e x](D[x(1-x),x]+I e x(1-x)),{x,0,1},Assumptions->e>0],
      Integrate[D[x(1-x),x]+I e x(1-x),{x,0,1}]-I e/6}],
    "finite-range potential bound" -> zero[Integrate[4 Pi r^2/x,{r,0,x}]+
      Integrate[4 Pi r,{r,x,b}]-2 Pi (b^2-x^2/3)],
    "exponential injection" -> zero[{
      FullSimplify[Integrate[Exp[-t/b] Exp[I x t]/b,{t,0,Infinity},
        Assumptions->x>0&&b>0]-1/(1-I x b)],
      ComplexExpand[Abs[1/(1-I x b)-1]^2]-(x b)^2/(1+(x b)^2)}],
    "phase, either ordering" -> zero[{
      (a+b) cm+(b-n)(t-r)-m t-n r-(a+b-m-n)t,
      (a+b) cm+(a-m)(r-t)-m t-n r-(a+b-m-n)r}],
    "one-leg equation" -> zero[Expand[D[mode,t]+I(w-m)mode-
      I Exp[I m t](g''[t]+w^2 g[t])]],
    "driven equation, eigenbra" -> zero[Expand[
      D[Exp[2I t] {1,I}.state,t]-Exp[2I t] {1,I}.j]],
    "F: both poles" -> zero[aa+bb-I/(4 w (e^2-w^2))],
    "F: negative pole matters" -> !zero[bb],
    "F: weighted equation, noncommuting test" -> zero[
      wgt.Inverse[id-vertex.wgt.wgt.v]-Inverse[id-wgt.vertex.wgt.v].wgt],
    "G: time transform" -> zero[FullSimplify[Integrate[
      Sqrt[x](1-x t) Exp[(-x+I s)t],{t,0,Infinity},Assumptions->x>0&&s>0]-ft,x>0&&s>0]],
    "G: time L2" -> zero[Integrate[x(1-x t)^2 Exp[-2 x t],
      {t,0,Infinity},Assumptions->x>0]-1/4],
    "G: spectator integral" -> zero[{
      FullSimplify[Abs[ft]^2,x>0&&s>0]-D[x^2/(2(x^2+s^2)),x],
      (x^2/(2(x^2+s^2))/.x->0), (x^2/(2(x^2+s^2))/.x->s)-1/4}],
    "H: on-shell invariant" -> zero[(e (e+(p^2-k^2)/(2e))-
      k(k^2-p^2)/(2e)-(e^2-k^2))/2-q2],
    "H: radial overlap" -> zero[ExpToTrig[Sin[u]/u+I Exp[I u]/u-I Cos[u]/u]],
    "H: transverse integral" -> zero[{D[logInt,p]-2 Pi p/q2,logInt/.p->0}],
    "F: T and production matching" -> zero[{nr-I wgt.bs.wgt/5,
      wgt.(id+bs.(I wgt.wgt.v))-(id+nr.(5 v)).wgt}],
    "H: detuned" -> zero[D[4 Pi/(1+k/e) Log[1+(1+k/e)p^2/
      ((1-k/e)k^2+4 eta^2)],p]-2 Pi p/(q2+eta^2)],
    "H: cone and z window" -> TrueQ[Reduce[ForAll[{a,c,t},Implies[
      1/2<a<=1&&-1/20<c<1/20&&0<t<1/4,t/5<ell-1<2t]],Reals]]
  |>;
  If[And @@ Values[checks],{"passed",Length[checks]},Select[checks,Not]]
]
