(* Revised manuscript: (1), (6), (7), (10)-(12), (16), Secs. 2.2 and 6, example A.
   Old equation labels in comments refer to 20a19a9. No imports.
   Evaluate the entire Module; the final key should be True. *)
Module[{x,y,t,z,j,k,c,r0,b,e,p,q,r,numeric,h,m,g0,g3,gp,gm,pr,ar,br,s,u,v,du,dv,dd,check,zh,eps},

 (* (1.14): x,y are the two energies; dx/dt=t/x, dy/dt=t/y. *)
 z=(2t+x-y)/(x+y);
 j=D[z,t]+t/x D[z,x]+t/y D[z,y];
 (* (3.5)-(3.6b): Rs=1. Each coordinate has variance p, covariance q.
    Condition on the first radius r; the second vector is normal with
    mean (q/p) r-vector and covariance (p^2-q^2)/p times the identity.
    Its Coulomb integral gives the Erf below. Split at the narrow scale. *)
 b[x_]:=(1-4 ArcTan[x]/Pi)/(1-x^2);
 e=1/100; p=1+e^2; q=1-e^2;
 numeric=NIntegrate[Sqrt[2/Pi]/(q Sqrt[p]) Exp[-r^2/(2p)] Erf[q r/Sqrt[2p (p^2-q^2)]],
   {r,0,e,10 e,15},WorkingPrecision->25,AccuracyGoal->14,
   Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 (* (2.15),(3.8): U=I-2|chi><chi|, phi=(4 Pi)^(-3/2) exp(-r^2/4).
    m=(integral chi)(integral chi phi), h=r_short in units of R=1. *)
 m=FullSimplify[(Pi h^2)^(-3/2) (2 Pi h^2)^(3/2) (4 Pi)^(-3/2) (Pi/(1/4+1/(2h^2)))^(3/2),h>0];
 (* Sec. 2.5: Hermitian conjugation vs. Dirac adjoint. *)
 g0=DiagonalMatrix[{1,1,-1,-1}];g3=KroneckerProduct[{{0,1},{-1,0}},PauliMatrix[3]];
 gp=(g0+g3)/Sqrt[2];gm=(g0-g3)/Sqrt[2];pr=gm.gp/2;
 (* (10): second derivative in the displacement direction; (16): quotient. *)
 dd=D[ar[t+s r/2] br[t-s r/2],{s,2}]/.s->0;
 check={Factor[j-(1-z^2)(x+y)/(2x y)]===0,
   Expand[dd-r^2/4 (ar''[t] br[t]-2ar'[t] br'[t]+ar[t] br''[t])]===0,
   Together[(D[(u+t du)/(v+t dv),t]/.t->0)-(du-(u/v)dv)/v]===0,
   (* 均匀方向平均：例 A 中 t 是方向余弦。 *)
   Integrate[(1+4 c k t+8 k^2 t^2)/2,{t,-1,1}]==1+8 k^2/3,
   (* 加号核反例：先验证变量代换，再检查积分的原函数与下限。 *)
   Together[((zh/v-zh)/(eps+zh/v-zh))/v/(1-v)-zh/v^2/(eps+zh/v-zh)]===0,
   Together[D[Log[1+(u-zh)/eps],u]-1/(eps+u-zh)]===0,
   (Log[1+(u-zh)/eps]/.u->zh)===0,
   (* At x=1 both parts vanish; evaluate the derivative ratio there. *)
   TrueQ[((D[1-4ArcTan[x]/Pi,x]/D[1-x^2,x])/.x->1)==1/Pi], Abs[numeric-b[e]]<10^-12,
   FullSimplify[D[ArcSin[(1-x^2)/(1+x^2)]+2 ArcTan[x],x]==0,0<x<1],
   Abs[(b[e]-1)/2+6316617191535664/10^18]<10^-15,
   Cancel[((1+k^2)^2-1)/k^2-(2+k^2)]===0,
   FullSimplify[m==(2h^2/(2+h^2))^(3/2),h>0],
   gp!=Sqrt[2] ConjugateTranspose[pr].pr,g0.gp==Sqrt[2] ConjugateTranspose[pr].pr};
 <|"Jacobian residual"->Factor[j-(1-z^2)(x+y)/(2x y)],
   "k^2 |f|^2 limit, a0=c/k"->Limit[4 c^2/(4-4 c k r0+c^2 (4+k^2 r0^2)),k->0,Assumptions->c>0],
   "Gaussian series"->Series[b[x],{x,0,3}],
   "B numerical, analytic, residual"->N[{numeric,b[e],numeric-b[e]},13],
   "lim (k Rs)^2 (Cexact-CKP), c=1"->N[(b[e]-1)/2,13],
   "squared amplitude absolute error"->Cancel[((1+k^2)^2-1)/k^2],
   "double integral of transformed kernel, h=0.1"->N[(1-2m)^2/.h->1/10,12],
   "gamma+ equals sqrt(2) Pdagger P"->(gp==Sqrt[2] ConjugateTranspose[pr].pr),
   "gamma0 gamma+ equals sqrt(2) Pdagger P"->(g0.gp==Sqrt[2] ConjugateTranspose[pr].pr),
   "checks"->check, "all listed checks pass"->AllTrue[check,TrueQ]|>
]
