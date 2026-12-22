(* Supplemental numerical cross-check for Eq. (12a), Rs=1, c=1.
   Returns {u, u^2 (C0-CKP)/eta for eta = u^4, u^2, u}; each tends to -2/Pi.
   No threshold expansion is used in the integrals. Finite quadrature windows
   and convergence checks are numerical diagnostics, not proof of the limit. *)
Module[{u, e, t, r, c = 1, lambda, both, rows},
 lambda = 1/(-1/c + I);
 both[u_?NumericQ, e_?NumericQ] := Module[{p=1+e^2, q=1-e^2, sc, mix},
   (* Spherical pair: integrate the relative angle and the sum of the two
      radii; t = |x-y|/e for radii x,y. Tail decays on a Gaussian scale. *)
   sc=NIntegrate[Cos[u e t] (Exp[-t^2/8] Erfc[e t/Sqrt[8]]-
       e Exp[-(e t)^2/8] Erfc[t/Sqrt[8]])/(Sqrt[2 Pi] q),
       {t,0,40},WorkingPrecision->50,AccuracyGoal->34,
       Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
   (* Mixed pair: condition the plane coordinate on the spherical one,
      then average over its direction. The diagonal uses v=w=1. *)
   mix[v_,w_]:=NIntegrate[Sqrt[2/Pi] r/v^(3/2)
       Exp[-r^2/(2v)-u^2(v-w^2/v)/2-I u r] Sinc[u w r/v],
       {r,0,20},WorkingPrecision->50,AccuracyGoal->34,
       Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
   u^2 (Exp[-2e^2 u^2]-1)+2u Re[lambda (mix[p,q]-mix[1,1])]+Abs[lambda]^2 (sc-1)];
 rows=Table[{u,both[u,u^4]/u^4,both[u,u^2]/u^2,both[u,u]/u},
       {u,{1/10,1/100,1/1000}}];
 <|"samples"->N[rows,10],"target"->N[-2/Pi,10],
   "last row within 0.0006"->(Max[Abs[Rest[Last[rows]]+2/Pi]]<6/10000)|>
]
