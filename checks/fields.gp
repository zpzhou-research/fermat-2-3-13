\\ Exact field data. Class-group certificates are run separately.
F(t)=(t^2+5*t+13)*(t^4+7*t^3+20*t^2+19*t+1)^3;
{
 for(i=1,4,
  my(j=[140608/3,-216,-13824,1536][i],pol=F(x)-j*x);
  if(lift(Mod(j,83))!=[2,33,37,42][i] || !polisirreducible(Mod(1,83)*pol),error("irreducibility at 83"));
  if(lift(Mod(j,7))!=[2,1,1,3][i],error("wrong fiber"));
  my(K=nfinit(polredbest(denominator(j)*pol)));
  if(K.sign!=[2,6],error("signature"));
  my(decs=apply(q->vecsort(Vec(apply(P->[P.e,P.f],idealprimedec(K,q)))),[2,3,7,13]));
  for(k=1,2,if(vecmax(apply(v->v[2],decs[k]))>2,error("bad residue degree")));
  if(decs[3]!=[[[1,1],[1,1],[1,12]],[[1,14]],[[1,14]],[[1,1],[1,1],[1,4],[1,4],[1,4]]][i],error("decomposition at 7"));
  if(decs[4]!=if(i==2,[[14,1]],[[1,1],[13,1]]),error("decomposition at 13"));
  print(i," signature ",K.sign," (e,f) at 2,3,7,13 ",decs)
 )
}
quit
