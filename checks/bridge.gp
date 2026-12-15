F(t)=(t^2+5*t+13)*(t^4+7*t^3+20*t^2+19*t+1)^3;
{
for(i=1,4,
  my(j=[140608/3,-216,-13824,1536][i],g=F(x)-j*x,p=denominator(j)*g);
  my(A=polredbest(p,1), f=A[1], a=A[2]);
  if(f!=polredbest(p)||poldegree(f)!=14||!polisirreducible(g),error("wrong degree or reduction"));
  if(subst(g,x,a)!=0||charpoly(a,x)!=g,error("change of generator"));
  my(K=nfinit(f));
  if(#nfcertify(K),error("maximal order unverified"));
  print(i," reduced=",f,"   field disc=",factor(K.disc)~,"   generator and maximal order OK");
)
}
quit
