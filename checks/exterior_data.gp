\\ All roots in each residue field, including roots from proper subfields.
\\ Output [label, factor, kind, h, residue, log(t)]. For kind=0 output
\\ the residue degree in place of h and the CRT basis in place of residue.
A(X)=X^2+5*X+13;
B(X)=X^4+7*X^3+20*X^2+19*X+1;
F=A(x)*B(x)^3;
coeffs(t)=Vec(Vecrev(liftall(lift(t)),fd));
red(t)=lift(Mod(1,7)*coeffs(t));
liftff(z)=subst(lift(z.pol),variable(z.pol),w)+0*w;
value(p,t)=subst(p,x,t);
\\ The correction is already divisible by 7. The inverse modulo 7 suffices.
newton(p,t)={my(v=t-value(p,t)*value(deriv(p,x),t)^(7^fd-2));if(value(p,v)!=0,error("lift failed"));v};
ulog(t)={my(v=coeffs(t^(7^fd-1)-1));if(v%7!=0*v,error("nonunit"));lift(Mod(1,7)*(v/7))};
{
 if(Mod(1,7)*A(x)!=Mod(1,7)*(x-4)*(x-5) || !polisirreducible(Mod(1,7)*B(x)),error("j=0"));
 for(lab=1,4,
  my(j=[2,1,1,3][lab],p=F-j*x,fac=factor(Mod(1,7)*p));
  if(vecmax(fac[,2])!=1,error("multiple root"));
  for(i=1,matsize(fac)[1],
   my(fi=subst(fac[i,1],x,y),g=ffgen(fi,'g));
   fd=poldegree(fi);w=Mod(y,Mod(1,49)*lift(fi));
   print([lab,i,0,fd,vector(14,k,red(w^(k-1))),[]]);
   my(roots=polrootsmod(p,g));
   if(#roots!=sum(k=1,matsize(fac)[1],my(d=poldegree(fac[k,1]));if(fd%d,0,d)),error("simple root count"));
   for(h=0,6,
    for(k=1,#roots,
     my(t=newton(p-7*h*x,liftff(roots[k])));
     print([lab,i,1,h,red(t),ulog(t)])
    )
   );
   if(lab==1 || lab==4,
    my(quartic=polrootsmod(B(x),g));
    if(#quartic!=if(fd%4,0,4),error("quartic root count"));
    for(h=0,6,
     for(a=4,5,
      my(t=newton(A(x),Mod(a,49)+0*w));
      print([lab,i,2,h,red(t),ulog(t)])
     );
     for(k=1,#quartic,
      my(z=quartic[k],b=newton(B(x),liftff(z)),rhs=h*z/A(z),vs=polrootsmod(x^3-rhs,g));
      if(#vs!=if(h==0,1,if(rhs^((7^fd-1)/3)==1,3,0)),error("cube root count"));
      for(l=1,#vs,
       my(t=b+7*liftff(vs[l])*value(deriv(B(x),x),b)^(7^fd-2));
       if(vs[l]^3!=rhs || value(B(x),t)!=7*liftff(vs[l]),error("cubic lift"));
       print([lab,i,2,h,red(t),ulog(t)])
      )
     )
    )
   )
  )
 )
}
quit
