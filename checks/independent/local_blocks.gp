\\ Mixed cases of Computation 2.9. Emit one block per completion.
\\ The Python script combines these blocks using the same digit at every place.
F(t) = (t^2+5*t+13)*(t^4+7*t^3+20*t^2+19*t+1)^3;
quart(t) = t^4+7*t^3+20*t^2+19*t+1;
need(b, s) = if(!b, error(s));
unpackval(row, t) = sum(k = 2, #row, row[k]*t^(k-2))/row[1];
coeffs(t) = Vecrev(liftall(lift(t)), fd);
asff(t, d) = {
  my(v = coeffs(t));
  need(v%d == 0*v,"coefficient divisibility");
  sum(k = 1, fd, (v[k]/d)*ffel^(k-1))
};
up(z) = subst(lift(z.pol), variable(z.pol), aRoot)+0*aRoot;
asvec(t) = lift(Mod(1, 7)*coeffs(t));
unitlog(t) = asvec(up(asff(t^(7^fd-1)-1, 7)));
linroots(p) = {my(m = factormod(p, ffel));select(z->poldegree(z) == 1, Vec(m[, 1]))};
evalj(t, j) = F(t)-j*t;
{
 forstep(label = 1, 4, 3,
  my(j0 = if(label == 1, 140608/3, 1536), j1 = lift(Mod(j0, 7)), g = F(y)-j0*y);
  my(factors = factorpadic(g, 7, 4));
  need(vecmax(factors[, 2]) == 1,"non-simple factor");
  for(place = 1, matsize(factors)[1],
   \\ The lift modulo 7^4 keeps one digit after division by 7^3.
   my(b = liftall(factors[place, 1]), res = Mod(1, 7)*b);
   fd = poldegree(b); ffel = ffgen(res, 'u); aRoot = Mod(y, Mod(1, 2401)*b);
   need(evalj(aRoot, j0) == 0,"alpha must be an actual root modulo 2401");
   my(ul = vector(7, k, unitlog(unpackval(unitsData[label][k], aRoot))));
   my(ts = if(label == 1, concat([aRoot], apply(z->unpackval(z, aRoot), extraData)), [aRoot]));
   print([label, place, 0, fd, ul, unitlog(aRoot), apply(asvec, ts)]);
   for(kind = 1, 2,
    my(p = if(kind == 1, F(x)-j1*x, F(x)), lf = linroots(p));
    for(h = 0, 6,
     my(j = if(kind == 1, j1+7*h, 343*h));
     for(r = 1, #lf,
      my(z = -polcoef(lf[r], 0)+0*ffel, c = up(z), v0 = evalj(c, j));
      if(kind == 1 || quart(z) != 0,
       my(v = asff(v0, 7), sl = asff(evalj(c+7, j)-v0, 7));
       need(sl != 0,"expected simple residue");
       my(t = c+7*up(-v/sl));
       need(coeffs(evalj(t, j))%49 == 0*coeffs(t),"simple root precision");
       print([label, place, kind, h, asvec(t), unitlog(t)]),
       \\ For a triple root the first nonzero term occurs after division by 7^3.
       \\ Modulo 7 the resulting polynomial has degree three in the increment.
       my(Q = polinterpolate([0, 1, 2, 3], vector(4, i, asff(evalj(c+7*(i-1), j), 343)), x));
       need(poldegree(Q) == 3,"cubic after division by 343");
       my(roots = linroots(Q));
       for(k = 1, #roots,
        my(t = c+7*up(-polcoef(roots[k], 0)+0*ffel));
        need(evalj(t, j) == 0,"failed singular lift modulo 2401");
        print([label, place, kind, h, asvec(t), unitlog(t)])
       )
      )
     )
    )
   )
  )
 )
}
quit
