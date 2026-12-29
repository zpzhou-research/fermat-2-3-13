\\ Local lists for Computation 2.9. Each line goes to exterior_check.py.
\\   [label, factor, 0, degree, images of 1,alpha,...,alpha^13 modulo 7, []]
\\   [label, factor, case, h, residue of t, logarithm of t]
\\ Cases 1 and 2 correspond to (i) and (ii) in Lemma 2.8.

A(X) = X^2 + 5*X + 13;
B(X) = X^4 + 7*X^3 + 20*X^2 + 19*X + 1;
F = A(x)*B(x)^3;

\\ For each factor, fd is the residue degree and w generates the ring
\\ modulo 49. Use ascending powers of w for both output vectors.
coeffs(t) = Vec(Vecrev(liftall(lift(t)), fd));
red(t) = lift(Mod(1,7)*coeffs(t));
liftff(z) = subst(lift(z.pol), variable(z.pol), w) + 0*w;
value(p,t) = subst(p, x, t);

newton(p,t) = {
  \\ p(t) is divisible by 7, so the inverse of p'(t) modulo 7 suffices.
  my(v = t - value(p,t)*value(deriv(p,x),t)^(7^fd-2));
  if(value(p,v) != 0, error("lift failed"));
  v
};

ulog(t) = {
  my(v = coeffs(t^(7^fd-1) - 1));
  if(v%7 != 0*v, error("nonunit"));
  lift(Mod(1,7)*(v/7))
};

simple_roots(lab,i,p,fac,g) = {
  \\ Every factor of degree d dividing fd contributes all d roots,
  \\ including those that lie in a proper subfield.
  my(roots = polrootsmod(p,g), expected = 0);
  for(k = 1, matsize(fac)[1],
    my(d = poldegree(fac[k,1]));
    if(fd%d == 0, expected += d)
  );
  if(#roots != expected, error("simple root count"));

  \\ Case (i). Here p = F(x) - j1*x and j = j1 + 7*h modulo 49.
  for(h = 0, 6,
    for(k = 1, #roots,
      my(t = newton(p - 7*h*x, liftff(roots[k])));
      print([lab, i, 1, h, red(t), ulog(t)])
    )
  )
};

zero_fiber(lab,i,g) = {
  \\ Case (ii). Here h = j/7^3 modulo 7.
  my(quartic = polrootsmod(B(x),g));
  if(#quartic != if(fd%4, 0, 4), error("quartic root count"));
  for(h = 0, 6,
    \\ The two roots of A lift to 4 and 40 for every h.
    for(a = 4, 5,
      my(t = newton(A(x), Mod(a,49) + 0*w));
      print([lab, i, 2, h, red(t), ulog(t)])
    );

    \\ For each root z of B, lift to beta and write t = beta + 7*v.
    \\ First solve u^3 = h*z/A(z) for u = B'(z)*v in the residue field.
    for(k = 1, #quartic,
      my(z = quartic[k], beta = newton(B(x),liftff(z)));
      my(rhs = h*z/A(z), roots = polrootsmod(x^3 - rhs,g));
      my(expected = if(h == 0, 1, if(rhs^((7^fd-1)/3) == 1, 3, 0)));
      if(#roots != expected, error("cube root count"));
      for(l = 1, #roots,
        my(u = roots[l], v = liftff(u)*value(deriv(B(x),x),beta)^(7^fd-2));
        my(t = beta + 7*v);
        if(u^3 != rhs || value(B(x),t) != 7*liftff(u), error("cubic lift"));
        print([lab, i, 2, h, red(t), ulog(t)])
      )
    )
  )
};

{
  if(Mod(1,7)*A(x) != Mod(1,7)*(x-4)*(x-5) || !polisirreducible(Mod(1,7)*B(x)),
    error("j=0")
  );
  for(lab = 1, 4,
    my(j1 = [2,1,1,3][lab], p = F - j1*x, fac = factor(Mod(1,7)*p));
    if(vecmax(fac[,2]) != 1, error("multiple root"));
    for(i = 1, matsize(fac)[1],
      my(fi = subst(fac[i,1],x,y), g = ffgen(fi,'g));
      fd = poldegree(fi);
      w = Mod(y, Mod(1,49)*lift(fi));
      print([lab, i, 0, fd, vector(14,k,red(w^(k-1))), []]);

      simple_roots(lab,i,p,fac,g);
      if(lab == 1 || lab == 4, zero_fiber(lab,i,g))
    )
  )
}
quit
