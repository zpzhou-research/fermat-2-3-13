\\ Computations 2.4 and 5.3. The driver supplies unitsData and extraData.
\\ The power basis starts at 1. Delta discards the constant term of t^7-t.

F(t) = (t^2+5*t+13)*(t^4+7*t^3+20*t^2+19*t+1)^3;
decode(v) = sum(k = 2, #v, v[k]*y^(k-2))/v[1];
require(b, s) = if(!b, error(s));
coeffs(t) = Vecrev(liftall(lift(t)), 14)~;
isunit(t) = {
  my(cp = charpoly(t, 'x));
  denominator(cp) == 1 && abs(polcoef(cp, 0)) == 1
};

\\ The lift t is known modulo 49. Use a common q for all residue factors.
ulog(t, q, g7) = {
  my(v = coeffs(t^(q-1)-1));
  require(v%7 == 0*v,"not a unit modulo 7");
  Mod(Polrev(v/7, 'y), g7)
};
delta(t) = {
  my(v = coeffs(t^7-t));
  Mod(1, 7)*v[2..14]
};
minorcheck(A, rows) = {
  my(n = matsize(A)[2], B = matrix(n, n, i, j, A[rows[i], j]));
  lift(matdet(B))
};
unique43(j) = {
  my(poly = Mod(1, 43)*(F(x)-j*x), roots = polrootsmod(poly, 43));
  require(#roots == 1 && subst(deriv(poly, x), x, roots[1]) != 0,"root at 43")
};

{
  my(labels = ["96a2","864a1","864b1","864c1"]);
  my(centres = [[140608/3, 7301384/3, 97336/81], [-216], [-13824], [1536]]);
  my(rows = [1, 2, 3, 4, 6, 7, 8, 9, 10]);
  my(expected = [[3, 5, [5, 6, 2]], [5, 6, [3]], [2, 3, [4]], [5, 5, [3]]]);
  for(i = 1, 4,
    my(js = centres[i], g = F(y)-js[1]*y);
    require(polisirreducible(Mod(1, 83)*g),"irreducibility modulo 83");
    my(g7 = Mod(1, 7)*g, g49 = Mod(1, 49)*g, q = 7^[12, 14, 14, 4][i]);
    require(poldegree(gcd(g7, deriv(g7, y))) == 0,"repeated root in special fibre");
    my(a = Mod(y, g7), w = Mod(y, g49));
    require(a^q == a,"residue degree multiple");

    \\ Compute all seven logarithms once and determine the rank with the scalar.
    require(#unitsData[i] == 7,"wrong number of units");
    my(logs = vector(7), one = vectorv(14, k, k == 1));
    for(k = 1, 7,
      my(v = decode(unitsData[i][k]));
      require(isunit(Mod(v, g)),"unit characteristic polynomial");
      logs[k] = ulog(Mod(v, g49), q, g7)
    );
    my(V = Mod(1, 7)*Mat(vector(7, k, coeffs(logs[k]))));
    my(augmented = matconcat([V, Mod(1, 7)*one]));
    my(d7 = minorcheck(V, [1..7]), d8 = minorcheck(augmented, [1..8]));
    require(d7 == [6, 2, 6, 5][i],"unit minor");
    require(d8 == [5, 0, 3, 3][i],"scalar minor");
    print(labels[i],"   unprojected unit minor=", d7,"   with scalar=", d8);
    my(r = matrank(augmented));
    require(matrank(V) == 7 && r == [8, 7, 8, 8][i],"unit and scalar ranks");
    if(i == 2,
      require(isunit(Mod(y, g)^14/13),"exceptional unit");
      require(ulog(w^14/13, q, g7) == Mod(5, g7),"exceptional scalar")
    );

    \\ Project ell(epsilon_1), ..., ell(epsilon_{r-1}), ell(alpha), then tau.
    my(U = Mat(vector(r-1, k, delta(logs[k]))));
    my(S = matconcat([U, delta(ulog(w, q, g7))]));
    my(res = vector(#js));
    for(t = 1, #js,
      my(j = js[t], v = if(t == 1, y, decode(extraData[t-1])));
      if(i == 1, unique43(j));
      require(Mod(F(v)-j*v, g) == 0,"incorrect centre coordinate");
      my(b = Mod(v, g7), slope = subst(deriv(F(x), x), x, b)-j, tau = -1/slope);
      require(tau*slope == -1,"singular slope");
      res[t] = minorcheck(matconcat([S, delta(tau)]), rows)
    );
    my(values = [minorcheck(U, rows), minorcheck(S, rows), res]);
    require(values == expected[i],"unexpected minor");
    print(labels[i],"   r=", r,"   projected unit minor=", values[1],
          "   augmented minor=", values[2],"   tangent minors=", res)
  );
  print("PASS: all six tangent minors and their unit and augmented subminors are nonzero.")
}
quit
