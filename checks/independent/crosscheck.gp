\\ Computations 2.9 and 5.3. Check both signs of the j increment
\\ independently of the derivative formula in the paper.

F(x) = (x^2+5*x+13)*(x^4+7*x^3+20*x^2+19*x+1)^3;
decode(v) = sum(k = 2, #v, v[k]*y^(k-2))/v[1];
need(b, s) = if(!b, error(s));
coefcol(t) = Vecrev(liftall(lift(t)), 14)~;
aselt(v) = Mod(Polrev(v, 'y), g7);
dcol(v) = {
  my(c = coefcol(aselt(v)^7-aselt(v)));
  Mod(1, 7)*c[2..14]
};
divcoeff(a) = {
  my(v = coefcol(a));
  need(v%7 == 0*v,"division by seven");
  Mod(1, 7)*(v/7)
};
logcol(t) = divcoeff(t^(q-1)-1);

\\ Solve G_j(t+7v) = 0 modulo 49 by testing the fourteen basis increments.
liftroot(t, j, w) = {
  my(b = F(t)-j*t, H = matrix(14, 14));
  for(k = 1, 14,
    my(test = t+7*w^(k-1));
    H[, k] = divcoeff(F(test)-j*test-b)
  );
  my(v = matsolve(H, -divcoeff(b)));
  my(s = t+7*Mod(Polrev(lift(v), 'y), g49));
  need(F(s) == j*s,"Hensel residual");
  s
};

{
my(js = [[140608/3, 7301384/3, 97336/81], [-216], [-13824], [1536]]);
my(labels = ["96a2","864a1","864b1","864c1"]);
for(i = 1, 4,
  my(j0 = js[i][1], g = F(y)-j0*y);
  g7 = Mod(1, 7)*g; g49 = Mod(1, 49)*g; q = 7^[12, 14, 14, 4][i];
  my(w = Mod(y, g49), U = matrix(14, 7));
  for(l = 1, 7,
    my(p = decode(unitsData[i][l]), cp = charpoly(Mod(p, g), 'x));
    need(denominator(cp) == 1 && abs(polcoef(cp, 0)) == 1,"unit characteristic polynomial");
    U[, l] = logcol(Mod(p, g49))
  );
  my(one = vectorv(14, k, k == 1), V = matconcat([U, Mod(1, 7)*one]));
  my(D = Mat(vector(8, k, dcol(V[, k]))), S = matconcat([D, dcol(logcol(w))]));
  my(B = Mat(vector(14, k, dcol(vectorv(14, l, l == k)))));
  my(r = matrank(V), rD = matrank(D), rS = matrank(S), nullity = 14-matrank(B));
  need([matrank(U), r, rD, rS, nullity] == [7, [8, 7, 8, 8][i], r-1, r, [3, 2, 2, 5][i]],"rank or nullity");

  \\ For the inert cases the roots form a single Frobenius orbit.
  if(i == 2 || i == 3,
    my(res = Mod(y, g7), logs = logcol(w), hits = List());
    my(start = res);
    for(orbit = 0, 13,
      if(orbit, need(res != start,"short orbit"));
      my(t0 = Mod(liftall(lift(res)), g49));
      for(digit = 0, 6,
        my(t1 = liftroot(t0, 1+7*digit, w));
        if(matrank(matconcat([V, logcol(t1)-logs])) == r, listput(hits, [orbit, digit]))
      );
      res = res^7
    );
    need(res == start && Vec(hits) == [[0, if(i == 2, 4, 6)]],"inert exterior hits");
    print(labels[i]," exterior: 98 pairs; (Frobenius power, common digit) = ", Vec(hits))
  );

  \\ At every center compare the two normalized differences.
  for(h = 1, #js[i],
    my(jstar = js[i][h], t = if(h == 1, w, Mod(decode(extraData[h-1]), g49)));
    need(F(t) == jstar*t,"center");
    my(direction);
    forstep(sign = -1, 1, 2,
      my(s = liftroot(t, jstar+7*sign, w));
      my(col = sign*(logcol(s)-logcol(t)));
      if(sign == -1, direction = col, need(direction == col,"signed difference"))
    );
    my(rT = matrank(matconcat([S, dcol(direction)])));
    need(rT == rS+1,"tangent not separated");
    print(labels[i]," ", jstar," | unit,scalar,DeltaU,S,tangent ", [7, r, rD, rS, rT],
          " | nullity(Delta) ", nullity," | signed lifts OK")
  )
);
my(G = (F(1)-140608/3)%49, G2 = (F(36)-36*140608/3)%49);
need(G == 21 && G2 == 0,"local model example");
print("96a2 at x = 1 mod 7: g(1) = ", G,", g(36) = ", G2," mod 49");
print("ALL CROSS-CHECKS PASS")
}
quit
