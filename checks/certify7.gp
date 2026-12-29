{
  R = (x^2+5*x+13)*(x^4+7*x^3+20*x^2+19*x+1)^3;
  i = eval(getenv("F13_CERT_LABEL"));
  j = [140608/3, -216, -13824, 1536][i];
  pol = R-j*x;
  if(i == 1, pol = 3*R-140608*x);
  f = polredbest(pol);
  b = bnfinit(f, 1);
  print(i, " ", b.cyc, " quotient certificate=", bnfcertify(b, 1));
}
