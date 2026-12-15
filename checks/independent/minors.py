"""Recompute the minors for the unit and tangent computations in the Fermat-13 paper.
For ordinary unit logarithms use the first 7 rows, or the first 8 with the scalar column.
For tangent computations omit the constant coefficient before choosing rows.
Run python3 minors.py ../uniform.py in checks/independent/ with PARI/GP on PATH.
Only the two arrays of rational coefficients are read from uniform.py.
For a matrix with k columns take the first k row numbers of [1,2,3,4,6,7,8,9,10].
The columns come from the first r-1 units, alpha, and the tangent at the center.
The extra two minors are diagnostics from the first r-1 and r columns.
All four ordinary unit ranks and the scalar direction on 864a1 are also checked.
This program makes no assertion about the class group.
"""
import ast
import os
from pathlib import Path
import subprocess
import sys

def inputs(path):
    data = {}
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and len(node.targets)==1:
            key = getattr(node.targets[0], "id", None)
            if key in {"UNITS", "EXTRA"}:
                data[key] = ast.literal_eval(node.value)
    return data

GP_PROGRAM = r"""
F(t)=(t^2+5*t+13)*(t^4+7*t^3+20*t^2+19*t+1)^3;
decode(v)=sum(k=2,#v,v[k]*y^(k-2))/v[1];
require(b,s)=if(!b,error(s));
coeffs(t)=Vecrev(liftall(lift(t)),14)~;
isunit(t)={my(cp=charpoly(t,'x));denominator(cp)==1 && abs(polcoef(cp,0))==1};
ulog(t,q,g7)={
  my(v=coeffs(t^(q-1)-1));
  require(v%7==0*v,"not a unit modulo 7");
  Mod(Polrev(v/7,'y),g7)
};
delta(t)={
  my(v=coeffs(t^7-t));
  Mod(1,7)*v[2..14]
};
minorcheck(A,rows)={
  my(n=matsize(A)[2],B=matrix(n,n,i,j,A[rows[i],j]));
  lift(matdet(B))
};
unique43(j)={
  my(poly=Mod(1,43)*(F(x)-j*x),roots=polrootsmod(poly,43));
  require(#roots==1 && subst(deriv(poly,x),x,roots[1])!=0,"root at 43")
};

{
  my(labels=["96a2","864a1","864b1","864c1"]);
  my(centres=[[140608/3,7301384/3,97336/81],[-216],[-13824],[1536]]);
  my(rows=[1,2,3,4,6,7,8,9,10]);
  my(expected=[[3,5,[5,6,2]],[5,6,[3]],[2,3,[4]],[5,5,[3]]]);
  for(i=1,4,
    my(js=centres[i],g=F(y)-js[1]*y);
    require(polisirreducible(Mod(1,83)*g),"irreducibility modulo 83");
    my(g7=Mod(1,7)*g,g49=Mod(1,49)*g,q=7^[12,14,14,4][i]);
    require(poldegree(gcd(g7,deriv(g7,y)))==0,"repeated root in special fibre");
    my(a=Mod(y,g7),w=Mod(y,g49),m=if(i==2,6,7));
    require(a^q==a,"residue degree multiple");
    my(U=matrix(13,m));
    for(t=1,7,
      my(v=decode(witness[i][t]));
      require(isunit(Mod(v,g)),"unit characteristic polynomial");
      if(t<=m,U[,t]=delta(ulog(Mod(v,g49),q,g7)))
    );
    if(i==2,
      require(isunit(Mod(y,g)^14/13),"exceptional unit");
      require(ulog(w^14/13,q,g7)==Mod(5,g7),"exceptional scalar")
    );
    require(#witness[i]==7,"wrong number of units");
    my(V=Mat(vector(7,k,coeffs(ulog(Mod(decode(witness[i][k]),g49),q,g7)))));
    my(one=vectorv(14,k,k==1));
    my(d7=minorcheck(Mod(1,7)*V,[1..7]),d8=minorcheck(Mod(1,7)*matconcat([V,one]),[1..8]));
    require(d7==[6,2,6,5][i],"unit minor");
    require(d8==[5,0,3,3][i],"scalar minor");
    print(labels[i],"   unprojected unit minor=",d7,"   with scalar=",d8);
    require(matrank(Mod(1,7)*V)==7,"rank of unit logs");
    require(matrank(Mod(1,7)*matconcat([V,one]))==m+1,"dimension of U");
    my(S=matconcat([U,delta(ulog(w,q,g7))]));
    my(res=vector(#js));
    for(t=1,#js,
      my(j=js[t],v=if(t==1,y,decode(extra[t-1])));
      if(i==1,unique43(j));
      require(Mod(F(v)-j*v,g)==0,"incorrect centre coordinate");
      my(b=Mod(v,g7),slope=subst(deriv(F(x),x),x,b)-j,tau=-1/slope);
      require(tau*slope==-1,"singular slope");
      res[t]=minorcheck(matconcat([S,delta(tau)]),rows)
    );
    my(values=[minorcheck(U,rows),minorcheck(S,rows),res]);
    require(values==expected[i],"unexpected minor");
    print(labels[i],"   r=",m+1,"   projected unit minor=",values[1],"   augmented minor=",values[2],"   tangent minors=",res)
  );
  print("PASS: all six tangent minors and their unit and augmented subminors are nonzero.")
}
quit
"""

if __name__ == "__main__":
    data = inputs(Path(sys.argv[1]))
    if set(data) != {"UNITS", "EXTRA"}:
        raise ValueError("Missing coordinate arrays")
    commands = "witness=" + str(data["UNITS"]) + ";\nextra=" + str(data["EXTRA"]) + ";\n"
    p = subprocess.run([os.environ.get("GP","gp"), "-fq", "-s", "128M"],
                       input=commands+GP_PROGRAM, text=True, capture_output=True, check=True)
    if p.stderr.strip() or "PASS: all six tangent minors" not in p.stdout:
        raise RuntimeError(p.stderr or p.stdout)
    print(p.stdout, end="")
