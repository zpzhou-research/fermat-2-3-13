#!/usr/bin/env python3
"""Audit all six tangent tests and the two inert exterior sieves with PARI. Supply the release's checks/uniform.py as the only input.
Only the input literals are read. No function from the manuscript supplement is executed.
Usage: python3 crosscheck.py /path/to/checks/uniform.py  (set GP to the gp executable if needed).
"""
import ast
import os
from pathlib import Path
import subprocess
import sys

def witness_rows(path):
    names = {"UNITS", "EXTRA"}
    result = {}
    for item in ast.parse(path.read_text(encoding="utf8")).body:
        if isinstance(item, ast.Assign) and len(item.targets) == 1:
            name = getattr(item.targets[0], "id", "")
            if name in names:
                result[name] = ast.literal_eval(item.value)
    if set(result) != names:
        raise ValueError("missing witness arrays in the release")
    return result

PROGRAM = r"""
F(x)=(x^2+5*x+13)*(x^4+7*x^3+20*x^2+19*x+1)^3;
decode(v)=sum(k=2,#v,v[k]*y^(k-2))/v[1];
need(b,s)=if(!b,error(s));
coefcol(t)=Vecrev(liftall(lift(t)),14)~;
aselt(v)=Mod(Polrev(v,'y),g7);
dcol(v)=my(c=coefcol(aselt(v)^7-aselt(v))); Mod(1,7)*c[2..14];
divcoeff(a)=my(v=coefcol(a));need(v%7==0*v,"division by seven");Mod(1,7)*(v/7);
logcol(t)=divcoeff(t^(q-1)-1);
{
my(js=[[140608/3,7301384/3,97336/81],[-216],[-13824],[1536]],labels=["96a2","864a1","864b1","864c1"]);
for(i=1,4,
  my(j0=js[i][1],g=F(y)-j0*y);
  g7=Mod(1,7)*g; g49=Mod(1,49)*g; q=7^[12,14,14,4][i];
  my(w=Mod(y,g49),U=matrix(14,7),C);
  for(l=1,7,
    my(p=decode(Udata[i][l]), cp=charpoly(Mod(p,g),'x));
    need(denominator(cp)==1 && abs(polcoef(cp,0))==1,"unit characteristic polynomial");
    U[,l]=logcol(Mod(p,g49))
  );
  my(one=vectorv(14,k,k==1),V=matconcat([U,Mod(1,7)*one]));
  my(D=matrix(13,8,a,b,dcol(V[,b])[a]),S=matconcat([D,dcol(logcol(w))]));
  my(B=matrix(13,14,a,b,dcol(vectorv(14,k,k==b))[a]));
  my(r=matrank(V),rD=matrank(D),rS=matrank(S),nullity=14-matrank(B));
  need([matrank(U),r,rD,rS,nullity]==[7,[8,7,8,8][i],r-1,r,[3,2,2,5][i]],"rank or nullity");
  if(i==2 || i==3,
    my(res=Mod(y,g7),logs=logcol(w),hits=List());
    my(start=res);
    for(orbit=0,13,
      if(orbit,need(res!=start,"short orbit"));
      my(t0=Mod(liftall(lift(res)),g49));
      for(digit=0,6,
        my(j=1+7*digit,b0=F(t0)-j*t0,H=matrix(14,14));
        for(k=1,14,
          my(test=t0+7*w^(k-1));
          H[,k]=divcoeff(F(test)-j*test-b0)
        );
        my(v=matsolve(H,-divcoeff(b0)),t1=t0+7*Mod(Polrev(lift(v),'y),g49));
        need(F(t1)==j*t1,"inert exterior residual");
        if(matrank(matconcat([V,logcol(t1)-logs]))==r,listput(hits,[orbit,digit]))
      );
      res=res^7
    );
    need(res==start && Vec(hits)==[[0,if(i==2,4,6)]],"inert exterior hits");
    print(labels[i]," exterior: 98 pairs; (Frobenius power, common digit) = ",Vec(hits))
  );
  for(h=1,#js[i],
    my(jstar=js[i][h],t=if(h==1,w,Mod(decode(Edata[h-1]),g49)));
    need(F(t)==jstar*t,"center");
    my(direction);
    forstep(sign=-1,1,2,
      my(j=jstar+7*sign,b0=F(t)-j*t,H=matrix(14,14));
      for(k=1,14,
        my(test=t+7*w^(k-1));
        H[,k]=divcoeff(F(test)-j*test-b0)
      );
      my(v=matsolve(H,-divcoeff(b0)),s=t+7*Mod(Polrev(lift(v),'y),g49));
      need(F(s)==j*s,"Hensel residual");
      my(col=sign*(logcol(s)-logcol(t)));
      if(sign==-1,direction=col,need(direction==col,"signed difference"))
    );
    my(rT=matrank(matconcat([S,dcol(direction)])));
    need(rT==rS+1,"tangent not separated");
    print(labels[i]," ",jstar," | unit,scalar,DeltaU,S,tangent ",[7,r,rD,rS,rT]," | nullity(Delta) ",nullity," | signed lifts OK")
  )
);
my(G=(F(1)-140608/3)%49,G2=(F(36)-36*140608/3)%49);
need(G==21 && G2==0,"local model example");
print("96a2 at x = 1 mod 7: g(1) = ",G,", g(36) = ",G2," mod 49");
print("ALL CROSS-CHECKS PASS")
}
quit
"""

if __name__ == "__main__":
    rows = witness_rows(Path(sys.argv[1]))
    inp = "Udata=" + str(rows["UNITS"]) + ";\nEdata=" + str(rows["EXTRA"]) + ";\n" + PROGRAM
    proc = subprocess.run([os.environ.get("GP","gp"), "-fq"], input=inp, text=True, capture_output=True)
    sys.stdout.write(proc.stdout)
    sys.stderr.write(proc.stderr)
    if proc.returncode or proc.stderr.strip() or "ALL CROSS-CHECKS PASS" not in proc.stdout:
        raise SystemExit(1)
