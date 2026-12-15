"""Independent mixed-field sieve at 7 for (2,3,13). Run with the release's checks/uniform.py as argument."""
import ast
from collections import defaultdict
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys

def read_inputs(path):
    rows = {}
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and len(node.targets)==1:
            key = getattr(node.targets[0], "id", None)
            if key in {"UNITS","EXTRA"}:
                rows[key] = ast.literal_eval(node.value)
    return rows

def nullspace(rows):
    """Equations rows*x = 0 modulo 7. Return a basis for the annihilator."""
    m = [list(row) for row in rows]
    width = len(m[0])
    pivots = []
    for j in range(width):
        i = len(pivots)
        k = next((k for k in range(i,len(m)) if m[k][j] % 7),None)
        if k is None:
            continue
        m[i],m[k] = m[k],m[i]
        inv = pow(m[i][j],-1,7)
        m[i] = [x*inv % 7 for x in m[i]]
        for k in range(len(m)):
            if k != i:
                scale = m[k][j]
                m[k] = [(x-scale*y)%7 for x,y in zip(m[k],m[i])]
        pivots.append(j)
    basis = []
    for j in (j for j in range(width) if j not in pivots):
        v = [0]*width
        v[j] = 1
        for i,p in enumerate(pivots):
            v[p] = -m[i][j]%7
        basis.append(v)
    return basis

def combined(items, dimension):
    if not items:
        return (0,)*dimension, ()
    residues, vectors = zip(*items)
    return tuple(sum(xs)%7 for xs in zip(*vectors)),tuple(residues)

def run(path):
    rows = read_inputs(path)
    parms = "Witness="+str(rows["UNITS"])+";\nExtra="+str(rows["EXTRA"])+";\n"
    code = (Path(__file__).parent/"local_blocks.gp").read_text(encoding="utf-8")
    p = subprocess.run([os.environ.get("GP","gp"),"-fq","-s","128M"],input=parms+code,
                       text=True,capture_output=True,check=True)
    if p.stderr.strip():
        raise RuntimeError(p.stderr)
    fields,lists = {},defaultdict(list)
    for line in p.stdout.splitlines():
        lab, w, kind, h, *data = json.loads(line)
        if not kind:
            units, alpha, centers = data
            fields[lab,w] = (h,units,alpha,centers)
        else:
            residue, logv = data
            lists[lab,w,kind,h].append((tuple(residue),logv))
    for lab in (1,4):
        places=sorted(w for ll,w in fields if ll==lab)
        degs=[fields[lab,w][0] for w in places]
        if sorted(degs) != ({1:[1,1,12],4:[1,1,4,4,4]}[lab]):
            raise ValueError("local degrees")
        columns=[sum((fields[lab,w][1][i] for w in places),[]) for i in range(7)]
        columns.append(sum(([1]+[0]*(d-1) for d in degs),[]))
        perp=nullspace(columns)
        if len(perp)!=6: raise ValueError("unit plus scalar rank")
        centers=list(zip(*(list(map(tuple,fields[lab,w][3])) for w in places)))
        for kind in (1,2):
            count=0
            hits=[]
            for h in range(7):
                blocks=[]
                pos=0
                for w,f in zip(places,degs):
                    opts=[]
                    alpha=fields[lab,w][2]
                    for res,logs in lists[lab,w,kind,h]:
                        corr=[x-y for x,y in zip(logs,alpha)]
                        sig=tuple(sum(a*b for a,b in zip(corr,row[pos:pos+f]))%7 for row in perp)
                        opts.append((res,sig))
                    blocks.append(opts)
                    pos+=f
                cut=len(places)//2
                left=defaultdict(list)
                for combo in product(*blocks[:cut]):
                    key,res=combined(combo,len(perp))
                    left[tuple(-x%7 for x in key)].append(res)
                for combo in product(*blocks[cut:]):
                    key,res=combined(combo,len(perp))
                    for first in left.get(key,()):
                        hits.append((centers.index(first+res)+1,h))
                n=1
                for block in blocks:n*=len(block)
                count+=n
            actual=(count,sorted(hits))
            expect={(1,1):(392,[(1,1),(2,4),(3,2)]),(1,2):(360,[(4,4)]),
                    (4,1):(76832,[(1,2)]),(4,2):(22944,[])}[lab,kind]
            print({1:"96a2",4:"864c1"}[lab],("simple" if kind==1 else "j=0"),*actual)
            if actual!=expect:raise ValueError("mixed sieve differs")
if __name__=="__main__":
    run(Path(sys.argv[1]))
