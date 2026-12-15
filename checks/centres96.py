"""Rebuild the 96 isogeny centers and the stabilizer at j=0 without a database."""
from fractions import Fraction
from itertools import product
def j_invariant(A, B):
    return Fraction(256*(A*A-3*B)**3, B*B*(A*A-4*B))
def shift(A,B,r):
    assert r*(r*r+A*r+B)==0
    return A+3*r, 3*r*r+2*A*r+B
def quotient(A, B):
    return -2*A, A*A-4*B
# Translate the root -3 of x^3+x^2-17x-33 to 0.
r=-3
A,B=1+3*r,3*r*r+2*r-17
middle=quotient(A,B)
assert middle==(16,48)
jlist=[j_invariant(A,B),j_invariant(*middle)]
for r in [-4,-12]:
    jlist.append(j_invariant(*quotient(*shift(*middle,r))))
assert jlist[:2]==[Fraction(140608,3),Fraction(21952,9)]
assert jlist[2:]==[Fraction(97336,81),Fraction(7301384,3)]
print("source, 2-isogeny target, two further 2-isogeny targets",list(map(str,jlist)))
p=13
def action(g,x):
    a,b,c,d=g
    u,v=(a,c) if x==p else (a*x+b,c*x+d)
    return u*pow(v,-1,p)%p if v%p else p
def determinant(g):
    a,b,c,d=g
    return (a*d-b*c)%p
lines=range(14)
auto=(3,0,0,1)
orbits={x:{x,action(auto,x),action(auto,action(auto,x))} for x in lines}
stabilizer=[]
for g in product(range(p),repeat=4):
    if not determinant(g) or next(z for z in g if z)!=1:
        continue
    if all(action(g,x) in orbits[x] for x in lines):
        stabilizer.append(g)
assert len(stabilizer)==3
assert {determinant(g) for g in stabilizer}=={1,3,9}
assert pow(2,6,13)==12 and pow(4,6,13)==1
print("orbit-wise PGL stabilizer",stabilizer,"square determinants",sorted(determinant(g) for g in stabilizer))
