"""Exact independent class-algebra computation on H_1(X(13),Q). Python 3."""
from itertools import product
from collections import Counter

p = 13
def canonical(g):
    a = tuple(v % p for v in g)
    return min(a, tuple(-v % p for v in a))
def mul(g,h):
    a,b,c,d = g
    e,f,i,j = h
    return canonical((a*e+b*i,a*f+b*j,c*e+d*i,c*f+d*j))
def inv(g):
    a,b,c,d = g
    return canonical((d,-b,-c,a))
identity = canonical((1,0,0,1))
group = sorted({canonical(g) for g in product(range(p),repeat=4) if (g[0]*g[3]-g[1]*g[2]) % p == 1})
assert len(group)==1092
unused=set(group)
classes=[]
while unused:
    g=min(unused)
    orbit={mul(mul(h,g),inv(h)) for h in group}
    classes.append(sorted(orbit))
    unused-=orbit
ix={g:k for k,c in enumerate(classes) for g in c}
def cycle(g):
    result=[identity]
    v=g
    while v!=identity:
        result.append(v)
        v=mul(v,g)
    return result
orders=[len(cycle(c[0])) for c in classes]
sizes=[len(c) for c in classes]
def basis(k):
    return [int(i==k) for i in range(len(classes))]
def linear(*terms):
    return [sum(a*v[i] for a,v in terms) for i in range(len(classes))]
one=basis(ix[identity])
hgens=[next(c[0] for c,d in zip(classes,orders) if d==n) for n in (2,3,13)]
def permchar(h):
    counts=Counter(ix[g] for g in cycle(h))
    return [len(group)//len(c)*counts[i]//len(cycle(h)) for i,c in enumerate(classes)]
chi=linear((2,[1]*len(classes)),(len(group),one),*[(-1,permchar(h)) for h in hgens])
def trace(v):
    return sum(n*a*t for n,a,t in zip(sizes,v,chi))
# (class_i class_j)[r] counts x in class_i with x^-1 r in class_j.
multiplication=[Counter((ix[x],ix[mul(inv(x),c[0])]) for x in group) for c in classes]
def times(a,b):
    return [sum(a[i]*b[j]*n for (i,j),n in counts.items()) for counts in multiplication]
def line(g,x):
    a,b,c,d=g
    u,v=(a,c) if x==13 else (a*x+b,c*x+d)
    return u*pow(v,-1,p)%p if v%p else 13
def determinant_on_homology(operator):
    # If det(1 - tZ) = sum c_n t^n, then n*c_n = -sum c_(n-i)*tr(Z^i).
    dimension = trace(one)
    coefficients = [1]
    power_traces = [0]
    power = one
    for n in range(1, dimension + 1):
        power = times(power, operator)
        power_traces.append(trace(power))
        numerator = -sum(coefficients[n-i] * power_traces[i] for i in range(1, n+1))
        coefficient, remainder = divmod(numerator, n)
        assert remainder == 0
        coefficients.append(coefficient)
    return (-1)**dimension * coefficients[-1]

assert trace(one) == 100
assert orders.count(7) == 3
print("group order", len(group), "H1 dimension", trace(one))
for k,order in enumerate(orders):
    if order!=7:
        continue
    orbit=set(classes[k])
    assert {inv(g) for g in orbit}==orbit
    assert {canonical((a,2*b,7*c,d)) for a,b,c,d in orbit}==orbit  # diag(2,1) induces the outer coset
    assert all(Counter(line(g,x) for g in orbit)==Counter({y:12 for y in range(14) if y!=x}) for x in range(14))
    Z=linear((26,one),(1,basis(k)))
    determinant = determinant_on_homology(Z)
    assert determinant == 2**28 * 7**24 * 13**100
    print("order-7 class", k, "size", len(orbit), "determinant = 2^28 * 7^24 * 13^100")
print("All exact group checks passed.")
