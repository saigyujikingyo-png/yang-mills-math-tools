"""Exact dense matrices for the two small independent audits. No external packages."""
from fractions import Fraction as Q
from itertools import combinations
def tr(a): return [list(r) for r in zip(*a,strict=True)]
def dot(u,v):return sum((x*y for x,y in zip(u,v,strict=True)),Q())
def mv(a,x):return [dot(r,x) for r in a]
def mul(a,b):return tr([mv(a,c) for c in tr(b)])
def eye(n):return [[Q(i==j) for j in range(n)] for i in range(n)]
def sc(c,a):return [[c*v for v in r] for r in a]
def add(a,b,c=1):return [[x+c*y for x,y in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]
def inv(a):
    n=len(a);w=[row[:]+t for row,t in zip(a,eye(n),strict=True)]
    for k in range(n):
        j=next(i for i in range(k,n) if w[i][k])
        w[k],w[j]=w[j],w[k];v=w[k][k];w[k]=[x/v for x in w[k]]
        for i in range(n):
            if i!=k:
                c=w[i][k]; w[i]=[x-c*y for x,y in zip(w[i],w[k])]
    return [r[n:] for r in w]
def quad(v,a):return dot(v,mv(a,v))
def gram(c,a):return mul(tr(c),mul(a,c))
def det(a):
    if not a:return Q(1)
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]]) for j,x in enumerate(a[0]) if x)
def psd(a):
    assert a==tr(a)
    return all(det([[a[i][j] for j in ids] for i in ids])>=0 for k in range(1,len(a)+1)
               for ids in combinations(range(len(a)),k))
def bounds(a,b):
    assert psd(b) and det(b)>0 and psd(a)
    if not det(a):return ["0","0"]
    x=Q(1)
    while not psd(add(a,b,-x)): x/=2
    z=2*x
    while psd(add(a,b,-z)):x=z;z*=2
    for _ in range(38):
        m=(x+z)/2
        if psd(add(a,b,-m)):x=m
        else:z=m
    return [format(float(t),'.12g') for t in (x,z)]
def fmt(a):return [[str(v) for v in r] for r in a]
