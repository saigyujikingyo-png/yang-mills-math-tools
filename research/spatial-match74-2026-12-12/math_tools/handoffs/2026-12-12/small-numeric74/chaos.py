"""Exact invariant polynomial calculus in Gaussian chaos coordinates."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent / "small-numeric72"
sys.path.insert(0,str(PRIOR))
sys.dont_write_bytecode = True
from trials import basis, degree, inner as monomial_inner, laplacian, apply_h as monomial_h


cache = lru_cache(None)
BASE = [(0,0,0,m) for m in range(3)]


@cache
def grade(t):
    return degree(*t)


def plus(*pairs):
    out = {}
    for a,w in pairs:
        if a:
            for k,v in w.items():
                out[k] = out.get(k,0)+a*v
    return {k:v for k,v in out.items() if v}


def apply(action,v):
    out = {}
    for t,x in v.items():
        if x:
            for k,c in action(t).items():
                out[k] = out.get(k,0)+x*c
    return {k:v for k,v in out.items() if v}


@cache
def lap(t):
    return laplacian(*t)


@cache
def adj(tag,t,r):
    # ad_Delta^r M_tag / (2^r r!), tag=0,1,2 for s,q,d.
    if not r:
        v = list(t)
        v[tag] += 1
        return {tuple(v):1}
    f = adj(tag,t,r-1)
    x = apply(lap,f)
    y = apply(lambda a:adj(tag,a,r-1),lap(t))
    out = plus((1,x),(-1,y))
    den = 2*r
    assert all(c%den == 0 for c in out.values()), (tag,t,r,out)
    return {k:v//den for k,v in out.items()}


@cache
def multiplication(tag,t):
    return plus(*[(1,adj(tag,t,n)) for n in range(2*tag+3)])


def mult(tag,v):
    return apply(lambda t:multiplication(tag,t),v)


@cache
def image(t,p,b):
    z = p**3
    return plus((z*(36+8*grade(t)),{t:1}),(-2*z,multiplication(0,t)),
                (b**3,multiplication(1,t)))


def h(v,p,b):
    return apply(lambda t:image(t,p,b),v)


@cache
def fischer(a,b):
    if grade(a) != grade(b):
        return 0
    if a < b:
        return fischer(b,a)
    if a[:3] == (0,0,0):
        assert a==b
        v = {a:1}
        if a[3] == 2:
            v[BASE[1]] = 2
        return monomial_inner(v,v)
    tag = next(k for k in range(3) if a[k])
    child = list(a)
    child[tag] -= 1
    child = tuple(child)
    return sum(c*fischer(child,k) for k,c in adj(tag,b,2*(tag+1)).items())


def inner(a,b):
    bygrade = defaultdict(list)
    for k,c in b.items():
        bygrade[grade(k)].append((k,c))
    return sum(x*sum(v*fischer(i,j) for j,v in bygrade[grade(i)])
               for i,x in a.items())


def convert(v,sign):
    # sign -1 maps chaos coefficients to monomials.
    total = v.copy()
    for n in range(1,max(map(grade,v))//2+1):
        v = apply(lap,v)
        den = 2*n
        assert all(c%den==0 for c in v.values())
        v = {k:sign*c//den for k,c in v.items()}
        for k,c in v.items():
            total[k] = total.get(k,0)+c
    return {k:c for k,c in total.items() if c}


def crosscheck():
    for spin in (0,2):
        tags = basis(16,spin)
        w = {k:((i+1)**3 % 31)-13 for i,k in enumerate(tags)}
        v = convert(w,-1)
        assert inner(w,w)==monomial_inner(v,v)
        assert plus((1,convert(v,1)),(-1,w))=={}
        for tag in range(3):
            t = {}
            for k,c in v.items():
                a = list(k)
                a[tag]+=1
                t[tuple(a)]=c
            assert convert(mult(tag,w),-1)==t
        a = convert(h(w,7,4),-1)
        assert plus((1,a),(-1,monomial_h(v,7,4)))=={}
        for i in tags:
            for j in tags:
                if grade(i)==grade(j):
                    assert fischer(i,j)==monomial_inner(convert({i:1},-1),convert({j:1},-1))
    print("Hermite conversion, Fischer matrices and Wilson moments agree")


if __name__=="__main__":
    crosscheck()
