"""Exact common-direction Gram pricing on rational data. No BLAS, no random input."""
from fractions import Fraction as Q
from itertools import product
import json
import sys


def matrix(x):
    v=[list(map(Q,r)) for r in x]
    if not v or not v[0] or len({len(r) for r in v})!=1:
        raise ValueError('empty or ragged matrix')
    return v


def tr(a):
    return list(map(list,zip(*a,strict=True)))


def sc(c,a):
    return [[c*x for x in row] for row in a]


def add(a,b,t=1):
    return [[x+t*y for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]


def mul(a,b):
    cols=tr(b)
    return [[sum(x*y for x,y in zip(r,c,strict=True)) for c in cols] for r in a]


def block(a,b,c):
    return [r+s for r,s in zip(a,b,strict=True)]+[r+s for r,s in zip(tr(b),c,strict=True)]


def psd(a):
    if a!=tr(a):
        return False
    while a:
        x=a[0][0]
        if x<0 or (x==0 and any(a[0])):
            return False
        a=[row[1:] if x==0 else [y-row[0]*z/x for y,z in zip(row[1:],a[0][1:])] for row in a[1:]]
    return True


def solve(a,b):
    """Return one solution. Refuse any response on null directions."""
    n=len(a)
    k=len(b[0])
    t=[x+y for x,y in zip(a,b,strict=True)]
    piv=[]
    for j in range(n):
        h=len(piv)
        i=next((i for i in range(h,n) if t[i][j]),None)
        if i is None:
            continue
        t[h],t[i]=t[i],t[h]
        t[h]=[z/t[h][j] for z in t[h]]
        for l in range(n):
            if l!=h:
                s=t[l][j]
                t[l]=[x-s*y for x,y in zip(t[l],t[h])]
        piv.append(j)
    if any(any(r) for r in t[len(piv):]):
        raise ValueError('response outside cost range')
    x=[[Q(0)]*k for _ in range(n)]
    for i,j in enumerate(piv):
        x[j]=t[i][n:]
    if mul(a,x)!=b:
        raise ValueError('bad solve')
    return x


def project(a,b):
    if not psd(a):
        raise ValueError('indefinite cost')
    return mul(tr(b),solve(a,b))


def sq(a,v):
    return mul([v],mul(a,tr([v])))[0][0]


def require(a,b):
    if not psd(add(a,b,-1)):
        raise ValueError('inconsistent Gram ordering')
