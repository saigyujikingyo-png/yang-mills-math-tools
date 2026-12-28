"""Offline checks of the STC finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Stretch252\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Stretch252\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)







def geometry():
    # Exhaust the integral periods, both generators and the short, untwisted cover.
    cuts = grid = seams = 0
    for m in range(2,18):
        p = 1 << (16*m).bit_length()
        for odd in range(1,24,2):
            s = 2*p*odd
            h = s//p
            for q in range(1,35):
                v1 = (s,-s)
                v2 = (2*q*s,2*q*s)
                assert (v2[0]-2*q*v1[0],v2[1]-2*q*v1[1]) == (0,4*q*s)
                assert s*4*q*s == 2*s*2*q*s
                assert (q*s-q*s, q*s+q*s) == (0,2*q*s)
                assert (-2*q*s+4*q*p*h//2, 2*q*s+4*q*p*h//2) == (0,4*q*s)
                assert 4*h < F(s,4*m)
                assert 2*q*s % (4*q*s) != 0
                cuts += 1
    for x,y,c in product(range(-10,11),range(-11,12),range(1,19)):
        t,z = c*(x+y), c*y
        assert t+z==c*x+2*c*y and z-t==-c*x
        assert (x!=-y or t==0)
        grid += 1
    # A twisted finite graph spin ring. Tags only at endpoints, no open seams.
    I=np.eye(8,dtype=object)
    perm = [i//2 + (i%2)*4 for i in range(8)]
    S=I[perm]
    for a in range(1,14):
        for b in range(1,12):
            K=np.array([[a+b, a],[a,a+b]], dtype=object)
            T=np.kron(K,np.kron(K,K))
            assert np.array_equal(S@T,T@S)
            for h in range(1,10):
                R=np.linalg.matrix_power(T,h)
                tr=np.trace(S@R)
                assert tr==np.trace(np.linalg.matrix_power(K,3*h))<np.trace(R)
                assert tr==sum(R[i,perm[i]] for i in range(8))
                seams += 1
    return cuts,grid,seams


def complex_bounds():
    # Max-exponent decay and harmonic rectangle boundary, checked as rationals.
    count = 0
    for i,j in product(range(65),repeat=2):
        assert 2*max(i,j) >= i+j
        count+=1
    for s in range(1,81):
        for y in range(-s,s+1):
            assert s*s-y*y+2*abs(y)*s>=s*s
            assert y*y-s*s+2*s*s>=s*s
            count+=2
    # Substantive check of descent from a huge complex bound.
    for c,e in product([1,2,7,11,32,64,127],repeat=2):
        h = F(c,16*(e+c))
        assert -c+(c+e)*(h*h+2*h) < -F(c,2)
        for t in (h,2*h,F(1,2),F(1,17)):
            for n in (1,17,1024):
                assert (1-t)*e+t*(e-n)+n*t/2 == e-n*t/2
                count+=1
    return count


def geometry_gaps():
    # Conditions for two retained arcs to have lengths <2 in units of a half-period.
    good = bad = 0
    for k in range(3,19):
        arcs=[(a,b) for a in range(k) for b in range(a+1,k+1)]
        for (a,b),(x,y) in product(arcs,repeat=2):
            lengths=(k+x-b,k+a-y)
            valid = max(lengths)<k
            assert valid == (max(a,x)<min(b,y))
            if valid:
                good+=1
            else:
                bad+=1
    assert bad>0
    return good,bad

def curtain():
    # Integrate out a 2-site finite positive interaction model with fixed boundary.
    models = 0
    for alpha,beta in product(range(1,8),repeat=2):
        patterns,mid = list(product((-1,1),repeat=4)),list(product((-1,1),repeat=2))
        rows=[]
        for l,r,u,v in patterns:
            def exact(x,y):
                return (10+alpha*l*x*u)*(10+beta*u*y*r)*(10+alpha*x*y*u*v)*(
                        10+beta*v*y*r)*(10+alpha*l*x*v)
            weights = [exact(x,y) for x,y in mid]
            kernels=[]
            for g,h in mid:
                outside=(10+g*alpha*l*r*u)*(10+h*beta*r*v)
                z=sum(outside*t for t in weights)
                kernels.append(tuple(F(outside*t,z) for t in weights))
                models+=1
            assert len(set(kernels))==1
            rows.append(kernels[0])
        assert len(set(rows))>1
    return models


def entropy(weights):
    return -sum(x*math.log(x) for x in weights if x)


def conditional():
    # Exhaust all eighth-valued posterior tables on (C,F,G) at a fixed Z.
    count = 0
    def parts(n,k):
        if k==1:
            yield (n,)
        else:
            for j in range(n+1):
                for tail in parts(n-j,k-1):
                    yield (j,)+tail
    for v in parts(8,8):
        arr=np.array(v,dtype=float).reshape(2,2,2)/8
        ef=np.trace(arr.sum(axis=2)[:,::-1])
        eg=np.trace(arr.sum(axis=1)[:,::-1])
        c=arr[0].sum()-arr[1].sum()
        fg=arr.sum(axis=0)
        a,b=fg.sum(axis=0),fg.sum(axis=1)
        h1=entropy(a)+entropy(b)-entropy(fg.ravel())
        h2=entropy([ef,1-ef])+entropy([eg,1-eg])
        assert h1+1e-12>=entropy(arr.sum(axis=(1,2)))-h2
        cov=2*fg.trace()-1-(2*a[0]-1)*(2*b[0]-1)
        assert cov>=1-6*max(ef,eg)-abs(c)
        count+=1
    return count

def parity():
    # C fair. Given C, two strings are independently uniform on their parity class.
    checks = 0
    for n in range(1,8):
        table = [(x,y,math.prod(x)) for x,y in product(
                 list(product((1,-1),repeat=n)),repeat=2) if math.prod(x)==math.prod(y)]
        assert len(table)==2**(2*n-1)
        assert 2*n-(len(table).bit_length()-1)==1
        for i in range(n):
            counts={}
            for x,y,c in table:
                z=x[:i]+x[i+1:]+y[:i]+y[i+1:]
                counts[z]=counts.get(z,0)+c
                assert x[i]*math.prod(x[:i]+x[i+1:])==c
                assert y[i]*math.prod(y[:i]+y[i+1:])==c
                checks+=1
            assert set(counts.values())=={0} and len(counts)==4**(n-1)
    return checks


if __name__=="__main__":
    print("STC4–12",geometry(),complex_bounds())
    print("STC14–18",geometry_gaps(),curtain(),conditional(),parity())
    if "--lean" in sys.argv:
        lean()
