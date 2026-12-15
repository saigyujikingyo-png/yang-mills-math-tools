"""Offline controls for the fixed-window argument and finite covariance bound."""
from cmath import exp as cexp
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, fsum, log, pi, sqrt
from pathlib import Path
from random import Random
import re

def F40(x):
    x = Q(x)
    return sum(Q((-1)**j*comb(7,j),40+j)*(1-(1+x)**(-40-j)) for j in range(8))


def window():
    # Rational endpoint test and one straight crossing with three spatial moves.
    values = [Q(n,160) for n in range(40,161)]
    mass = {v: F40(v) for v in values}
    assert F40(0)==0
    hits=0
    for i,v in enumerate(values):
        for u in values[:i+1]:
            assert (v-u)/4**7/2**48 <= mass[v]-mass[u] <= v-u
            hits+=1
    for j in [2,3,4,7,10,16,31,63,127,255,511,1023]:
        c=2-Q(1,j)
        ratio=2*c**3
        for sigma in [Q(2),Q(6),Q(12),Q(15),Q(159,10),Q(1599,100),Q(15999,1000)]:
            if sigma<ratio:
                assert c**3/sigma>Q(1,2)
            hits+=1
    assert 2*Q(3,2)**3>2 and Q(3,2)**3>1
    return hits


def propagation():
    # At a fixed starting layer the count inequality iterates only on
    # finitely many preselected thresholds. The test never links n and e.
    rng = Random(778521)
    hits=0
    for k in range(1,14):
        for sigma in [Q(3,2),Q(2),Q(9,2),Q(12),Q(15),Q(159,10)]:
            c=2-Q(1,1000)
            assert 2*c**3>sigma
            levels=[Q(0)]*k+[Q(rng.randrange(1,500),5000) for _ in range(50)]
            after=[e*2*c**3 for e in levels]
            for e in [Q(1,100),Q(1,10),Q(1,4),Q(1,3)]:
                assert sum(t<e for t in after)<=sum(t<e/sigma for t in levels)
                assert sum(t<=e for t in after)<=sum(t<=e/sigma for t in levels)
                hits+=2
    # R2 alone cannot exclude an upward jump.
    walk=[Q(3,2)/2**a for a in range(4)]
    assert walk[0]>1 and 2*walk[-1]<1
    return hits


def recurrence():
    hits=0
    for c in [Q(i,100) for i in range(1,100)]:
        for p in [Q(j,100) for j in range(0,101)]:
            assert p*p <= c*p+int(p>c)*(1-c)
            hits+=1
    for m in [1,2,3,10,100,2**47]:
        assert (m-1)*(1+m+m*m)==m**3-1
        assert 2+4+8+2==16
    return hits


def determinant():
    # F1--F3. Gaussian on a uniform two-dimensional grid, periodic Fourier
    # aliases at multiples of q. A positive definite quadratic form with
    # off-diagonal entries. F2 uses the exact operator norm b + |r|.
    hits=0
    for b,r,q in product([1.,3.,11.,17.],[0.,.1,.7],[2,3,4,8,12,16]):
        det=b*b-r*r
        cond=pi/(b+abs(r))
        for shift in (0.,.3):
            moment=fsum(b*(x*x+y*y)+2*r*x*y for x,y in
                         (((i+shift)/q-.5,(j-shift)/q-.5)
                          for i in range(q) for j in range(q)))/q**2
            L=10
            corr=fsum(exp(-pi*(b*(i*i+j*j)-2*r*i*j)/det)
                      for i in range(-L,L+1) for j in range(-L,L+1)
                      if not (i==j==0) and i%q==j%q==0)
            tail=4*(1+sqrt(pi/cond))*exp(-cond*(L+1)**2)/(1-exp(-cond*(2*L+3)))
            assert log(det)<=2*pi*moment+2*log(1+corr+tail)+1e-12
            ext=fsum(exp(-pi*(b*(i*i+j*j)-2*r*i*j)/det)
                     for i in range(-25,26) for j in range(-25,26)
                     if max(abs(i),abs(j))>L)
            assert ext<=tail*(1+1e-12)
            hits+=1
    assert 1/12>1/(2*pi*exp(1))
    return hits


def fejer():
    hits=0
    # F5 with a cosine trial density and an atomic spectral measure.
    for n,theta,u in product(range(1,20),[0.,.11,.28,.5],[.1,.4,.75,.95]):
        phase=cexp(2j*pi*theta)
        lhs=sum((1. if i==j else u/2 if abs(i-j)==1 else 0.)
                *(phase**(i-j)).real for i in range(n) for j in range(n))/n
        rhs=1+u*(1-1/n)*phase.real
        assert abs(lhs-rhs)<1e-13
        D0,D1=1.,1.
        for _ in range(n-1):
            D0,D1=D1,D1-u*u/4*D0
        assert log(D1)/n>=log((1+sqrt(1-u*u))/2)-1e-13
        hits+=1
    return hits


def sources():
    root=Path(__file__).resolve().parent
    hits=0
    for path in sorted(root.glob('*.md')):
        tx=path.read_text()
        for ref in re.findall(r'\]\(([^)]+\.md)\)',tx):
            if '://' not in ref:
                assert (root/ref).is_file(), (path,ref)
                hits+=1
    for doc,key,count in [('CLOSE','L',8),('DET','F',5)]:
        text=(root/(doc+'.md')).read_text()
        assert sorted(map(int,re.findall(r'\\tag\{'+key+r'(\d+)\}',text)))==list(range(1,count+1))
    return hits


if __name__=="__main__":
    for test in [window,propagation,recurrence,determinant,fejer,sources]:
        print(test.__name__,test())
