"""Check periodic incidence, analytic truncation, and the compiled six-edge reader."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.special import iv, eval_chebyu
from replay import HERE, ORIGINAL, PIN
from hashlib import sha256

def tail_bounds():
    beta=F(23,10)
    r=5*beta
    def cap(x,j):return prod(min(1,x/(2*(i+1))) for i in range(1,j+1))
    # Relative errors of the scalar Bessel continued fractions, using positive denominators.
    eps=max(prod((r/(2*(i+1)))**2 for i in range(j,37)) for j in range(1,18))
    # Up to five normalised characters, each a product of at most seventeen ratios.
    assert (1+eps)**85-1<100*eps
    # For discarded j>=17 all three series are bounded by
    # (j+2)^4 cap(beta,j-1) cap(5 beta,j)^3, using |U'_j| <= j(j+1)(j+2)/3.
    growth=F(20,19)**4*(beta/(2*18))*(r/(2*19))**3
    assert growth<F(1,2)
    tail=2*19**4*cap(beta,16)*cap(r,17)**3
    error=tail+17*19**4*100*eps
    # In the Wilson convention the denominator is normalised by the single-link partition.
    # Z >= exp(-2 beta) > 1/128. The Taylor series has a geometric remainder.
    t=F(1)
    total=t
    for j in range(1,24):
        t*=2*beta/j
        total+=t
    assert total+t*(2*beta/24)/(1-2*beta/25)<128
    assert error<F(1,10**17)
    # |untruncated vector numerator| <= Z; axial and tangential coordinates
    # have combined absolute numerator error <= 2*error.
    norm_error=3*error/(F(1,128)-error)
    assert norm_error<F(1,10**14)
    return float(tail),float(norm_error)

def geometry(side):
    shape=(8,side,side,side)
    def shift(p,i,d=1):
        q=list(p)
        q[i]=(q[i]+d)%shape[i]
        return tuple(q)
    def edges(p,i,j):return {(p,i),(p,j),(shift(p,i),j),(shift(p,j),i)}
    cases=0
    for a,b in permutations(range(1,4),2):
        for offset in range(side):
            p=(0,offset,(offset+1)%side,(offset+2)%side)
            q=shift(p,b)
            face1,face2=edges(p,a,b),edges(q,a,b)
            assert face1&face2=={(q,a)}
            released=face1^face2
            incident=set()
            for u,e in released:
                for d in range(4):
                    if e==d:continue
                    for base in (u,shift(u,d,-1)):incident.add((base,min(e,d),max(e,d)))
            multi=[edges(z,i,j)&released for z,i,j in incident if len(edges(z,i,j)&released)>1]
            assert sorted(map(len,multi))==[3,3] and set.union(*multi)==released
            assert all(len([1 for z,i,j in incident if edge in edges(z,i,j)])==6 for edge in released)
            for dt in (1,2,3):
                partner={(shift(z,0,dt),i) for z,i in released}
                crosses=any(edges(z,i,j)&partner for z,i,j in incident)
                assert crosses==(dt==1)
            cases+=1
    return cases

def compiled_quadrature():
    code=(ORIGINAL/'observe.cpp').read_bytes()
    assert sha256(code).hexdigest()==PIN
    cases=[(*r,c) for r in ((0,0,0),(0,.8,11.),(.5,2.,4.),(8.,10.,11.49),(11.495,)*3)
           for c in (-1.,-.79,0.,.61,.999,1.)]
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)
        (path/'z2-frozen-engine.hpp').write_bytes(code.split(b'int main(int argc,char** argv)')[0])
        exe=path/'probe'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize','-I',d,
                        '-I',str(ORIGINAL),str(HERE/'probe.cpp'),'-o',str(exe)],check=True)
        got=subprocess.run([str(exe)],input=''.join(' '.join(map(str,case))+'\n' for case in cases),
                           text=True,check=True,capture_output=True)
    output=np.array([list(map(float,row.split())) for row in got.stdout.splitlines()])
    nodes,weights=np.polynomial.legendre.leggauss(112)
    theta=(nodes+1)*np.pi/2
    cost=np.cos(theta)[:,None]
    z=np.sin(theta)[:,None]*nodes
    base=(weights*np.sin(theta)**2)[:,None]*weights/2
    worst=0.
    for (a,b,d,c),cpp in zip(cases,output,strict=True):
        u=np.sin(np.arccos(c))
        density=np.ones_like(cost)
        if min(a,b,d)>0:
            for j in range(1,41):
                density+=(j+1)*prod(iv(j+1,r)/iv(1,r) for r in (a,b,d))*eval_chebyu(j,cost)
        measure=base*density*np.exp(2.299188*(c*cost+u*z))
        want=np.array([(measure*cost).sum(),(measure*z).sum(),0,0])/measure.sum()
        worst=max(worst,float(np.abs(want-cpp).max()))
    assert worst<1e-11,worst
    return len(cases),worst

if __name__=='__main__':
    print('geometries',sum(geometry(s) for s in (4,6)))
    print('tail and normalized vector bounds',*tail_bounds())
    print('direct group integrals',*compiled_quadrature())
