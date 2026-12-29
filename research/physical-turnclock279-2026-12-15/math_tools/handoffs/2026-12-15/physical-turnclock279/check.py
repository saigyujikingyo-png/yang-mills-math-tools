"""Offline checks of the turn-clock finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Turnclock279\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Turnclock279\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 45
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def exact_blocks():
    # Four cubical bridges with events allowed to read the two endpoints.
    # Compute Tr(U^4) in two ways. One choice has a negative eigenvalue.
    n=0
    total=0
    neg=0
    for a,b in ((4,1),(7,2),(10,3)):
        W=((a,b),(b,a))
        def trace4(U):
            return (U[0][0]**2+U[0][1]**2)**2+(
                U[1][1]**2+U[1][0]**2)**2+2*(U[0][0]+U[1][1])**2*U[0][1]**2
        # Each 2-step bridge is a whole weighted block. Group all 256
        # closed words by which of the six reflection orbits they used.
        orbit={(i,j,k):2*(i+k)+j for i,j,k in product(range(2),repeat=3)}
        data=[]
        for p in product(range(2),repeat=8):
            c=p+(p[0],)
            weight=math.prod(W[c[i]][c[i+1]] for i in range(8))
            hits=0
            for i in range(0,8,2):
                hits |= 1<<orbit[c[i:i+3]]
            data.append((weight,hits))
        for mask in range(64):
            U=[[sum(W[i][j]*W[j][k] for j in range(2)
                    if mask >> orbit[i,j,k]&1) for k in range(2)] for i in range(2)]
            assert U[0][1]==U[1][0]
            p=sum(w for w,hits in data if hits&mask==hits)
            assert p==trace4(U)
            weight=F(U[0][0]+U[1][1]+2*U[0][1],2)
            weight2=F(U[0][0]+U[1][1]-2*U[0][1],2)
            assert p>=weight**4+weight2**4
            den=(a+b)**8+(a-b)**8
            num=(a+b)**6*weight+(a-b)**6*weight2
            assert F(p,den)>=F(num,den)**4
            n+=1
            total+=len(data)
            neg+=U[0][0]*U[1][1]<U[0][1]**2
    assert neg
    print('TC5 exact blocks, words, indefinite filters',n,total,neg)


def periodic_fragments():
    # Check the shift argument of TC1 by integer arithmetic for the
    # entire powerset of times. No assumption that an occurrence is an interval.
    examined=0
    accepted=0
    for n,r in [(8,4),(12,4),(12,6),(16,4)]:
        h=n//r
        for width in (0,1):
            for mask in range(1,1<<n):
                count=mask.bit_count()
                ballmax=0
                for i in range(n):
                    if mask>>i&1:
                        ballmax=max(ballmax,sum((mask>>((i+k)%n))&1
                                                for k in range(-width,width+1)))
                far=count*count-sum((mask>>i&1)*sum((mask>>((i+k)%n))&1
                    for k in range(-width,width+1)) for i in range(n))
                assert far>=count*(count-ballmax)
                examined+=1
                if count-ballmax>2:
                    continue
                yes=0
                for w in range(h):
                    top=max(sum((mask>>((w+j*h+i)%n))&1 for i in range(1,h))
                            for j in range(r))
                    yes+=top>=ballmax
                assert yes>=h-2*width-1
                accepted+=yes
    print('TC6 cyclic finite sets, valid cut phases',examined,accepted)


def posterior_rank():
    # Edge star with normalized masses p_i and b_i glued per hidden
    # record. Add a self-loop on each leaf. This gives PSD by construction.
    count=attained=0
    for raw in product((1,2,4),repeat=5):
        for slope in (F(1,9),F(1,2),F(1),F(2)):
            for form in range(3):
                p=[F(v,sum(raw)) for v in raw]
                b=[slope*v if form==0 else slope*(F(1,5) if form==1 else p[-1-i])
                   for i,v in enumerate(p)]
                flow=[a*y/(a+y) for a,y in zip(p,b)]
                c=sum(flow)
                assert c<=slope/(1+slope)
                if form==0:
                    assert c==slope/(1+slope)
                    attained+=1
                for t in (F(1,9),F(1,4),F(2,5),F(3,4)):
                    rates=[a/(a+y) for a,y in zip(p,b)]
                    assert sum(a/d for a,d in zip(p,rates))==1+slope
                    mass=sum(a for a,d in zip(p,rates) if d<=t)
                    assert mass<=slope*t/(1-t)
                    count+=1
    print('PK1 equality cases, PK5 and rank checks',attained,count)


def target_laws():
    # Finite PK6 diagonal approximation under positive order-N refresh.
    # Atoms include very small t and t=1. Keep all v^2 positive.
    rows = 0
    worst = F(0)
    for weights in product((F(0),F(1,16),F(1,2),F(2),F(5)),repeat=4):
        B=sum(weights)/4
        if not (0<B<=1):
            continue
        prev=None
        for n in (16,128,1024,8192):
            rv=[(b+F(1,n))/(B+F(1,n)) for b in weights]  # n times v_i²
            assert sum(rv)==4 and min(rv)>0
            rates=[1/(1+B*z) for z in rv]
            assert sum(1/t-1 for t in rates)==4*B
            err=max(abs(t-1/(1+b)) for t,b in zip(rates,weights))
            if prev is not None:
                assert err<=prev
            prev=err
            assert err<=F(3,n)
            for p in (1,2,3,7):
                assert sum(t**p for t in rates)>=4/(1+B)**p
            if n==8192:
                worst=max(worst,err)
            rows+=1
    print('PK6 finite law checks, max last error',rows,worst)


def poisson():
    # Sum the exact circle void-volume series by high precision.
    import decimal
    with decimal.localcontext() as ctx:
        ctx.prec=70
        R=decimal.Decimal
        checks=0
        for size in [64,4096,2**16,2**30,2**50]:
            l=R(size)
            for w in [-1,0,1,3,l.ln()]:
                p=(l.ln()+w)/l
                d=l*(-l*p).exp()
                est=R(0)
                for j in range(1,101):
                    vol=max(R(0),1-j*p)**(j-1)
                    est-=(-d)**j*vol/R(math.factorial(j))
                approx=1-(-d).exp()
                assert abs(est-approx)<=p*d*d*d.exp()+R("1e-59")
                for r in [8,16,32,128,1024]:
                    bound=1-(1-d/r)**r
                    assert approx<=bound<=approx+d*d/r
                    checks+=1
            print('TC7 logX',size,'test at w=loglogX',float(est))
        print('TC7 arithmetic checks',checks)


if __name__ == '__main__':
    import runpy
    for program in ['check_sync.py','check_sharp.py','check_moments.py','check_pair.py','check_clash.py']:
        runpy.run_path(str(Path(__file__).resolve().with_name(program)),run_name='__main__')
    exact_blocks()
    periodic_fragments()
    posterior_rank()
    target_laws()
    poisson()
    if '--lean' in sys.argv:
        lean()
