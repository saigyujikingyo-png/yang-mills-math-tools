"""Independent deterministic finite checks for OR1–42. No Wilson sampling."""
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
    results = re.findall(r"'Orbit173\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Orbit173\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 26
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def grids():
    cases = 0
    for s in range(2, 57):
        for t in range(1, s+1):
            m = math.ceil(s/t)
            lo = s//m
            assert 2*lo >= t and (s+m-1)//m <= t
            for j in range(m):
                a,b=j*s//m,(j+1)*s//m
                assert t <= 2*(b-a) <= 2*t
                cases += 1
    print("OR5–9     integer anchor intervals", cases)
    for j in range(1, 513):
        b=F(j)
        assert (1+1/(8*b))**3 <= 1+1/b
        assert b**5*(1/b**6+1/b**7) <= 2/b
        assert (1+1/b)**j < 3
    assert 260 < 3*107 and 48+8+2+1+48 == 107
    for cutoff,n,d in [(96,107,185),(8,63,61)]:
        assert cutoff+F(1+3*n,4)+5 <= d
        assert F(3+n,4)+5 <= d
    print("OR11–18   512 generations, two exponent budgets")


def pins():
    # Single point on a finite, noncommuting group. Six fibres. The retained
    # pin is not a random replacement independent of the trial gauge.
    import itertools
    G = list(itertools.permutations(range(3)))
    s3 = range(len(G))
    identity = 0
    table = [[G.index(tuple(G[i][x] for x in G[j])) for j in s3] for i in s3]
    inv = [table[i].index(identity) for i in s3]
    moves = [sum(a != b for a,b in enumerate(g)) for g in G]
    dot = lambda i,j: table[i][j]
    cap = lambda g,h: 4-moves[dot(g,inv[h])]
    def weight(x,h):
        return 1 + moves[dot(h,x)]
    def one(x):
        normal = sum(weight(x,h) for h in s3)
        zpin = sum(cap(p,0) for p in s3)
        val = []
        for a,g in product(range(2),s3):
            v = F(0)
            for h in s3:
                grid = F(weight(x,h),6)
                if a:
                    grid = 1-grid
                v += F(weight(x,h)*cap(g,h),normal*zpin)*grid
            val.append(v)
        return val
    marg = [one(x) for x in s3]
    for x in s3:
        assert sum(marg[x]) == 1
    assert max(marg[0]) != min(marg[0])
    count = 0
    for x,g,y,k,a in product(s3,s3,s3,s3,range(2)):
        z = dot(inv[g],dot(k,y))
        u = dot(inv[k],dot(g,x))
        # Full integrand with common uniform grid choice divided by count.
        for p,q,v,w in ((x,g,u,k),(y,k,z,g)):
            assert marg[p][6*a+q] == marg[v][6*a+w]
        count += 1
    print("OR20–22   S3 hidden gauge and pinned node identities",2*count)


def finite_cone():
    # Positive weights give primal and dual witnesses on irregular meshes.
    rng = np.random.default_rng(20261217173)
    peak=0.0
    for case in range(192):
        n = case%9+1
        m = (case+2)**2
        nd = 3 + case%7
        d = 0.03+rng.random(n)
        d /= d.sum()
        b0=np.diff(np.eye(n+1),axis=0)
        op=np.roll(np.eye(nd),1,axis=1)-np.eye(nd)
        lam=op.T@op
        mu=rng.random(n+1)+0.05
        mu /= mu.sum()
        y=rng.standard_normal((n,nd))*d[:,None]
        raw=rng.standard_normal((n,nd))
        for r in (1.,.4,.8):
            w=1. if r==1. else 1.-r
            a=np.kron((b0/(r*mu))@b0.T/m,np.eye(nd))+np.kron(np.diag(d)/w,lam)
            b=np.linalg.solve(a,y.ravel()).reshape(n,nd)
            p=(b0.T@b)/(math.sqrt(m)*r*mu[:,None])
            J=(b@op.T)/w
            r1=b0@p/math.sqrt(m)+d[:,None]*(J@op)
            dual=np.sum(b*y)
            pri=r*np.sum(mu*np.sum(p*p,axis=1))+w*np.sum(d*np.sum(J*J,axis=1))
            peak=max(peak,float(np.linalg.norm(r1-y)),float(abs(dual-pri)/(1+pri)))
            den=np.linalg.norm(b0.T@raw,axis=1).sum()/math.sqrt(m)
            den += math.sqrt(np.sum(d[:,None]*(raw@op.T)**2))
            upper=max(np.max(np.linalg.norm(p,axis=1)),
                      math.sqrt(np.sum(d[:,None]*J**2)))
            assert abs(np.sum(raw*y)) <= den*upper+1e-8
            jumps=np.linalg.norm(b0.T@raw,axis=1)
            mu0=jumps/jumps.sum()
            assert np.isclose((jumps**2/mu0).sum(),jumps.sum()**2)
            assert abs(dual - np.sum(y*b))<1e-12
        # On the zero mode a jump in and out realizes half the range.
        x=np.r_[0.,np.cumsum(y[:,0])]*math.sqrt(m)
        i,j=sorted((np.argmin(x),np.argmax(x)))
        z=np.zeros(n)
        z[i:j]=math.sqrt(m)/2
        assert abs(abs(z@y[:,0])-np.ptp(x)/2)<1e-9
    assert peak<1e-8
    print("OR28–42   576 primal/dual systems, maximum residual %.3g"%peak)


def pulses():
    rng=np.random.default_rng(173041)
    for j in range(4,11):
        K=2**j
        k=np.arange(1,K)
        C=np.cos(np.pi*k[:,None]*(np.arange(K)+.5)/K)
        assert np.max(np.abs(C@C.T-np.eye(K-1)*K/2))<1e-8
        for attempt in range(10000):
            s=rng.choice([-1.,1.],K)
            S=C@s
            if abs(S).max()>3*math.sqrt(K*math.log(K)):
                continue
            if all(4*np.sum(S[(k<=K>>l)&(k>=K>>(l+1))]**2) >=
                   K*((K>>(l+1))+1) for l in range(1,j//2+1)):
                break
        else:
            raise AssertionError("no witness")
        a=np.outer(s,[1.,-1.]).ravel()
        assert abs(np.cumsum(a)).max()==1
        A=-4*math.sqrt(2)/(np.pi*k)*np.sin(np.pi*k/(4*K))**2*S
        xx=np.arange(2*K+1)/(2*K)
        exact=-math.sqrt(2)*(np.diff(np.cos(np.pi*k[:,None]*xx),axis=1)@a)/(np.pi*k)
        assert np.max(abs(A-exact))<1e-10
        assert np.min(K*abs(A)/(np.pi*k)-abs(S)/(8*K))>=-1e-10
    print("OR36–40   pulse and cosine tests for seven dyadic lengths")


def audit():
    here = Path(__file__).resolve().parent
    codes = []
    for stem in ('ANCHOR','COUNT','DUAL'):
        s=(here/(stem+'.md')).read_text()
        codes.extend(int(x) for x in re.findall(r'\\tag\{OR(\d+)\}',s))
    assert codes==list(range(1,43)), codes
    for path in here.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)',path.read_text()):
            if '://' not in target:
                assert (here/target.split('#')[0]).is_file(), (path,target)
    print('OR1–42    numbers and local sources checked')


if __name__=='__main__':
    grids()
    pins()
    finite_cone()
    pulses()
    audit()
    if '--lean' in sys.argv:
        lean()
    print('PASS finite checks only, no Wilson production ensemble.')
