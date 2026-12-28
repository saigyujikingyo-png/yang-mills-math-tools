"""ALS finite certificate checks.  All files including Mathlib are read only."""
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
    results = re.findall(r"'AliasTight249\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'AliasTight249\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 39
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def mesh():
    """Integer arithmetic only, across both parities of n/4 and n=2 mod 4."""
    count = odd = 0
    for K, A in product(range(1, 13), (8, 9, 17, 33)):
        L = math.factorial(K)
        H = 2*A*A*L**5
        R = A*L*K
        for offset in (0, 2, 4, 8, 100, H, H+2, H+4):
            n = 64*(H+R**4)+offset
            N = H*((n+H-1)//H)
            for a, j in product(range(1, K+1), repeat=2):
                r, d = A*L*j, L//a
                assert N % (2*L*r*r) == 0 and a*d == L
                m = N-2*r**3
                g, rem = divmod(m, 2*L*r**2)
                assert not rem
                b = 2*L*r*(r+1)*g
                h = a*g+r+1
                q = 2*d*r*(r+1)
                p = b+q
                assert m*(r+1) == b*r and q <= 3*R**3
                assert p == q*(a*g+1) and b == q*a*g and p-m == 2*d*r*h
                assert h-(a*g+1)==r and h-a*g==r+1
                assert n <= N < n+H and all(t % 2 == 0 and n <= 2*t <= 4*n
                                            for t in (m,n,N,N+2,b,p))
                paths = ((n,N+2,1),(m,N+2,r+1),(m,p,h),(N,p,r))
                assert all(lo <= hi and (hi-lo) % (2*step) == 0 and
                           4*step <= lo for lo,hi,step in paths)
                assert (N+2-m)//(2*(r+1)) == r*r-r+1
                assert (p-N)//(2*r) == L*g+d*(r+1)-r*r
                price=sum(hi-lo for lo,hi,_ in paths)
                assert price==N-n+4+2*(N//r)-4*r*r+2*q
                assert A*price<=A*(H+4+6*R**3)+2*N
                count+=1
                odd+=int(n%8==4)
    return count, odd


def returns():
    count = 0
    for J,P in ((1,3),(1,5),(2,2),(2,3),(3,2)):
        K = P**(2*J)
        for den in range(2,102):
            phases = [(den//2 + t**3 + 17*t + 11) % den for t in range(2*J)]
            bins = {}
            for power in range(K+1):
                pos = tuple(P*(power*h%den)//den for h in phases)
                if pos in bins:
                    jump=power-bins[pos]
                    assert 1 <= jump <= K
                    assert all(P*min(jump*h%den,(-jump*h)%den)<den for h in phases)
                    count+=1
                    break
                bins[pos]=power
            else:
                raise AssertionError("pigeonhole principle failed")
    return count


def bits(n):
    return np.array(list(product((-1,1),repeat=n)),dtype=np.int64)


def cut(t,n,h):
    """Nearest-neighbour spin weight 2 or 1. Ordinary transfer with one twist."""
    X=bits(n)
    bonds=np.sum(X==np.roll(X,1,axis=1),axis=1)
    exponent=bonds[:,None]+np.sum(X[:,None,:]==X[None,:,:],axis=2)
    S=np.left_shift(1,exponent).astype(object)
    return twisted(S,t,X,h)


def twisted(S,t,X,h):
    pos={tuple(a):i for i,a in enumerate(X)}
    P=np.linalg.matrix_power(S,t)
    return sum(P[i,pos[tuple(np.roll(a,h))]] for i,a in enumerate(X))


def cuts():
    compares=swaps=0
    for n,h in ((2,1),(4,1),(4,2),(6,1)):
        l=n+h
        X=bits(l)
        exponent=sum(np.sum(X[:,None,:]==np.roll(X,j,axis=1)[None,:,:],axis=2)
                     for j in (0,1))
        M=np.left_shift(1,exponent).astype(object)
        D=M@M.T
        for m,sign in ((n,-1),(n+2*h,1)):
            assert cut(l,m,sign*h)==twisted(D,m//2,X,m//2)
            compares+=1
    for q in (2,3,4):
        for t in range(2,8//q+1):
            for g in range(1,8//q):
                for step in (g,g+1):
                    assert cut(t,q*step,step)==cut(step,q*t,t)
                    swaps+=1
    return compares,swaps


def thresholds():
    total=0
    for den in range(1,112):
        for i in range(den+1):
            x=F(i,den)
            fee=x*(1-x)**2
            assert fee-F(400,9261)==(x-F(1,21))*(F(16,21)-x)*(F(25,21)-x)
            keep=int(x>F(16,21))
            if fee<F(400,9261):
                assert keep or x<F(1,21)
                assert abs(keep-(3*x*x-2*x**3))<=F(53,16)*fee
                if keep:
                    assert 4*x-3>F(1,21)
            total+=1
    cycles=0
    for n in range(2,109):
        for h in range(1,n):
            seen=set()
            j=h
            while j not in seen:
                seen.add(j)
                j=2*j%n
            # Defect at least 3/2 exactly when 1/3 <= j/n <= 2/3.
            assert any(n<=3*j<=2*n for j in seen)
            cycles+=1
    return total,cycles


def signs():
    """Exact rational recovery with centre and independent reflection signs."""
    count=0
    labels=tuple(product((-1,1),repeat=6))
    for t in (650,999,2000,8000):
        eig=[F(t-1,t) if i%11==1 else F(1,t*t) for i in range(64)]
        eig[0]=F(1)
        fee=sum(x*(1-x)**2 for x in eig)
        assert fee < F(400,9261)
        for k in (2,3):
            twist=[sum(x**k*math.prod(s for s,h in zip(label,mask) if h<0)
                       for label,x in zip(labels,eig)) for mask in labels]
            table=[sum(val*math.prod(s for s,h in zip(label,mask) if h<0)
                       for val,mask in zip(twist,labels))/64 for label in labels]
            assert table==[x**k for x in eig]
            if k==2:
                first=table
        for x,v,w in zip(eig,first,table):
            assert abs(3*v-2*w-int(x>F(16,21)))<=F(53,16)*fee
            count+=1
    return count


def permutations(n):
    I=np.eye(n)
    return I, np.roll(I,1,axis=0), I[(-np.arange(n))%n]


def seams():
    count=adaptive=0
    for n in (4,6,8,10,12):
        I,U,R=permutations(n)
        B=(I*.52+.24*(U+U.T))
        for s in (1,3,9):
            S=np.linalg.matrix_power(B,s)
            z=np.trace(S)
            d=z-np.trace(U@S)
            powers=[np.linalg.matrix_power(U,t) for t in range(n)]
            wall=np.diag(S)/z
            ratios=np.array([np.diag(F@V@S)/np.diag(S) for F in (I,R)
                             for V in powers]).reshape(2,n,n)
            # For reflections the opposite convention reverses l, so include both signs.
            for J in range(n//2+1):
                best=np.max([np.max(abs(ratios-np.roll(ratios,l,axis=1))**2,axis=(0,1))
                             for l in range(-J,J+1)],axis=0)
                envelopes=np.max([2*(1-np.diag(V@S)/np.diag(S))
                                  for V in powers[:J+1]],axis=0)
                assert np.all(best<=envelopes+2e-12)
                assert wall@best<=2*J**2*d/z+2e-12
                adaptive+=1
            for C in (I,np.linalg.matrix_power(U,n//2)):
                folds=[C@np.linalg.matrix_power(U,t)@R for t in range(n)]
                traces=[np.trace(F@S) for F in folds]
                for a,b in product(range(n),repeat=2):
                    h=min((a-b)%n,(b-a)%n)
                    V=np.linalg.matrix_power(U,a-b if a>=b else a-b+n)
                    assert np.array_equal(folds[a]@folds[b],V)
                    assert abs(traces[a]-traces[b])<=d*((a-b)%2)+2e-12
                    assert z-np.trace(V@S)<=h*h*d+2e-12
                    diff=(folds[a]-folds[b])@S
                    assert np.linalg.norm(diff,ord='nuc')<=h*math.sqrt(2*z*d)+2e-12
                    # Two gaps, observe all endpoints. Change just the first fold.
                    right=(R@S).T
                    variation=np.sum(abs(diff)*right)
                    assert variation<=np.linalg.norm(diff,ord='nuc')+2e-12
                    count+=1
    return count,adaptive


def red_team():
    # Order two on a strictly positive two-state kernel, threshold approached from above.
    for k in range(5,30):
        x=F(16,21)+F(1,10*k)
        assert x*(1-x)**2<F(400,9261) and 2*x>F(32,21)
        assert (2*x)/(1+x)<1
    # A swap hidden on every fixed aligned denominator along n=4*j!.
    for j in range(1,16):
        n=4*math.factorial(j)
        assert all(n%q==0 and (n//q)%2==0 for q in range(1,j+1))
    I,U,_=permutations(16)
    S=np.linalg.matrix_power(.5*I+.25*(U+U.T),5)
    assert np.trace((I-U)@S)<32/21
    assert np.trace(S@(I-S)@(I-S))>400/9261
    assert sorted(np.linalg.eigvalsh(S))[-2]>16/21
    j=np.arange(16)
    S=(1+2*.999*np.cos(2*np.pi*(j[:,None]-j[None,:])/16))/16
    assert np.min(S)<-.06 and np.min(np.linalg.eigvalsh(S))>-1e-12
    assert np.trace((I-U)@S)<32/21 and np.trace(S@(I-S)@(I-S))<400/9261
    assert np.linalg.norm((I-U)@S)>0.1
    return 25,15,2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    print("ALS mesh / with n/4 odd",mesh())
    print("ALS simultaneous phase returns",returns())
    print("ALS integer diagonal / swapped spin traces",cuts())
    print("ALS exact scalar bands / doubling orbits",thresholds())
    print("ALS signed ranks",signs())
    print("ALS one fold and two folds / adaptive wall choices",seams())
    print("ALS threshold, alias, missing hypotheses",red_team())
    if "--lean" in sys.argv[1:]:
        lean()
