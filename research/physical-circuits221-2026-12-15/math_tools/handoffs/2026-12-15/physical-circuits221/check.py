"""Independent deterministic finite checks for CI. No Wilson sampling."""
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
    results = re.findall(r"'Circuits221\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Circuits221\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 39
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)



from itertools import permutations, combinations
from functools import lru_cache


@lru_cache(None)
def perms(k):
    return tuple((p, (-1)**sum(p[i] > p[j] for i in range(k) for j in range(i+1,k)))
                 for p in permutations(range(k)))


def vals(a, left, right):
    return [(math.prod(int(a[left[i], right[j]]) for i, j in enumerate(p)), s)
            for p, s in perms(len(left))]


def det(a):
    return sum(v*s for v,s in vals(a, range(len(a)),range(len(a))))


def batch(a, n, t):
    """Integer weights. Keep repeated slots, normalize only after summing."""
    count = obs = parity = whole = nm = restricted = high = 0
    bias2 = collision = F(0)
    rows = list(map(int,a.sum(axis=1)))
    cols = list(map(int,a.sum(axis=0)))
    norm = sum(rows)
    mask = (a*norm > t*np.outer(rows,cols)).astype(np.int64)
    for i,j in np.ndindex(a.shape):
        high += int(a[i,j])*int(mask[i,j])
    deck = list(product(range(len(rows)), repeat=n))
    deck2 = list(product(range(len(cols)), repeat=n))
    for x in deck:
        for y in deck2:
            z = vals(a,x,y)
            per = sum(v for v,_ in z)
            if not per:
                continue
            count += 1
            d = sum(v*s for v,s in z)
            obs += per
            parity += abs(d)
            whole += max(v for v,s in z)
            bias2 += F(d*d,per)
            collision += F(sum(v*v for v,s in z),per)
            match = sum(v for v,_ in vals(mask,x,y))
            nm += match*per
            restricted += abs(d)*bool(match)
    den = math.factorial(n)*norm**n
    assert obs == den
    q = F(high,norm)
    D,T,R,M,N,C = (F(num,den) for num in (parity,bias2,collision,whole,nm,restricted))
    assert 0 <= D**2 <= T <= D <= 1 and F(1,math.factorial(n)) <= R <= M <= 1
    assert C**2 <= T*N and q**(2*n) <= R*N
    assert C >= math.prod(max(0,q-F(245*i,8*t)) for i in range(n))
    assert M <= sum(math.comb(n,j)*q**(n-j)*F(t**j,math.factorial(j))
                    for j in range(n+1))
    if t >= n:
        assert float(N) <= float(q)*(float(q)+n/t)**(n-1) + 1.e-12
    return D,T,R,M,count


def circuits():
    cases = [
        [[3,0,0],[0,3,0],[0,0,3]], [[11,1],[2,7]], [[1,1,1],[1,1,1]],
        [[999,1,2],[3,25,1],[1,2,12]], [[13,2,1],[3,31,4],[5,11,91]],
        [[11,2,1,9],[1,13,4,1],[1,3,9,3],[8,1,4,15]]
    ]
    cases = list(map(np.array,cases))
    count = 0
    for a in cases:
        seq=[F(1)]
        for n in range(1,5):
            for t in [1,2,5,37,201]:
                d,z,r,m,k = batch(a,n,t)
                count += k
            assert d == math.factorial(n)*F(sum(
                abs(sum(v*s for v,s in vals(a,x,y)))
                for x in combinations(range(len(a)),n)
                for y in combinations(range(a.shape[1]),n)), int(a.sum())**n)
            seq.append(d)
            assert all(seq[n]<=seq[i]*seq[n-i] for i in range(n+1))
            if n > min(a.shape):
                assert z == d == 0 < r
    print("CI1–12 exact slot and cycle checks, positive weight decks",count)


def schur():
    """Signed full graph, exact Schur steps with both column mask and pivot."""
    rng=np.random.default_rng(221734)
    checks=0
    for size in (2,3,4,5):
        for j in range(110):
            p=rng.integers(1,13,(size,size))*1.
            p[range(size),rng.permutation(size)] += rng.integers(50,201,size)
            p/=p.sum()
            mu,nu=p.sum(axis=1),p.sum(axis=0)
            base=np.outer(mu,nu)
            l=p/base
            u=1.+j%3
            mask=l>u
            k=l+rng.normal(0,0.15 if j%5 else .8,p.shape)
            delta=np.sum(abs(k-l)*base)
            row=abs(k)@nu
            col=mu@abs(k)
            ok=mask & (abs(k)>=2*l/3) & (row[:,None]<=1.5) & (col[None,:]<=1.5)
            assert np.sum(abs(k)*base*ok)>=p[mask].sum()-7*delta-1e-10
            for x,y in zip(*np.where(ok)):
                rem=k-np.outer(k[:,y],k[x])/k[x,y]
                rem[:,mask[x]]=0
                assert np.sum(abs(rem-l)*base)<=delta+35/(8*u)+1e-9
                ids=[h for h in range(size) if h!=x]
                js=[h for h in range(size) if h!=y]
                sq=np.linalg.det(rem[np.ix_(ids,js)])
                close(abs(sq*k[x,y]),abs(np.linalg.det(k))*(mask[x].sum()==1))
                checks+=1
    assert checks>900
    print("CI6–7 signed pivots including column mask", checks)


def cycles():
    ncases=0
    for n in [1,2,3,4,9,11,23,35,53]:
        for den in (1,2,5,10,40):
            x=F(1,den**2)
            for i in range(11):
                q=F(i,10)
                b=[F(1)]
                z=q+x
                for j in range(1,n+1):
                    b.append(q*b[-1]+q*sum(x**(k-1)*b[j-k] for k in range(2,j+1)))
                    assert b[j]==q*z**(j-1)
                assert max(0,q-F(245,8)*x)**2/z>=q-F(249,4)*x
                ncases+=1
    # Nonvacuous restricted minor bound. On a uniform alphabet all right matches
    # are forced if the n symbols are distinct.
    for n in [2,5,8,16,32,64]:
        for m in [200*n,2000*n,20000*n]:
            d=F(math.prod(m-i for i in range(n)),m**n)
            assert d>=math.prod(1-F(245*i,8*(m-1)) for i in range(n))>0
            assert d<=1-F(1,m)
    print("CI8–11 rational long-cycle bounds", ncases, "diffuse diagonal tests", 18)

def pair_kernels(K, n):
    """Unnormalized tensors, (det,per) divided by n factorial."""
    X=list(product(range(K.shape[0]),repeat=n))
    Y=list(product(range(K.shape[1]),repeat=n))
    k=np.array(X)
    bins=[np.zeros((len(X),len(Y))) for _ in range(2)]
    for p,s in perms(n):
        z=K[k[:,None,:],np.array(Y)[None,:,p]].prod(axis=-1)
        bins[0]+=s*z
        bins[1]+=z
    return [x/math.factorial(n) for x in bins]


def layer_tests():
    # Two unequal positive arms with separate endpoint weights.
    rng=np.random.default_rng(425221)
    cases=0
    for a in range(12):
        for n in [2,3,4]:
            width=max(3,n)
            K,L,M = [(rng.uniform(.2,5.,size=(width,width))/5)**2 for _ in range(3)]
            A,B=pair_kernels(K,n)
            C,D=pair_kernels(L,n)
            G,J=pair_kernels(M,n)
            P,Q=pair_kernels(K@L@M,n)
            P1,Q1=pair_kernels(L@M,n)
            close(A@C@G,P)
            close(B@D@J,Q)
            Z=Q.sum()
            T=((P/Q)**2*Q).sum()/Z
            T1=(((A/B)**2*B)@((P1/Q1)**2*Q1)).sum()/Z
            T2=(((A/B)**2*B)@((C/D)**2*D)@((G/J)**2*J)).sum()/Z
            assert T<=T1+1.e-10 and T1<=T2+1.e-10 and T2<=1+1.e-10
            # Square gain by explicitly summing the first reveal.
            gain=sum((B[:,j,None]*Q1[None,j,:]*
                      ((A[:,j,None]/B[:,j,None])*(P1[None,j,:]/Q1[None,j,:])
                       -P/Q)**2).sum() for j in range(len(C)))/Z
            close(T1-T,gain)
            r,c=rng.uniform(.3,3.,size=(2,width))
            U,V=pair_kernels(r[:,None]*K*c,n)
            close(U/V,A/B)
            cases+=1
    print("CI15–16 noncommuting positive products and reveal budgets",cases)


def z2_fold():
    """A finite gauge check. One open spatial square, periodic time.
    Gauge-summed electric transfer, spatial weights w(p)=(2,1).
    Fix the vertical edge at vertex 0 on the outbound half and let
    a second vertex be pinned at nonconstant values. Use both arms.
    """
    states=tuple(product([-1,1],repeat=4))
    mat=[]
    for v in [None,1,-1]:
        raw=[]
        for a in states:
            row=[]
            for b in states:
                total=0
                for t in states:
                    if v is not None and (t[0]!=1 or t[1]!=v):
                        continue
                    total+=math.prod(2 if a[i]*b[i]*t[i]*t[(i+1)%4]==1 else 1
                                     for i in range(4))
                row.append(total*(2 if math.prod(b)==1 else 1))
            raw.append(row)
        mat.append(np.array(raw,dtype=object))
    M,P,N=mat
    # On both arms throw spatial factors to the arrival wall, then fix
    # the two duplicated/missing terminal factors.
    w=np.array([2 if math.prod(s)==1 else 1 for s in states],dtype=object)
    A=P@N
    B=M@M
    full=A*B.T
    assert np.array_equal(A*B*w[:,None],full*w[None,:])
    # Complete sum over 2x2 folded intermediate states, using integer weights.
    H=np.array([np.outer(P[i,:],M[i,:]).flatten() for i in range(16)],dtype=object)
    J=np.array([np.outer(N[:,j],M[:,j]).flatten() for j in range(16)],dtype=object).T
    assert np.array_equal((H@J)*w[:,None],full*w[None,:])
    # n=2: Cauchy-Binet and unsigned permanent convolution; repetitions count.
    ns=0
    for i,k in [(0,1),(0,7),(3,11),(10,15)]:
        for j,l in [(1,2),(5,8),(10,14)]:
            a,b=H[i],H[k]
            c,d=J[:,j],J[:,l]
            for sign in [1,-1]:
                q=np.outer(a,b)+sign*np.outer(b,a)
                r=np.outer(c,d)+sign*np.outer(d,c)
                assert (q*r).sum()==2*((a@c)*(b@d)+sign*(a@d)*(b@c))
                ns+=1
    # A conditional label transposition on the true root.
    root=np.array(full,dtype=float)
    root/=root.sum()
    TT=0.
    alt=0.
    for i,k,j,l in product(range(16),repeat=4):
        v=root[i,j]*root[k,l]
        z=root[i,l]*root[k,j]
        m=(v-z)/(v+z)
        TT+=v*m*m
        alt+=v*m
    close(TT,alt)
    assert 0<TT<1
    print("Z2 one open spatial square, exact folded arm checks",ns,
          "posterior parity second moment %.12g"%TT)


def mixed_masks():
    # independent label shifts on dyadic groups. Integrate out all proper
    # subfamilies and use inclusion-exclusion on actual ordered kernels.
    counts=0
    for N in [4,8,16,32]:
        U=np.ones((N,N))/N
        e=np.arange(N)
        a=.77
        labels=[1,2,3,0,1]
        for b in range(1,6):
            residual=np.zeros_like(U)
            for mask in product((0,1),repeat=b):
                z=np.eye(N)
                for i,on in enumerate(mask):
                    z=z@(a*np.eye(N)[e^labels[i]]+(1-a)*U if on else U)
                residual+=(-1)**(b-sum(mask))*z
            g=0
            for h in labels[:b]:
                g^=h
            close(residual,a**b*(np.eye(N)[e^g]-U))
            # The signed table has vanished margins, not a probability.
            close(residual.sum(axis=1),0)
            # D2 by all minors.
            minor=np.abs(residual[:,None,:,None]*residual[None,:,None,:]-
                         residual[:,None,None,:]*residual[None,:,:,None])
            D2=minor.sum()/(2*N*N)
            assert D2>0
            counts+=1
    print("CI21–23 all proper removals and signed minor checks",counts)


if __name__=='__main__':
    circuits()
    cycles()
    schur()
    layer_tests()
    z2_fold()
    mixed_masks()
    if '--lean' in sys.argv:
        lean()
    print('CI complete')
