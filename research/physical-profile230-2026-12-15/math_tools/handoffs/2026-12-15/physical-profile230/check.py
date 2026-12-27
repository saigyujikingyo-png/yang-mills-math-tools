"""Independent deterministic finite checks for PRF. No Wilson sampling."""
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
    results = re.findall(r"'Profile230\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Profile230\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 57
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def relative_table(p):
    marg = [p.sum(axis=tuple(j for j in range(3) if j != k),keepdims=True) for k in range(3)]
    base = marg[0]*marg[1]*marg[2]
    pair = [p.sum(axis=j,keepdims=True) / base.sum(axis=j,keepdims=True) for j in range(3)]
    return p/base, np.array([np.broadcast_to(x,p.shape) for x in pair])


def drop_table(h):
    """Subset recurrence for the double permanent. Rows are B anchors."""
    from functools import lru_cache
    n = h.shape[0]
    @lru_cache(None)
    def weight(ri, rj, rk):
        if not ri:
            return 1.
        i = ri[0]
        return sum(h[i,j,k] * weight(ri[1:], rj[:a]+rj[a+1:], rk[:b]+rk[b+1:])
                   for a,j in enumerate(rj) for b,k in enumerate(rk))
    I = tuple(range(n))
    rm = [I[:i]+I[i+1:] for i in I]
    D = weight(I,I,I)
    q = np.zeros_like(h)
    for i,j,k in np.ndindex(h.shape):
        q[i,j,k] = h[i,j,k]*weight(rm[i],rm[j],rm[k])/D
    return D / math.factorial(n)**2, q


def permutations_all(h, n):
    from itertools import permutations
    p = np.array(list(permutations(range(n))))
    i,j,k = np.repeat(p,len(p),axis=0),np.arange(n),np.tile(p,(len(p),1))
    w = h[i,j,k].prod(axis=1)
    q = np.zeros_like(h)
    for a in j:
        q[:,a,:] = np.bincount(n*i[:,a]+k[:,a],weights=w,minlength=n*n).reshape(n,n)/w.sum()
    return w.mean(),q


def real_slots(p,good):
    """Go through every ordered input. Compare entropy increments before and after thinning."""
    import itertools
    support = list(np.ndindex(p.shape))
    s = p[good].sum()
    h,pair = relative_table(p)
    bound=max(max(h[y]/pair[(j,)+y],pair[(j,)+y]) for j in (0,2)
              for y in support if good[y])
    old=np.zeros(2)
    er_good=[]
    tally=0
    total=np.zeros(4)
    for n in range(1,5):
        D=np.zeros(2)
        er=np.zeros(2)
        counts=np.zeros(n+1)
        inv=np.zeros(4)
        invscores=np.zeros(4)
        shifts=np.zeros(2)
        info=np.zeros(3)
        cone=0.
        l=math.log(n)
        for ys in itertools.product(support,repeat=n):
            y=ys[0]
            sel=np.array([good[z] for z in ys])
            sub=np.flatnonzero(sel)
            k=len(sub)
            mass=math.prod(p[z] for z in ys)
            points=np.array(ys).T
            ht=h[np.ix_(*points)]
            d,q=permutations_all(ht,n)
            qr=q[0,0,0]
            W=math.log(n*n*qr)
            R=W-math.log(h[y])
            D[0]+=mass*math.log(d)
            er[0]+=mass*R
            sig=np.array([q[:,0,0].sum(),q[0,:,0].sum(),q[0,0,:].sum()])
            T=np.log(n*qr/sig)
            prices=np.log(h[y]/pair[(slice(None),)+y])
            rx,ry=R-(T[2]-prices[2]),R-(T[0]-prices[0])
            ref=math.log(h[y]/pair[(0,)+y]/pair[(2,)+y])
            est=T[0]+T[2]-W
            assert abs(est-ref-(R-rx-ry)) < 3e-12
            err=np.r_[W-min(2*l,math.log(h[y]),l+prices.min()),T-np.minimum(prices,l)]
            invscores+=mass*np.exp(-err)
            info += mass*np.array([est,ref,R])
            assert abs(W-math.log(n*n*qr))<1.e-12
            for v in (0,l/3,l,1+l):
                a,b,c=prices[0],prices[2],prices[1]
                phi=min(2*v,math.log(h[y]),v+min(a,b,c))
                real=min(v,a)+min(v,b)-phi
                curve=min(v,T[0])+min(v,T[2])-min(2*v,W,v+min(T))
                if v<=l:
                    assert abs(curve-real)<=3*max(abs(err))+1e-11
                else:
                    assert abs(curve-real)<=3*max(abs(W-math.log(h[y])),max(abs(T-prices)))+1e-11
                r=math.log(pair[(1,)+y])
                assert abs(max(real,0)-max(ref-max(a-v,0)-max(b-v,0)+max(r-v,0),0))<1e-11
            if sel[0]:
                kg,qq=permutations_all((good*h/s)[np.ix_(*points[:,sub])],k)
                Rgood=math.log(k*k*qq[0,0,0]*s/h[y])
                if k==n:
                    D[1] += mass*math.log(kg)/s**n
                    er[1]+=mass*Rgood/s**n
                counts[k]+=mass/s
                inv+=mass*np.exp(-np.array([rx,ry,R-rx,R-ry]))
                shifts+=mass/s*np.array([R,Rgood+2*math.log(n/k)-math.log(s)])
                dc=math.log((1+(bound-1)/n)/s)
                co=math.cosh((est-ref)/2)*math.cosh((rx-ry)/2)
                assert abs(co-math.exp(R/2)*np.exp(-np.array([rx,ry,R-rx,R-ry])).mean())<1e-10
                cone+=mass/s*(math.log(co)-dc-R/2)
            tally+=1
        assert np.all(np.abs(er+D-old)<2e-11)
        assert np.max(inv)<=1+(bound-1)/n+1e-10
        assert np.max(invscores-[5,2,2,2])<1e-10
        assert max(abs(counts[k]-math.comb(n-1,k-1)*s**(k-1)*(1-s)**(n-k)) for k in range(1,n+1))<1.e-10
        assert shifts[0]<=shifts[1]+1.e-10 and cone<1.e-10
        er_good.append(er[1])
        assert all(er[1]<er_good[j-1]+2*math.log(n/j)+1.e-10 for j in range(1,n+1))
        assert abs(sum(counts[k]*(er_good[k-1]+2*math.log(n/k)-math.log(s)) for k in range(1,n+1))-shifts[1])<1.e-10
        assert info[0]>=-1.e-11 and info[0]<=l+1.e-10
        total[:3]+=info
        total[3]+=shifts[0]
        assert total[0]<=total[1]+1.e-10 and total[3]<=-3*n*math.log(s)+1.e-10
        old=D
    return tally


def normalization():
    # Exact coefficient checks of the binomial tail and reciprocal mean.
    a=0
    for n in range(1,18):
        for s in [F(1,17),F(1,3),F(9,16),F(31,32),F(1)]:
            for k in range(1,n+1):
                w=sum(math.comb(t-1,k-1)*s**(k-1)*(1-s)**(t-k) for t in range(k,n+1))
                t=sum(math.comb(n,j)*s**j*(1-s)**(n-j) for j in range(k,n+1))
                assert w*s==t
                a+=1
            assert s*sum(F(n,k)*math.comb(n-1,k-1)*s**(k-1)*(1-s)**(n-k) for k in range(1,n+1))==1-(1-s)**n
    return a

def slot_sum(a,d):
    return a.sum(axis=tuple(j for j in range(3) if j!=d),keepdims=True)


def repair(a):
    n=len(a)
    t=a.copy()
    for j in range(3):
        t/=np.maximum(1,slot_sum(a,j))
    d=max(0.,n-t.sum())
    h=t.copy()
    if d>3.e-13:
        h+=math.prod(np.maximum(0.,1-slot_sum(t,j)) for j in range(3))/(d*d)
    return h,d/n


def evaluate(g,rng,count):
    # Stage the three unknown single slot factors independently.
    amp=[np.exp(rng.uniform(-2,2,len(g))) for j in range(3)]
    f=g*amp[0][:,None,None]*amp[1][None,:,None]*amp[2][None,None,:]
    n=len(g)
    _,p=drop_table(g)
    _,d=permutations_all(g,n)
    _,pp=permutations_all(f,n)
    assert abs(d-p).max()<5.e-12 and abs(pp-p).max()<1.e-11
    a=f/slot_sum(f,1)
    omega=math.log(f.max()/f.min())
    s0=(p*np.log(p/a)).sum()/n
    for l in range(2000):
        change=[]
        for axis in (0,2,1):
            b=slot_sum(a,axis)
            tv=abs(1-b).sum()/(2*n)
            change.append(tv)
            a/=b
            assert a.min()>=math.exp(-4*omega)/n**2-1.e-12
            s=(p*np.log(p/a)).sum()/n
            assert abs(s0-s+(np.log(b)).sum()/n)<2.e-10
            assert s0-s>=2*tv*tv-2.e-10
            s0=s
        count[0]+=1
        h,ex=repair(a)
        assert ex<=change[1]+2*change[2]+3.e-12
        assert max(abs(1-slot_sum(h,j)).max() for j in range(3))<1.e-10
        et=(h*np.log(h/a)).sum()/n
        assert et<ex*(1+4*omega+2*math.log(n))+1.e-10
        if l==0:
            test,t=repair(a)
            assert abs(test-h).max()<1.e-8 and t==ex
        if ex<2.e-11:
            break
    else:
        raise AssertionError('scale')
    # Reconstruct PRF34 using the finite marginal law of the observed slots.
    normal=g/g.sum()
    raw,pair=relative_table(normal)
    for z in (.37,.89,1.):
        i,j,k=np.indices((n,n,n))
        identical=(i==j)&(j==k)
        all_dist=(i!=j)&(i!=k)&(j!=k)
        f=raw/n**2
        penalty=np.zeros_like(raw)
        for l,match in enumerate((j==k,i==k,i==j)):
            select=match&~identical
            f[select]=raw[select]*z/(n*pair[l][select])
            penalty[select]=math.log(n*z)-np.log(pair[l][select])
        f[identical]=z*z
        penalty[identical]=2*math.log(n*z)-np.log(raw[identical])
        assert np.allclose(f[all_dist],raw[all_dist]/n**2)
        left=np.log(n*n*a[identical]/raw[identical]).mean()
        right=(h*(np.log(h/f)+penalty)).sum()/n-et
        assert abs(left-right)<4.e-9
        count[1]+=1
    return s0


def audit_perms():
    rng=np.random.default_rng(230)
    done=[0,0]
    vals=[]
    for n in (2,3,4,5):
        for _ in range(22):
            g=rng.integers(1,170,(n,n,n)).astype(float)
            vals.append(evaluate(g,rng,done))
    assert max(vals)>1.e-6 and min(vals)>-2.e-10
    return (len(vals),*done)


def fractional():
    # Fractional triangle extreme point; check every chamber with integer scores.
    done=0
    for a,b,c,d in product(range(-6,7),repeat=4):
        h=max(0,a,b,c,d)
        miss=max(0,a+b-d,a+c-d,b+c-d)
        assert max(2*h,a+b+c)<=2*h+miss
        for t in (0,1,5):
            base=max(0,a-t,b-t,c-t,d-2*t)
            assert max(2*h,a+b+c)<=2*base+4*t+miss
        done+=1
    # Every integral vertex triple has capacity 2. Iterate half-integers.
    for v in product(range(3),repeat=3):
        if any(sum(v)-z>2 for z in v):
            continue
        for a,b,c in product(range(-3,5),repeat=3):
            assert a*v[0]+b*v[1]+c*v[2]<=max(0,2*a,2*b,2*c,a+b+c)
            done+=1
    return done


def factorial_quad():
    # Hopf cubature for S3 vs exact moments of the real unit sphere.
    rng=np.random.default_rng(2301)
    done=0
    for degree in (2,4,7):
        nodes,mass=np.polynomial.legendre.leggauss(3*degree+1)
        z=(nodes+1)/2
        angles=2*math.pi*np.arange(6*degree+1)/(6*degree+1)
        cs,sn=np.cos(angles),np.sin(angles)
        for _ in range(80):
            a,b,c,d=map(int,rng.multinomial(int(rng.integers(0,6*degree+1)),[.25]*4))
            quad=(cs**a*sn**b).mean()*(cs**c*sn**d).mean()
            quad*=((mass/2)*z**((a+b)/2)*(1-z)**((c+d)/2)).sum()
            exact=F(0)
            if all(x%2==0 for x in (a,b,c,d)):
                m=(a+b+c+d)//2
                exact=F(math.prod(math.prod(range(1,u,2)) for u in (a,b,c,d)),
                        2**m*math.factorial(m+1))
            assert abs(quad-float(exact))<1.e-13
            done+=1
    # A full little closed S3 circle. K(q,q')=1+c q.q'.
    # Trace = 1 + 4(c/4)^p. Compare the raw ring and two-end contraction.
    nodes,mass=np.polynomial.legendre.leggauss(3)
    ang=2*math.pi*np.arange(5)/5
    x=[]; w=[]
    for z,p in zip((nodes+1)/2,mass/2):
        for a,b in product(ang,repeat=2):
            x.append([math.sqrt(z)*math.cos(a),math.sqrt(z)*math.sin(a),
                      math.sqrt(1-z)*math.cos(b),math.sqrt(1-z)*math.sin(b)])
            w.append(p/25)
    z=np.array(x)
    for c in (.1,.5,.96):
        T=(1+c*z@z.T)*np.array(w)[None,:]
        for n in (2,3,4,6,9):
            A=np.linalg.matrix_power(T,n//2)
            B=np.linalg.matrix_power(T,n-n//2)
            assert abs((A*B.T).sum()-(1+4*(c/4)**n))<1.e-13
            done+=1
    # Nonnegative Poisson tail bound with positive shifted variable.
    for beta in (.3,2.299188,2.510363,6.,10.,15.):
        for k in (4,32,256):
            m=6*4*4*8*32*k**4
            D=math.ceil(max(4*math.e*beta,math.log2(2*m*k)))-1
            assert F(1,2**(D+1))<=F(1,2*m*k)
            for x in np.linspace(0,2*beta,17):
                term=x**(D+1)/math.factorial(D+1)
                assert term*math.exp(-x)/(1-x/(D+2))<1/(2*k*m)
                done+=1
    return done


if __name__=='__main__':
    g=np.array([1,0,1,0,1,1,0,1],dtype=bool).reshape(2,2,2)
    p=np.array([9,8,47,5,1,35,3,11],float).reshape(g.shape)
    print('ordered triples, n=1..4',real_slots(p/p.sum(),g))
    print('binomial reciprocal checks',normalization())
    print('two contractions, iterations, accounting',audit_perms())
    print('fractional prices',fractional())
    print('S3 and positive tails',factorial_quad())
    if '--lean' in sys.argv:
        lean()
    assert set(sys.argv[1:])<={'--lean'}
