"""Exact finite checks of the posterior and centre comparisons."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import isqrt
from random import Random


def tr(a):
    return list(zip(*a))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def powers(A):
    @lru_cache(None)
    def power(n):
        if n == 0:
            return [[int(x == y) for y in range(len(A))] for x in range(len(A))]
        return mm(A,power(n-1))
    return power


def mass(power,t):
    return sum(r[i] for i,r in enumerate(power(t)))


def joint(power,t,sites):
    # sites in report order, not necessarily circle order
    m = len(sites)
    S = [x%t for x in sites]
    assert len(set(S)) == m and len(S) >= 2
    I = sorted(range(m),key=S.__getitem__)
    pairs = list(zip(I,I[1:]+I[:1]))
    bonds = [(x,y,power((S[y]-S[x])%t)) for x,y in pairs]
    z = mass(power,t)
    p = {}
    for v in product(range(len(power(1))),repeat=m):
        a = 1
        for x,y,K in bonds:
            a *= K[v[x]][v[y]]
        p[v] = F(a,z)
    assert sum(p.values()) == 1
    return p


def reduce_law(p,report):
    res = defaultdict(F)
    for x,y in p.items():
        res[report(x)] += y
    return dict(res)


def exch(p,s):
    assert all(s(s(x)) == x for x in p)
    return sum((w-p[s(x)])**2/(w+p[s(x)]) for x,w in p.items())/2


def flip(x):
    return (x[0],x[2],x[1],*x[3:])


def a_enclose(p):
    scale = 10**30
    a = 0
    for x,v in p.items():
        y = v*p[flip(x)]
        a += isqrt((y.numerator*scale**2)//y.denominator)
    return F(a,scale),F(a+len(p),scale)


def square():
    rng = Random(8107)
    counts = [0]*4
    for dim in range(2,6):
        for sample in range(4):
            x = [[rng.randrange(1,14) for j in range(dim)] for i in range(dim)]
            A = mm(x,tr(x))
            for i in range(dim):
                A[i][i] += rng.randrange(1,25)
            K = powers(A)
            for l,d,r in product((1,2,4),(1,3),(0,1,2,5)):
                t = 2*l+2*d+r
                near = joint(K,t,[0,l,l+d])
                far = joint(K,t,[0,l,-l-d])
                for z in range(-1,dim):
                    def select(p):
                        a = {k:y for k,y in p.items() if z<0 or k[0] == z}
                        m = sum(a.values())
                        return {k:x/m for k,x in a.items()}
                    n,f = select(near),select(far)
                    tn,tf = exch(n,flip),exch(f,flip)
                    assert tf <= 1-(1-tn)**4 <= 4*tn
                    counts[0] += 1
                    if r == 0:
                        assert n == f
                        counts[1] += 1
                    else:
                        assert a_enclose(f)[0]>=a_enclose(n)[1]**2
                        counts[2] += 1
                    if z>=0:
                        B = K(r)
                        p = K(l+d)[z]
                        q = K(l+d+r)[z]
                        h = [rng.randrange(1,12) for i in range(dim)]
                        norm = sum(i*j for i,j in zip(p,q))
                        v = sum(F(p[i]*q[i]**2*h[i],sum(B[i][j]*p[j]*h[j]
                            for j in range(dim))) for i in range(dim))
                        assert v<=norm
                        counts[3]+=1
    return counts


def fixed(A,B):
    # two charges, simultaneous flips of all four states
    assert A[0][0]*A[1][1] > A[0][1]**2
    assert B[0][0]*B[1][1] > B[0][1]**2
    M = [[A[x//2][y//2]+(-1)**(x^y)*B[x//2][y//2]
         for y in range(4)] for x in range(4)]
    assert min(map(min,M))>0
    N = [[a-b*((-1)**(x^y)) for y,(a,b) in enumerate(zip(row,
         (B[x//2][j//2] for j in range(4))))] for x,row in enumerate(M)]
    assert mm(M,N)==mm(N,N)
    return powers(M),powers(N)


def full():
    cnt = [0]*6
    out = []
    for case,(A,B) in enumerate([([[4,1],[1,4]],[[2,0],[0,1]]),
            ([[8,4],[4,7]],[[5,-2],[-2,5]]),([[9,1],[1,6]],[[8,0],[0,2]])]):
        K,U = fixed(A,B)
        for r in range(1,20):
            if not case:
                assert U(r)[0][0]*4==mass(U,r)
                assert K(r)[0][0]*4>mass(K,r)
                cnt[0]+=1
        for t,l in [(12,1),(16,2),(20,3)]:
            ratio = F(mass(K,t),mass(U,t))
            assert 1<=ratio<=2
            L=t//2
            w = lambda x,y: ratio*U(L)[x][y]/K(L)[x][y]
            p = joint(K,t,[0,L])
            for a,b in enumerate((1,1,ratio)):
                assert sum(m*w(*x)**a for x,m in p.items())==b
                cnt[1]+=1
            for d in (1,2):
                if l+d>=t//4:
                    continue
                for third in (l+d,-l-d):
                    triple=[0,l,third]
                    t0=joint(U,t,triple)
                    proj=exch(t0,flip)
                    raw=joint(K,t,triple+[-t//4,t//4])
                    hidden=lambda x: tuple(i//2 for i in x[:3])+x[3:]
                    obs=reduce_law(raw,hidden)
                    weighted=reduce_law({x:y*w(*x[-2:]) for x,y in raw.items()},
                                        lambda x:hidden(x)[:3])
                    assert weighted==reduce_law(t0,lambda x:hidden(x))
                    assert proj**2<=ratio*exch(obs,flip)
                    cnt[2]+=1
                    if third < 0:
                        continue
                    p5=joint(K,t,triple+[-l,-l-d])
                    r5=reduce_law(p5,lambda x:tuple(i//2 for i in x))
                    val=exch(r5,flip)
                    f={x:(u-t0[flip(x)])/(u+t0[flip(x)]) for x,u in t0.items()}
                    assert sum(u*f[x] for x,u in t0.items())==proj
                    moment=sum(u*f[x[:3]]*f[(x[0],*x[3:])] for x,u in p5.items())
                    assert proj**2<=ratio*moment and moment**2<=val
                    assert max(proj**4/ratio**2,proj**3/(2*ratio))<=val
                    cnt[3]+=1
                    if d==1:
                        out.append([t,l]+[int(x*10**10) for x in (proj,moment,val)])
            # independently randomised time directions remove a false signal
            pair=joint(K,t,[0,1,2,3])
            swap=lambda x:x[2:]+x[:2]
            a=exch(pair,swap)
            assert a>0
            folded=reduce_law(pair,lambda x:tuple(sorted(x[:2]))+tuple(sorted(x[2:])))
            assert exch(folded,swap)==0
            cnt[4]+=1
    # Monotonicity of endpoint observations, keeping the signs hidden.
    K=powers([[6,2],[2,3]])
    for base in range(1,6):
        for l in range(7,11):
            t=5*l+base
            pos=joint(K,t,[0,l,2*l])
            old=exch(pos,flip)
            for h in (1,2,3):
                paired=joint(K,t,[z+s for z in (0,l,2*l) for s in (-h,h)])
                reported=reduce_law(paired,lambda x:tuple(
                    tuple(sorted(x[j:j+2])) for j in (0,2,4)))
                new=exch(reported,flip)
                assert old<=new<=1
                cnt[5]+=1
                old=new
    return cnt,out


if __name__=='__main__':
    print(json.dumps(dict(tests=square(),projection=full()),sort_keys=True))
