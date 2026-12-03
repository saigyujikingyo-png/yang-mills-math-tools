"""Integer enclosures for the infinite four-dimensional massless lattice Green function."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial, isqrt, lcm
import json

B = 1 << 224
G = 1 << 42
M = 20
N = 24
# Extended from mirror-width for all adjacent time pairs n=1,...,4.


def conv(a, b):
    out = [0] * (len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def integrate_weights():
    w = []
    for i in range(M+1):
        p, den = [1], 1
        for j in range(M+1):
            if i != j:
                p = conv(p, [-j,M])
                den *= i-j
        w.append(sum(Q(a,(j+1)*den) for j,a in enumerate(p)))
    for j in range(M+1):
        assert sum(v*Q(i,M)**j for i,v in enumerate(w)) == Q(1,j+1)
    assert sum(map(abs,w)) < 1 << 12
    den = lcm(*(t.denominator for t in w))
    nodes = {}
    # Width 1/8 in [0,1] then eight equal panels per dyadic octave to 2^40.
    for a,h in [(0,1)] + [(1<<i,1<<i) for i in range(40)]:
        for s in range(8):
            for j,v in enumerate(w):
                p=8*M*a+(s*M+j)*h
                nodes[p]=nodes.get(p,0)+h*int(v*den)
    assert sum(nodes.values())==8*den*2**40
    assert Q(factorial(M),(8*M)**(M+1))*2**40 < Q(1,2**52)
    assert Q(1,M**(M+1)*(M+1)) < Q(1,2**90)
    return nodes,8*den


def atan(a):
    x=sum(Q((-1)**j,(2*j+1)*a**(2*j+1)) for j in range(70))
    return x,x+Q(1,141*a**141)


def pi():
    l,u=atan(5)
    x,y=atan(239)
    t=int((16*l-4*y)*B)
    assert t<=B*(16*l-4*y)<B*(16*u-4*x)<t+2
    return t


PI=pi()


def small(p,q):
    # Floors in units 1/B. Orders above the common cut have a Poisson tail.
    if p==0:
        return [B]+[0]*32
    n=max(180,(4*p+q-1)//q)
    v=z=B
    for j in range(1,n+1):
        v=v*p//(q*j)
        z+=v
    out=[]
    for m in range(33):
        v=(B*p**m)//((2*q)**m*factorial(m))
        a=v
        for i in range(1,n//2+1):
            v=v*p*p//(4*q*q*i*(m+i))
            a+=v
        out.append((B*a)//z)
    return out


def asymptotic():
    # Chebyshev T_m(1-y/x), binomial series and exact gamma ratios.
    t=[[1],[1,-1]]
    for _ in range(2,33):
        a=conv(t[-1],[2,-2])
        for j,v in enumerate(t[-2]):
            a[j]-=v
        t.append(a)
    out=[]
    for p in t:
        z=conv(p,[Q(comb(2*j,j),8**j) for j in range(N)])
        z=[a*Q(factorial(2*i),4**i*factorial(i)) for i,a in enumerate(z)]
        assert all((v*B).denominator==1 for v in z)
        assert sum(abs(x)*Q(2,512)**i for i,x in enumerate(z)) < 8
        out.append(list(map(lambda v:int(v*B),z)))
    assert 2*Q(factorial(2*N),4**N*factorial(N)*(2*512)**N)<Q(1,2**139)
    return out


C=asymptotic()


def large(p,q):
    # Integer Horner rule at x=p/q>=512.
    inv=isqrt(B**3*q//(2*PI*p))
    out=[]
    for row in C:
        v=0
        for a in reversed(row):
            v=a+(v*q)//p
        assert abs(v)<8*B
        out.append(inv*v//B)
    return out


def compute():
    nodes,den=integrate_weights()
    # A common roundoff/tail bound at each Bessel input.
    # For n>=180 and n>=4x, actual ratio exp(1)/4<11/16.
    # Over the small branch, after normalizing the tails gain e^-x.
    assert 8*Q(11,16)**180*Q(2,5)**45 < Q(1,2**131)
    assert 2**40*2**12*8*Q(1,2**126)<Q(1,2**70)
    # Tuples for the odd Gram and the cross pairs only.
    keys=[(*t,0) for t in combinations_with_replacement(range(33),3)]
    keys += [(*t,h) for t in combinations_with_replacement(range(18),3) for h in range(1,6)]
    keys += [(*t,h) for h in range(6,11) for t in [(0,0,0),(0,1,1)]]
    # Symmetry of all four axes is used only within the free-field integral.
    uniq=sorted({tuple(sorted(t)) for t in keys})
    totals=[0]*len(uniq)
    for p,nw in nodes.items():
        if not nw:continue
        x=small(p,8*M) if p<512*8*M else large(p,8*M)
        assert max(x)<=B+1000 and min(x)>=-1000
        xx=[[a*b for b in x] for a in x]
        wx=[[nw*v for v in row] for row in xx]
        for i,(a,b,c,h) in enumerate(uniq):
            totals[i] += wx[a][b]*xx[c][h]
    values={t:(v*G)//(2*den*B**4) for t,v in zip(uniq,totals)}
    data={','.join(map(str,t)):values[tuple(sorted(t))] for t in keys}
    assert 0<data['0,0,0,0']<G
    assert Q(1,2**41)+Q(1,2**52)+Q(1,2**70)+Q(1,G)<Q(1,2**40)
    return dict(scale=G,error_units=4,quadrature_nodes=len(nodes),green=data)


if __name__=='__main__':
    print(json.dumps(compute(),indent=2))
