"""Finite checks for the exterior-power argument. Python 3, no dependencies."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as multicomb
from itertools import product, combinations
from math import comb, factorial, prod
from collections import Counter
from functools import lru_cache
from random import Random

@lru_cache(None)
def partitions(h):
    def visit(n, top):
        if not n:
            yield ()
        for v in range(1, min(n, top) + 1):
            for w in visit(n-v, v):
                yield (v,)+w
    out=[]
    for part in visit(h, h):
        cnt=tuple(sorted(Counter(part).items()))
        coeff=Q((-1)**(h-len(part)), prod(a**b*factorial(b) for a,b in cnt))
        out.append((cnt, coeff))
    assert sum(abs(q) for _,q in out)==1
    return tuple(out)

def coeff(h,p):
    return sum(q*prod(p[a-1]**b for a,b in C) for C,q in partitions(h))

def elementary(v,h):
    p=[1]+[0]*h
    for x in v:
        for j in range(h,0,-1):
            p[j]+=p[j-1]*x
    return p[h]

def delta_from_sums(moments):
    """Raw Z(j*s), on one common spatial box. Requires exact/rational inputs."""
    z=list(map(Q,moments))
    assert z[0]>0
    e=[Q(1)]
    for j in range(1,len(z)+1):
        e.append(sum((-1)**(i-1)*z[i-1]*e[j-i] for i in range(1,j+1))/j)
    assert coeff(len(z),z)==e[-1]
    return e[-1]/z[0]**len(z)

def numbers(k):
    h=k+1
    ss=[0,0]
    for C,q in partitions(h):
        ss[int(q<0)]+=prod(comb(k+b-1,b) for a,b in C)
    return tuple(ss)

def constants(k,small=False):
    h=k+1
    plus,neg=numbers(k)
    D=min(2*plus, 2*neg+1,plus+neg)
    assert D>=h
    B=max(2**D*(2*k)**h,h*(2*k)**(2*h-1))
    C=max(2**k*factorial(h),(4*k)**h*(B*comb((h+3)*D if small else 3*D-1,D))**3)
    return D,B,C

def five_bound(k,K,small=False):
    """Box ratio and guaranteed 1/m in units T, each expressed using log 2."""
    assert Q(1)<K<k+1
    D,_,C=constants(k,small)
    h=k+1
    def ok(b):
        return 2*C*(K/h)**(h*(b-1))*K**h<=factorial(h)
    L,H=1,2
    while not ok(H):
        L,H=H,H*2
    while H-L>1:
        u=(H+L)//2
        if ok(u):
            H=u
        else:
            L=u
    assert ok(H) and not ok(H-1)
    return (H,2*(h+1 if small else D)*H,2*D*H)

def bits(k, small):
    """A sufficient input to (67) is delta <= 2^(-bits), rounded outwards."""
    D,B,C=constants(k,small)
    width=2*(k+2 if small else D)
    P=(2*width-1)**3
    h=k+1
    def ceil_log2(n):return (n-1).bit_length()
    return max(k+ceil_log2(factorial(h)),ceil_log2(4*k)*h*P*P+ceil_log2(2*C)*P)

def verification_table():
    cases=[]
    for k in range(1,6):
        pos,neg=numbers(k)
        D,B,C=constants(k)
        b=five_bound(k,Q(2*k+1,2))
        bs=five_bound(k,Q(2*k+1,2),True)
        assert D==[2,9,43,225,1181][k-1]
        assert b[1]==[136,2790,58222,1533150,41949120][k-1]
        cases.append((k,pos,neg,D,C.bit_length(),b[0],b[1],bs[0],bs[1],bits(k,True)))
    print("k,+,-,D,Cbits,b,X/T,b',X'/T,sufficient small-box bits")
    for row in cases:print(*row)

def basic_probability():
    rng=Random(925)
    n=0
    for k in (1,2,3,4,5):
        h=k+1
        for size in (1,k,h,h+2,6,11,16):
            for run in range(12):
                raw=[Q(rng.randint(0,30),47) for i in range(size)]+[Q(1)]
                if run%3==1:
                    raw=[x/(2**40) if i>=k else x for i,x in enumerate(raw)]
                raw.sort(reverse=True)
                a=[x/sum(raw) for x in raw]
                delta=delta_from_sums([sum(x**j for x in raw) for j in range(1,h+1)])
                assert delta==elementary(a,h)
                assert sum(a[k:])**k<=factorial(h)*delta
                norm=sum(x*x for x in a)
                sq=elementary([x*x/norm for x in a],h)
                assert sq*norm**h<=delta**2
                if 2**k*factorial(h)*delta<=1:
                    assert norm*4*k>=1 and a[0]*2*k>=1
                    assert sq<=(4*k)**h*delta**2
                n+=1
    print("exact probabilities and doubling",n)

def roots_and_mass(tables,k):
    a=tables
    h=k+1
    pos,neg=numbers(k)
    out=[[],[]]
    mass=Counter()
    for C,q in partitions(h):
        for tail in (False,True):
            prods=[(Q(1),1)]
            for col,mul in C:
                v=a[col-1] if tail else a[col-1][:k]
                # Index combinations count equal-valued entries separately.
                elt=[(prod(v[i] for i in ids),factorial(mul)//prod(
                     factorial(r) for r in Counter(ids).values()))
                     for ids in multicomb(range(len(v)),mul)]
                prods=[(v0*w,t0*t1) for v0,t0 in prods for w,t1 in elt]
            for z,n in prods:
                if not tail:
                    out[int(q<0)].append(z)
                else:
                    mass[z]+=q*n
    assert [len(x) for x in out]==[pos,neg]
    return out,mass

def rec_weights(roots):
    p=[1]
    for z in roots:
        p=[p[0]]+[p[i]-z*p[i-1] for i in range(1,len(p))]+[-z*p[-1]]
    return p

def extrapolate():
    rng=Random(349)
    nc=0
    for k in (1,2,3):
        h=k+1
        for trial in range(6):
            # The separate spectra are independent stress cases for the coefficient
            # bounds, without any claim that they come from a common transfer.
            tables=[]
            for _ in range(h):
                v=[Q(rng.randrange(1,6),6) for _ in range(k)]
                v += [Q(rng.randrange(3),2**(trial+2)) for _ in range(2)]
                if trial==1:v=[Q(1,3)]*(k+2)
                tables.append(tuple(sorted(v,reverse=True)))
            (pos,neg),mass=roots_and_mass(tables,k)
            H=h*(2*k)**(2*h-1)
            d=max(elementary(v,h) for v in tables)/(2*k)**h
            for idx,rr in enumerate((pos+neg,[Q(1)]+neg+neg,pos+pos)):
                D=len(rr)
                c=rec_weights(rr)
                assert sum(abs(a) for a in c)<=2**D
                for j in [1,2,5]:
                    lhs=sum(coef*(x**j)*prod(x-r for r in rr) for x,coef in mass.items())
                    assert lhs<=H*d
                    if not idx:assert abs(lhs)<=H*d
                    rhs=sum(c[i]*coeff(h,[sum(x**(j+D-i) for x in v) for v in tables])
                            for i in range(D+1))
                    assert lhs==rhs
                    nc+=1
    print("signed recurrence coefficients including repeated roots",nc)

def sparse_grids():
    checks=0
    for k in range(1,6):
        D,_,_=constants(k,True)
        h=k+1
        short={D*i for i in range(1,h)} | set(range(D*h,D*h+D))
        allgrid={D*i for i in range(1,h)} | set(range(D*h,2*D*(h+1)+1))
        assert {2*x for x in short}<=allgrid
        assert {i*D for i in range(1,h+1)}<=short
        for j in allgrid:
            if j not in short:
                assert D<=j-D*h<=D*(h+2)
            checks+=1
    print("small-aspect grids",checks)

def lattice_example():
    """Z2 Wilson on t by x by 1 by 1. Two transverse self-loops = two Ising fields."""
    def transfer(n,w):
        states=tuple(product((-1,1),repeat=n))
        def val(X,Y):
            return w**sum(int(X[i]==Y[i])+int(X[i]==X[i-1]) for i in range(n))
        return tuple(tuple(val(X,Y) for Y in states) for X in states)
    def mm(A,B):
        cols=tuple(zip(*B))
        return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in A]
    @lru_cache(None)
    def Z(n,j,w=3):
        # Omit one common positive factor per cell. For the remaining Wilson plane
        # only the empty and full closed plaquette sets occur.
        if n>j: return Z(j,n,w)
        W=transfer(n,w)
        X=W
        for _ in range(j-1):X=mm(X,W)
        return ((w+1)**(n*j)+(w-1)**(n*j))*sum(x[i] for i,x in enumerate(X))**2
    def raw_periodic_sum(n,j,w):
        # Direct all edge sum on periodic volume n*j*1*1, used only at small n,j.
        vals=0
        v=n*j
        nxt=[[a//j*j+(a+1)%j,(a+j)%v,a,a] for a in range(v)]
        for field in product((-1,1),repeat=4*v):
            p=0
            for a in range(v):
                for i,l in combinations(range(4),2):
                    p+=field[4*a+i]*field[4*nxt[a][i]+l]*field[4*nxt[a][l]+i]*field[4*a+l]==1
            vals+=w**p
        return vals
    for n,j in ((1,1),(1,2),(1,3),(2,2)):
        w=3
        assert raw_periodic_sum(n,j,w)==Z(n,j,w)*(2*w)**(n*j)
    num=0
    for k in (1,2,3):
        h=k+1
        D,B,_=constants(k)
        for w in (2,3,5):
            vals=[delta_from_sums([Z(n,j,w) for n in range(1,h+1)]) for j in range(1,2*D+2)]
            d=max(vals[:D])
            assert all(0<=x<=Q(1,factorial(h)) for x in vals)
            for j,x in enumerate(vals,1):
                if d<=Q(1,2**k*factorial(h)):
                    assert x<=B*comb(j+D-1,D)*d
                num+=1
    print("periodic 4D Z2 with two unit transverse periods, full sums and spectra",4,num)

def integer_plateau():
    n=0
    for T in (2,3,16,64,2**19):
        for l in range(25):
            z=Q(2+l,26*T)
            a=[z*(z-2)*(z-3)/2,-z*(z-1)*(z-3)/2,z*(z-1)*(z-2)/6]
            assert sum(abs(x) for x in a)<=Q(5,T)
            for j in (1,2,3):
                assert sum(c*i**j for i,c in enumerate(a,1))==z**j
            n+=1
    print("three polynomial degrees on zero-constant basis",n)

def run():
    basic_probability()
    integer_plateau()
    sparse_grids()
    verification_table()
    extrapolate()
    lattice_example()

if __name__=="__main__":
    run()
