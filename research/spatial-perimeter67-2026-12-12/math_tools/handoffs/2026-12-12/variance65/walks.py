"""Exact signed nonbacktracking loop sums for a 4^3 spatial cube."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import prod,lcm

V = list(product(range(4),repeat=3))
E = [(i,V.index(tuple((x[k]+(k==d))%4 for k in range(3))),d)
     for i,x in enumerate(V) for d in range(3)]
REF = tuple(range(3))
DIR = range(3)
DEN = 10**15


def change_sign(x,nu):
    return 1 if (x&nu).bit_count()%2==0 else -1


def walsh(v,h):
    return sum(change_sign(m,h)*w for m,w in enumerate(v))/8


def floorq(x,scale=DEN):
    return Q(x.numerator*scale//x.denominator,scale)


def ceilq(x,scale=DEN):
    return -floorq(-x,scale)


def signmask(nu):
    return tuple((-1 if nu & (1<<d) and V[i][d]==3 else 1) for i,j,d in E)


def relation(nu):
    # Eigenvalues are m + k sqrt(2). Conjugate pairs are kept together.
    slots=[((-1,1),(1,1)) if nu&(1<<d) else ((-2,1),(0,2),(2,1)) for d in DIR]
    spectrum=Counter()
    for xs in product(*slots):
        m=sum(t[0] for t in xs if abs(t[0])!=1)
        k=sum(t[0] for t in xs if abs(t[0])==1)
        spectrum[m,k]+=prod(t[1] for t in xs)*2**nu.bit_count()
    assert sum(spectrum.values())==64
    factors=[]
    for (m,k),mult in sorted(spectrum.items()):
        if k<0:
            continue
        assert spectrum[m,-k]==mult
        # Coefficients in descending order.
        factors.append(((1,-2*m,m*m-2*k*k) if k>0 else (1,-m),mult))
    return tuple(factors)


def polyprod(factors):
    poly=[1]
    for c in factors:
        t=[0]*(len(poly)+len(c)-1)
        for i,a in enumerate(poly):
            for j,b in enumerate(c):
                t[i+j]+=a*b
        poly=t
    return poly


def polyval(c,x):
    v=0
    for t in c:
        v=x*v+t
    return v


def mv(row,sgn):
    nxt=[0]*64
    for (i,j,d),s in zip(E,sgn):
        nxt[j]+=row[i]*s
        nxt[i]+=row[j]*s
    return nxt


@lru_cache(None)
def kernel(t,nu):
    assert 0<t<Q(1,5)
    sigma=signmask(nu)
    factors=relation(nu)
    poly=polyprod([c for c,m in factors])
    x=1/t+5*t
    det=(1-t*t)**128*t**64*prod(polyval(c,x)**m for c,m in factors)
    z=det**-2
    # The divided difference of poly gives the inverse at the origin.
    w=[1]+[0]*63
    words=[w]
    for _ in range(len(poly)-1):
        words.append(mv(words[-1],sigma))
    assert all(sum(s[j]*c for s,c in zip(reversed(words),poly))==0 for j in range(64))
    h=0
    inv=[Q(0)]*64
    for row,c in zip(reversed(words[:-1]),poly[:-1]):
        h=x*h+c
        inv=[a+h*b for a,b in zip(inv,row)]
    inv=[a/(t*polyval(poly,x)) for a in inv]
    assert [(1+5*t*t)*a-t*b for a,b in zip(inv,mv(inv,sigma))]==w
    den=lcm(*(a.denominator for a in inv))
    a=[int(y*den) for y in inv]
    P=[]
    for X in V:
        row=[]
        for Y in V:
            i=sum(((y-x)%4)*4**(2-j) for j,(x,y) in enumerate(zip(X,Y)))
            m=sum((y<x)<<j for j,(x,y) in enumerate(zip(X,Y)))
            row.append(a[i]*change_sign(m,nu))
        P.append(row)
    assert all(P[j][i]==P[i][j] for i in range(64) for j in range(64))
    u,v=t.numerator,t.denominator
    qden=(v*v-u*u)*den
    def qr(i,j,e,h,k,f):
        # v*qden gives one common denominator for every oriented pair.
        y=(u*u*v*den if (i,j)==(h,k) else -u*v*v*den*e if (i,j)==(k,h) else 0)
        return y+u*v*v*P[j][h]*f-u*u*v*(P[j][k]+e*f*P[i][h])+u**3*e*P[i][k]
    div=v*qden
    terms=[((i,j,s),(j,i,s)) for (i,j,d),s in zip(E,sigma)]
    first=[2*sum(qr(*e,*e) for e in terms[a]) for a in REF]
    for k,trs in enumerate(terms):
        assert first[k%3]==2*sum(qr(*e,*e) for e in trs)
    d1=[z*a/div for a in first]
    d2={}
    for a in REF:
        for b,rs in enumerate(terms):
            # For a=b the expression gives the factorial moment n_e(n_e-1).
            m=first[a]*first[b%3]+2*sum(qr(*e,*f)*qr(*f,*e) for e in terms[a] for f in rs)
            d2[a,b]=z*m/(div*div)
    return z,d1,d2


@lru_cache(None)
def degrees(nu,limit=10):
    # Directly enumerate signed closed walks by the first directed edge.
    ed=[(x,y,d,s) for (i,j,d),s in zip(E,signmask(nu)) for x,y in ((i,j),(j,i))]
    near=[tuple(k for k,(w,t,a,b) in enumerate(ed) if w==y and t!=x) for x,y,d,s in ed]
    coef=[[0]*(limit+1) for _ in DIR]
    for d in DIR:
        seed=2*d
        layer={seed:1}
        for n in range(1,limit+1):
            vals=Counter()
            for f,m in layer.items():
                for e in near[f]:
                    vals[e]+=m*ed[e][3]
            layer=vals
            coef[d][n]=4*layer[seed]
    total=[Q(1)]
    for n in range(1,limit+1):
        total.append(64*sum(total[n-j]*sum(row[j] for row in coef) for j in range(1,n+1))/n)
    dirs=[[sum(total[n-j]*c[j] for j in range(n+1)) for n in range(limit+1)] for c in coef]
    return total,dirs


def geometry():
    ids={(i,d):k for k,(i,j,d) in enumerate(E)}
    sq=[]
    for i in range(64):
        for x,y in combinations(DIR,2):
            a,b=ids[i,x],ids[i,y]
            sq.append(frozenset((a,b,ids[E[b][1],x],ids[E[a][1],y])))
    conflict={e:set().union(*(t for t in sq if e in t))-{e} for e in range(len(E))}
    assert len(set(sq))==192
    for e in conflict:
        assert len(conflict[e])==12
        assert all(sum(s%3==d for s in conflict[e])==4 for d in DIR)
    cliques=[frozenset((e,)) for e in conflict]
    layers=[]
    while cliques:
        layers.append(cliques)
        cliques=[C|{f} for C in cliques for f in set.intersection(*(conflict[e] for e in C)) if f>max(C)]
    assert len(layers)==4 and set(layers[-1])==set(sq)
    return conflict


def hist(t,keep=10):
    ans=[]
    for nu in range(8):
        z,d1,d2=kernel(t,nu)
        small,mom=degrees(nu,keep)
        z-=sum(c*t**i for i,c in enumerate(small[:keep]))
        d1=[b-sum(c*t**i for i,c in enumerate(row[:keep])) for b,row in zip(d1,mom)]
        ans.append((z,d1))
    return [walsh([a[0] for a in ans],h) for h in range(8)], [
           [walsh([a[1][j] for a in ans],h) for j in REF] for h in range(8)]


def caps(t):
    info=[kernel(t,nu) for nu in range(8)]
    conflict=geometry()
    out=[]
    for h in (0,1,3,7):
        mass=walsh([a[0]-1 for a in info],h)
        hit=[walsh([a[1][j] for a in info],h) for j in REF]
        close=far=Q(0)
        for key in info[0][2]:
            if key[0]==key[1]:
                continue
            # Bound each *signed* moment on both sides before inversion.
            both=sum((ceilq(a[2][key]) if change_sign(nu,h)>0 else -floorq(a[2][key]))
                     for nu,a in enumerate(info))/8
            assert both>=0
            if key[1] in conflict[key[0]]:
                close=max(close,both)
            else:
                far=max(far,both)
        out.append((ceilq(mass),ceilq(max(hit)),ceilq(close),ceilq(far)))
    return out

