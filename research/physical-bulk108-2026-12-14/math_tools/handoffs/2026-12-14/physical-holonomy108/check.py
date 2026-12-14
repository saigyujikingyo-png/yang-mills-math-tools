"""R108. Offline arithmetic, noncommutative cubical checks and a finite spectral test."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from random import Random


class I:
    """Closed rational intervals for the few irrational scalar coefficients."""
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(a if b is None else b)
        assert self.lo <= self.hi

    @staticmethod
    def coerce(x):
        return x if isinstance(x, I) else I(x)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        y = I.coerce(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-I.coerce(other))

    def __rsub__(self, other):
        return I.coerce(other) - self

    def __mul__(self, other):
        y = I.coerce(other)
        values = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I.coerce(other)
        assert y.lo * y.hi > 0
        return self * I(1/y.hi, 1/y.lo)

    def __rtruediv__(self, other):
        return I.coerce(other)/self

    def sqrt(self):
        den = 10**25
        return I(F(isqrt(int(self.lo * den**2)), den),
                 F(isqrt(int(self.hi * den**2))+1, den))

    def contains(self, x):
        return self.lo <= x <= self.hi


def arctan_inverse(n):
    s = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(32))
    return I(s, s+F(1, 65*n**65))


pi = 16*arctan_inverse(5) - 4*arctan_inverse(239)
c = ((2+I(2).sqrt())/4).sqrt()
s = ((2-I(2).sqrt())/4).sqrt()
d = 1-c
a0 = F(3, 2)-3*s
kappa = s*(F(4, 3)-1/(6*c*s))
h = (kappa/8)/(kappa+F(1, 8))
f = (5*kappa/192)/(kappa-F(20, 192))
Lcoef = 4*s*s+16*d*s
Rcoef = 2*s*s-8*d*s


def scalars():
    assert c.lo > s.hi > 0 and (c-1/(2*c)-s).contains(0)
    assert a0.lo > 0 and kappa.lo > F(20, 192)
    b = 6+64*d+24*h*s*s-96*f*d*d
    l = 2*s/3 - h*s*s - f*Lcoef
    r = 2*s/3 + s*s/a0 + h*s*s/2 + f*Rcoef
    assert b.lo > F('11.169') and l.lo > F('.20') and r.hi < F('.681')
    assert F('11.169')-F(3,10)-F('.681')*F(3,10)**2 > F('10.80')
    bare = 11/(3*pi*pi)
    eta = F('8.1')*bare-3
    zeta = F('10.8')*bare-4
    assert eta.lo > F('.009') and zeta.lo > F('.012')
    assert (F('11.5')*bare-4).lo > 0
    assert (6-F(5,4)+48*d-s*F(25,32)).lo > F('8.104')
    u = F(7,6)
    assert u-F(1,1)/u == F(13,42)
    assert F(1,4)+u+1/u+F(13,42)+F(42,13) < F('5.9')
    assert 1+12*I(2).sqrt().hi < 18
    for leaves, heat, diff in [(1,11,19), (2,20,28)]:
        def marginal(j):
            D = 2*pi*pi*(1+2*leaves)*32**j+8*leaves
            return D if leaves == 1 else 5+160*D
        assert (leaves*marginal(1)).hi < 2**heat
        assert (F(1,2)+4*leaves*marginal(2)).hi < 2**diff
    assert (pi*pi/2).hi < 5
    # exp(1) < 3, so 3*pi*sqrt(pi)*sqrt(exp(1))/2 < 16.
    assert (27*pi*pi*pi/4).hi < 16**2
    eps = F(1,32)
    assert (1-eps)**2 > 25*(4*eps)**2
    assert 1+4*(1+eps) < 9
    assert 2*(1-eps**2/(2*(1-eps)))-2*eps**2 > 1
    assert (pi*pi/32**2).hi < F(1,100)
    assert (100**12-1)//2 > 49*10**22
    print("second_shell", *(f"{float(x.lo):.11f}" for x in (b,l,r,eta,zeta)))


O = (0, 0, 0, 0)
time = 4
directions = (-3,-2,-1,1,2,3)
pairs = [(i,j) for i,j in combinations(directions,2) if abs(i) != abs(j)]
ordered = pairs + [(j,i) for i,j in pairs]
triads = [(i,j,k) for i in directions for j,k in pairs
          if abs(i) not in (abs(j),abs(k))]
unit = (F(1),F(0),F(0),F(0))


def shift(x, *steps):
    y = list(x)
    for step in steps:
        y[abs(step)-1] += 1 if step > 0 else -1
    return tuple(y)


def face(x,i,j):
    assert abs(i) != abs(j)
    return (shift(x, *[v for v in [i,j] if v<0]), *sorted((abs(i),abs(j))))


def cube(x,i,j,k):
    return {face(y,a,b) for a,b,t in [(i,j,k),(i,k,j),(j,k,i)]
            for y in [x,shift(x,t)]}


def geometric_faces():
    core = {face(O,i,time) for i in directions}
    m = {face(O,i,j) for i,j in pairs}
    n = {face(shift(O,time),i,j) for i,j in pairs}
    e = {face(shift(O,i),j,time) for i,j in ordered}
    assert set.union(*(cube(O,i,j,time) for i,j in pairs)) == core | m | n | e
    A = []
    for layer,t in [(O,-time),(shift(O,time),time)]:
        count = Counter(p for i,j in pairs for p in
                        cube(layer,i,j,t)-{face(layer,i,j)})
        assert Counter(count.values()) == {4:6,1:36}
        A.append(set(count))
    count = Counter(p for i,j in ordered for p in
                    cube(shift(O,i),i,j,time)-{face(shift(O,i),j,time)})
    assert Counter(count.values()) == {4:6,1:96}
    B = set(count)
    count = Counter(p for i,j,k in triads for p in
                    cube(shift(O,i),j,k,time)-
                    {face(shift(O,i),j,time),face(shift(O,i),k,time)})
    assert Counter(count.values()) == {2:24, 1:48}
    assert all((time in p[1:]) == (num == 2) for p,num in count.items())
    D = set(count)
    parts = [core,m,n,e,*A,B,D]
    assert [len(k) for k in parts] == [6,12,12,24,42,42,102,72]
    assert len(set.union(*parts)) == sum(map(len,parts)) == 312
    print("distinct_faces", *(len(p) for p in parts), 312)
    return parts


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def mul(x,y):
    a,b,c,d = x
    p,q,r,s = y
    return (a*p-b*q-c*r-d*s, a*q+b*p+c*s-d*r,
            a*r-b*s+c*p+d*q, a*s+b*r-c*q+d*p)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def qsum(v):
    return tuple(map(sum,zip(*v)))


def prod(*quats):
    value = unit
    for q in quats:
        value = mul(value,q)
    return value


def random_unit(rng,scale):
    x = [rng.randint(-3,3) for _ in range(3)]
    ss = dot(x,x)
    y = (scale*scale-ss, *(2*scale*a for a in x))
    return tuple(F(a,scale**2+ss) for a in y)


def quaternions(parts,seed):
    rng = Random(seed)
    scale = [3,9,35][seed%3]
    @lru_cache(None)
    def raw(x,i):
        return random_unit(rng,scale)
    @lru_cache(None)
    def gauge(x):
        return random_unit(rng,3)
    pinned = {}
    def edge(x,i,frame=False):
        if i < 0:
            return conj(edge(shift(x,i),-i,frame))
        u = pinned.get((x,i),raw(x,i))
        return prod(gauge(x),u,conj(gauge(shift(x,i)))) if frame else u
    def path(x,*steps,frame=False):
        u = unit
        for i in steps:
            u = mul(u,edge(x,i,frame))
            x = shift(x,i)
        return u
    if seed%2:
        for i in directions:
            target = tuple(F((1 if i>0 else -1) if abs(i)==j else 0)
                           for j in range(4))
            pinned[(shift(O,i),time)] = prod(conj(edge(O,i)),target,edge(shift(O,time),i))
    def costs(frame=False):
        return [sum(1-path(x,i,j,-i,-j,frame=frame)[0] for x,i,j in block)
                for block in parts]
    S,M,N,E,Am,Ap,B,D = prices = costs()
    assert prices == costs(True)
    p = {i:path(O,i,time,-i) for i in directions}
    p2 = {(i,j):path(O,i,j,time,-j,-i) for i,j in ordered+[(i,i) for i in directions]}
    F0 = qsum(p.values())
    r2 = dot(F0,F0)
    W0 = sum(1-mul(p[i],conj(p[j]))[0] for i,j in combinations(directions,2))/18
    assert 0<=W0==1-r2/36<=1
    fg = qsum(path(O,i,time,-i,frame=True) for i in directions)
    assert dot(fg,fg) == r2
    if seed%2:
        assert r2 == 0 and S == 6
    L = sum(1+dot(p[i],p[-i]) for i in (1,2,3))
    P = {(i,j):mul(p[i],conj(p[j])) for i,j in ordered}
    X = {(i,j):path(O,i,j,-i,-j) for i,j in pairs}
    Y = {(i,j):path(shift(O,time),i,j,-i,-j) for i,j in pairs}
    U = {(i,j):mul(p[i],conj(p2[i,j])) for i,j in ordered+[(i,i) for i in directions]}
    assert sum(1-q[0] for q in X.values()) == M
    assert sum(1-q[0] for q in Y.values()) == N
    assert sum(1-U[i,j][0] for i,j in ordered) == E
    def error(target,q):
        return 2+2*c*s*target[0]-2*c*q[0]-2*s*dot(q,target)
    err_a = I(0)
    err_e = I(0)
    wrong = 0
    for i,j in pairs:
        last = prod(p[j],conj(Y[i,j]),conj(p[j]))
        factors = (U[i,j],X[i,j],conj(U[j,i]),last)
        assert prod(*factors) == P[i,j]
        wrong += prod(X[i,j],U[i,j],conj(U[j,i]),last) != P[i,j]
        extra = 4*c+s*P[i,j][0]-sum(z[0] for z in factors)
        ea = error(P[i,j],X[i,j])+error(mul(conj(p[i]),p[j]),Y[i,j])
        ee = error(P[i,j],U[i,j])+error(P[j,i],U[j,i])
        assert (extra-s*ea).lo > 0 and (extra-s*ee).lo > 0
        err_a,err_e = err_a+ea,err_e+ee
    assert wrong
    Delta = M+N+E-48*d+s*(r2/2-L)
    assert (Delta-s*err_a).lo>0 and (Delta-s*err_e).lo>0
    for layer,t,A,Q in [(O,-time,Am,X),(shift(O,time),time,Ap,Y)]:
        R = {i:path(layer,i,t,-i,-t) for i in directions}
        lhs = 3*A-3*sum(1-z[0] for z in R.values())
        assert lhs >= sum(1-prod(conj(R[i]),Q[i,j],R[j])[0] for i,j in pairs)
    assert (Am+Ap-(M+N)/3+2*s*L/3+s*s*r2/a0+Delta/(6*c*s)).lo>0
    # Check shared-cube estimates before using stationarity of the two updated edges.
    for i in directions:
        js=[j for j in directions if abs(j)!=abs(i)]
        u=mul(p[i],conj(edge(O,time)))
        assert P[i,js[0]]==mul(u,conj(mul(p[js[0]],conj(edge(O,time)))))
        Q0=[U[i,j] for j in js]
        Q1=[path(O,i,j,-i,-j) for j in js]
        for qs,jout in [(Q0,0),(Q1,1)]:
            extra=sum(4-U[i,j][0]-U[j,i][0]-path(O,i,j,-i,-j)[0]
                      -path(shift(O,time),i,j,-i,-j)[0] for j in js)
            J=extra-sum(1-q[0] for q in qs)
            err=sum(1-dot(q,P[i,j]) for q,j in zip(qs,js))/3
            am=-sum(P[i,j][0] for j in js)
            bm=sum(q[0] for q in qs)
            assert J>=err>=(am+bm)**2/24
            assert (max(0,16+am*bm-12*err))**2<=(16-am*am)*(16-bm*bm)
            if jout:
                assert u==path(O,i,time,-i,-time)
            else:
                assert U[i,i]==prod(edge(O,i),path(shift(O,i),time,i,-time,-i),
                                    conj(edge(O,i)))
    W = sum(dot(b,b) for i in directions
            for b in [qsum(sub(U[i,j],unit) for j in directions if abs(j)!=abs(i))])
    V = 2*E-W/4
    B0 = sum(1-U[i,i][0] for i in directions)
    assert B >= B0+sum(1-dot(U[i,i],U[i,j]) for i,j in ordered)/4
    assert B >= E/4-W/64
    assert D >= sum(1-dot(U[i,j],U[i,k]) for i,j,k in triads)/6 >= V/6
    assert B+D>= E/3+V/8-5*W/192
    vstar = s*s*(24-L-r2/2)
    wstar = 96*d*d+Lcoef*L+Rcoef*r2
    assert (kappa*Delta/s+V/8-5*W/192-h*vstar+f*wstar).lo > 0
    assert (sum(prices)-6-64*d+I(r2).sqrt()-2*s*L/3+
            (2*s/3+s*s/a0)*r2-h*vstar+f*wstar).lo > 0
    if seed%2:
        assert sum(prices)>F('10.8')
    return wrong


def pair_geometry(parts):
    def expand(old):
        cubes = {}
        for p in old:
            x,i,j = p
            cubes[p] = [cube(x,i,j,k)-{p} for k in (*directions,-time,time)
                        if abs(k) not in (i,j) and len(cube(x,i,j,k)&old)==1]
        cnt = Counter(f for cs in cubes.values() for c_ in cs for f in c_)
        weight = {p: 1+sum(F(1,sum(cnt[q] for q in c_)) for c_ in cs)
                  for p,cs in cubes.items()}
        return cnt,weight

    def ring(x,t):
        ds = [v for v in (*directions,-time,time) if abs(v)!=abs(t)]
        core = {face(x,i,t) for i in ds}
        groups = [cube(x,i,j,t) for i,j in combinations(ds,2) if abs(i)!=abs(j)]
        assert len(core)==6 and len(groups)==12
        return core,groups

    cnt,w = expand(set.union(*parts))
    assert len(cnt)==186 and len(w)==312
    a3 = {face(shift(O,-4),i,j) for i,j in pairs}
    a3 |= {face(shift(O,4,4),i,j) for i,j in pairs}
    b2 = {face(shift(O,i,i),j,4) for i,j in ordered}
    assert len(a3)==len(b2)==24
    assert {p: a for p,a in w.items() if a!=1}==(
        {p:F(12,11) for p in a3}|{p:F(9,8) for p in b2})
    e,ge=ring(O,time)
    p=face(O,1,time)
    for parallel in [False,True]:
        u,gu=ring(shift(O,1),time) if parallel else ring(O,1)
        assert e&u=={p}
        core=e|u
        shared=[c_ for c_ in ge if p in c_]
        assert len(shared)==4 and all(c_ in gu for c_ in shared)
        middle=[c_-core for c_ in shared]
        assert all(len(c_)==3 for c_ in middle)
        rest1=[c_-core for c_ in ge if p not in c_]
        rest2=[c_-core for c_ in gu if p not in c_]
        assert all(len(c_)==4 for c_ in rest1+rest2)
        all_counts=Counter(p for group in middle+rest1+rest2 for p in group)
        assert max(all_counts.values())<=2
        assert sum(q==2 for q in all_counts.values())==(0 if parallel else 4)
        old=core|set(all_counts)
        cnt,weights=expand(old)
        assert (len(old),len(cnt))==((87,284) if parallel else (83,226))
        assert all(all_counts[q]==1 and weights[q]>=F(15,14)
                   for group in middle for q in group)
        for groups in (rest1,rest2):
            mins=sorted(min(weights[q]/all_counts[q] for q in group) for group in groups)
            assert mins[0]>=F(1,2) and mins[4]>=1
            for group in groups:
                assert sorted(weights[q]/all_counts[q] for q in group)[1]>=F(12,11)
    print('pair_shells',312+186,83+226,87+284)


def pair_bounds():
    eps=F(1,5000)
    assert eps*(1+1/(F('.3')*(F('.3')-eps)))<F(1,400)
    assert (F('10.77')*11/(3*pi*pi)-4).lo>F('.001')
    assert eps/(1+eps)>F(1,5002)
    # Schur complements of the four-face paths.
    q=F(12,11)
    prices=[]
    for u,w,d1,d2,C in [('.35','1','1.98','2.08','.3169'),
                        ('.35','.5','1.4','2.07','.2516'),
                        ('.29','1','2.05','2.15','.2869'),
                        ('.29','.5','1.46','2.11','.2522')]:
        u,w,d1,d2,C=map(F,(u,w,d1,d2,C))
        det=w*q**3/u
        assert det>0 and d1*d2>q*q
        d3=(det+q*q*d1)/(d1*d2-q*q)
        cost=w+3*q-(d1+d2+d3+
             (w*w*(d2*d3-q*q)+q*q*(d1*d2-q*q))/det)/2
        assert cost>C
        prices.append(C)
    rate=F(15,14*24)
    for v in [F('.43'),F(1)]:
        y=1/v
        lower=10-v-y+4*sum(prices)-F('.35')*(v+v*v/4)-F('.29')*(y+y*y/4)+rate*(v+y)**2
        assert lower>F('10.78')
    assert rate<F('.29')/4 and 1-2*rate*3*3>0
    assert F('.43')+1/F('.43')+eps+F(1,400)<3
    assert 1+F('.35')*(1+F(4,2))<3
    # Parallel edge. Constant term from the distinguished row.
    a1=F(2,3)-F(1,400)
    assert a1*(6-a1)/24-F(1,24)>F('.1')
    k=F('.27')
    kap=s*(F(4,3)-1/(6*c*s)-k)
    hv=kap/8/(kap+F(1,8))
    fw=5*kap/192/(kap-F(20,192))
    assert kap.lo>F(20,192)
    assert (2*s/3-hv*s*s-fw*Lcoef-k*s).lo>0
    for r in [F('.30'),F('.43')]:
        y=1/r
        value=(6-r+64*d-(2*s/3+s*s/a0)*r*r + hv*s*s*(20-r*r/2)
               - fw*(96*d*d+Rcoef*r*r) + k*(4-y-16*d-s*r+(r+y)**2/24)+F('.1'))
        assert value.lo>F('10.78')
    assert 2*F('.3')>F(1,4)+F('.43')**4/12
    # Perpendicular edge. The reported bound is computed with exact covering intervals.
    m,ell=F(12,35),F(9,35)
    hv0=F(1,6)+(ell-m)/2
    fw0=m/8-ell/(8*(1+4*ell))
    assert hv0>0 and fw0>0
    tab=[(300,342,390,130,620),(342,370,390,225,505),
         (370,400,386,290,440),(400,430,382,320,415)]
    minima=[]
    for r0,r1,al,a,j in tab:
        al,a,j=(F(x,1000) for x in (al,a,j))
        nu=1+m-m/(4*al*s)-j
        kap=s*j
        hv=kap*hv0/(kap+hv0)
        fw=kap*fw0/(kap-4*fw0)
        b=1/(2*m)-3*s+2*c-4*al
        beta=m/(m/6+5/(12*a))
        assert 0<nu.lo<nu.hi<F('.35') and al<c.lo/2 and 0<a<b.lo
        assert kap.lo>4*fw0 and c.lo/2>al
        off=6+48*(1+m)*d+24*hv*s*s-96*fw*d*d
        r2=((1+m)*s/2+F(3,2)*m*s*s*(1/(b-a)+1/b)+hv*s*s/2+fw*Rcoef)
        lv=(1-m)*s-hv*s*s-fw*Lcoef
        vals=[]
        for n in range(5*r0,5*r1):
            r=I(F(n,5000),F(n+1,5000))
            y=1/r
            A=(16-r*r).sqrt()
            B=(16-y*y).sqrt()
            mu=(y+r*B/A)/12
            nu2=(r+y*A/B)/12
            G=(16+r*y-A*B)/12
            assert (1+s*r-r*mu-nu2).lo>0
            assert (beta-nu*(1-nu2)).lo>0
            assert lv.lo>0 and (lv+nu*(mu-s)).lo>0
            val=off-r-r2*r*r+nu*(4-y-16*d-s*r+G)
            vals.append(val.lo)
        minima.append(min(vals))
    assert all(x>F(y) for x,y in zip(minima,('10.793','10.784','10.779','10.772')))
    assert min(minima)>F('10.771')
    assert F('10.771')-F('.35')/400>F('10.77')
    print("pair_price_lower", *(f"{float(x):.9f}" for x in minima))


def action_polynomials():
    """Independent formal continued fraction and positive-resolvent computations."""
    assert F('11.169')-1/(4*(F(49,36)-F('.681')))>F('10.80')
    n,deg=8,14
    def vec(A,x):
        return [dot(row,x) for row in A]
    def inv(A):
        U=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
        for i in range(n):
            piv=U[i][i]
            assert piv
            U[i]=[a/piv for a in U[i]]
            for j in range(n):
                if i!=j:
                    U[j]=sub(U[j],tuple(U[j][i]*z for z in U[i]))
        return [row[n:] for row in U]
    D=[4+2*i for i in range(n)]
    A=[[F((j==i+1)-(i==j+1),D[i]) for j in range(n)] for i in range(n)]
    F0=[[-dot(row,col) for col in zip(*A)] for row in A]
    e=[F(i==0) for i in range(n)]
    for beta in [F(1,3),F(2),F(5)]:
        t2=36*beta**2
        B=inv([[F(i==j)+t2*F0[i][j] for j in range(n)] for i in range(n)])
        # Invert each denominator as a formal series in W.
        cf=[F(0)]*(deg+1)
        for d0 in reversed(D):
            a=[t2*(cf[i]-(cf[i-1] if i else 0)) for i in range(deg+1)]
            a[0]+=d0
            cf=[1/a[0]]
            for i in range(1,deg+1):
                cf.append(-sum(a[j]*cf[i-j] for j in range(1,i+1))/a[0])
        v=vec(B,e)
        assert 36*beta*cf[0]==9*beta*v[0]
        paid=F(0)
        for i in range(1,deg+1):
            bv=vec(B,v)
            dj=9*beta*bv[0]
            assert dj==36*beta*(cf[i-1]-cf[i])>0
            v=sub(v,bv)
            paid+=dj
        assert 0<paid<36*beta*cf[0]
    print('action_coefficients',n,deg,3)


def four_star():
    v = [(F(1,4),0,0,0),(-F(1,4),0,0,0),(0,F(1,4),0,0),(0,0,F(1,4),0)]
    n = 0
    rng = Random(83)
    for bits in product(range(2),repeat=6):
        edges = [ij for ij,b in zip(combinations(range(4),2),bits) if b]
        adj = [{j for j in range(4) if (min(i,j),max(i,j)) in edges} for i in range(4)]
        if any(i<j<k and k in adj[i] for i in range(4) for j in adj[i] for k in adj[j]):
            continue
        reach = {0}
        for _ in range(3):
            reach = reach.union(*(adj[i] for i in reach))
        if len(reach)<4:
            continue
        n += 1
        assert len(edges) in [3,4]
        field = [qsum(sub(v[i],v[j]) for j in adj[i]) for i in range(4)]
        assert all(dot(a,a)<=F(len(neigh)**2,4) for a,neigh in zip(field,adj))
        max_val = sum(1+dot(sub(v[i],v[j]),sub(v[i],v[j]))/2 for i,j in edges)
        for _ in range(4):
            spins = [random_unit(rng,2) for _ in range(4)]
            val = sum(dot(a,t) for a,t in zip(field,spins))
            val += sum(dot(spins[i],spins[j]) for i,j in edges)
            delta = [sub(a,b) for a,b in zip(spins,v)]
            assert 2*(max_val-val) == sum(dot(sub(delta[i],delta[j]),sub(delta[i],delta[j])) for i,j in edges)
    assert n == 19
    assert F(1,2400)-F(4,2*200**2)>F(1,3000)
    assert 1-(F(1,4)+F(41,400))**2-2*F(123,400)**2 > F(11,20)**2
    # Local force identity from Haar moments at a single tilted SU(2) edge.
    moments = [F(1)]
    for j in range(1,122):
        moments.append(moments[-1]*F(2*j-1,2*j+2))
    for j in range(120):
        assert 3*moments[j+1] == (2*j+1)*(moments[j]-moments[j+1])
    print("four_edge_graphs, moment_orders",n,120)


def finite_test():
    """Finite two-spin layers, no continuum or production sampling."""
    import numpy as np
    from math import acosh,cosh
    spins = list(product((-1,1),repeat=2))
    N = 4
    T = np.array([[2**(int(x[0]==x[1])+int(y[0]==y[1])+
                    sum(a==b for a,b in zip(x,y))) for x in spins] for y in spins],dtype=float)
    perm = np.array([spins.index(x[::-1]) for x in spins])
    flip = np.eye(4)[perm]
    t = T/np.linalg.eigvalsh(T)[-1]
    power = lambda j:np.linalg.matrix_power(t,j)
    K = lambda j:float(np.trace(power(j)))
    for ell in (4,8):
        A = power(ell//2)/K(ell)**.5
        marginal = np.diag(A@A)
        C = A**2/np.sqrt(np.outer(marginal,marginal))
        r,s6 = np.trace(np.linalg.matrix_power(A,4)),np.trace(np.linalg.matrix_power(A,6))
        assert abs(r-K(ell*2)/K(ell)**2)<1e-10
        assert abs(s6-K(ell*3)/K(ell)**3)<1e-10
        assert (s6-r*r)/r**3 <= K(ell)**2*(K(ell)-1)+1e-10
        rho = np.trace(flip@power(ell))/K(ell)
        assert np.sum(A*C)>=K(ell)**.5-1e-10
        assert np.sum((A-flip@A)*(C-flip@C))/4>=2*((1-rho)/2)**1.5-1e-10
        # Given all odd layers, all even layers are conditionally independent.
        odd = np.array(list(product(range(N),repeat=ell//2)))
        w = np.ones((len(odd),len(odd)))
        for j in range(ell//2):
            w*=T[odd[:,j,None],odd[None,:,j]]*T[odd[:,(j+1)%(ell//2),None],odd[None,:,j]]
        w/=np.sum(w)
        dx,dy=w.sum(1),w.sum(0)
        link=w/np.sqrt(dx[:,None]*dy[None,:])
        B=link@link.T
        vec = np.eye(4)[odd[:,0]]*np.sqrt(dx[:,None]/marginal)
        far = np.eye(4)[odd[:,ell//4]]*np.sqrt(dx[:,None]/marginal)
        for j in range(ell//4+1):
            actual=vec.T@np.linalg.matrix_power(B,j)@far
            assert np.max(abs(actual-C))<1e-10
        assert np.max(abs(vec.T@np.linalg.matrix_power(B,ell//4+1)@far-C))>1e-7
        if ell!=4:
            continue
        # All 2^8 microscopic configurations, conjugated by sqrt(probability).
        states = np.array(list(product(range(N),repeat=ell)))
        prob = np.prod(T[states,np.roll(states,-1,axis=1)],axis=1)
        prob/=prob.sum()
        rows=np.arange(len(states))
        H=np.zeros((len(states),len(states)))
        for bit in range(2*ell):
            other=rows^(1<<bit)
            H[rows,rows]+=prob[other]/(prob+prob[other])
            H[rows,other]-=(prob*prob[other])**.5/(prob+prob[other])
        ids=states[:,0]*4+states[:,2]
        coupled=np.zeros((len(states),len(odd)))
        coupled[rows,ids]=np.sqrt(prob/dx[ids])
        gp=np.array([int(sum(int(perm[j])*4**(ell-i-1) for i,j in enumerate(x))) for x in states])
        def sector(g):
            return (np.eye(len(g))-np.eye(len(g))[g])*.5
        def restriction(mat,proj):
            a,Q=np.linalg.eigh(proj)
            Q=Q[:,a>.5]
            return Q.T@mat@Q
        def eig(mat):
            return np.linalg.eigvalsh(mat)[::-1]
        for neg in (0,1):
            P=sector(perm) if neg else np.eye(4)
            R=sector(gp) if neg else np.eye(len(gp))
            lam=np.maximum(0,eig(restriction(H,R))[::-1])
            angular=eig(restriction(coupled@B@coupled.T,R))
            corr=eig(restriction(C,P))
            # Temporal inter-layer neighbor number is two in the spin control.
            # Pair interaction is exp((log 2)/2 * xy), so chi=1/3 suffices.
            b=2/3
            assert max(angular-(1+lam/b)**-2)<1e-10
            bounds=np.array([1/cosh(ell/2*acosh(1+x/b)) for x in lam])
            assert max(corr-bounds[:len(corr)])<1e-10
            for z in (.1,.35,.7,.95):
                sf=np.linalg.norm(bounds[lam<z])
                dh=1/cosh(ell/2*acosh(1+z/b))
                if neg:
                    km=np.trace(P@power(ell//2))
                    assert 1-rho<=sf+(2*dh*dh*km*km/K(ell))**(1/3)+1e-9
                else:
                    assert K(ell)**.5<=sf+dh*K(ell//2)/K(ell)**.5+1e-9
        print("finite_model_K_Q_rho",*(f"{x:.11g}" for x in [K(ell),(s6-r*r)/r**3,rho]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("use Python with assertions enabled")
    scalars()
    blocks=geometric_faces()
    pair_geometry(blocks)
    pair_bounds()
    print("noncommuting_swaps_detected",sum(quaternions(blocks,j) for j in range(12)))
    action_polynomials()
    four_star()
    finite_test()
    print("all checks passed")

