"""Independent exact flux audit: planar binomial walks, oriented cubes and integer determinant bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt, lcm, prod
from pathlib import Path
import json
zero=(0,0,0,0)
def add(x,i,v=1):return tuple(a+(i==j)*v for j,a in enumerate(x))
def star(x):return {(v,i) for i in range(3) for v in [x,add(x,i,-1)]}
A=star(zero);one=add(zero,0);B=star(one);both=A|B;shared=(zero,0)
leaf=(add(zero,0,-1),0)
red=both-{shared,leaf}
def graph():
    # Work on the interior of a wired spatial cube. Outer edges are available and reach infinity.
    nodes=set(product(range(-1,3),range(-1,2),range(-1,2),[0]))
    edge=sorted(both);hist=[0]*3;closed=0
    for mask in range(1<<11):
        cut={e for i,e in enumerate(edge) if mask>>i&1}
        left=set(nodes);components=[]
        while left:
            x=left.pop();st=[x];q={x};outside=False
            while st:
                u=st.pop()
                for a,i in star(u)-cut:
                    v=add(a,i) if a==u else a
                    if v not in nodes:outside=True
                    elif v in left:left.remove(v);st.append(v);q.add(v)
            if not outside:components.append(q)
        c=len(components)
        hist[c]+=1
        if len(cut)==10 and shared not in cut:assert components==[{zero,one}]
        # Count an independent row per finite component by contraction of the retained edges.
        D=[[int(add(x,i) in t)-int(x in t) for t in components] for x,i in cut]
        if c==1:assert sum(z[0]**2 for z in D)>0
        if c==2:assert any(x*w-y*z for x,y in D for z,w in D)
        b=set(cut)
        while True:
            prev=len(b)
            for u in (zero,one):
                if len(star(u)-b)==1:b|=star(u)
            if prev==len(b):break
        assert len(b)-len(cut)==int(A<=b)+int(B<=b)-c
        closed+=int(b==both)
    return dict(histogram=hist,same_zero_event_as_eleven=closed)
def conv(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        if v:
            for j,w in enumerate(b):r[i+j]+=v*w
    return r
def div8(c,d):
    # (d-c(u))/(8-u)
    a=[0]*(len(c)-1);v=0
    for i in range(len(c)-1,0,-1):v=8*v+c[i];a[i-1]=v
    assert c[0]+8*a[0]==d
    return a
def kernel(n,q):
    if q==0:
        r=[comb(n,i)*8**(n-i) for i in range(n+1)]
        return r,16**n
    a,b=[1],[0,1]
    for _ in range(1,n):
        a,b=b,[2*x-64*y for x,y in zip([0]+b,a+[0,0])]
    d=8**n*n*n;v=[8*x for x in div8(b,8**n)]
    g=gcd(d,*v);d//=g;v=[x//g for x in v]
    r=[1]
    for _ in range(q):r=conv(r,v)
    return r,d**q
@lru_cache(None)
def bn(n,k):return comb(n,k) if 0<=k<=n else 0
@lru_cache(None)
def planar(n,a,b):
    return 0 if (n-a-b)%2 else bn(n,(n+a+b)//2)*bn(n,(n+a-b)//2)
@lru_cache(None)
def walk(n,d):
    if n<sum(d) or (n-sum(d))%2:return 0
    x,y,z,t=d
    return sum(bn(n,k)*planar(k,x,y)*planar(n-k,z,t) for k in range(x+y,n-z-t+1,2))
def tabcheck():
    v={zero:1};tests=0
    for j in range(10):
        w={}
        for a,x in v.items():
            assert x==walk(j,tuple(sorted(map(abs,a),reverse=True)));tests+=1
            for i in range(4):
                for s in [-1,1]:
                    z=add(a,i,s);w[z]=w.get(z,0)+x
        v=w
    return tests
def det(a):
    # Fractional row Schur elimination, checking all pivots are positive.
    m=[list(map(Q,r)) for r in a];d=Q(1)
    for k in range(len(m)):
        pivot=m[k][k];assert pivot>0;d*=pivot
        for i in range(k+1,len(m)):
            r=m[i][k]/pivot
            for j in range(k+1,len(m)):m[i][j]-=r*m[k][j]
    return d
def cube(e):
    # Incidence of an electric face in the two cubes for each other spatial direction.
    x,i=e
    return [(tuple(sorted((i,j))),v,s*(1 if i<j else -1)) for j in range(3) if j!=i
            for v,s in [(x,1),(add(x,j,-1),-1)]]
def offset(x,y):return tuple(sorted((abs(i-j) for i,j in zip(x,y)),reverse=True))
def mat(a,b):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def trans(a):return list(zip(*a))
def ata(a):return mat(trans(a),a)
def comp(a,b):return mat(trans(b),mat(a,b))
def ker(E,C):return [[int(add(x,i) in c)-int(x in c) for c in C] for x,i in E]
def poly(n,q):
    r,d=kernel(n,q)
    g=div8(r,d)
    @lru_cache(None)
    def integral(v):return Q(sum(a*walk(i,v) for i,a in enumerate(r)),d)
    r0=integral(zero)
    r1=8*r0-Q(sum(a*walk(i+1,zero) for i,a in enumerate(r)),d)
    assert 0<r1<=16*r0
    @lru_cache(None)
    def G(v):
        h=Q(sum(a*walk(i,v) for i,a in enumerate(g)),d)
        if q==0:return h,Q(0)
        a=[i*i for i in v]
        e=sum(Q(b*(b-1),6) for b in a)+sum(b*c for i,b in enumerate(a) for c in a[:i])
        return h-sum(a)*r0/8,min(e/4,Q(max(a)**2,8))*r1
    @lru_cache(None)
    def entry(e,f):
        m=err=Q(0)
        for i,x,a in cube(e):
            for j,y,b in cube(f):
                if i==j:
                    u,v=G(offset(x,y))
                    m+=a*b*u;err+=v
        if q and e==f:
            assert abs(m-Q(1,2))<=err
            return Q(1,2),Q(0)
        return m,err
    def interval(E,C,omit):
        ee=sorted(E);k=len(ee);D=ker(ee,C)
        M=[[entry(a,b)[0] for b in ee] for a in ee]
        if q:
            assert not C
            cost=max(sum(entry(a,b)[1] for b in ee) for a in ee)
            def bound(s):
                return det([[m+(i==j)*s*cost for j,m in enumerate(row)] for i,row in enumerate(M)])
            return bound(-1),bound(1),1
        R=[[integral(offset(a[0],b[0])) if a[1]==b[1] else Q(0) for b in ee] for a in ee]
        U=[[m+w for m,w in zip(x,y)] for x,y in zip(M,R)]
        if not C:return det(M),det(U),1
        assert all(all(t==0 for t in row) for row in mat(M,D))
        dd=det(ata(D));J=[i for i,x in enumerate(ee) if x not in omit]
        X=[r[:] for i,r in enumerate(D) if i not in J]
        assert det(ata(X))==1
        # Integer basis of ker(D*) by completion of the retained rows.
        V=[]
        for i in J:
            opts=[b for b in product((-1,0,1),repeat=len(X)) if all(sum(t*r[j] for r,t in zip(X,b))==-D[i][j] for j in range(len(C)))]
            assert len(opts)==1
            a=iter(opts[0]);V.append([int(t==i) if t in J else next(a) for t in range(k)])
        V=trans(V)
        assert det(ata(V))==dd and not any(any(z) for z in mat(trans(D),V))
        lo=det([[M[i][j] for j in J] for i in J])*dd
        assert lo==det(comp(M,V))/dd
        return lo,det(comp(U,V))/dd,int(dd)
    return interval,r0,r1

def fmt(i,s):
    return str(i//10**s)+'.'+str(i%10**s).zfill(s)
def angle(n):
    # pi / 4 = atan(1/2) + atan(1/3)
    return 4*sum(Q((-1)**j,(2*j+1)*a**(2*j+1)) for a in (2,3) for j in range(n))
pi_lo,pi_hi=angle(64),angle(65)
def coeff(lo,hi,t,p,s):
    def rt(x):
        return isqrt(x.numerator*(10**(2*s))//x.denominator)
    return [fmt(rt((2/pi_hi)**p*(t/hi)**3),s),fmt(1+rt((2/pi_lo)**p*(t/lo)**3),s)]
def suite():
    before=json.loads((Path(__file__).resolve().parent.parent/'cut-stability/flux.json').read_text())
    hist=graph()
    assert list(before['deletion_forest'].values())==hist['histogram']
    table={'edge':({shared},[],set()),'star':(A,[{zero}],{leaf}),
           'adjacent':(both,[{zero},{one}],{leaf,shared}),'joined':(both-{shared},[{zero,one}],{leaf})}
    rows={}
    for n in [32,192]:
        old=before['N'+str(n)]
        I,_,_=poly(n,0);row={}
        for name,e in table.items():
            lo,hi,d=I(*e)
            assert Q(str(old[name]['det_low']))<=lo<=hi<=Q(str(old[name]['det_high']))
            a=coeff(lo,hi,d,len(e[0])-len(e[1]),8)
            if name!='joined':
                assert all(Q(v)==Q(str(old[name][z])) for v,z in zip(a,['constant_lower','constant_upper']))
            row[name]=dict(gram=d,constant=a)
        assert I(*table['adjacent'])[0]/35==I(*table['joined'])[0]/10==I(red,[],set())[0]
        rows[str(n)]=row
    acceleration=[]
    for n in [48,96,160,320]:
        I,m,t=poly(n,4)
        def solve(e):
            lo,hi,d=I(e,[],set())
            assert 0<lo<=hi
            return coeff(lo,hi,d,len(e),14)
        a=solve(red);b=solve(A-{leaf});c=solve({shared})
        assert Q(c[0])**2<16/pi_hi<16/pi_lo<Q(c[1])**2
        if acceleration:assert Q(last[0])<=Q(a[0])<=Q(a[1])<=Q(last[1])
        last=a
        acceleration.append(dict(order=n,degree=4*(n-1),mass='%.8e'%float(m),moment='%.8e'%float(t),edge=c,star=b,common=a))
    return dict(forest=hist,direct_walk=tabcheck(),original=rows,accelerated=acceleration)
if __name__=='__main__':print(json.dumps(suite(),indent=2))
