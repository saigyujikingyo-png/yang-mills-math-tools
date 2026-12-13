"""Small exact tests for the tensor, transport, and obstruction statements."""
from math import comb, isqrt
from fractions import Fraction as F
from itertools import product, permutations, combinations
import json


def triangle():
    # G3,G4 have a common integer normalization. v_j/100 is exp(-s E_j).
    count=0
    ref=[99,98,92,88,76,66,50,3]
    for mask in range(256):
        v=[100]+[a for i,a in enumerate(ref) if mask>>i&1]
        for m in (4,8,16,32):
            full=sum(a**(m+2) for a in v)
            for k in range(1,len(v)+1):
                w=v[:k]
                n=sum(w)**2*sum(a**m for a in w)
                assert n<=k*k*full
                assert 10000*n>=k*k*min(w)**2*sum(a**(m+2) for a in w)
                count+=1
    assert count==5120
    return count


def rank(rows):
    a=[list(map(F,row)) for row in rows]
    k=0
    for j in range(len(a[0])):
        p=next((h for h in range(k,len(a)) if a[h][j]),None)
        if p is None:
            continue
        a[k],a[p]=a[p],a[k]
        for h in range(k+1,len(a)):
            w=a[h][j]/a[k][j]
            if w:
                a[h]=[x-w*y for x,y in zip(a[h],a[k])]
        k+=1
    return k


def support(columns):
    # Return an orthogonal (not normalized) basis, all entries rational.
    prev=[]
    for col in columns:
        u=list(map(F,col))
        for v,norm in prev:
            w=sum(x*y for x,y in zip(u,v))/norm
            u=[x-w*y for x,y in zip(u,v)]
        norm=sum(x*x for x in u)
        if norm:
            prev.append((u,norm))
    return prev


def trials():
    # random-looking signed sums on an exact three-edge state.
    ids=range(4)
    points=list(product(ids,repeat=3))
    def unfold(y,i):
        return [[v for pt,v in zip(points,y) if pt[i]==t] for t in ids]
    cases=0
    for b,m in product([2,3,5],[3,6]):
        amp=[b,1]
        L=[[1,1,0,-1],[0,1,-1,1],[1,0,0,0],[-1,0,1,0]]
        state=[0]*64
        for i,j,k in product(range(2),repeat=3):
            ix=(2*j+k)*16+(2*i+k)*4+2*i+j
            state[ix]=amp[i]*amp[j]*amp[k]**m
        norm=(b*b+1)**2*(b**(2*m)+1)
        assert sum(x*x for x in state)==norm
        for seed in range(1,21):
            terms=[]
            prices=[]
            for h in range(1+seed%3):
                a=(h+seed)%3
                x,y=(a+1)%3,(a+2)%3
                # One low-rank column and a nonsymmetric full plane.
                z=[L[(seed+h)%4][p[a]]*
                    (L[(p[x]+seed+h)%4][p[y]]+(p[x]==p[y])*(1+(h%2))) for p in points]
                r=[rank(unfold(z,i)) for i in range(3)]
                assert r[2]<=r[0]*r[1]
                prices.append(r[0]*r[1]*r[2]**m)
                terms.append(z)
            Y=[sum(row) for row in zip(*terms)]
            Y2=sum(t*t for t in Y)
            if not Y2:
                continue
            f=F(sum(v*w for v,w in zip(Y,state))**2,Y2*norm)
            # Lower endpoints for the roots in B yield the stronger test.
            def root(num,n,scale=10**7):
                v=num*scale**n
                l,h=0,scale*num+1
                while l+1<h:
                    y=(h+l)//2
                    if y**n<=v:
                        l=y
                    else:
                        h=y
                return F(l,scale)
            cost=sum(root(p,m+2) for p in prices)
            assert f*norm<=cost*(b**(2*(m+2))+1)
            basis=support(zip(*unfold(Y,2)))
            r=len(basis)
            # Check the rank relation without root rounding.
            assert r<=sum(rank(unfold(z,2)) for z in terms)
            assert r**(m+1)<=sum(prices)*len(prices)**(m+1)
            d=[sum(v[i]*v[i]/n for v,n in basis) for i in ids]
            assert sum(d)==r
            p=[F(b*b,b*b+1),F(1,b*b+1)]
            captured=sum(d[2*i+j]*p[i]*p[j] for i,j in product(range(2),repeat=2))
            leverage=sum(d[2*i+j]*(p[i]**2+p[j]**2)/2 for i,j in product(range(2),repeat=2))
            assert f<=captured<=leverage<=r*p[0]**2
            cases+=1
    return cases


def rotations():
    cases=bad=0
    for n in range(3,7):
        a=list(range(1,n+1))
        for p in permutations(range(n)):
            inv=[p.index(i) for i in range(n)]
            def score(b):
                return sum(F(a[i]**2*a[b[i]],a[i]+a[b[i]]) for i in range(n))
            f=score(p)
            value=sum(a[i]*a[p[i]] for i in range(n))
            assert f+score(inv)==value
            bad+=int(2*f!=value)
            cases+=1
    assert bad>0
    return dict(permutations=cases,one_way_fails=bad)


def clipping():
    def fresh(h,bit):
        return [(x+h[i^(1<<bit)])/2 for i,x in enumerate(h)]
    comparisons=0
    for n in range(1,10):
        for mode in (0,1):
            h=[F(2**n)]+[F(0)]*(2**n-1)
            for bit in range(n):
                cap=1 if mode==0 else 2**(n-bit-1)
                h=[min(F(cap),x) for x in fresh(h,bit)]
            assert sum(h)==(2 if mode==0 else 2**n)
    def owed(h,k):
        return sum(max(F(0),y-x) for x,y in zip(h,k))
    # All grid candidates, two steps, one binary state. Include a nonprojection kernel.
    for a,b,cap,p,q in product(range(4),range(4),[1,2],[0,1,2],[0,1,2]):
        def kernel(x,t):
            return [(F(t)*x[i]+(2-t)*x[1-i])/2 for i in range(2)]
        g=kernel([a,b],p)
        v=[min(F(cap),x) for x in g]
        minimum=owed(kernel(v,q),[1,1])
        found=False
        for i,j in product(range(2*cap+1),repeat=2):
            h=[F(i,2),F(j,2)]
            qval=owed(g,h)+owed(kernel(h,q),[1,1])
            assert qval>=minimum
            found|=qval==minimum
            comparisons+=1
        assert found
    return dict(bit_windows=18,grid_comparisons=comparisons)


def quotient():
    out=[]
    for x,cap in [("2",526),("2.299188",508),("2.510363",498)]:
        b=F(x)
        q=b*b/(8*(4+6*b)*(1+3*b))
        assert F(1,224)<=q<=F(1,144)
        # (1-exp(-q))/q = integral from 0 to 1 of exp(-q t).
        upper=1-q/2+q**2/6
        assert upper**577<F(cap,1000)**2
        out.append(dict(beta_min=x, q=str(q),upper_milli=cap))
    for l in [4,6,8,12]:
        def e(v,i):
            return (v,i)
        def move(v,i):
            return tuple((x+int(i==j))%l for j,x in enumerate(v))
        def colour(c):
            v,i=c
            return i,(sum(v)-v[i])%2
        for v in product(range(l),repeat=3):
            for i,j in combinations(range(3),2):
                E=(e(v,i),e(move(v,i),j),e(move(v,j),i),e(v,j))
                assert len(set(map(colour,E)))==4
    return out


def spins():
    # t=1/sqrt(2), b=log_2 R even. Exact variance and dyadic exponents.
    # Never print an integer of size exponential in ell.
    rows=[]
    for ell in [2,3,4,5,6]:
        R=4**ell
        b=2*ell
        n=R**3
        def q(d):
            assert d%2==0
            return (F(1,2**(d//2))+F(1,2**((R-d)//2)))/(1+F(1,2**(R//2)))
        x,y=q(b),q(2*b)
        assert F(1,2**ell)<x<=F(2,2**ell)
        assert F(1,R)<y<=F(2,R)
        assert n*x*x>=R**2 and n*y>=R**2
        assert y>=x*x
        # Conditional construction for a single pair with uniform endpoints.
        for s,t in product([-1,1],repeat=2):
            A=lambda h,k,d:F(1,2**(d//2))*h*k+1
            assert (A(s,t,b)*A(s,t,R-b)/(1+F(1,2**(R//2))))==1+s*t*x
        rows.append(dict(R=R,b=b,scaled_info_moment=2**(4*ell),
                         scaled_generation=2**(5*ell),generation_at_double=2**(4*ell)))
    return rows


def check():
    return dict(triangle=triangle(),signed_trials=trials(),rotation=rotations(),
                clipping=clipping(),quotient=quotient(),spins=spins())


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
