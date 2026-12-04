"""Independent finite laws and incidence tests for the thermal and old-layer estimates."""
from fractions import Fraction as F
from itertools import product
from math import comb,prod
import numpy as np

def mean(d,f):
    return sum(w*f(x) for x,w in d.items())
def conditional(d,field,indices):
    table={}
    for x,p in d.items():
        tag=tuple(x[j] for j in indices)
        prob,numerator=table.get(tag,(0,0))
        table[tag]=(prob+p,numerator+p*field(x))
    return {k:v/p for k,(p,v) in table.items()}
def solve(a,b):
    rows=[list(row)+[val] for row,val in zip(a,b)]
    n=len(rows)
    for j in range(n):
        k=next(k for k in range(j,n) if rows[k][j]);rows[k],rows[j]=rows[j],rows[k]
        piv=rows[j][j];rows[j]=[x/piv for x in rows[j]]
        for i in range(n):
            if i!=j:
                v=rows[i][j];rows[i]=[x-v*y for x,y in zip(rows[i],rows[j])]
    return [r[-1] for r in rows]
def ring_test():
    cases=0
    for length,k in product((4,5),(1,2,3)):
        w=[[2+k,2,1],[1,2,3+k],[2+k,1,3]]
        rows=list(product(range(3),repeat=length))
        weights={s:F(prod(w[s[i]][s[(i+1)%length]] for i in range(length))) for s in rows}
        z=sum(weights.values());d={s:p/z for s,p in weights.items()}
        pi=[mean(d,lambda s,j=j:int(s[0]==j)) for j in range(3)]
        def trial(s):return F((s[1]-1)*(s[2]+2),3)+s[0]
        shift=lambda s,j:s[j:]+s[:j]
        orig=mean(d,trial);g=lambda s:trial(s)-orig
        m=lambda s:sum(g(shift(s,j)) for j in range(length))/length
        q=conditional(d,g,[0])
        kernels=[[[mean(d,lambda x,i=i,j=j,n=n:int(x[0]==i and x[n]==j))/pi[i]
                   for j in range(3)] for i in range(3)] for n in (1,2)]
        eps=min(a[i][j]/pi[j] for a in kernels for i in range(3) for j in range(3))
        t=[[sum(a[i][j] for a in kernels)/2 for j in range(3)] for i in range(3)]
        eq=[[int(i==j)-t[i][j]+pi[j] for j in range(3)] for i in range(3)]
        xw=solve(eq,[q[i,] for i in range(3)])
        fix=lambda x:g(x)+(xw[x[1]]+xw[x[2]])/2-xw[x[0]]
        assert all(not a for a in conditional(d,fix,[0]).values())
        assert mean(d,lambda s:m(s)*g(s))==mean(d,lambda s:m(s)*fix(s))
        assert eps*mean(d,lambda s:fix(s)**2)<=3*mean(d,lambda s:g(s)**2)
        cases+=1
    for p in (F(0),F(1,3),F(7,8),F(255,256)):
        dist={s:(1-p)/8+p*(len(set(s))==1)/2 for s in product((-1,1),repeat=3)}
        m=lambda s:F(sum(s),3)
        D=mean(dist,lambda s:m(s)**2);q=conditional(dist,m,[0])
        V=D-mean(dist,lambda s:q[s[0],]**2)
        assert V/D==2*(1-p)/3
    for L,r in product((4,5,6),(F(1,2),F(3,4))):
        # Positive product-spin transfer; mean spin and full parity are exact eigenvectors.
        d={s:F(1,2**L) for s in product((-1,1),repeat=L)}
        avg=lambda s:F(sum(s),L)
        m1=lambda s:r*avg(s)+r**L*prod(s)
        weak=lambda s:(r**(2*L)-r*r**L)*prod(s)
        assert mean(d,lambda s:weak(s)**2)>0 and all(v==0 for v in conditional(d,weak,[0,1,2]).values())
        assert conditional(d,m1,[0,1,2])!=dict.fromkeys(conditional(d,m1,[0,1,2]),0)
    return cases

def incidence():
    count=0
    for L in (4,6,8):
        N=8
        sites=list(product(range(N),range(L),range(L),range(L)))
        add=lambda a,i,dr:tuple((x+(dr if i==j else 0))%(N if j==0 else L) for j,x in enumerate(a))
        faces=[];lookup={}
        for p in sites:
            for a in range(4):
                for b in range(a+1,4):
                    f={(p,a),(add(p,b,1),a),(p,b),(add(p,a,1),b)}
                    index=len(faces);faces.append(f)
                    for e in f:lookup.setdefault(e,set()).add(index)
        for sidetime in ((0,), (0,N//2)):
            selected={(s,i) for s in sites for i in (1,2) if s[0] in sidetime and s[3]==0
                      and not (i==1 and s[1]<L-1 or i==2 and s[1]==0 and s[2]<L-1)}
            outside=[f for f in faces if f&selected and any(e[1] in (0,3) for e in f)]
            assert len(selected)==len(sidetime)*(L*L+1)
            assert len(outside)==4*len(selected) and all(len(f&selected)==1 for f in outside)
        for p in sites:
            if p[0]:continue
            for a in (1,2,3):
                other=[i for i in (1,2,3) if i!=a]
                priv=[(add(p,i,s),a) for i in other for s in (-1,1)]
                assert len(set(priv))==4 and all(not lookup[u]&lookup[v] for j,u in enumerate(priv) for v in priv[j+1:])
                count+=1
        for t in (0,2):
            for p in sites:
                if p[0]!=t:continue
                for a in (1,2,3):
                    e=(p,a);c=sum(p[j] for j in (1,2,3) if j!=a)%2
                    for idx in lookup[e]:
                        assert sum(1 for v,b in faces[idx] if b==a and v[0] in (0,2)
                                   and sum(v[j] for j in (1,2,3) if j!=a)%2==c)==1
    return count

def band_tests():
    chars=[[F(1)],[F(0),F(2)]]
    for n in range(2,10):
        t=[F(0)]+[2*x for x in chars[-1]]
        for i,x in enumerate(chars[-2]):t[i]-=x
        chars.append(t)
    def moment(k):
        return F(0) if k%2 else F(comb(k,k//2),4**(k//2)*(1+k//2))
    assert all(sum(u*v*moment(i+j) for i,u in enumerate(a) for j,v in enumerate(b))==int(m==n)
               for m,a in enumerate(chars) for n,b in enumerate(chars))
    count=0
    for L,s,c in product((4,8,16),(F(3,8),F(3,4),F(7,8)),(F(1,4),F(1,2),F(3,4))):
        assert 1+s**L-(s*s+s**(L-2))==(1-s*s)*(1-s**(L-2))
        if s>=c:
            for ell in range(1,L//2):
                assert (1-s*s)*(1-s**(L-2))<=(1-c*c)*(1-c**(L-2))*(s/c)**(2*ell)
                count+=1
    for L in (8,16,32,64,128,256):
        s=1-F(1,L);q=2**L
        Z=1+s**L+q*s**L*(1+F(1,2**L))
        slow=L*(1-s*s);fast=q*s**L*F(3,4)
        assert slow>=1 and (slow+fast)/Z>=F(1,4) and slow/(slow+fast)<=F(12*L,2**L)
    return count

def quadrature(executable):
    import subprocess
    from scipy.special import iv,eval_chebyu
    rng=np.random.default_rng(972254)
    k=np.arange(1,129);x=np.cos(k*np.pi/129);w=2*np.sin(k*np.pi/129)**2/129
    def mul(a,b):
        return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
    rows=[];expected=[]
    for j in range(36):
        axes=rng.normal(size=(4,4));axes/=np.linalg.norm(axes,axis=1)[:,None]
        r=rng.uniform(0.03,5,size=4)
        if j==0:r[2]=0.
        cosine=mul(*axes[:2])@mul(*axes[2:]);v=axes*r[:,None]
        base=np.ones(len(x))
        if min(r)>0:
            for n in range(1,40):
                ratio=prod(iv(n+1,2.299188*r)/iv(1,2.299188*r))
                base+=ratio*eval_chebyu(n,cosine)*eval_chebyu(n,x)
        weights=w*np.exp(2.299188*x)*base
        expected.append([weights@x/weights.sum(),weights@(x*x)/weights.sum()])
        rows.append(" ".join(format(vv,'.17g') for vv in v.flat))
    p=subprocess.run([str(executable),"--moments"],input="\n".join(rows)+"\n",capture_output=True,text=True,check=True)
    observed=np.array([list(map(float,r.split())) for r in p.stdout.splitlines()])
    err=np.max(abs(observed-np.array(expected)))
    assert err<9e-14,err
    return len(rows),err
