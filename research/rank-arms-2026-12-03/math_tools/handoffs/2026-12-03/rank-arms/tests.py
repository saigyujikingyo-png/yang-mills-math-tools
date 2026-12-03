"""Independent finite-law and matrix checks. Exact fractions where stated."""
import json
import math
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import numpy as np
from numpy.linalg import norm,svd
from scipy.integrate import quad
import rankarms as ra
from filter import H,K,blocks,interval,shrink,exact
here=Path(__file__).resolve().parent
rng=np.random.default_rng(173521)

def rank(p,M,Q):
    return sum((v for i,v in enumerate(p,1) if M*i<=len(p) and v<=Q*p[M*i-1]),F(0))
def layer(p,M,Q):
    pts=sorted({F(0)}|set(p)|{Q*x for x in p})
    return sum((b-a)*min(sum(x>=b for x in p),F(sum(x*Q>=b for x in p),M))
               for a,b in zip(pts,pts[1:]))
def small(p,M,Q):
    return sum((min(p[i-1],Q*p[M*i-1]) for i in range(1,len(p)//M+1)),F(0))
def ordering():
    n=0
    p=[F(2,3),F(1,3)]
    assert layer(p,3,2)==F(4,9) and small(p,3,2)==0
    for length in range(2,7):
        for x in product((1,3),repeat=length):
            p=sorted([F(a,sum(x)) for a in x],reverse=True)
            for M,Q in product((2,3,4,6),(1,2,4)):
                l=layer(p,M,Q)
                assert rank(p,M,Q)<=small(p,M,Q)<=l
                for k in range(1,1+M//2):assert l<=small(p,k,Q)+F(k-1,M)
                n+=1
    p=[F(9,10),F(1,10)]
    q=[F(4,5),F(1,5)]
    assert rank(p,2,4)==0 and rank(sorted([a*b for a in p for b in q],reverse=True),2,4)==F(18,25)
    return n

def bernoulli():
    g=F(1)
    for j in range(1,257):
        assert g==2*j*F(math.comb(2*j,j),4**j)
        assert g*g<=F(4*j,3)
        g*=1+F(1,2*j)
    for i in range(33):
        p=F(i,32)
        z=2*p*(1-p)
        g=F(1)
        first=second=F(0)
        for j in range(1,33):
            u=z*z*(1-z)**(j-1)
            first+=g*u
            second+=g*g*u
            g*=1+F(1,2*j)
            assert first**2<=z and 2*second<=F(8,3)
            assert z*(1-z)**j<=F(1,j+1)
        assert math.sqrt(2*z)-math.sqrt(2)*float(first)<=math.sqrt(8/(3*33))
    for data,target in [([1,1],(0.,2)),([1,0,1,0],(math.sqrt(2),4)),
                        ([1,0,1,1,1,0],(math.sqrt(2)*1.5,6))]:
        g=iter(data)
        assert ra.root(lambda:next(g))==target
    g=iter([0,1,1,1])
    assert ra.root(lambda:next(g),1)==(0.,4)
    # An inner draw shared across the two outer factors adds a spurious 1/4.
    assert (F(1,2)*0**2+F(1,2)*1**2)-F(1,2)**2==F(1,4)
    return 33*32
def post():
    n=0
    for dim in (3,4,6,7):
        for _ in range(8):
            x=rng.uniform(.1,1,(dim,dim))
            T=x@x.T+np.eye(dim)*rng.uniform(.1,4)
            G=T/norm(T)
            J=G*G
            rho=J.sum(1)
            P=J/rho[:,None]
            A=np.sqrt(P)@np.sqrt(P).T
            L=np.zeros_like(A)
            # State = hidden order of marked y, plus the unmarked value.
            for a,b in product(range(dim),repeat=2):
                for y in range(dim):
                    w=np.r_[P[a,y]*P[b],P[b,y]*P[a]]
                    pi=w/w.sum()
                    b0=np.arange(dim)
                    C=np.zeros((2*dim,2*dim))
                    for k in b0:
                        row=np.array([k,k+dim])
                        C[np.ix_(row,row)]=pi[row]/pi[row].sum()
                    U=np.zeros_like(C)
                    U[:dim,:dim]=P[b]
                    U[dim:,dim:]=P[a]
                    M=C@U
                    assert np.max(abs(pi@M-pi))<1.e-13
                    z=np.r_[np.ones(dim),-np.ones(dim)]
                    last=0.
                    cap=2*np.sqrt(pi[:dim].sum()*pi[dim:].sum())
                    for j in range(1,8):
                        z=M@z
                        value=pi@np.sqrt((1-z*z).clip(min=0))
                        assert last-1.e-12<=value<=cap+1.e-12
                        last=value
                        if j==2:L[a,b]+=value*w.sum()/2
            assert (L>=0).all() and np.min(A-L)>-1.e-12
            group=np.eye(2)[np.arange(dim)%2]
            d=group.T@J@group
            C=np.sqrt(d)
            masses=group.T@rho
            assert abs(masses.sum()-1)<1.e-13
            for h in (1,2,3):
                B=A@np.linalg.matrix_power(rho[:,None]*A,h-1)
                l=L@np.linalg.matrix_power(rho[:,None]*L,h-1)
                U=np.trace(np.linalg.matrix_power(C@C.T,2*h))
                joint=np.outer(rho,rho)
                mass=np.outer(masses,masses)
                def sq(x):return ((group.T@(x*joint)@group)**2/mass).sum()
                R=(B*B*joint).sum()-sq(B)
                v=(l*l*joint).sum()
                c2=sq(l)
                assert math.sqrt(max(R,0))+1.e-10>=math.sqrt(max(v-c2,0))-math.sqrt(max(U-v,0))
                assert R<=U-c2+1.e-12
                if h==1:
                    bound=1-sum(np.diag(group.T@(l*joint)@group)/masses)
                    assert sum(np.linalg.eigvalsh(G@G)[:-2])<=bound+1.e-12
                n+=1
    return n

def soft():
    n=t=0
    gl,gw=np.polynomial.legendre.leggauss(100)
    s=(1+gl)/(1-gl)
    weights=2*gw/(1-gl)**2
    for dim in (2,3,5):
        for k in range(8):
            p=rng.uniform(.5,2,dim)
            p/=p.sum()
            g=np.diag(np.sqrt(p))
            words=[]
            for j in range(2):
                a=rng.normal(size=(dim,dim))
                words.append((a+a.T)/5)
            f0=[x@g for x in words]
            d=.08
            z=p[:,None]/p[None,:]
            f=[u*z**d for u in f0]
            Q=1.+k
            theta=.05+k/50
            r=4
            rho=np.array([.55,.37,.08])
            gs=np.kron(np.diag(np.sqrt(rho)),g)
            fs=[np.kron(np.diag(np.sqrt(rho)),u) for u in f]
            K0=K(p,f)
            assert abs(K0-K(np.kron(rho,p),fs))<1.e-11
            W=exact(p,f,Q)
            assert abs(W-exact(np.kron(rho,p),fs,Q))<1.e-11
            band=sum((abs(u)**2*(Q*z>=1)).sum() for u in f)
            assert band<=3*W+1.e-10
            vals=[]
            for x in s:
                b=H(g,f,x,Q)
                b0=blocks(g,words,x,Q)
                assert norm(H(g,f0,x,Q)-b0)<1.e-10
                row=p<=r*x
                col=np.tile(p>=x/r,len(f))
                u=b*np.outer(row,col)
                assert np.min((r**(2*d))*svd(b0,compute_uv=False)-svd(u,compute_uv=False))>=-1.e-10
                if x>.08 and x<1:
                    left=shrink(H(gs,fs,x,Q),theta)
                    right=sum(shrink(H(g,f,x/y,Q),theta) for y in rho)
                    assert abs(left-right)<1.e-11
                    t+=1
                vals.append([norm(b)**2,norm(b@b.T)**2,shrink(b,theta)])
            w,a,phi=weights@np.array(vals)
            assert abs(W-w)<1.e-10 and a<=K0/3+1.e-11 and w<=phi+K0/(12*theta)+1.e-10
            lower,upper=interval(g,f,theta,Q,1.e-4,100.,1.17)
            assert lower<=phi<=upper
            assert abs(np.sum([norm(x)**2 for x in f])-sum((abs(u)**2).sum() for u in f))<1.e-11
            n+=1
    return n,t
def errors():
    count=0
    for i in range(36):
        x,y=rng.normal(size=2)
        a,b=abs(x),abs(y)
        def phi(s):return (x*x/(x*x+s)-y*y/(y*y+s))**2
        val=quad(phi,0,np.inf,epsabs=1.e-11)[0]
        assert val<=4/3*(a-b)**2+1.e-10
        n=4
        G0=rng.normal(size=(n,n))
        G=G0@G0.T
        G/=norm(G)
        E=rng.normal(size=(n,n))
        G1=G+.003*(E+E.T)
        O=rng.normal(size=(2,n,n))
        F=[v@G for v in O]
        F1=[v@G1 for v in O]
        delta=norm(G1-G)
        df=norm(np.hstack(F)-np.hstack(F1))
        for s in (.001,.01,.1,1,10):
            Q=7
            cap=df/(2*math.sqrt(s))+(1+math.sqrt(Q)/2)*norm(np.hstack(F1))*delta/s
            assert norm(H(G,F,s,Q)-H(G1,F1,s,Q))<=cap+1.e-13
            count+=1
    return count
def main():
    example=json.loads((here/'trial.json').read_text())
    cap=ra.endpoint(example['endpoint'])
    assert F(cap['nonnegative_band'])<F('0.000000060')
    assert F(ra.output(example['output'])['band'])<F('0.027')
    assert F(ra.posterior(example['posterior'])['upper']['total'])<F('0.126')
    try:ra.endpoint(dict(example['endpoint'],shift_factor=1))
    except ValueError:pass
    else:raise ValueError('wrong shift factor accepted')
    return dict(exact_rank_cases=ordering(),exact_root_partials=bernoulli(),
                grouped_thermal_tests=post(),soft_and_spectator_tests=soft(),
                resolvent_checks=errors(),examples=example,endpoint=cap)
if __name__=='__main__':print(json.dumps(main(),indent=2))
