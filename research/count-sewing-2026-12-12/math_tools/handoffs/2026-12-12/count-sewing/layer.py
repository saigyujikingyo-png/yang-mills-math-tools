"""Independent checks for the layer-score identities and the asymmetric lengths."""
from itertools import product
from math import sqrt,log,pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive
from circles import make


def colour():
    cases=[]
    for dims in ((2,2,2),(4,4,4),(4,6,8),(6,6,6),(3,4,5),(7,5,3)):
        edges={}
        even=all(n%2==0 for n in dims)
        def cycle(x,n):return 2 if n%2 and x==n-1 else x%2
        d=((0,1,2),(1,0,3),(2,3,0))
        for pos in product(*(range(n) for n in dims)):
            for i in range(3):
                if even:
                    c=(0,2,3)[i]
                    for j in range(3):c^=(pos[j]%2)*d[i][j]
                else:
                    c=3*i+sum(cycle(pos[j],dims[j]) for j in range(3) if i!=j)%3
                edges[pos,i]=c
        paid=dict.fromkeys(edges,0)
        for pos,i in edges:
            def shift(j):
                return tuple((pos[k]+(k==j))%dims[k] for k in range(3))
            for j in range(i+1,3):
                face=((pos,i),(shift(j),i),(pos,j),(shift(i),j))
                assert len({edges[key] for key in face})==4
                for key in face:paid[key]+=1
        assert set(paid.values())=={4}
        cases.append([list(dims),len(edges),max(edges.values())+1])
    return cases


def haar():
    # Directional second moment in a vMF density on S^3 by two independent integrals.
    rng=np.random.default_rng(7006)
    theta=pi*np.arange(1,257)/257
    tau=np.cos(theta);wt=np.sin(theta)**2
    def E2(d,q):
        r=np.linalg.norm(d)
        norm=np.dot(q,q)
        if r<1e-13:return 0.,norm/4
        p=wt*np.exp(r*(tau-1));p/=p.sum()
        a=np.dot(q,d)/r
        return a*(p@tau),a*a*(p@(tau*tau))+(norm-a*a)*(p@(1-tau*tau))/3
    def mean(r):return ive(2,r)/ive(1,r) if r>0 else 0.
    def unit(x):return x/np.linalg.norm(x)
    err=[];end=[];rat=[]
    for beta,s in product((1.,2.299188,2.510363,4.),(1.,.75,.25,.0625,.015625)):
        for _ in range(24):
            a,b=unit(rng.normal(size=4)),unit(rng.normal(size=4))
            u=a@b
            pins=[unit(rng.normal(size=4)) for _ in range(4)]
            chi=np.mean(pins,axis=0)
            H=beta*(b+4*s*chi)
            lam=beta/s
            d=lam*a+H
            def terms(d,h):
                ax,aa=E2(d,a);hx,hh=E2(d,h)
                v=1-ax
                rhs=lam**2*(v-(1-aa)/2)+1.5*lam*ax+.5*(-3*hx+h@h-hh)
                return v,rhs
            v,a1=terms(d,H)
            v0,a0=terms(lam*a,0*a)
            psi=lam**2/beta*(v-v0)
            direct=lam**2/beta*(mean(lam)-mean(np.linalg.norm(d))*(d@a)/np.linalg.norm(d))
            err.append(max(abs(psi-(a1-a0)/beta),abs(psi-direct)))
            assert -2-1e-10<=psi<=(9+sqrt(17))*beta+1e-10
            m=1-E2(d,chi)[0]
            assert 0<=m<=2
            rat.append(psi-beta*m)
            # Small-s limit (the universal formula uses unit radius).
            end.append(abs(.5*(-3*beta*u+beta**2-(beta*u)**2)/beta
                            -(.5*beta*(1-u*u)-1.5*u)))
    assert max(err)<2e-10 and max(end)<5e-14
    return dict(rows=len(err),max_error=max(err),end_formula=max(end),
                score_range=[min(rat),max(rat)])


def torus():
    # SU(2) one spatial circle. Spin truncation is used only for a matched
    # numerical identity; no claim on a physical cutoff is made from this check.
    samples=[]
    n=np.arange(20)
    for beta in (1.,2.299188,2.510363,4.):
        for width,N in ((2,6),(3,8),(4,6)):
            def z(x):
                v=ive(n+1,x)
                L=v/v[0]
                d=ive(n+2,x)/v+n/x-v[1]/v[0]
                return L,d
            base=z(beta)[0]
            expected=sum(a*log(np.sum(base**(length*width)))
                         for a,length in ((1,N),(-2,N-1),(1,N-2)))
            x,weights=leggauss(40)
            vals=[];scores=[]
            for s in (x+1)/2:
                L,r=z(beta/s)
                vals.append(L**width)
                scores.append(-width*beta*r/s**2)
            A=np.array(vals);f=np.array(scores)
            w=base**(width*(N-2))
            den=(A*w)@A.T
            one=(A*f*w)@A.T
            mixed=(A*f*w)@(A*f).T/den-(one*one.T)/(den*den)
            actual=weights@mixed@weights/4
            samples.append((actual,expected,abs(actual-expected)))
    assert max(e for a,b,e in samples)<3e-12
    return dict(circles=len(samples),error=max(e for a,b,e in samples),
                first=list(samples[0][:2]))


def motion():
    tests=rows=0;paid=0.
    for n in [2,3,5]:
        for seed in range(4):
            for R,s,sg,a in [(18,2,2,1),(12,1.5,.5,.5),(10,1,.5,.25)]:
                K,E=make(n,seed+7741)
                tr=np.trace(K(R))
                mean=(E*np.exp(-R*E)).sum()/tr
                Z=tr*np.exp(mean*R)
                def C(t):return np.exp(mean*t)*K(t)
                def z(t):return np.trace(C(R+t))/Z
                W=lambda t:.5*(C(t)+C(t+sg))
                f=lambda t:(C(t+sg)-C(t))/(sg*W(t))
                p=lambda t:W(t)*W(R-sg-t)/(N*Z)
                N=(z(sg)+z(-sg)+2)/4
                B=(z(sg)+z(-sg)-2)/(sg**2*N)
                m=int((.5*(R-sg)-s)/a)
                seq=s+np.arange(m+1)*a
                w=np.array([np.sum(p(t)*f(t)**2)-B for t in seq])
                assert np.min(w)>-2e-12 and np.max(np.diff(w))<2e-12
                H=[];errs=[]
                for j,t in enumerate(seq[:-1]):
                    c=R-sg-t
                    L=np.einsum('xy,yz,zx->xyz',W(t),C(a),W(c-a))/(N*Z)
                    assert abs(L.sum(2)-p(t)).max()<1e-13
                    assert abs(L.sum(1)-p(t+a)).max()<1e-13
                    assert abs((L*f(t)[:,:,None]).sum(1)-p(t+a)*f(t+a)).max()<1e-13
                    gap=np.sum(L*(f(t)[:,:,None]-f(t+a)[:,None,:])**2)
                    assert abs(gap-w[j]+w[j+1])<2e-13
                    assert abs((p(t)*f(t)*f(c)).sum()-B)<5e-13
                    delta=np.sum(f(t)*(p(t+a)-p(t)))
                    h=np.linalg.norm(np.sqrt(L)-np.sqrt(L.swapaxes(1,2)))
                    step=np.sqrt(np.sum((f(t)-f(t+a))**2*p(t+a)))
                    assert abs(delta)<=h*(sqrt(max(0,gap))+step)+5e-13
                    H.append(h*h)
                    errs.append(j*a*(max(0,a*w[j]-delta)+h*step))
                    rows+=1
                r=a*np.arange(m)
                X=a*r@w[:-1];Y=a*r.sum()*w[-1]
                eps=a*a*np.sum(w[1:-1]-w[-1])
                assert abs(r**2@(-np.diff(w))-2*(X-Y)+eps)<1e-12
                budget=2*(sum(H)+sum(errs))
                assert X+Y<=budget+3e-12
                if budget>1e-12:paid=max(paid,float((X+Y)/budget))
                tests+=1
    u=np.linspace(.0,.999999,250)
    ratios=np.linspace(0.,2.,161)
    for z in ratios:
        B=max(0.,1-z*z)
        k=2/(1+sqrt(1-B*B))
        assert np.max((1-u*u)/(1+(z*z-1)*u))<=k+3e-11
    return dict(models=tests,transitions=rows,max_fraction=paid,
                unequal_lengths=len(u)*len(ratios))


def verify():
    return dict(geometries=colour(),single=haar(),short_circle=torus(),motion=motion())
