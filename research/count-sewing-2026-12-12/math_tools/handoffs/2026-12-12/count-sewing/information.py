"""Conditional direction bits, true prefix information and the missing tag term."""
import numpy as np
from math import exp,log
import mpmath as mp
from circles import make,norm

def kl(p,q):
    return float(np.sum(p*np.log(p/q)))

def check(n,seed,b,v,l,R):
    T,_=make(n,seed)
    Z=lambda t:np.trace(T(t))
    F=lambda t:log(Z(t))
    marginal=np.diag(T(R))/Z(R)
    p=lambda s:T(s)*T(R-s)/Z(R)
    refs=lambda s:T(s)**2/Z(2*s)
    def mutual(s):return kl(p(s),np.outer(marginal,marginal))
    J=lambda s:F(2*s)+F(2*R-2*s)-2*F(R)
    B=lambda s:mutual(s)-mutual(s+l)
    def D(s):
        P=np.einsum('ab,bc,ca->abc',T(s),T(l),T(R-s-l))/Z(R)
        Q=np.einsum('ab,bc,ca->abc',T(R-s),T(l),T(s+l))/Z(R+2*l)
        return kl(P,Q)
    def C(s,u):
        X=np.einsum('ax,xy,yb,ba->axyb',T(l),T(s),T(u-s),T(R-u-l))/Z(R)
        Q=X.sum(2,keepdims=True)*X.sum(1,keepdims=True)/X.sum((1,2),keepdims=True)
        assert abs(X.sum()-1)<1e-12
        # Lexicographic two-coordinate encoding, including conditional prefixes.
        x=X.reshape(n,n,2,n//2,n)
        q=Q.reshape(n,n,2,n//2,n)
        initial=kl(x.sum(3),q.sum(3))
        tail=np.sum(x*np.log((x/x.sum(3,keepdims=True))/(q/q.sum(3,keepdims=True))))
        assert initial>=-1e-13 and tail>=-1e-13
        assert abs(initial+tail-kl(X,Q))<2e-12
        return kl(X,Q)
    c=C(b,v);d=C(R-v-l,R-b-l)
    W=B(b)-B(v)
    assert abs(W-c-d)<1e-12
    assert abs(D(b)-D(v)-c+d)<1e-12
    assert J(b)+c<=J(b)+W+1e-12<=2*(J(b)+c)+2e-12
    assert abs(kl(p(b),refs(b))+kl(p(b),refs(R-b))-J(b))<1e-12
    assert (R-2*b)%l==0
    assert sum(D(u) for u in range(b,R-b,l))<=2*(J(b)-kl(p(b),refs(b)))+2e-12
    return abs(W-c-d)

def red():
    with mp.workdps(70):
        R=mp.mpf(48); b=6; v=18
        out=[]
        for n in (8,16,32,64,96):
            d=mp.mpf(2)**n
            F=lambda s:mp.log(d+mp.expm1(s/R))
            def H(s):
                diag=(1+mp.expm1(s/R)/d)*(1+mp.expm1((R-s)/R)/d)
                off=(d-1)*mp.expm1(s/R)*mp.expm1((R-s)/R)/d**2
                den=1+mp.expm1(1)/d
                x=mp.expm1(s/R)/d
                return (diag*mp.log(d*(1+x))+off*mp.log(d*x))/den
            C=d*((H(b)-H(b+1))-(H(v)-H(v+1)))
            J=d*(F(2*b)+F(2*R-2*b)-2*F(R))
            out.append([n,float(J),float(C)])
        assert out[-1][2]>5*out[0][2] and abs(out[-1][1]-out[-2][1])<1e-13
    return out

def coin():
    rng=np.random.default_rng(670)
    worst=0.; sharp=0
    for n in (2,3,4,7,20):
        for trial in range(30):
            p,q=rng.dirichlet(np.ones(n)*.7,size=2)
            nu=.5*(p+q)
            f=(p-q)/(p+q)
            r=nu@(f*f)
            P=np.outer(p,q)
            C=.5*np.sum((P-P.T)**2/(P+P.T))
            assert r<=C+2e-13 and C<=2*r-r*r+2e-13
            accum=1.
            for j in range(20):
                accum-=(nu@((1-f**2)*f**j))**2
                k=j+1
                assert -2e-12<=accum-C<=(k/(k+1))**k/(k+1)+2e-12
            worst=max(worst,accum-C)
    for k in range(1,22):
        r=k/23
        p=np.array([r,0,1-r])
        q=np.array([0,r,1-r])
        P=np.outer(p,q)
        den=P+P.T
        C=.5*np.sum((P-P.T)[den>0]**2/den[den>0])
        assert abs(C-2*r+r*r)<1e-13
        sharp+=1
    return dict(pairs=150,equality=sharp,worst_after_20=float(worst))

def weighted():
    vals=[]
    for n in (2,3,5):
        for seed in range(8):
            T,_=make(n,seed)
            Y=1
            t=3
            m=3
            # Condition on the same terminal vertex for both half bridges.
            old=np.outer(T(1)[0]*T(m*t+2)[:,Y],T(1)[0]*T(m*t+2)[:,Y])
            old/=old.sum()
            upper=1.
            naive=1.
            raw=old.copy()
            for j in range(m):
                remaining=(m-j-1)*t+2
                K=T(t)*T(remaining)[None,:,Y]/T(t+remaining)[:,Y,None]
                assert abs(K.sum(axis=1)-1).max()<1e-13
                new=np.zeros_like(old)
                r=np.zeros_like(old)
                S=np.zeros_like(old)
                for x in range(n):
                    for y in range(n):
                        A=np.outer(K[x],K[y])
                        chi2=((A-A.T)/(A+A.T))**2
                        r[x,y]=.5*np.sum((K[x]-K[y])**2/(K[x]+K[y]))
                        S[x,y]=np.sum(A*chi2)
                        new+=old[x,y]*A*chi2
                factor=np.sum(old*r)/old.sum()
                upper*=2*factor-factor*factor
                naive*=np.sum(raw*S)
                raw=K.T@raw@K
                old=new
            assert old.sum()<=upper+1e-13
            vals.append([float(old.sum()),float(upper),float(naive)])
    assert max(abs(a-c) for a,_,c in vals)>1e-6
    return dict(chains=len(vals),examples=vals[:2],max_naive_error=max(abs(a-c) for a,_,c in vals))

def verify():
    counts=[check(n,s,b,v,l,R) for n in (4,6) for s in range(8)
            for b,v,l,R in ((2,5,1,16),(4,8,2,24),(3,6,3,24),(8,12,4,40))]
    return dict(information_checks=len(counts),max_split_error=max(counts),label_example=red(),
                single=coin(),weighted=weighted())
