"""Spectral folding, both walls, geometry of innovation and the prefix estimate."""
import json
import numpy as np
from scipy.linalg import eigvalsh
from fractions import Fraction as Q

def folded():
    count=sharp=0
    for M in range(1,14):
        i=np.arange(M+1)
        W=np.eye(M+1)[:,1:]-np.eye(M+1)[:,:1]
        for d in (1,2,4,7):
            for u,v in [(0,0),(2,0),(0,3),(2,5)]:
                l=d+u
                N=2*(l+M+d+v)
                for z in (.002,.1,.4,.8,.994,.999999):
                    x=i+l
                    sep=np.abs(x[:,None]-x)
                    dist=x[:,None]+x
                    G=z**sep+z**(N-sep)
                    H=z**dist+z**(N-dist)
                    Z=z**np.abs(i[:,None]-i)
                    A=np.stack([z**i,z**(M-i)]).T
                    assert np.max(abs((1-z**N)*Z+z**(N-M)*A@A[:,::-1].T-G))<2e-14
                    assert eigvalsh(G-(1-z**(N-M))*Z)[0]>-1e-13
                    assert eigvalsh(W.T@((1-z**M)*Z-A@A.T)@W)[0]>-1e-12
                    # Remove the common 1+z^N *before* subtracting rows at z close to 1.
                    def centered(k):return -np.expm1(k*np.log(z))*np.expm1((N-k)*np.log(z))
                    assert np.max(abs(centered(dist)+1+z**N-H))<3e-14
                    t=eigvalsh(W.T@centered(dist)@W,W.T@centered(sep)@W)
                    bound=z**(2*d)*(1-z**M)/(1-z**(4*d+M))
                    assert t[0]>-1e-8 and t[-1]<=bound+1e-8 and bound<=M/(4*d+M)+1e-9
                    count+=1
                if not u+v:
                    for q in (Q(1,5),Q(99,100),Q(999999,1000000)):
                        a=q**(2*d)*(1-q**M)**2
                        b=1+q**N-q**M-q**(N-M)
                        assert a/b==q**(2*d)*(1-q**M)/(1-q**(4*d+M))
                        assert a*(4*d+M)<M*b
                        sharp+=1
    return count,sharp

def test():
    rng=np.random.default_rng(162024)
    def arr(n,k):return rng.normal(size=(n,k))+1j*rng.normal(size=(n,k))
    adj=lambda x:x.T.conj()
    gram=lambda x:adj(x)@x
    count=0
    for i in range(270):
        m=arr(17,4)
        g=arr(17,3)
        g[12:]=0
        h=arr(17,2)
        h[4:]=0
        U=arr(2,3)
        w=g-h@U
        # first 4 old coordinates, next 8 new, last 5 unread
        e=gram(arr(3,3))
        H=gram(g[:4])+e
        K=adj(g)@h@U+adj(U)@adj(h)@g-gram(h@U)
        assert np.max(abs(gram(g)-gram(w)-K))<1e-12
        assert np.max(abs(H-K-gram(w[:4])-e))<1e-12
        L=adj(w)@m
        X=arr(3,4)
        t=rng.uniform(.01,.99)
        v=gram(m[4:12])
        Y=adj(X)@L+adj(L)@X-adj(X)@(gram(w)+(1/t-1)*(H-K))@X-t*gram(m)
        D=(1-t)*v-Y
        W=w@X
        target=gram(W[:4]-t*m[:4])/t+gram(W[4:12]-m[4:12])+t*gram(m[12:])+(1/t-1)*adj(X)@e@X
        assert np.max(abs(target-D))<1e-8 and eigvalsh(D)[0]>-1e-8
        a=m[:,0]; b=w[:,0]
        a=a/np.linalg.norm(a); b=b/np.linalg.norm(b)
        c=np.linalg.norm(b[:4])**2
        r=abs(np.vdot(a,b))**2
        assert np.linalg.norm(a[4:12])**2+1e-13>=max(0,(r*(1-c))**.5-((1-r)*c)**.5)**2
        count+=1
    return count

def prefixes():
    n=0
    rng=np.random.default_rng(25121)
    for N in range(6,66,2):
        for k in range(1,N//2+1):
            x=rng.normal(size=N)+1j*rng.normal(size=N)
            x/=np.linalg.norm(x)
            y=np.roll(x,k)
            p=lambda a:np.r_[0,np.cumsum(abs(a)**2)]
            a,b=p(x),p(y)
            L=N//2
            diff=np.sqrt(max(0,1-abs(np.vdot(x,y))**2))
            assert np.max(b-a)<=diff+1e-12
            assert np.sum(a[k:k+L]-a[:L])<=k+1e-12
            assert min(b[k:k+L]-a[:L])<=diff+2*k/N+1e-12
            n+=1
    return n
if __name__=='__main__':
    c,s=folded()
    print(json.dumps(dict(folded=c,endpoint_exact=s,matrices=test(),prefixes=prefixes()),indent=2))
