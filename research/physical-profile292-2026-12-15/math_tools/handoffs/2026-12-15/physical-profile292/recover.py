"""WP7–14. Three independent tests: actual positive transfers, integral, rational moments."""
from math import comb,cosh,tanh,exp,expm1,log
from fractions import Fraction as F
import itertools
import numpy as np


def symker(z,t):
    return (exp(-z*t)+exp(-z*(1-t)))/(1+exp(-z))


def kernel(z,t):
    if z==0:
        return t*t
    return 2*(-t*z*expm1(-z)+expm1(-t*z)+exp(-(1-t)*z)-exp(-z))/(z*z*(1+exp(-z)))


def directly():
    tests=0
    # independent positive scalar transfers from a path Laplacian, measured in a site basis
    for n in (2,3,6,10):
        for k in (1,4,11):
            d = np.diff(np.eye(n),axis=0)
            gen = k*d.T@np.diag(np.arange(1,n)/n)@d
            E,Q = np.linalg.eigh(gen)
            E[0]=0
            ns=256
            W = (Q*np.exp(-E/ns))@Q.T
            assert min(W.flat)>-2e-14
            B = [np.eye(n)]
            for _ in range(ns):
                B.append(W@B[-1])
            Z = np.trace(B[-1])
            omega = np.exp(-E)/Z
            for s in [np.linspace(0,1,n),np.arange(n)%2, np.ones(n)]:
                f = s - s @ np.diag(B[-1])/Z
                h = (Q.T * f)@Q
                vs = [(E[q]-E[p], (omega[p]+(p!=q)*omega[q])*h[p,q]**2)
                      for p in range(n) for q in range(p,n)]
                cov = np.array([(f@(B[j]*B[ns-j].T)@f)/Z for j in range(ns)])
                pred = np.array([sum(r*symker(z,t/ns) for z,r in vs) for t in range(ns)])
                np.testing.assert_allclose(cov,pred,atol=2e-12)
                assert abs(np.sum(cov)/ns-sum(r*kernel(z,1) for z,r in vs))<3e-5
                circ = cov[(np.arange(ns)[:,None]-np.arange(ns)[None,:])%ns]
                for a in [1,3,8,31,64,113,128,240,ns]:
                    t=a/ns
                    y=np.sum(circ[:a,:a])/ns**2
                    x=sum(r*kernel(z,t) for z,r in vs)
                    assert abs(y-x)<4e-5
                    assert t**2*cov.mean()-1e-10 <=y <= t*cov.mean()+1e-10
                    tests+=1
                fhalf=np.ones(ns)/ns
                fhalf[ns//2:]*=-1
                half = sum(r*(2*tanh(z/2)/z-8*(1-1/cosh(z/2))/z**2) for z,r in vs if z)
                assert abs(fhalf@circ@fhalf-half)<4e-5
    print('WP7-9 positive periodic windows',tests)


def differences():
    t=0
    for z in [.07,.2,.8,1,2,4,9,32,100]:
        assert 0<4*kernel(z,.5)-kernel(z,1)<1
        for b,a in [(1/48,1/25),(1/31,1/15),(1/24,1/14)]:
            for j in range(10):
                c=.5+j*b
                assert a+c<1
                f=(kernel(z,c+a)+kernel(z,c-a)-2*kernel(z,c))/(2*a*a)
                v=cosh(j*b*z)*2*(cosh(a*z)-1)/(a*a*z*z*cosh(z/2))
                assert abs(f-v)<1e-8,(z,a,b,j,f,v)
                t+=1
    print('WP13 finite differences',t)


def determinant(matrix):
    a = [row[:] for row in matrix]
    out = F(1)
    for i in range(len(a)):
        j = next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None: return F(0)
        if i!=j:
            a[i],a[j]=a[j],a[i]
            out=-out
        out*=a[i][i]
        for j in range(i+1,len(a)):
            q=a[j][i]/a[i][i]
            a[j]=[y-q*x for x,y in zip(a[i],a[j])]
    return out


def moment():
    n=0
    # e^(bz) rational. Use a common zero atom and energy differences with repeated values.
    for roots in itertools.combinations_with_replacement([1,2,3,4,6],4):
        vals = [F(b,a) for a,b in itertools.combinations(roots,2)]+[F(1)]
        w = [F(k%3+1,30) for k in range(len(vals))]
        x = [(z+1/z)/2 for z in vals]
        R = [sum(r*(z**j+z**-j)/2 for z,r in zip(vals,w)) for j in range(13)]
        a = [sum(comb(k,i)*R[abs(k-2*i)] for i in range(k+1))/2**k for k in range(13)]
        assert all(a[k]==sum(r*v**k for v,r in zip(x,w)) for k in range(13))
        for k in range(1,7):
            normal = [[a[i+j] for i in range(k)] for j in range(k)]
            excess = [[a[i+j+1]-a[i+j] for i in range(k)] for j in range(k)]
            r=len(set(x))
            for M,rank in ((normal,r),(excess,r-1)):
                det=determinant(M)
                assert det>=0 and (det>0)==(k<=rank)
                n+=1
    print('WP14 exact Hankel and shifted minors',n)


if __name__=='__main__':
    directly()
    differences()
    moment()
