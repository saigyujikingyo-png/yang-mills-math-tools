"""Separate Gauss--Hermite and transfer computations for the same symmetric prior."""
from pathlib import Path
from itertools import product
import numpy as np
from scipy.special import roots_hermitenorm,eval_hermitenorm,ndtr
from math import factorial,sqrt,pi,cosh,exp
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'prefix-force'))
from threshold import nested
def trial(n):
    beta=.62
    X=np.array([[1.,0],[-1.,0],[0,1.],[0,-1.]])
    alpha=np.array([.15,.15,.35,.35])
    q=beta*(X@X.T)
    joint=alpha[:,None]*np.exp(q)*alpha[None,:]
    Z=joint.sum();joint/=Z
    pr=joint.sum(1);P=joint/pr[:,None]
    f=np.array([1.,1.,0.,0.]);f-=pr@f
    h,w=roots_hermitenorm(n);w/=sqrt(2*pi)
    g=np.array(np.meshgrid(h,h)).reshape(2,-1).T;wt=np.outer(w,w).ravel()
    e=np.exp(sqrt(beta)*(g@X.T)-beta/2)
    root=e@alpha/sqrt(Z)
    m=(e@(alpha*f))/(root*sqrt(Z))
    def inner(a,b):return (pr*a)@b
    I=inner(f,P@f)-inner(P@f,P@f)
    assert np.allclose((wt*root**2)@m**2,inner(f,P@f),atol=1e-9,rtol=0)
    errors=[];rows=[]
    for d in [0,2,4,6]:
        # Direct chaos expansion in the orthonormal Gaussian normalization.
        v=np.zeros(len(g))
        for i,j in product(range(d+1),repeat=2):
            if i+j>d:continue
            basis=eval_hermitenorm(i,g[:,0])*eval_hermitenorm(j,g[:,1])/sqrt(factorial(i)*factorial(j))
            v+=basis*((wt*basis)@(m*root))
        A=v/root
        # Direct conditional expectations, keeping the common Gaussian on each arm.
        EXA=np.zeros((4,4))
        for i,j in product(range(4),repeat=2):
            EXA[i,j]=(wt*e[:,i]*e[:,j]*np.exp(-q[i,j]))@A
        mean=(P*EXA).sum(1)
        J=(joint*(f[:,None]-(P@f)[None,:])*EXA).sum()
        C=(wt*root**2)@(A*A)-inner(mean,mean)
        ratio=sum(q**k/factorial(k) for k in range(0,d+1,2))/np.cosh(q)
        K=P*ratio;df=(P-K)@f
        a=inner(f,K@f)
        b=inner(P@f,K@f)
        c=inner(K@f,K@f)
        err=max(abs(J-(a-b)),abs(C-(a-c)),abs(I-2*J+C-inner(f,df)+inner(df,df)),
                np.max(np.abs(K@f-mean)))
        errors.append(float(err))
        loss=inner(f,df)-inner(df,df)
        assert -1e-13<=loss<=(1-ratio.min())*inner(f,f)+1e-13
        rows.append([d,round(2*J-C,12),round(loss,12)])
    assert np.max(np.abs(K@P-P@K))>1e-10
    return rows,max(errors),float(I)
def bins():
    # Separate partition-function computation on (-infinity, l0), ... , (l2, infinity).
    tests=0;err=0.
    L=[-1.,0.,1.]
    def moments(m):
        t=np.array([-np.inf,*L,np.inf])-m
        p=np.diff(ndtr(t));e=np.exp(-t*t/2)/sqrt(2*pi);e1=m*p-np.diff(e)
        v=np.zeros((4,4));v[0,0]=1+m*m
        for i in range(1,4):
            v[i,0]=v[0,i]=sum(e1[i:])
            for j in range(1,4):v[i,j]=sum(p[max(i,j):])
        return np.array([m,*[sum(p[i:]) for i in range(1,4)]]),v
    for m,n in product(np.linspace(-5,5,21),repeat=2):
        a,A=moments(m);b,B=moments(n)
        D=(A+B-np.outer(a,b)-np.outer(b,a))/2
        f,c,_=nested(m,n,L,.5,[1,-2,1],1.,.25)
        err=max(err,np.max(np.abs(D[1:,1:]-c)),np.max(np.abs(.5*(a-b)[1:]-f)))
        for j in range(1,4):
            u,v=m-L[j-1],n-L[j-1]
            err=max(err,abs(D[0,j]-.5*((m-n)*(ndtr(u)-ndtr(v))+
                    (exp(-u*u/2)+exp(-v*v/2))/sqrt(2*pi))))
        assert np.linalg.eigvalsh(D)[0]>-1e-13
        tests+=1
    assert err<1e-13
    return tests
if __name__=='__main__':
    a,b,c=trial(84);e,f,g=trial(120)
    assert b<1e-10 and f<1e-10 and np.max(np.abs(np.array(a)-np.array(e)))<3e-11
    print(json.dumps(dict(orders=[84,120],error_below=1e-10,innovation=round(g,12),degree_gain_loss=e,nested_cases=bins()),indent=2))
