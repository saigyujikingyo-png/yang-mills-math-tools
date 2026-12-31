"""Finite independent checks for P10, (21), (27) and (SP2).
Use ordinary quaternion arithmetic. No Monte Carlo on the Wilson action."""
from fractions import Fraction as F
from random import Random
from itertools import product
from pathlib import Path
import runpy

code=runpy.run_path(str(Path(__file__).with_name("first.py")))
mul,quat,add,dot,adj=[code[k] for k in ('mul','quat','add','dot','adj')]
rng=Random(530)

def unit():
    a=tuple(rng.randrange(-8,9) for j in range(3))
    r=dot(a,a)
    return mul(F(1,1+r),(1-r,*(2*j for j in a)))

def conj(q):
    return q[0], *[-z for z in q[1:]]

def diff():
    zero=(0,0,0,0)
    cnt=0
    for e in range(3):
        c=(0,*(int(j==e) for j in range(3)))
        for _ in range(64):
            t,x,u=unit(),unit(),unit()
            w=tuple(rng.randrange(-6,7) for _ in range(3))
            # left and right endpoint controls need not be equal
            g=quat(quat(t,x),conj(u))
            a=quat(quat(mul(w[0],quat(c,t)),x),conj(u))
            b=quat(quat(t,mul(w[1],quat(quat(quat(conj(t),c),t),x))),conj(u))
            d=quat(quat(t,x),conj(mul(w[2],quat(c,u))))
            assert add(add(a,b),d)==add(mul(w[0]+w[1],quat(c,g)),mul(-w[2],quat(g,c)))
            cnt+=1
    return cnt

def spectral():
    import numpy as np
    rn=np.random.default_rng(305)
    cnt=0
    for dim in (2,3,5,8):
        for _ in range(12):
            x=rn.random((dim,2*dim))
            T=x@x.T/dim
            x=rn.random((3*dim,3*dim))-.5
            S=(x+x.T)/dim
            B=rn.random((3*dim,dim))
            lam,u=np.linalg.eigh(T)
            theta,v=np.linalg.eigh(S)
            N=16
            norm=sum(lam**N)
            V=(v.T@B@u)**2
            for r in range(1,N-1):
                m1=np.trace(B.T@np.linalg.matrix_power(S,r-1)@B@
                            np.linalg.matrix_power(T,N-r-1))/norm
                m2=np.sum(V*theta[:,None]**(r-1)*lam[None,:]**(N-r-1))/norm
                assert abs(m1-m2)<(abs(m2)+1)*1e-11
                cnt+=1
    return cnt

def weighted():
    cnt=0
    for n in range(1,7):
        for s in product((-1,0,1),repeat=n):
            t=sum(x*x for x in s)
            if not t:
                continue
            for v in (F(0),F(1),F(-3,2),F(5,4)):
                p=sum(v**(j-i)*s[i]*s[j] for i in range(n) for j in range(i+1,n))
                w=[0]+[sum(sum(s[max(0,i-l):min(i,n)])**2
                           for i in range(1,n+l)) for l in range(1,n+1)]
                e=v**n*sum(s)**2+(1-v)*v**(n-1)*w[n]
                e+=(1-v)**2*sum(v**(l-1)*w[l] for l in range(1,n))
                assert t+2*p==e
                cnt+=1
    return cnt

if __name__=="__main__":
    print("two sided derivatives, spectral, windows",diff(),spectral(),weighted())
