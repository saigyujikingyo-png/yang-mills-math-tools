"""Local ordered Wilson derivatives for HX9. Not a sampling test of HX10."""
import numpy as np
rng=np.random.default_rng(407044)

def q():
    x=rng.normal(size=4)
    return x/np.linalg.norm(x)

def iv(x):
    return x*np.array([1,-1,-1,-1])

def times(p,q):
    r,a,b,c=p
    s,x,y,z=q
    return np.array([r*s-a*x-b*y-c*z,r*x+a*s+b*z-c*y,r*y-a*z+b*s+c*x,r*z+a*y-b*x+c*s])

def prod(*args):
    out=args[0]
    for y in args[1:]:
        out=times(out,y)
    return out

def ad(a,v):
    return prod(a,v,iv(a))

def eps(v,t):
    a=np.linalg.norm(v)
    return np.array([np.cos(a*t),0,0,0])+v*(np.sin(a*t)/a)

def trial(flat=False):
    A,B,C,D=[q() for _ in range(4)]
    X,Y0=[np.r_[0.,rng.normal(size=3)] for _ in range(2)]
    if flat:
        D=prod(A,B,iv(C))
        Y0=ad(iv(D),X)
    P=prod(A,B,iv(C),iv(D))
    Y=ad(D,Y0)
    err=cost=0.
    for b in np.eye(4)[1:]:
        v=ad(A,b)
        T=(prod(X,v,P)-prod(v,P,Y))[1:]
        # Differentiate Im P first in A and C together, then in B.
        def G(t,s):
            return prod(eps(X,t),A,eps(b,s),B,iv(C),eps(Y0,-t),iv(D))[1:]
        def diff(h):
            return (G(h,h)-G(h,-h)-G(-h,h)+G(-h,-h))/(4*h*h)
        exact=(4*diff(0.0015)-diff(0.003))/3
        err=max(err,np.linalg.norm(exact-T))
        cost+=T@T
    if flat:
        assert abs(cost-8*(X@X)) < 1e-10
    return err

if __name__=='__main__':
    for flag in [False,True]:
        es=[trial(flag) for _ in range(180)]
        print('HX9', 'flat' if flag else 'arbitrary', len(es), 'max error',max(es))
        assert max(es)<1e-8
