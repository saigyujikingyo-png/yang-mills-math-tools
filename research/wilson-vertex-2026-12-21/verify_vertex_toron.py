"""VT local Taylor coefficient, toron symbol, and normalized time sum.
This script is not a simulation of the weighted Wilson posterior.
"""
import math
import numpy as np


def qmul(a,b):
    return np.r_[a[0]*b[0]-np.dot(a[1:],b[1:]),
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]


def qinv(a):
    return a*np.array([1.,-1.,-1.,-1.])


def qexp(v):
    r=np.linalg.norm(v)
    return np.r_[math.cos(r),v*np.sinc(r/math.pi)]


def mixed_test(X,v,w):
    # Use d_s (1/2)|1-P(s,t)|^2 at s=0. Then a centered t^2 coefficient.
    def ds(t):
        a,b=qexp(t*v),qexp(t*w)
        seq=[a,b,qinv(a),qinv(b)]
        dseq=[qmul(a,np.r_[0.,X[0]]),qmul(b,np.r_[0.,X[1]]),
              qmul(np.r_[0.,-X[2]],qinv(a)),qmul(np.r_[0.,-X[3]],qinv(b))]
        val=np.array([1.,0,0,0])
        der=np.zeros(4)
        for p,dp in zip(seq,dseq):
            der=qmul(der,p)+qmul(val,dp)
            val=qmul(val,p)
        return np.dot(der,val-np.array([1.,0,0,0]))
    def estimate(t):
        return (ds(t)+ds(-t))/t**2
    dt=.003
    actual=(4*estimate(dt/2)-estimate(dt))/3
    expected=4*np.dot(X[0]+X[1]-X[2]-X[3],np.cross(v,w))
    return abs(actual-expected)/(1+abs(expected))


def spectral_test(X,v,k):
    p=np.r_[2*np.sin(X),2*np.sin(k/2)]
    q=np.r_[2*v*np.cos(X),0.]
    c=np.dot(p,q)
    nu=np.dot(p,p)
    K=nu*np.eye(4)-np.outer(p,p)
    P=K/nu
    pq=np.outer(p,q)+np.outer(q,p)
    B=pq-2*c*np.eye(4)
    T=(pq-c*np.eye(4))/nu
    M=pq[:3,:3]-c*np.eye(3)
    mu2=np.dot(p[:3],p[:3])
    return max(np.linalg.norm(K@T+T@K-B),
               np.linalg.norm(T@p-q),
               np.linalg.norm(P@T@P+c/nu*P),
               abs(np.sum(M*M)-2*mu2*np.dot(q,q)-c*c))


def time_sum(mu):
    gamma=2*math.asinh(mu/2)
    t=np.arange(-math.ceil(40/gamma),math.ceil(40/gamma)+1)
    actual=np.sum((t*np.exp(-gamma*abs(t))/(2*math.sinh(gamma)))**2)
    expected=math.cosh(gamma)/(8*math.sinh(gamma)**5)
    return abs(actual/expected-1)


if __name__=='__main__':
    rng=np.random.default_rng(7435)
    taylor=max(mixed_test(rng.normal(size=(4,3)),rng.normal(size=3),
                          rng.normal(size=3)) for _ in range(128))
    frequency=max(spectral_test(rng.normal(size=3),rng.normal(size=3),
                               rng.uniform(-math.pi,math.pi)) for _ in range(512))
    time=max(time_sum(2.**(-j)) for j in range(11))
    print('128 Taylor relative errors',taylor)
    print('512 Ward, Sylvester and TT errors',frequency)
    print('11 weighted time sum relative errors',time)
    assert taylor<2.e-7 and frequency<1e-10 and time<1e-11
