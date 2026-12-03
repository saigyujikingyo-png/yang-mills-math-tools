"""Early linear observables for one common periodic geometry.

All calls assume exact population moments C(k) on a common spacing.  The bounds
on samples need a joint event.  C(k) may be scalar or a real symmetric matrix.
"""
from fractions import Fraction as Q
from math import comb
import numpy as np

def price(period,t,l):
    """Smallest correction for the whole offset interval [0,l], in units of h."""
    j=Q(period)/2-Q(t)-1
    if j<0 or l<=0:raise ValueError('target exceeds midpoint or empty trial interval')
    return Q(l)/((2*j+1)*(j+l))

def early(t,l,w=0):
    if not isinstance(l,int) or l<1 or t-2*l<=w:raise ValueError('keep the earliest pair separated')

def row(period,t,c,w=0):
    """Upper coefficients for C(t+1). c is indexed 1,...,l. Exact on rational input."""
    l=len(c);early(t,l,w)
    theta=price(period,t,l)
    den=1+theta*sum(Q(v)**2 for v in c)
    z=[Q(1)]+[-Q(v) for v in c];d={}
    def put(k,v):
        if k<=t:d[k]=d.get(k,0)+v/den
    for a,x in enumerate(z):
        for b,y in enumerate(z):
            put(t-a-b,x*y);put(t+1-a-b,-x*y)
            put(t+1-a-b,theta*x*y);put(t+1-abs(a-b),-theta*x*y)
    return {k:v for k,v in sorted(d.items()) if v}

def blocks(C,period,t,l,w=0):
    """Return early H, the diagonal coefficient in (3), and C(t). No call at t+1."""
    early(t,l,w)
    theta=float(price(period,t,l))
    A=np.atleast_2d(np.asarray(C(t),float))
    def read(k):
        return np.zeros_like(A) if k==t+1 else np.atleast_2d(C(k))
    def key(i,j):
        return read(t-i-j)+(theta-1)*read(t+1-i-j)-theta*read(t+1-abs(i-j))
    H=np.block([[key(i,j) for j in range(l+1)] for i in range(l+1)])
    return H,np.diag([1]+[theta]*l),A

def upper(C,period,t,l,q,n,Y,w=0):
    """(6) for target indices 0,...,n in backwards order and probes n+1,...,l.

    Input t is the LATEST early separation.  In the note this is t'=t0+2nh.
    Y is a (probe x target) matrix.  Complex coefficients stay conjugated.
    """
    early(t,l,w)
    if not 0<=n<l or not 0<q<1:raise ValueError('need both targets and probes, 0<q<1')
    th=float(price(period,t,l));A=np.atleast_2d(C(t));m=len(A)
    Y=np.asarray(Y)
    if Y.shape!=((l-n)*m,(n+1)*m):raise ValueError('wrong shape')
    def read(k):return np.zeros_like(A) if k==t+1 else np.atleast_2d(C(k))
    def form(fun):return np.block([[fun(i,j) for j in range(l+1)] for i in range(l+1)])
    G=form(lambda i,j:read(t-i-j))
    H=form(lambda i,j:read(t+1-i-j))
    S=H-form(lambda i,j:read(t+1-abs(i-j)))
    D=G-H;z=Y.shape[1]
    V=np.vstack([np.eye(z),-Y])
    return ((1-float(q))*G[:z,:z] - D[:z,z:]@Y-Y.conj().T@D[z:,:z]
            +Y.conj().T@D[z:,z:]@Y + th*(V.conj().T@S@V))

def window(n):
    """Coefficients of (7), keyed by the backward displacement in units of h/n."""
    if not isinstance(n,int) or n<1:raise ValueError('n positive')
    b=[(-1)**k*sum(comb(n+j-1,j)*comb(j,k) for j in range(k,n+1)) for k in range(n+1)]
    v={0:1}
    def add(k,c):
        v[k]=v.get(k,0)+c;v[k-n]=v.get(k-n,0)-c
    for i,x in enumerate(b):
        add(n+i,-2*x)
        for j,y in enumerate(b):add(2*n+i+j,x*y)
    return b,{k:y for k,y in sorted(v.items()) if y}

if __name__=='__main__':
    print('C(4) upper from C(1..3)',row(10,3,[Q(1,32)]))
    print('Window order 2',window(2))
