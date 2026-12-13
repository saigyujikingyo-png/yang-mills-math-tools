"""Offline finite checks of the coarse posterior, balanced time placements and volume threshold."""
from fractions import Fraction as F
from itertools import product
from decimal import Decimal as D, localcontext
import json
import numpy as np
from circle import matrix
from triple import symmetric_three


def triangle(x,y):
    return .5*np.sum(np.divide((x-y)**2,x+y,out=np.zeros_like(x),where=x+y>0))


def tests(T,near,second,label):
    delta=second-near
    assert delta>=2 and delta%2==0
    T=T/np.linalg.eigvalsh(T)[-1]
    K=lambda j:np.linalg.matrix_power(T,j)
    Z=np.trace(K(2*second))
    A=K(near)
    B=K(second)
    w0=A[:,:,None]*K(delta)[None,:,:]*B[:,None,:]/Z
    assert abs(w0.sum()-1)<2e-12
    target=triangle(w0,w0.transpose(0,2,1))
    hinge=0
    ds=[]
    for i in range(delta+1):
        left=K(i)
        right=K(delta-i)
        den=left[:,None,:,None]*right[None,:,None,:]/Z
        x=den*B[:,:,None,None]*A[None,None,:,:]
        y=den*A[:,:,None,None]*B[None,None,:,:]
        assert abs(x.sum()-1)<2e-12 and abs(y.sum()-1)<2e-12
        ds.append(triangle(x,y))
        if i*2==delta:
            # Conditional means agree at the equal split, before integrating the common point.
            assert np.max(abs((left@B)/(left@A)-(B@left)/(A@left)))<3e-11
            hinge=np.max(abs((A@left)-(left@A)))
    assert abs(ds[0]-target)<8e-13 and max(ds)<=2*target+8e-13
    assert max(abs(x-y) for x,y in zip(ds,ds[::-1]))<8e-13
    assert max(np.diff(ds,n=2))<3e-12 and hinge<1e-12
    return [label,near,second,[round(1e12*x) for x in ds]]


def bound_independent():
    # Compare all pairs of mean-one two-point laws, including the zero atom.
    def d(x,y):
        return (x-y)**2/(x+y) if x+y else F(0)
    p=[]
    for a,b in product(range(9),range(1,12)):
        x=F(a,10)
        y=F(1)+F(b,4)
        p.append(((x,(y-1)/(y-x)),(y,(1-x)/(y-x))))
    def cost(u,v):
        return sum(s*t*d(x,y) for x,s in u for y,t in v)
    diag=[cost(u,u) for u in p]
    for i,u in enumerate(p):
        for j,v in enumerate(p):
            assert cost(u,v)<=diag[i]+diag[j]
    return len(p)**2


def posterior(a):
    # a[j,A,B,Z] uses J with its fair prior. Aggregate the displayed variables.
    def sq(p):
        return ((p[1]-p[0])**2/p.sum(axis=0)).sum()
    keep1=sq(a.sum(axis=2))
    keep2=sq(a.sum(axis=1))
    p=a.sum(axis=1)[:,None,:,:]*a.sum(axis=3)[:,:,:,None]/a.sum(axis=(1,3))[:,None,:,None]
    kl=np.sum(a*np.log(a/p))
    gain=sq(a)-keep2
    assert keep1-keep2<=gain+1e-12 and -1e-12<=gain<=2*kl+1e-12
    return int(keep1>keep2),int(keep1<keep2)


def model(n,k):
    # R=4^n, ell=kn, T has eigenvalues 1 and 1/2. 8 states before replication.
    R=4**n
    l=k*n
    M=R**3
    with localcontext() as c:
        c.prec=95
        c.Emin=-10**15
        def kernel(i,j,t):
            return (1+(1 if i==j else -1)*D(2)**(-t))/2
        def p(z,x,y):
            return kernel(z,x,l)*kernel(x,y,R//2-l)*kernel(y,z,R//2)/(1+D(2)**(-R))
        Aff=sum((p(i,j,h)*p(i,h,j)).sqrt() for i,j,h in product(range(2),repeat=3))
        assert 0<Aff<1
        rate=-(Aff.ln()*M)
        assert D('.24')<rate/(M*D(2)**(-2*l))<D('.26')
        # Guaranteed interval [1-A, 1-A^2] in exact arithmetic. Output is descriptive.
        return [n,k,format(rate,'.9e'),round(10**12*(1-Aff**M)),round(10**12*(1-Aff**(2*M)))]


def check():
    out=[]
    for x in (2,3):
        T=np.array(matrix(x)[0],dtype=float)
        for l,h in ((1,5),(2,4),(2,8),(3,7)):
            out.append(tests(T,l,h,'Z2-'+str(x)))
    T=symmetric_three()
    out.append(tests(T,1,7,'S3'))
    rng=np.random.default_rng(57794)
    for k in range(75):
        d=2+k%5
        M=np.exp(rng.normal(size=(d,d)))
        K=M@M.T+np.eye(d)*(k/25+.01)
        out.append(tests(K,k%4+1,k%4+3+2*(k%5),'abstract'))
    counts=np.zeros(2,dtype=int)
    for _ in range(512):
        base=rng.exponential(size=(1,5,3,1))
        raw=rng.exponential(size=(2,5,3,4))
        raw=raw/raw.sum(axis=3,keepdims=True)*base/(2*base.sum())
        counts+=posterior(raw)
    assert counts.min()>0
    return dict(scale='1e-12',schedules=len(out),bands=sum(len(row[-1]) for row in out),
                full=out[:9],posterior_changes=counts.tolist(),scalar=bound_independent(),
                no_new_samples=True,
                spins=[model(n,k) for n,k in product((6,10,17),(2,3,4))])


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
