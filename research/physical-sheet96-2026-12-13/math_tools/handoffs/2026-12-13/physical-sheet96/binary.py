"""Finite alphabet and drifting-correlation checks for BINARY."""
import itertools
import math
import numpy as np


def phi(x):
    q = math.log1p
    return ((1+x)*q(x)+(1-x)*q(-x))/2


def estimate(n, theta, eps):
    c = -math.log1p(-eps)
    d = max(0., theta - 2*math.sqrt(2*c/n))
    return 2*n*phi(math.sqrt(d)) - n*phi(theta) - c - math.atanh(theta)*math.sqrt(2*n*c)


def check(n, t):
    x = np.asarray(list(itertools.product((-1,1),repeat=n)))
    q = 2**n
    def law(u):
        return np.prod(1+u*x[:,None,:]*x[None,:,:],axis=2)/q
    ch = law(math.sqrt(t))
    p = law(t)/q
    assert np.max(abs(ch.T@ch/q-p))<1e-14
    I = np.log(q*q*p)
    assert abs((p*I).sum()-n*phi(t))<1e-13
    assert abs((p*(I-n*phi(t))**2).sum()-n*(1-t*t)*math.atanh(t)**2)<1e-13
    r = (1-math.sqrt(1-t*t))/2
    b = np.asarray([t**sum(row) for row in itertools.product((0,1),repeat=n)])
    h = np.asarray([r**sum(row)*(1-r)**(n-sum(row)) for row in itertools.product((0,1), repeat=n)])
    assert np.max(abs(np.sort(b)-np.linalg.eigvalsh(p*q)))<1e-12
    assert np.max(abs(np.sort(h)-np.linalg.eigvalsh(np.sqrt(p))**2))<1e-12
    qz = ch[0,:,None]*ch[0,None,:]
    J = np.log(qz/p)
    # By simultaneous sign symmetry any given hidden word has the same law of J.
    assert abs((qz*J).sum()-n*(2*phi(math.sqrt(t))-phi(t)))<1e-12
    checks = 0
    for k in range(1,q+1):
        z = ch[:k].T@ch[:k]/k
        err = abs(z-p).sum()/2
        overlap = np.minimum(p,z)/(1-err)
        assert abs(overlap.sum()-1)<1e-12
        c = -math.log1p(-err)
        for base in (p,z):
            assert np.sum(overlap*np.log(overlap/base))<=c+1e-12
        assert estimate(n,t,err) <= math.log(k)+1e-12
        checks += 1
    return checks


def run():
    tests = sum(check(n,t) for n in range(1,7) for t in (1/100,1/5,1/3,2/3,9/10))
    result=[]
    for l in (4,6,8,10):
        # R=2^(4l), Cg=1/4. The wrap correction is omitted only here.
        M=2**(12*l)
        t=2**(-l)
        base=M*t
        a=estimate(M,t,0.8)/base
        b=(M*(2*phi(math.sqrt(t))-phi(t))+2*base**(2/3)+1)/base
        assert 0<a<1<b+0.2
        result.append([12*l,l,round(a,6),round(b,6)])
    return dict(overlap=tests, scale_log2=result)


if __name__=='__main__':
    print(run())
