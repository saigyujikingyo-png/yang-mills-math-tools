"""AF. Fidelity of antipodal marginals, curvature and discounted tail."""
import numpy as np
from itertools import product

def check(dim,rho,s):
    v = np.arange(1,dim+1,dtype=float)
    v /= np.linalg.norm(v)
    vv = np.outer(v,v)
    P = lambda n: vv+(np.eye(dim)-vv)*rho**n
    F = lambda n: np.log1p((dim-1)*rho**n)
    a = lambda n: F(n)-2*F(2*n)+F(3*n)
    B = lambda n: 2*F(n)-F(2*n)
    D = lambda n: F(n)-F(2*n)
    def p(n):
        return P(n//2)**2/np.exp(F(n))
    l = np.min(P(1))/np.max(P(1))
    assert F(2)<=-2*np.log(l)
    assert rho<=1-l*l+1e-12
    eps = 1.e-11
    for j in range(14):
        n = s*2**j
        x,y = p(n),p(3*n)
        assert abs(x.sum()-1)<eps and abs(y.sum()-1)<eps
        h = np.sqrt(x*y).sum()
        assert abs(-2*np.log(h)-a(n))<eps
        v,w = x.sum(1),y.sum(1)
        cost = 1-np.sqrt(v*w).sum()
        cond = np.sqrt(x/v[:,None]*y/w[:,None]).sum(1)
        cost += np.sqrt(v*w)@(1-cond)
        assert abs(h+cost-1)<eps
        gap = B(n)-B(2*n)
        assert 2*a(n)-eps <= gap <= 2*a(n)+a(2*n)+eps
        assert B(n)<=2/l**2*np.exp(-l*l*(n-2))+eps
        assert D(n)/(n)<=F(n-1)-F(n)+eps
    J = 12
    seq = [a(s*2**j) for j in range(J+1)]
    assert 2*sum(seq[:-1])-eps<=B(s)<=3*sum(seq)-a(s)+B(s*2**J)+eps
    assert sum(2.**(-j)*x for j,x in enumerate(seq[:-1]))<=D(s)+eps
    assert D(s)<=2*sum(2.**(-j)*x for j,x in enumerate(seq))+F(2)/2**J+eps

if __name__=="__main__":
    for d,r,s in product([2,5,17],[.31,.67,.98,.999],[4,6,12]):
        check(d,r,s)
    for M in [16,128,2048,16384]:
        F = lambda n: np.log1p((M-1)*np.exp(n*np.log1p(-1./M**2)))
        assert 2*F(4)-F(8)>np.log(M)-.01
        assert F(4)-F(8)<=-4*np.log1p(-1./M**2)
    print("AF: 504 antipodal and conditional affinity checks, 36 discounted sums, 4 cold-tail obstructions.")

